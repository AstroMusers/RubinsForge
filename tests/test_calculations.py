"""Regression tests for the maintained RubinsForge calculation pipeline.

Tests use the installed src-layout package and synthetic positions; they do
not download ephemerides or execute deprecated simulation scripts.
"""
from datetime import datetime, timedelta, timezone
from types import SimpleNamespace
from unittest.mock import MagicMock, Mock

import numpy as np
import pytest
from astropy import units
from astropy.coordinates import SkyCoord

from rubinsforge.utils import calculations
from rubinsforge.satellites import satellite_photometry, starlink_sat
from rubinsforge.satellites.satellite_photometry import calculate_observer_brightness
from rubinsforge.tracking import satellite_tracker, trail_recording
from rubinsforge.tracking.satellite_tracker import SatelliteTracker
from rubinsforge.tracking.trail_recording import within_observer_range

def satellite_position(altitude, azimuth):
    return SimpleNamespace(altaz=lambda: (
        SimpleNamespace(degrees=altitude), SimpleNamespace(degrees=azimuth), object(),
    ))



def test_target_filter_includes_either_endpoint_without_changing_single_epoch_calls():
    current = SkyCoord(alt=[60.0, 60.0] * units.deg, az=[40.0, 80.0] * units.deg, frame='altaz')
    previous = SkyCoord(alt=[60.0, 60.0] * units.deg, az=[0.0, 80.0] * units.deg, frame='altaz')
    start, end = satellite_position(60.0, 359.0), satellite_position(60.0, 1.0)

    current_only = calculations.filter_targets(current, end, start)
    both_epochs = calculations.filter_targets(current, end, start, previous_targets_altaz=previous)

    np.testing.assert_array_equal(current_only, [False, False])
    np.testing.assert_array_equal(both_epochs, [True, False])



@pytest.mark.parametrize(('start_az', 'end_az'), [(359.0, 1.0), (1.0, 359.0)])
def test_target_filter_preserves_wraparound_and_inclusive_boundaries(start_az, end_az):
    azimuths = np.array([359.0, 359.5, 0.0, 0.5, 1.0, 1.5, 180.0])
    targets = SkyCoord(alt=np.full(azimuths.size, 60.0) * units.deg, az=azimuths * units.deg, frame='altaz')

    selected = calculations.filter_targets(
        targets, satellite_position(60.0, end_az), satellite_position(60.0, start_az), 0.0,
    )

    np.testing.assert_array_equal(selected, [True, True, True, True, True, False, False])



def test_target_filter_rejects_unaligned_endpoint_lengths():
    with pytest.raises(ValueError, match='same length'):
        calculations.filter_targets([], object(), object(), previous_targets_altaz=[object()])



def test_target_filter_preserves_altitude_and_azimuth_padding():
    targets = SkyCoord(
        alt=[60.0, 60.005, 60.01, 60.0] * units.deg,
        az=[120.015, 120.0, 120.0, 120.02] * units.deg,
        frame='altaz',
    )
    position = satellite_position(60.0, 120.0)

    selected = calculations.filter_targets(targets, position, position, 30.0)

    np.testing.assert_array_equal(selected, [True, True, False, False])



@pytest.mark.parametrize('with_previous', [False, True])
def test_target_filter_preserves_empty_boolean_masks(with_previous):
    position = satellite_position(60.0, 120.0)
    kwargs = {'previous_targets_altaz': []} if with_previous else {}

    selected = calculations.filter_targets([], position, position, **kwargs)

    assert selected.shape == (0,)
    assert selected.dtype == bool



@pytest.mark.parametrize(
    ('first_longitude', 'first_latitude', 'second_longitude', 'second_latitude', 'expected_arcseconds'),
    [
        (0.0, 0.0, 0.0, 0.0, 0.0),
        (0.0, 0.0, 90.0, 0.0, 324000.0),
        (0.0, 0.0, 180.0, 0.0, 648000.0),
        (359.0, 0.0, 1.0, 0.0, 7200.0),
        (0.0, 89.99, 180.0, 89.99, 72.0),
    ],
)
def test_shared_angular_separation_preserves_degree_and_arcsecond_units(first_longitude, first_latitude, second_longitude, second_latitude, expected_arcseconds):
    actual = calculations.manual_angular_separation(
        first_longitude, first_latitude, second_longitude, second_latitude,
    )
    assert actual == pytest.approx(expected_arcseconds, rel=1e-10, abs=1e-8)



def test_angular_separation_remains_finite_for_antipodes_and_preserves_array_shapes():
    latitudes = np.linspace(-89.0, 89.0, 1001)
    with np.errstate(invalid='raise'):
        actual = calculations.manual_angular_separation(
            np.zeros_like(latitudes), latitudes, np.full_like(latitudes, 180.0), -latitudes,
        )
    np.testing.assert_allclose(actual, 648000.0, rtol=1e-13)
    assert actual.shape == latitudes.shape
    broadcast = calculations.manual_angular_separation(
        np.array([[0.0, 90.0], [180.0, 270.0]]), 0.0, np.array([0.0, 90.0]), 0.0,
    )
    np.testing.assert_allclose(broadcast, [[0.0, 0.0], [648000.0, 648000.0]], atol=1e-8)



@pytest.mark.parametrize(('altitudes', 'azimuths', 'heights'), [
    ([30.0, 40.0], [100.0, 120.0], [500000.0, 550000.0]),
    (30.0, 100.0, 500000.0),
    ([], [], []),
])
def test_shared_photometry_preserves_grid_model_and_conversion(altitudes, azimuths, heights, monkeypatch):
    """Check geometry plumbing with explicit synthetic observer and Lumos interfaces."""
    import rubinsforge.satellites.satellite_photometry as satellite_photometry

    observer = Mock()
    observation_time = object()
    sun = object()
    surfaces = object()
    observer.at.return_value.observe.return_value.apparent.return_value.altaz.return_value = (
        SimpleNamespace(degrees=-12.0), SimpleNamespace(degrees=220.0), object(),
    )
    expected_altitudes, expected_azimuths = np.meshgrid(altitudes, azimuths)
    intensities = np.ones_like(expected_altitudes)
    magnitudes = np.full_like(expected_altitudes, 9.0)
    calculator = Mock(return_value=intensities)
    converter = Mock(return_value=magnitudes)
    grid_helper = Mock(wraps=satellite_photometry.brightness_from_angular_grid)
    monkeypatch.setattr(satellite_photometry, 'brightness_from_angular_grid', grid_helper)

    result = calculate_observer_brightness(
        observer, observation_time, sun, altitudes, azimuths, heights,
        surfaces=surfaces, intensity_calculator=calculator, magnitude_converter=converter,
    )

    assert result[0] is intensities
    assert result[1] is magnitudes
    observer.at.assert_called_once_with(observation_time)
    observer.at.return_value.observe.assert_called_once_with(sun)
    actual_surfaces, actual_heights, actual_altitudes, actual_azimuths = calculator.call_args.args
    assert actual_surfaces is surfaces
    assert actual_heights is heights
    np.testing.assert_array_equal(actual_altitudes, expected_altitudes)
    np.testing.assert_array_equal(actual_azimuths, expected_azimuths)
    assert calculator.call_args.kwargs == {'sun_altitude': -12.0, 'sun_azimuth': 220.0, 'include_sun': True, 'include_earthshine': False, 'earth_brdf': None}
    converter.assert_called_once_with(intensities)
    grid_helper.assert_called_once()
    assert grid_helper.call_args.args[0] is surfaces
    assert grid_helper.call_args.args[1] is heights



def test_shared_photometry_slices_after_solar_observation():
    observer, sun, instant = Mock(), object(), object()
    altitudes, azimuths, heights = [0.0, 30.0, 40.0], [0.0, 100.0, 120.0], [0.0, 500000.0, 550000.0]
    class SolarAltitude:
        @property
        def degrees(self):
            altitudes[1] = 31.0
            return -12.0

    def solar_altaz():
        azimuths[1] = 101.0
        heights[1] = 501000.0
        return SolarAltitude(), SimpleNamespace(degrees=220.0), object()
    observer.at.return_value.observe.return_value.apparent.return_value.altaz.side_effect = solar_altaz
    calculator = Mock(return_value=np.ones((2, 2)))
    converter = Mock(return_value=np.zeros((2, 2)))
    surfaces = object()

    actual = calculate_observer_brightness(observer, instant, sun, altitudes, azimuths, heights,
        surfaces=surfaces, intensity_calculator=calculator, magnitude_converter=converter, sample_slice=slice(1, 3))

    assert actual[0] is calculator.return_value and actual[1] is converter.return_value
    assert calculator.call_args.args[0] is surfaces
    np.testing.assert_array_equal(calculator.call_args.args[1], [501000.0, 550000.0])
    expected_altitudes, expected_azimuths = np.meshgrid([31.0, 40.0], [101.0, 120.0])
    np.testing.assert_array_equal(calculator.call_args.args[2], expected_altitudes)
    np.testing.assert_array_equal(calculator.call_args.args[3], expected_azimuths)



@pytest.mark.parametrize(('start', 'clock_value'), [
    (0.0, 0.0), (0.0, 59.9), (0.0, 60.0), (0.0, 120.0), (0.0, -1.0),
    (0.0, float('nan')), (float('nan'), 0.0),
    (0.0, float('inf')), (0.0, -float('inf')),
])
@pytest.mark.parametrize('helper_name', ['guarded_callback', 'guarded_brightness_calculation'])
def test_guarded_photometry_preserves_callback_and_clock_behavior(start, clock_value, helper_name):
    import rubinsforge.satellites.satellite_photometry as satellite_photometry

    clock = Mock(side_effect=[start, clock_value])
    output = object()
    calculate = Mock(return_value=output)
    result = getattr(satellite_photometry, helper_name)(calculate, clock=clock)
    assert clock.call_count == 2
    if np.isfinite(start) and np.isfinite(clock_value):
        assert result is output
        calculate.assert_called_once_with()
    else:
        assert result is None
        calculate.assert_not_called()



@pytest.mark.parametrize('helper_name', ['guarded_callback', 'guarded_brightness_calculation'])
def test_guarded_photometry_propagates_callback_failure(helper_name):
    import rubinsforge.satellites.satellite_photometry as satellite_photometry

    failure = RuntimeError('brightness failed')
    with pytest.raises(RuntimeError, match='brightness failed') as caught:
        getattr(satellite_photometry, helper_name)(Mock(side_effect=failure), clock=lambda: 0.0)
    assert caught.value is failure



@pytest.mark.parametrize(('elapsed', 'runs'), [
    (0.0, True), (2.99, True), (3.0, False), (59.9, False),
    (60.0, True), (61.0, True), (63.0, False), (float('nan'), False),
])
def test_guarded_callback_supports_custom_duration_and_start(elapsed, runs):
    from rubinsforge.satellites.satellite_photometry import guarded_callback

    clock = Mock(side_effect=[5.0, 5.0 + elapsed])
    calculate = Mock(return_value=object())
    result = guarded_callback(calculate, clock=clock, max_duration=3, pass_start=True)
    assert clock.call_count == 2
    if runs:
        assert result is calculate.return_value
        calculate.assert_called_once_with(5.0)
    else:
        assert result is None
        calculate.assert_not_called()



def test_brightness_guard_retains_public_signature_and_delegates(monkeypatch):
    import inspect
    import rubinsforge.satellites.satellite_photometry as satellite_photometry

    guard = Mock(wraps=satellite_photometry.guarded_callback)
    monkeypatch.setattr(satellite_photometry, 'guarded_callback', guard)
    callback = Mock(return_value=object())
    clock = Mock(return_value=0.0)
    result = satellite_photometry.guarded_brightness_calculation(callback, clock=clock)

    assert satellite_photometry.guarded_brightness_calculation.__name__ == 'guarded_brightness_calculation'
    assert str(inspect.signature(satellite_photometry.guarded_brightness_calculation)) == '(calculate, *, clock)'
    assert result is callback.return_value
    guard.assert_called_once_with(callback, clock=clock)



@pytest.mark.parametrize(('distance', 'limit_km', 'expected'), [
    (1999 * units.km, 2000, True), (2000000 * units.m, 2000, False),
    (2500 * units.km, 2000, False), (float('nan') * units.km, 2000, False),
    (500 * units.km, 500, False), (500 * units.km, 501, True),
])
def test_observer_range_preserves_strict_boundary_and_units(distance, limit_km, expected):
    assert bool(within_observer_range(distance, limit_km)) is expected



def target_data(names, altitudes, azimuths):
    """Synthetic target cache in the same format as TargetTracker."""
    return {
        "names": list(names),
        "skycoords": [
            SkyCoord(alt=alt * units.deg, az=az * units.deg, frame="altaz")
            for alt, az in zip(altitudes, azimuths)
        ],
        "apparent_positions": [
            SimpleNamespace(
                radec=lambda: (
                    SimpleNamespace(degrees=0.0),
                    SimpleNamespace(degrees=0.0),
                    None,
                )
            )
            for _ in names
        ],
    }


@pytest.mark.parametrize("offset_arcsec, expected", [(0.0, True), (15.0, False)])
def test_calculated_target_check_closest_approach(offset_arcsec, expected):
    targets = target_data(["target_1"], [60.0 + offset_arcsec / 3600], [120.01])
    result = calculations.calculated_target_check(
        targets, targets,
        satellite_position(60.0, 120.02),
        satellite_position(60.0, 120.00),
        threshold=10.0,
    )
    detected, positions, names, fractions, distances, separations = result
    assert detected is expected
    assert separations == pytest.approx([offset_arcsec], abs=1e-8)
    if expected:
        assert len(positions) == 1
        assert names == ["target_1"]
        assert fractions == pytest.approx([0.5])
        assert distances == pytest.approx([0.0], abs=1e-8)
    else:
        assert positions == names == fractions == distances == []


def test_calculated_target_check_moving_target():
    previous = target_data(["target_1"], [60.0], [120.004])
    current = target_data(["target_1"], [60.0], [120.014])
    result = calculations.calculated_target_check(
        current, previous,
        satellite_position(60.0, 120.020),
        satellite_position(60.0, 120.000),
        threshold=10.0,
    )
    assert result[0] is True
    assert result[2] == ["target_1"]
    assert result[3] == pytest.approx([0.4])
    assert result[4] == pytest.approx([0.0], abs=1e-8)


def test_calculated_target_check_preserves_target_order_and_nonmatches():
    targets = target_data(
        ["far", "crossing", "near_miss"],
        [60.0, 60.0, 60.0 + 15.0 / 3600],
        [180.0, 120.01, 120.01],
    )
    detected, positions, names, fractions, distances, separations = (
        calculations.calculated_target_check(
            targets, targets, satellite_position(60, 120.02),
            satellite_position(60, 120), threshold=10.0,
        )
    )
    assert detected is True
    assert names == ["crossing"]
    assert len(positions) == 1
    assert fractions == pytest.approx([0.5])
    assert distances == pytest.approx([0.0], abs=1e-8)
    assert separations == pytest.approx([0.0, 15.0], abs=1e-8)


def test_calculated_target_check_rejects_mismatched_names():
    current = target_data(["A", "B"], [60, 60], [120, 121])
    previous = target_data(["B", "A"], [60, 60], [121, 120])
    position = satellite_position(60, 120)
    with pytest.raises(ValueError, match="ordering"):
        calculations.calculated_target_check(
            current, previous, position, position, threshold=10,
        )


@pytest.mark.parametrize("targets", [[], ["far"]])
def test_calculated_target_check_empty_candidates(targets):
    data = target_data(targets, [60] * len(targets), [180] * len(targets))
    position = satellite_position(60, 120)
    assert calculations.calculated_target_check(
        data, data, position, position, threshold=10,
    ) == (False, [], [], [], [], [])


def test_calculated_target_check_stationary_relative_position():
    targets = target_data(["target_1"], [60.0], [120.0])
    position = satellite_position(60, 120)
    result = calculations.calculated_target_check(
        targets, targets, position, position, threshold=10,
    )
    assert result[0] is True
    assert result[3] == [0.0]
    assert result[4] == [0.0]


@pytest.mark.parametrize("start,end,expected", [
    (116.0, 124.0, True),  # Crosses even though both endpoints are outside.
    (130.0, 134.0, False),
    (120.0, 120.0, True),
])
def test_check_visit_region_crossing(start, end, expected):
    center = satellite_position(60, 120)
    assert bool(calculations.check_visit_region(
        center, center, satellite_position(60, start),
        satellite_position(60, end), radius=1.0,
    )) is expected


def test_check_visit_region_moving_center():
    assert bool(calculations.check_visit_region(
        satellite_position(60, 116), satellite_position(60, 124),
        satellite_position(60, 120), satellite_position(60, 120),
        radius=1.0,
    ))


def test_check_visit_region_wraparound():
    center = satellite_position(60, 0)
    assert bool(calculations.check_visit_region(
        center, center, satellite_position(60, 359),
        satellite_position(60, 1), radius=0.1,
    ))


def test_check_visit_region_conservative_near_zenith_and_failure():
    assert bool(calculations.check_visit_region(
        satellite_position(81, 0), satellite_position(81, 0),
        satellite_position(60, 180), satellite_position(60, 180),
    ))
    assert bool(calculations.check_visit_region(
        object(), object(), object(), object(),
    ))


def test_satellite_period_uses_exact_endpoints_and_matching_times(monkeypatch):
    class Instant:
        def __init__(self, tt):
            self.tt = tt

        def __lt__(self, other):
            return self.tt < other.tt

    before, start, middle, end, after = map(Instant, range(5))
    starlink, observer, astrometric = MagicMock(), object(), Mock()
    star = object()
    sat_positions = {t: object() for t in (start, middle, end)}
    visit_positions = {t: object() for t in (start, middle, end)}
    difference = starlink.__sub__.return_value
    difference.at.side_effect = sat_positions.__getitem__
    astrometric.at.side_effect = lambda t: SimpleNamespace(
        observe=lambda target: SimpleNamespace(apparent=lambda: visit_positions[t])
    )
    checker = Mock(side_effect=[False, True])
    monkeypatch.setattr(calculations, "check_visit_region", checker)

    assert calculations.satellite_period_crosses_visit(
        starlink, observer, astrometric, start, end,
        [before, end, middle, middle, start, after], star,
    )
    assert [c.args[0] for c in difference.at.call_args_list] == [start, middle, end]
    assert [c.args[0] for c in astrometric.at.call_args_list] == [start, middle, end]
    assert [c.args for c in checker.call_args_list] == [
        (visit_positions[start], visit_positions[middle], sat_positions[start], sat_positions[middle]),
        (visit_positions[middle], visit_positions[end], sat_positions[middle], sat_positions[end]),
    ]


@pytest.mark.parametrize("point", [False, True])
@pytest.mark.parametrize("include_sun,earthshine", [(True, False), (False, True), (True, True)])
def test_photometry_adapters_forward_physical_options(monkeypatch, point, include_sun, earthshine):
    shape = (1, 1) if point else (2, 2)
    intensity = np.full(shape, 2.0)
    magnitude = np.full(shape, 9.0)
    calculate = Mock(return_value=(intensity, magnitude))
    monkeypatch.setattr(calculations, "calculate_observer_brightness", calculate)
    # Run the real compatibility guard with a deterministic clock.
    monkeypatch.setattr(calculations, "time", SimpleNamespace(time=lambda: 0.0))
    observer, instant, sun = object(), object(), object()
    earth_brdf = object() if earthshine else None
    kwargs = dict(include_sun=include_sun, earthshine=earthshine, earth_brdf=earth_brdf)
    if point:
        result = calculations.point_brightness_calculation(
            observer, instant, sun, 30, 100, 500000, **kwargs,
        )
        assert result == (2.0, 9.0)
        assert calculate.call_args.args[5] == 500000
    else:
        result = calculations.brightness_calculation(
            observer, instant, sun, 1, 3, [0, 30, 40], [0, 100, 120],
            [0, 500000, 550000], **kwargs,
        )
        assert result[0] is intensity
        assert result[1] is magnitude
        assert calculate.call_args.kwargs["sample_slice"] == slice(1, 3)
    assert calculate.call_args.args[:3] == (observer, instant, sun)
    options = calculate.call_args.kwargs
    assert options["surfaces"] is starlink_sat.SURFACES_LAB_BRDFS
    assert options["include_sun"] is include_sun
    assert options["include_earthshine"] is earthshine
    assert options["earth_brdf"] is earth_brdf


def test_point_photometry_defaults_to_earth_brdf(monkeypatch):
    function = Mock(return_value=(np.ones((1, 1)), np.zeros((1, 1))))
    monkeypatch.setattr(calculations, "calculate_observer_brightness", function)
    monkeypatch.setattr(calculations, "time", SimpleNamespace(time=lambda: 0.0))
    assert calculations.point_brightness_calculation(
        object(), object(), object(), 30, 120, 500000,
        include_sun=False, earthshine=True,
    ) == (1.0, 0.0)
    assert function.call_args.kwargs["earth_brdf"] is calculations.DEFAULT_EARTH_BRDF


def test_starlink_surface_areas():
    # Values intentionally retained from cont-improvement.
    assert [s.area for s in starlink_sat.SURFACES_LAB_BRDFS] == pytest.approx([3.64, 22.68])


def test_topocentric_geometry_distinguishes_height_from_distance(monkeypatch):
    starlink = MagicMock()
    observer, instant, geocentric, position = object(), object(), object(), Mock()
    starlink.__sub__.return_value.at.return_value = position
    starlink.at.return_value = geocentric
    altitude, azimuth = SimpleNamespace(degrees=60), SimpleNamespace(degrees=120)
    position.altaz.return_value = (altitude, azimuth, 1500 * units.km)
    height_of = Mock(return_value=500 * units.km)
    monkeypatch.setattr(trail_recording, "wgs84", SimpleNamespace(height_of=height_of))

    result = trail_recording.topocentric_altaz(starlink, observer, instant)
    assert result[:3] == (position, altitude, azimuth)
    assert result[3].to_value(units.m) == 500000
    assert result[4].to_value(units.m) == 1500000
    height_of.assert_called_once_with(geocentric)


@pytest.mark.parametrize("distance_km,accepted", [(1999, True), (2000, False), (2500, False)])
def test_record_radec_trail_distinct_height_and_distance(monkeypatch, distance_km, accepted):
    starlink = MagicMock()
    observer = object()
    midnight = datetime(2026, 1, 1, tzinfo=timezone.utc)
    instant = SimpleNamespace(astimezone=lambda zone: midnight + timedelta(hours=1.5))
    position = starlink.__sub__.return_value.at.return_value
    distance = distance_km * units.km
    position.radec.return_value = (SimpleNamespace(hours=2.5), SimpleNamespace(degrees=-15), distance)
    position.altaz.return_value = (SimpleNamespace(degrees=60), SimpleNamespace(degrees=120), distance)
    monkeypatch.setattr(trail_recording, "wgs84", SimpleNamespace(height_of=Mock(return_value=500 * units.km)))
    buffers = {name: [] for name in ("sat_ra", "sat_dec", "sat_dist", "sat_t", "sat_al", "sat_az", "sat_hght")}
    result = trail_recording.record_radec_trail(
        starlink, observer, instant, midnight, timezone.utc, **buffers,
    )
    if accepted:
        assert result is position
        assert buffers == dict(sat_ra=[2.5], sat_dec=[-15], sat_dist=[distance_km * 1000],
                               sat_t=[1.5], sat_al=[60], sat_az=[120], sat_hght=[500000])
    else:
        assert result is None
        assert all(not values for values in buffers.values())


FIELDS = ("alt", "az", "height", "distance", "topocentric", "time", "satellite_name")


def test_tracker_position_state_and_resets():
    tracker = SatelliteTracker()
    assert tracker.get_current_position() == dict.fromkeys(FIELDS)
    assert tracker.get_previous_position() == dict.fromkeys(FIELDS)
    p0, p1, t0, t1 = object(), object(), object(), object()
    tracker._update_positions(SimpleNamespace(degrees=60), SimpleNamespace(degrees=120),
                              500 * units.km, 1500 * units.km, p0, t0, "starlink")
    first = tracker.get_current_position()
    tracker._update_positions(SimpleNamespace(degrees=61), SimpleNamespace(degrees=121),
                              501 * units.km, 1400 * units.km, p1, t1, "starlink")
    assert tracker.get_previous_position() == first
    assert tracker.current_height == 501000
    assert tracker.current_distance == 1400000
    assert tracker.get_height_km() == 501
    assert tracker.get_distance_km() == 1400
    assert tracker.get_previous_height_km() == 500
    assert tracker.get_previous_distance_km() == 1500
    tracker.position_history.append("entry")
    assert SatelliteTracker().position_history == []
    tracker.reset_current_position()
    assert tracker.get_current_position() == dict.fromkeys(FIELDS)
    assert tracker.get_previous_position() == first
    tracker.reset_all_positions()
    assert tracker.get_previous_position() == dict.fromkeys(FIELDS)
    assert tracker.position_history == ["entry"]


def test_tracker_event_brightness_uses_event_time_and_height(monkeypatch):
    starlink, observer, astrometric, sun, instant = (object() for _ in range(5))
    geometry = Mock(return_value=(object(), SimpleNamespace(degrees=60), SimpleNamespace(degrees=120),
                                  500 * units.km, 1500 * units.km))
    brightness = Mock(return_value=(2.0, 9.0))
    monkeypatch.setattr(satellite_tracker, "topocentric_altaz", geometry)
    monkeypatch.setattr(satellite_tracker, "point_brightness_calculation", brightness)
    tracker = SatelliteTracker()
    assert tracker.brightness_calculation_at_event_time(
        starlink, observer, astrometric, sun, instant, include_sun=False, earthshine=True,
    ) == (2.0, 9.0)
    geometry.assert_called_once_with(starlink, observer, instant)
    brightness.assert_called_once_with(astrometric, instant, sun, [60], [120], 500000,
                                       include_sun=False, earthshine=True)
    assert tracker.get_current_position() == dict.fromkeys(FIELDS)


@pytest.mark.parametrize("seconds", [2.0, 0.0, -1.0])
def test_velocity_units_and_nonpositive_intervals(seconds):
    tracker = SatelliteTracker()
    initial = datetime(2026, 1, 1, tzinfo=timezone.utc)
    tracker.previous_alt, tracker.previous_az = 80.0, 0.0
    tracker.current_alt, tracker.current_az = 80.0, 1.0
    tracker.previous_time = SimpleNamespace(utc_datetime=lambda: initial)
    tracker.current_time = SimpleNamespace(utc_datetime=lambda: initial + timedelta(seconds=seconds))
    actual = tracker.calculate_angular_velocity()
    if seconds <= 0:
        assert actual is None
    else:
        first = SkyCoord(alt=80 * units.deg, az=0 * units.deg, frame="altaz")
        second = SkyCoord(alt=80 * units.deg, az=1 * units.deg, frame="altaz")
        assert actual == pytest.approx(first.separation(second).arcsecond / seconds, rel=1e-12)


def test_velocity_zero_motion_and_missing_positions():
    tracker = SatelliteTracker()
    assert tracker.calculate_angular_velocity() is None
    initial = datetime(2026, 1, 1, tzinfo=timezone.utc)
    tracker.previous_alt = tracker.current_alt = 80.0
    tracker.previous_az = tracker.current_az = 0.0
    tracker.previous_time = SimpleNamespace(utc_datetime=lambda: initial)
    tracker.current_time = SimpleNamespace(utc_datetime=lambda: initial + timedelta(seconds=1))
    assert tracker.calculate_angular_velocity() == 0.0
    tracker.previous_time = None
    assert tracker.calculate_angular_velocity() is None


@pytest.mark.xfail(strict=True, reason=(
    "Endpoint-only coarse filtering can discard a moving target that crosses "
    "the satellite path between samples. Remove this marker when fixed."
))
def test_moving_target_crosses_between_two_outside_endpoints():
    # Both endpoint offsets exceed the coarse padding, but the relative
    # trajectory crosses the stationary satellite exactly halfway through.
    previous = target_data(["crossing"], [59.98], [120.0])
    current = target_data(["crossing"], [60.02], [120.0])
    position = satellite_position(60.0, 120.0)
    result = calculations.calculated_target_check(
        current, previous, position, position, threshold=10.0,
    )
    assert result[0] is True
    assert result[2] == ["crossing"]
    assert result[3] == pytest.approx([0.5])
    assert result[4] == pytest.approx([0.0], abs=1e-8)
