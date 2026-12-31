"""Regression tests for the maintained visit-based TargetTracker."""

from datetime import datetime, timedelta, timezone
from types import SimpleNamespace
from unittest.mock import Mock

from astropy.coordinates import EarthLocation
from astropy.time import Time
from astropy import units
import pytest

from rubinsforge.tracking.target_tracker import TargetTracker
from rubinsforge.tracking.trail_recording import refracted_altaz

@pytest.mark.parametrize(('kwargs', 'expected'), [
    ({}, {'temperature_C': 12.0, 'pressure_mbar': 750}),
    ({'temperature_C': -5., 'pressure_mbar': 810}, {'temperature_C': -5., 'pressure_mbar': 810}),
])
def test_refracted_altaz_preserves_arguments_and_result(kwargs, expected):
    from rubinsforge.tracking.trail_recording import refracted_altaz

    result = (object(), object(), object())
    apparent = SimpleNamespace(altaz=Mock(return_value=result))

    assert refracted_altaz(apparent, **kwargs) is result
    apparent.altaz.assert_called_once_with(**expected)



@pytest.mark.parametrize(('temperature', 'pressure'), [(12., 750), (-5., 810), (12., 0)])
def test_refracted_altaz_matches_real_skyfield(temperature, pressure):
    import numpy as np
    from skyfield.api import load, wgs84
    from skyfield.positionlib import ICRF
    from rubinsforge.tracking.trail_recording import refracted_altaz

    instant = load.timescale().utc(2026, 1, 1)
    site = wgs84.latlon(-30, -70, elevation_m=2000)  # [m]
    position = ICRF(np.array([1., 2., 3.]), t=instant, center=site)  # [AU]
    expected = position.altaz(temperature_C=temperature, pressure_mbar=pressure)
    actual = refracted_altaz(position, temperature_C=temperature, pressure_mbar=pressure)

    for index, (value, reference) in enumerate(zip(actual, expected)):
        np.testing.assert_array_equal(value.radians if index < 2 else value.au,
                                      reference.radians if index < 2 else reference.au)



@pytest.fixture
def location():
    return EarthLocation.from_geodetic(-70 * units.deg, -30 * units.deg, 2000 * units.m)



def test_explicit_earth_location_is_preserved_without_site_lookup(location, monkeypatch):
    lookup = Mock(side_effect=AssertionError('Explicit location must not trigger a site lookup'))
    monkeypatch.setattr(EarthLocation, 'of_site', lookup)
    observer = object()

    tracker = TargetTracker([], [], observer, location)

    assert tracker.rubin_location_geocentric is location
    assert tracker.rubin_location_astrometric is observer
    lookup.assert_not_called()



def test_default_location_uses_the_existing_site_lookup(location, monkeypatch):
    lookup = Mock(return_value=location)
    monkeypatch.setattr(EarthLocation, 'of_site', lookup)

    tracker = TargetTracker([], [], object())

    assert tracker.rubin_location_geocentric is location
    lookup.assert_called_once_with('rubin')



class ExposureInstant:
    """A hashable time interface for synthetic cache tests, not an orbital clock."""

    def __init__(self, seconds):
        self.seconds = seconds

    def astimezone(self, zone):
        return (datetime(2026, 1, 1, tzinfo=timezone.utc) + timedelta(seconds=self.seconds)).astimezone(zone)

    def to_astropy(self):
        return Time(self.astimezone(timezone.utc))



@pytest.fixture
def moving_observer():
    """Return explicit synthetic positions that change with requested time."""
    def at(instant):
        def observe(target):
            altitude = 35.0 + instant.seconds if target == 'up' else -10.0 + 3 * instant.seconds
            apparent = SimpleNamespace(
                instant=instant, target=target,
                altaz=Mock(return_value=(
                    SimpleNamespace(degrees=altitude),
                    SimpleNamespace(degrees=120.0 + instant.seconds),
                    object(),
                )),
            )
            return SimpleNamespace(apparent=lambda: apparent)
        return SimpleNamespace(observe=observe)
    return SimpleNamespace(at=Mock(side_effect=at))



def test_exposure_cache_replaces_previous_exposure_positions(location, moving_observer):
    tracker = TargetTracker(['up'], ['UP'], moving_observer, location)
    initial, replacement = ExposureInstant(0), ExposureInstant(20)
    tracker.calculate_targets_for_exposure([initial], moving_observer, timezone.utc)

    tracker.calculate_targets_for_exposure([replacement], moving_observer, timezone.utc)

    assert not tracker.has_time_cached(initial)
    assert tracker.has_time_cached(replacement)
    assert tracker.get_skycoords(replacement)[0].alt.degree == 55.0



def test_empty_exposure_is_rejected_without_erasing_a_valid_cache(location, moving_observer):
    tracker = TargetTracker(['up'], ['UP'], moving_observer, location)
    instant = ExposureInstant(0)
    tracker.calculate_targets_for_exposure([instant], moving_observer, timezone.utc)
    previous_entry = tracker.get_targets_at_time(instant)

    with pytest.raises(ValueError, match='At least one exposure time'):
        tracker.calculate_targets_for_exposure([], moving_observer, timezone.utc)

    assert tracker.get_targets_at_time(instant) is previous_entry
    assert tracker.exposure_times == [instant]
    assert tracker.get_targets() == ['up']
    assert tracker.get_names() == ['UP']



def test_constructor_rejects_mismatched_target_and_name_counts(location):
    with pytest.raises(ValueError, match="corresponding name"):
        TargetTracker(["A", "B"], ["A"], object(), location)


def test_exposure_cache_uses_each_timestamp_and_preserves_target_order(location, moving_observer):
    tracker = TargetTracker(["up", "down"], ["UP", "DOWN"], moving_observer, location)
    first, second = ExposureInstant(0), ExposureInstant(10)

    selected = tracker.calculate_targets_for_exposure([first, second], moving_observer, timezone.utc)

    # Target selection belongs to upstream visit construction. The tracker
    # retains every supplied target, even below the horizon.
    assert selected == ["up", "down"]
    assert tracker.get_targets() == ["up", "down"]
    assert tracker.get_names() == ["UP", "DOWN"]
    assert [call.args for call in moving_observer.at.call_args_list] == [(first,), (second,)]
    initial = tracker.get_targets_at_time(first)
    final = tracker.get_targets_at_time(second)
    assert initial is not final

    for instant, entry, expected_altitudes, azimuth in [
        (first, initial, [35.0, -10.0], 120.0),
        (second, final, [45.0, 20.0], 130.0),
    ]:
        assert entry["targets"] == ["up", "down"]
        assert entry["names"] == ["UP", "DOWN"]
        assert tracker.get_targets(instant) == ["up", "down"]
        assert tracker.get_names(instant) == ["UP", "DOWN"]
        assert tracker.get_apparent_positions(instant) is entry["apparent_positions"]
        assert tracker.get_skycoords(instant) is entry["skycoords"]
        for i, altitude in enumerate(expected_altitudes):
            apparent = entry["apparent_positions"][i]
            coord = entry["skycoords"][i]
            assert apparent.instant is instant
            assert apparent.target == entry["targets"][i]
            # No atmospheric refraction, matching satellite alt/az.
            apparent.altaz.assert_called_once_with()
            assert coord.alt.degree == pytest.approx(altitude)
            assert coord.az.degree == pytest.approx(azimuth)
            assert coord.obstime == instant.to_astropy()
            for actual, expected in zip(coord.location.to_geocentric(), location.to_geocentric()):
                assert actual.to_value(units.m) == pytest.approx(
                    expected.to_value(units.m), abs=1e-6
                )
            assert entry["alt_az_tuples"][i] == pytest.approx((altitude, azimuth))

    assert initial["apparent_positions"][0] is not final["apparent_positions"][0]
    assert initial["skycoords"][0] is not final["skycoords"][0]
    assert tracker.get_cache_info() == {
        "cached_times": 2, "exposure_duration": 2, "targets": 2,
    }


def test_empty_target_catalog_keeps_per_timestamp_entries(location, moving_observer):
    tracker = TargetTracker([], [], moving_observer, location)
    instants = [ExposureInstant(0), ExposureInstant(10)]
    selected = tracker.calculate_targets_for_exposure(instants, moving_observer, timezone.utc)

    assert selected == []
    assert tracker.get_targets_at_time(instants[0]) is not tracker.get_targets_at_time(instants[1])
    for instant in instants:
        assert tracker.has_time_cached(instant)
        entry = tracker.get_targets_at_time(instant)
        assert entry["targets"] == entry["names"] == []
        assert entry["apparent_positions"] == entry["skycoords"] == entry["alt_az_tuples"] == []
        assert tracker.get_names(instant) == []
    assert tracker.get_cache_info() == {
        "cached_times": 2, "exposure_duration": 2, "targets": 0,
    }


def test_below_horizon_target_is_not_filtered(location, moving_observer):
    tracker = TargetTracker(["down"], ["DOWN"], moving_observer, location)
    instant = ExposureInstant(0)
    assert tracker.calculate_targets_for_exposure(
        [instant], moving_observer, timezone.utc,
    ) == ["down"]
    assert tracker.get_names(instant) == ["DOWN"]
    assert tracker.get_skycoords(instant)[0].alt.degree == pytest.approx(-10.0)


def test_getters_and_cache_reset(location, moving_observer):
    tracker = TargetTracker(["down", "up"], ["DOWN", "UP"], moving_observer, location)
    instant = ExposureInstant(0)
    assert tracker.get_names() == ["DOWN", "UP"]
    assert tracker.get_targets() is None

    tracker.calculate_targets_for_exposure([instant], moving_observer, timezone.utc)
    assert tracker.get_targets() == ["down", "up"]
    assert tracker.get_names() == ["DOWN", "UP"]
    assert tracker.get_names(instant) == ["DOWN", "UP"]
    assert tracker.has_time_cached(instant)

    tracker.clear_cache()
    assert tracker.get_targets() is None
    assert tracker.get_names() == ["DOWN", "UP"]
    assert not tracker.has_time_cached(instant)
    assert tracker.exposure_times == []
    assert tracker.get_cache_info() == {
        "cached_times": 0, "exposure_duration": 0, "targets": 0,
    }


def test_missing_timestamp_has_clear_error(location, moving_observer):
    tracker = TargetTracker(["up"], ["UP"], moving_observer, location)
    instant = ExposureInstant(0)
    assert not tracker.has_time_cached(instant)
    with pytest.raises(ValueError, match="not calculated"):
        tracker.get_targets_at_time(instant)


def test_two_trackers_have_independent_caches(location, moving_observer):
    first = TargetTracker(["up"], ["UP"], moving_observer, location)
    second = TargetTracker(["down"], ["DOWN"], moving_observer, location)
    instant = ExposureInstant(0)
    first.calculate_targets_for_exposure([instant], moving_observer, timezone.utc)
    second.calculate_targets_for_exposure([instant], moving_observer, timezone.utc)
    assert first.get_names(instant) == ["UP"]
    assert second.get_names(instant) == ["DOWN"]
    first.clear_cache()
    assert second.has_time_cached(instant)
    assert second.get_skycoords(instant)[0].alt.degree == pytest.approx(-10.0)
