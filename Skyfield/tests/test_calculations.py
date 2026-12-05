import ast
from datetime import datetime, timedelta, timezone
import io
import logging
from pathlib import Path
import subprocess
import sys
from types import ModuleType, SimpleNamespace
from unittest.mock import MagicMock, Mock, call

from astropy import units
from astropy.coordinates import SkyCoord, angular_separation
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
import numpy as np
import pytest

from satellite_photometry import calculate_observer_brightness
from trail_recording import record_radec_trail, topocentric_altaz, within_observer_range


@pytest.fixture
def calculations():
    """Load the checked helper without importing optional satellite pipelines."""
    path = Path(__file__).parents[1] / 'src' / 'utils' / 'calculations.py'
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    imports = [node for node in tree.body if isinstance(node, ast.ImportFrom)
               and node.module in ('trail_recording', 'satellite_photometry')]
    definitions = [node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name in {'target_check', 'trail_event', 'point_trail_event', 'record_radec_trail', 'filter_targets', 'manual_angular_separation', 'brightness_calculation', 'point_brightness_calculation'}]
    namespace = {
        'time': SimpleNamespace(time=lambda: 0.0),
        'logger': logging.getLogger('rubinsforge.test.target_check'),
        'u': units,
        'np': np,
        'angular_separation': angular_separation,
        'calculate_observer_brightness': calculate_observer_brightness,
    }
    exec(compile(ast.Module(body=imports + definitions, type_ignores=[]), str(path), 'exec'), namespace)
    return namespace


def test_root_starlink_model_preserves_surface_parameters(monkeypatch):
    import runpy

    lumos = ModuleType('lumos')
    lumos.__path__ = []
    geometry = ModuleType('lumos.geometry')
    brdf = ModuleType('lumos.brdf')
    brdf.__path__ = []
    library = ModuleType('lumos.brdf.library')
    geometry.Surface = Mock(side_effect=lambda area, normal, model: SimpleNamespace(area=area, normal=normal, model=model))
    library.BINOMIAL = Mock(side_effect=lambda values_b, values_c, **kwargs:
                           SimpleNamespace(values_b=values_b, values_c=values_c, options=kwargs))
    library.PHONG = Mock(side_effect=lambda *parameters: parameters)
    for name, module in (('lumos', lumos), ('lumos.geometry', geometry),
                         ('lumos.brdf', brdf), ('lumos.brdf.library', library)):
        monkeypatch.setitem(sys.modules, name, module)
    monkeypatch.delitem(sys.modules, 'starlink_models', raising=False)
    source = Path(__file__).parents[1] / 'starlink_sat.py'
    model = runpy.run_path(str(source))
    laboratory, inferred = model['SURFACES_LAB_BRDFS'], model['SURFACES_INFER_BRDFS']
    assert [surface.area for surface in laboratory] == [3.65, 22]
    assert [surface.area for surface in inferred] == [1.0, 1.0]
    np.testing.assert_array_equal(model['chassis_normal'], [0, 0, -1])
    np.testing.assert_array_equal(model['solar_array_normal'], [0, 1, 0])
    np.testing.assert_array_equal(laboratory[0].model.values_b, [[3.34, -98.085]])
    np.testing.assert_array_equal(laboratory[0].model.values_c,
                                  [[-999.999, 867.538, 1000., 1000., -731.248, 618.552, -294.054, 269.248, -144.853, 75.196]])
    np.testing.assert_array_equal(model['B'], [[0.534, -20.409]])
    np.testing.assert_array_equal(model['C'], [[-527.765, 1000., -676.579, 430.596, -175.806, 57.879]])
    assert laboratory[0].model.options == {'d': 3.0, 'l1': -5}
    assert laboratory[1].model.options == {'d': 3.0, 'l1': -3}
    assert laboratory[0].normal is inferred[0].normal is model['chassis_normal']
    assert laboratory[1].normal is inferred[1].normal is model['solar_array_normal']
    assert laboratory[1].model.values_b is model['B'] and laboratory[1].model.values_c is model['C']
    assert [surface.model for surface in inferred] == [(0.34, 0.40, 8.9), (0.15, 0.25, 0.26)]


@pytest.mark.parametrize(('altitudes', 'azimuths', 'heights'), [
    ([30.0, 40.0], [100.0, 120.0], [500000.0, 550000.0]),
    (30.0, 100.0, 500000.0),
    ([], [], []),
])
def test_shared_photometry_preserves_grid_model_and_conversion(altitudes, azimuths, heights, monkeypatch):
    """Check geometry plumbing with explicit synthetic observer and Lumos interfaces."""
    import satellite_photometry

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
    assert calculator.call_args.kwargs == {'sun_altitude': -12.0, 'sun_azimuth': 220.0, 'include_earthshine': False}
    converter.assert_called_once_with(intensities)
    grid_helper.assert_called_once()
    assert grid_helper.call_args.args[0] is surfaces
    assert grid_helper.call_args.args[1] is heights


def test_legacy_brightness_uses_shared_grid_without_reobserving_sun(monkeypatch, capsys):
    import runpy
    import satellite_photometry
    import skyfield.api

    source = Path(__file__).parents[1] / 'brightness.py'
    earth, observer, satellite, observatory, instant, sun = MagicMock(), Mock(), MagicMock(), object(), object(), object()
    earth.__add__.return_value = observer
    observer.at.return_value.observe.return_value.apparent.return_value.altaz.return_value = (
        SimpleNamespace(degrees=-12.0, dstr=lambda: '-12 deg'),
        SimpleNamespace(degrees=220.0, dstr=lambda: '220 deg'), 'sun distance',
    )
    satellite.__sub__.return_value.at.return_value.altaz.return_value = (None, None, 500000.0 * units.m)
    magnitudes = np.full((180, 90), 10.0)
    magnitudes[20, 30] = 4.0
    intensity = np.full((180, 90), 0.1)
    lumos = ModuleType('lumos')
    lumos.__path__ = []
    lumos.calculator = ModuleType('lumos.calculator')
    lumos.calculator.get_intensity_observer_frame = Mock(return_value=intensity)
    lumos.conversions = SimpleNamespace(intensity_to_ab_mag=Mock(return_value=magnitudes))
    lumos.plot = ModuleType('lumos.plot')
    lumos.brdf = ModuleType('lumos.brdf')
    lumos.brdf.__path__ = []
    lumos.brdf.library = ModuleType('lumos.brdf.library')
    starlink = ModuleType('starlink_sat')
    starlink.SURFACES = object()
    for name, module in (('lumos', lumos), ('lumos.calculator', lumos.calculator),
                         ('lumos.plot', lumos.plot), ('lumos.brdf', lumos.brdf),
                         ('lumos.brdf.library', lumos.brdf.library), ('starlink_sat', starlink)):
        monkeypatch.setitem(sys.modules, name, module)
    loader = Mock(return_value={'earth': earth, 'sun': sun})
    monkeypatch.setattr(skyfield.api, 'load', loader)
    shared = Mock(wraps=satellite_photometry.brightness_from_angular_grid)
    monkeypatch.setattr(satellite_photometry, 'brightness_from_angular_grid', shared)
    namespace = runpy.run_path(str(source))

    assert namespace['calculate_brightness'](satellite, observatory, instant) == 4.0
    loader.assert_called_once_with('de421.bsp')
    observer.at.assert_called_once_with(instant)
    observer.at.return_value.observe.assert_called_once_with(sun)
    satellite.__sub__.assert_called_once_with(observatory)
    shared.assert_called_once()
    actual_surfaces, height, altitudes, azimuths, solar_altitude, solar_azimuth = shared.call_args.args
    assert actual_surfaces is starlink.SURFACES and height == 500000.0
    np.testing.assert_array_equal(altitudes, np.meshgrid(np.linspace(0, 90, 90), np.linspace(0, 360, 180))[0])
    np.testing.assert_array_equal(azimuths, np.meshgrid(np.linspace(0, 90, 90), np.linspace(0, 360, 180))[1])
    assert (solar_altitude, solar_azimuth) == (-12.0, 220.0)
    lumos.conversions.intensity_to_ab_mag.assert_called_once_with(intensity)
    assert capsys.readouterr().out == ('-12 deg\n220 deg\nsun distance\n sat height  500000.0\n'
                                       'Brightest: 4.0 AB Magnitude\nAltitude: 30°\nAzimuth: 40°\n')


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
    import satellite_photometry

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
    import satellite_photometry

    failure = RuntimeError('brightness failed')
    with pytest.raises(RuntimeError, match='brightness failed') as caught:
        getattr(satellite_photometry, helper_name)(Mock(side_effect=failure), clock=lambda: 0.0)
    assert caught.value is failure


@pytest.mark.parametrize(('elapsed', 'runs'), [
    (0.0, True), (2.99, True), (3.0, False), (59.9, False),
    (60.0, True), (61.0, True), (63.0, False), (float('nan'), False),
])
def test_guarded_callback_supports_custom_duration_and_start(elapsed, runs):
    from satellite_photometry import guarded_callback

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
    import satellite_photometry

    guard = Mock(wraps=satellite_photometry.guarded_callback)
    monkeypatch.setattr(satellite_photometry, 'guarded_callback', guard)
    callback = Mock(return_value=object())
    clock = Mock(return_value=0.0)
    result = satellite_photometry.guarded_brightness_calculation(callback, clock=clock)

    assert satellite_photometry.guarded_brightness_calculation.__name__ == 'guarded_brightness_calculation'
    assert str(inspect.signature(satellite_photometry.guarded_brightness_calculation)) == '(calculate, *, clock)'
    assert result is callback.return_value
    guard.assert_called_once_with(callback, clock=clock)


@pytest.mark.parametrize('point', [False, True])
@pytest.mark.parametrize('timing_guard', [False, True])
def test_maintained_photometry_adapters_preserve_surface_choice_shape_and_guard(calculations, point, timing_guard):
    """Preserve public adapters with explicit synthetic observer/Lumos interfaces."""
    from satellite_photometry import guarded_callback

    assert calculations['guarded_callback'] is guarded_callback
    guard = Mock(wraps=guarded_callback)
    calculations['guarded_callback'] = guard
    observer = Mock()
    observation_time = object()
    sun = object()
    observer.at.return_value.observe.return_value.apparent.return_value.altaz.return_value = (
        SimpleNamespace(degrees=-12.0), SimpleNamespace(degrees=220.0), object(),
    )
    intensities = np.full((1, 1) if point else (2, 2), 2.0)
    magnitudes = np.full_like(intensities, 9.0)
    calculator = Mock(return_value=intensities)
    surfaces = object()
    calculations.update(
        lumos=SimpleNamespace(calculator=SimpleNamespace(get_intensity_observer_frame=calculator), conversions=SimpleNamespace(intensity_to_ab_mag=Mock(return_value=magnitudes))),
        starlink_sat=SimpleNamespace(SURFACES_LAB_BRDFS=surfaces),
        time=SimpleNamespace(time=Mock(side_effect=[0.0, np.nan if timing_guard else 0.0])),
    )

    if point:
        result = calculations['point_brightness_calculation'](observer, observation_time, sun, 30.0, 100.0, 500000.0)
    else:
        result = calculations['brightness_calculation'](observer, observation_time, sun, 1, 3, [0, 30, 40], [0, 100, 120], [0, 500000, 550000])

    guard.assert_called_once()
    assert calculations['time'].time.call_count == 2
    if timing_guard:
        assert result is None
        calculator.assert_not_called()
        observer.at.assert_not_called()
    else:
        assert calculator.call_args.args[0] is surfaces
        np.testing.assert_array_equal(calculator.call_args.args[1], 500000.0 if point else [500000, 550000])
        if point:
            assert result == (2.0, 9.0)
        else:
            assert result[0] is intensities
            assert result[1] is magnitudes


@pytest.mark.parametrize('path', sorted(Path(__file__).parents[1].glob('skyfield_101224_positions_and_contamination_final_ver*.py')) + [
    Path(__file__).parents[1] / 'skyfield_101224_positions_and_contamination_targetpos_funct.py'
], ids=lambda path: path.name)
@pytest.mark.parametrize('timing_guard', [False, True])
def test_historical_photometry_adapters_keep_current_time_and_inferred_surfaces(path, timing_guard):
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    imports = [node for node in tree.body if isinstance(node, ast.ImportFrom) and node.module == 'satellite_photometry']
    assert any(alias.name == 'calculate_observer_brightness' for node in imports for alias in node.names)
    node = next(node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name == 'brightness_calculation')
    observer = Mock()
    observer.at.return_value.observe.return_value.apparent.return_value.altaz.return_value = (
        SimpleNamespace(degrees=-12.0), SimpleNamespace(degrees=220.0), object(),
    )
    intensities = np.ones((2, 2))
    magnitudes = np.full((2, 2), 9.0)
    calculator = Mock(return_value=intensities)
    surfaces = object()
    timestamp = object()
    namespace = {
        'time': SimpleNamespace(time=Mock(side_effect=[0.0, np.nan]) if timing_guard else lambda: 0.0),
        'lumos': SimpleNamespace(calculator=SimpleNamespace(get_intensity_observer_frame=calculator), conversions=SimpleNamespace(intensity_to_ab_mag=Mock(return_value=magnitudes))),
        'starlink_sat': SimpleNamespace(SURFACES_INFER_BRDFS=surfaces), 'ti': timestamp,
    }
    exec(compile(ast.Module(body=imports + [node], type_ignores=[]), str(path), 'exec'), namespace)
    args = (observer, object(), 1, 3, [0, 30, 40], [0, 100, 120], [0, 500000, 550000])

    result = namespace['brightness_calculation'](*args)

    if timing_guard:
        assert result is None
        observer.at.assert_not_called()
        calculator.assert_not_called()
    else:
        assert result[0] is intensities and result[1] is magnitudes
        assert calculator.call_args.args[0] is surfaces
        np.testing.assert_array_equal(calculator.call_args.args[1], [500000, 550000])
        observer.at.assert_called_once_with(timestamp)
        next_time = object()
        namespace['ti'] = next_time
        namespace['brightness_calculation'](*args)
        assert observer.at.call_args_list == [call(timestamp), call(next_time)]


@pytest.mark.parametrize('path', sorted(Path(__file__).parents[1].glob('skyfield_101224_positions_and_contamination_final_ver*.py')) + [
    Path(__file__).parents[1] / 'skyfield_101224_positions_and_contamination_targetpos_funct.py'
], ids=lambda path: path.name)
@pytest.mark.parametrize('timing_guard', [False, True])
def test_historical_photometry_defers_missing_context(path, timing_guard):
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    imports = [node for node in tree.body if isinstance(node, ast.ImportFrom) and node.module == 'satellite_photometry']
    function = next(node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name == 'brightness_calculation')
    namespace = {'time': SimpleNamespace(time=Mock(side_effect=[0.0, np.nan if timing_guard else 0.0]))}
    exec(compile(ast.Module(body=imports + [function], type_ignores=[]), str(path), 'exec'), namespace)
    observer = Mock()
    arguments = (observer, object(), 0, 1, [1.0], [2.0], [3.0])
    if timing_guard:
        assert namespace['brightness_calculation'](*arguments) is None
    else:
        with pytest.raises(NameError, match='ti'):
            namespace['brightness_calculation'](*arguments)
    observer.at.assert_not_called()


def test_shared_photometry_cold_import_does_not_load_optional_pipeline_dependencies():
    subprocess.run(
        [sys.executable, '-c', "import sys; import satellite_photometry; assert all(name not in sys.modules for name in ('skyfield', 'lumos', 'src'))"],
        cwd=Path(__file__).parents[1], capture_output=True, text=True, check=True,
    )


def test_trail_recorder_is_packaged_and_imported_without_satellite_pipeline():
    try:
        import tomllib
    except ModuleNotFoundError:
        import tomli as tomllib

    root = Path(__file__).parents[1]
    metadata = root / 'pyproject.toml'
    print(f'Reading from {metadata}...')
    configuration = tomllib.loads(metadata.read_text())
    assert 'trail_recording' in configuration['tool']['setuptools']['py-modules']
    path = root / 'src' / 'utils' / 'calculations.py'
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    imports = [node for node in tree.body if isinstance(node, ast.ImportFrom) and node.module == 'trail_recording']
    assert len(imports) == 1
    namespace = {}
    exec(compile(ast.Module(body=imports, type_ignores=[]), str(path), 'exec'), namespace)
    assert namespace['record_radec_trail'] is record_radec_trail
    assert namespace['topocentric_altaz'] is topocentric_altaz
    subprocess.run(
        [sys.executable, '-c', "import sys; import trail_recording; assert all(name not in sys.modules for name in ('skyfield', 'lumos', 'src'))"],
        cwd=root, capture_output=True, text=True, check=True,
    )


@pytest.mark.parametrize('debug_enabled', [False, True])
@pytest.mark.parametrize(('arcseconds', 'expected'), [(5.0, True), (10.0, True), (11.0, False)])
def test_target_check_uses_supplied_altaz_and_preserves_threshold_behavior(calculations, caplog, debug_enabled, arcseconds, expected):
    target = object()
    coordinates = [SimpleNamespace(degrees=40.0), SimpleNamespace(degrees=120.0), object()]
    topocentric = Mock()
    topocentric.separation_from.return_value = SimpleNamespace(arcseconds=lambda: arcseconds)
    separations = []
    level = logging.DEBUG if debug_enabled else logging.CRITICAL

    with caplog.at_level(level, logger=calculations['logger'].name):
        result = calculations['target_check'](target, coordinates, topocentric, separations, 10.0)

    assert result is expected
    assert separations == [arcseconds]
    topocentric.separation_from.assert_called_once_with(target)
    if debug_enabled and expected:
        assert any('40.0 , 120.0' in message for message in caplog.messages)


@pytest.mark.parametrize('filename', ['skyfield_sim.py', 'skyfield_sim_new.py'])
def test_pipeline_target_check_calls_match_the_shared_signature(calculations, filename):
    path = Path(__file__).parents[1] / 'scripts' / filename
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    calls = [
        node for node in ast.walk(tree)
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == 'target_check'
    ]
    assert len(calls) == 1
    topocentric = Mock()
    topocentric.separation_from.return_value = SimpleNamespace(arcseconds=lambda: 5.0)
    separations = []
    namespace = {
        **calculations,
        'target_appr': object(),
        'target_altaz': [SimpleNamespace(degrees=40.0), SimpleNamespace(degrees=120.0), object()],
        'topocentric': topocentric, 'separation': separations, 'treshold': 10.0,
    }

    result = eval(compile(ast.Expression(calls[0]), str(path), 'eval'), namespace)

    assert result is True
    assert separations == [5.0]


@pytest.mark.parametrize(('elapsed', 'allowed'), [
    (0.0, True), (2.99, True), (3.0, False), (59.9, False),
    (60.0, True), (61.0, True), (63.0, False), (float('nan'), False),
])
def test_target_check_reuses_guard_and_preserves_elapsed_log(calculations, caplog, elapsed, allowed):
    from satellite_photometry import guarded_callback

    assert calculations['guarded_callback'] is guarded_callback
    guard = Mock(wraps=guarded_callback)
    calculations['guarded_callback'] = guard
    clock = Mock(side_effect=[10.0, 10.0 + elapsed, 14.0])
    calculations['time'] = SimpleNamespace(time=clock)
    topocentric = Mock()
    topocentric.separation_from.return_value = SimpleNamespace(arcseconds=lambda: 5.0)
    coordinates = [SimpleNamespace(degrees=40.0), SimpleNamespace(degrees=120.0)]
    separations = []
    with caplog.at_level(logging.DEBUG, logger=calculations['logger'].name):
        result = calculations['target_check'](object(), coordinates, topocentric, separations, 10.0)

    assert result is (True if allowed else None)
    assert clock.call_count == (3 if allowed else 2)
    assert separations == ([5.0] if allowed else [])
    assert topocentric.separation_from.call_count == int(allowed)
    assert ('target check done 4.0 seconds' in caplog.messages) is allowed
    guard.assert_called_once()
    assert guard.call_args.kwargs['max_duration'] == 3
    assert guard.call_args.kwargs['pass_start'] is True


@pytest.mark.parametrize('elapsed', [3.0, 3.1])
def test_target_check_preserves_timeout_return_without_computing_separation(calculations, elapsed):
    calculations['time'] = SimpleNamespace(time=Mock(side_effect=[0.0, elapsed]))
    topocentric = Mock()
    separations = []

    result = calculations['target_check'](object(), [], topocentric, separations, 10.0)

    assert result is None
    assert separations == []
    topocentric.separation_from.assert_not_called()


def test_geocentric_radec_position_matches_skyfield():
    from skyfield.api import load, wgs84
    from skyfield.positionlib import position_of_radec
    from trail_recording import geocentric_radec_position

    instant = load.timescale(builtin=True).utc(2026, 1, 1)
    expected = position_of_radec(2.5, -4., t=instant, center=399)
    actual = geocentric_radec_position(2.5, -4., instant, position_factory=position_of_radec)
    np.testing.assert_array_equal(actual.xyz.au, expected.xyz.au)
    expected_subpoint, actual_subpoint = wgs84.subpoint(expected), wgs84.subpoint(actual)
    assert actual_subpoint.latitude.degrees == expected_subpoint.latitude.degrees
    assert actual_subpoint.longitude.degrees == expected_subpoint.longitude.degrees


@pytest.mark.parametrize('version', ['2', '3', '4', '5'])
@pytest.mark.parametrize('coordinates', [[], [(12.5, -4.0), (359.0, 7.0)]])
def test_historical_catalog_targets_reuse_radec_subpoint(version, coordinates):
    from trail_recording import geocentric_radec_position

    path = Path(__file__).parents[1] / f'skyfield_101224_positions_and_contamination_final_ver{version}.py'
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    imports = [node for node in tree.body if isinstance(node, ast.ImportFrom) and node.module == 'trail_recording']
    loop = next(node for node in ast.walk(tree) if isinstance(node, ast.For)
                and any(isinstance(item, ast.Assign) and isinstance(item.value, ast.Call)
                        and isinstance(item.value.func, ast.Name) and item.value.func.id == 'geocentric_radec_position'
                        for item in node.body))
    namespace = {}
    exec(compile(ast.Module(body=imports, type_ignores=[]), str(path), 'exec'), namespace)
    assert namespace['geocentric_radec_position'] is geocentric_radec_position
    shared = Mock(wraps=geocentric_radec_position)
    positions = [object() for item in coordinates]
    subpoints = [object() for item in coordinates]
    position_factory = Mock(side_effect=positions)
    subpoint_factory = Mock(side_effect=subpoints)
    instant = object()
    namespace.update(geocentric_radec_position=shared, data=coordinates, ra_i=[ra for ra, dec in coordinates],
                     dec_i=[dec for ra, dec in coordinates], obs_start=instant, targets=[],
                     sf=SimpleNamespace(positionlib=SimpleNamespace(position_of_radec=position_factory)),
                     wgs84=SimpleNamespace(subpoint=subpoint_factory))

    exec(compile(ast.Module(body=[loop], type_ignores=[]), str(path), 'exec'), namespace)

    assert namespace['targets'] == subpoints
    assert shared.call_count == len(coordinates)
    assert position_factory.call_args_list == [call(ra, dec, t=instant, center=399) for ra, dec in coordinates]
    assert subpoint_factory.call_args_list == [call(position) for position in positions]
    if coordinates:
        assert namespace['target_i'] is positions[-1]


@pytest.mark.parametrize('version', ['4.1', '4.1.1', '4.1.2', '4.2 .2', '4.2.1', '4.2'])
@pytest.mark.parametrize('altitude', [29.9, 30., 30.1, float('nan')])
def test_historical_apparent_target_filter_uses_shared_geometry(version, altitude):
    from trail_recording import apparent_target_altaz, geocentric_radec_position

    path = Path(__file__).parents[1] / f'skyfield_101224_positions_and_contamination_final_ver{version}.py'
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    imports = [node for node in tree.body if isinstance(node, ast.ImportFrom) and node.module == 'trail_recording']
    loop = next(node for node in ast.walk(tree) if isinstance(node, ast.For)
                and isinstance(node.target, ast.Name) and node.target.id == 'target'
                and any(isinstance(item, ast.Assign) and isinstance(item.value, ast.Call)
                        and isinstance(item.value.func, ast.Name)
                        and item.value.func.id == 'apparent_target_altaz' for item in node.body))
    namespace = {}
    exec(compile(ast.Module(body=imports, type_ignores=[]), str(path), 'exec'), namespace)
    assert namespace['apparent_target_altaz'] is apparent_target_altaz
    assert namespace['geocentric_radec_position'] is geocentric_radec_position
    shared = Mock(wraps=apparent_target_altaz)
    position_helper = Mock(wraps=geocentric_radec_position)
    observer, observer_at, observed, apparent = Mock(), Mock(), Mock(), Mock()
    target, instant = object(), object()
    observer.at.return_value = observer_at
    observer_at.observe.return_value = observed
    observed.apparent.return_value = apparent
    altitude_angle, azimuth, height = SimpleNamespace(degrees=altitude), object(), object()
    apparent.altaz.return_value = (altitude_angle, azimuth, height)
    ra, dec, distance = SimpleNamespace(hours=2.), SimpleNamespace(degrees=-4.), object()
    apparent.radec.return_value = (ra, dec, distance)
    position, subpoint = object(), object()
    position_of_radec, wgs84 = Mock(return_value=position), Mock()
    wgs84.subpoint.return_value = subpoint
    namespace.update(apparent_target_altaz=shared, geocentric_radec_position=position_helper,
                     targets=[target], rubinobs_astr=observer, ti=instant,
                     sf=SimpleNamespace(positionlib=SimpleNamespace(position_of_radec=position_of_radec)),
                     wgs84=wgs84, filt_targets=[])

    exec(compile(ast.Module(body=[loop], type_ignores=[]), str(path), 'exec'), namespace)

    shared.assert_called_once_with(observer, target, instant)
    observer.at.assert_called_once_with(instant)
    observer_at.observe.assert_called_once_with(target)
    observed.apparent.assert_called_once_with()
    apparent.altaz.assert_called_once_with()
    assert namespace['topocentric_t'] is observed and namespace['appr'] is apparent
    assert namespace['alt_t'] is altitude_angle and namespace['az_t'] is azimuth and namespace['height'] is height
    assert namespace['filt_targets'] == ([subpoint] if altitude > 30 else [])
    assert apparent.radec.call_count == position_of_radec.call_count == wgs84.subpoint.call_count == int(altitude > 30)
    assert position_helper.call_count == int(altitude > 30)
    if altitude > 30:
        position_of_radec.assert_called_once_with(ra.hours, dec.degrees, t=instant, center=399)
        wgs84.subpoint.assert_called_once_with(position)


@pytest.mark.parametrize('version', ['4', '5'])
@pytest.mark.parametrize('altitude', [29.9, 30., 30.1, float('nan')])
def test_historical_target_filter_reuses_topocentric_altaz(version, altitude):
    from trail_recording import topocentric_altaz_from_difference

    path = Path(__file__).parents[1] / f'skyfield_101224_positions_and_contamination_final_ver{version}.py'
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    imports = [node for node in tree.body if isinstance(node, ast.ImportFrom) and node.module == 'trail_recording']
    loop = next(node for node in ast.walk(tree) if isinstance(node, ast.For)
                and isinstance(node.target, ast.Name) and node.target.id == 'target'
                and any(isinstance(item, ast.Assign) and isinstance(item.targets[0], ast.Name)
                        and item.targets[0].id == 'difference_t' for item in node.body))
    namespace = {}
    exec(compile(ast.Module(body=imports, type_ignores=[]), str(path), 'exec'), namespace)
    assert namespace['topocentric_altaz_from_difference'] is topocentric_altaz_from_difference
    shared = Mock(wraps=topocentric_altaz_from_difference)
    target, difference, position, axis = MagicMock(), Mock(), Mock(), Mock()
    observer, instant = object(), object()
    target.__sub__.return_value = difference
    difference.at.return_value = position
    altitude_angle, azimuth, height = SimpleNamespace(degrees=altitude), object(), object()
    position.altaz.return_value = (altitude_angle, azimuth, height)
    position.radec.return_value = (SimpleNamespace(hours=2.), SimpleNamespace(degrees=-4.), object())
    namespace.update(topocentric_altaz_from_difference=shared, targets=[target], rubin_obs=observer,
                     t00=instant, ax=axis, filtered_targets=[])

    exec(compile(ast.Module(body=[loop], type_ignores=[]), str(path), 'exec'), namespace)

    target.__sub__.assert_called_once_with(observer)
    shared.assert_called_once_with(difference, instant)
    difference.at.assert_called_once_with(instant)
    position.altaz.assert_called_once_with()
    assert namespace['difference_t'] is difference and namespace['topocentric_t'] is position
    assert namespace['alt_t'] is altitude_angle and namespace['az_t'] is azimuth and namespace['height'] is height
    assert namespace['filtered_targets'] == ([target] if altitude > 30 else [])
    assert position.radec.call_count == axis.scatter.call_count == int(altitude > 30)


@pytest.mark.parametrize('version', ['2', '3', '4', '4.1', '4.1.1', '4.1.2', '4.2 .2', '4.2.1', '4.2', '5', 'targetpos'])
@pytest.mark.parametrize('arcseconds', [5.0, 10.0, 11.0, float('nan')])
@pytest.mark.parametrize('clock_value', [0.0, float('nan')])
def test_historical_target_separation_preserves_original_behavior(version, arcseconds, clock_value, capsys):
    from satellite_photometry import guarded_callback
    from trail_recording import target_topocentric_separation

    root = Path(__file__).parents[1]
    filename = ('skyfield_101224_positions_and_contamination_targetpos_funct.py' if version == 'targetpos'
                else f'skyfield_101224_positions_and_contamination_final_ver{version}.py')
    path = root / filename
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    definition = next(node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name == 'target_check')
    imports = [node for node in tree.body if isinstance(node, ast.ImportFrom) and node.module in ('trail_recording', 'satellite_photometry')]
    namespace = {'time': SimpleNamespace(time=lambda: clock_value), 'L': []}
    exec(compile(ast.Module(body=imports + [definition], type_ignores=[]), str(path), 'exec'), namespace)
    guard = None
    if version != 'targetpos':
        assert namespace['guarded_callback'] is guarded_callback
        guard = Mock(wraps=guarded_callback)
        namespace['guarded_callback'] = guard
    assert namespace['target_topocentric_separation'] is target_topocentric_separation
    shared = Mock(wraps=target_topocentric_separation)
    namespace['target_topocentric_separation'] = shared
    target = MagicMock()
    observer, instant = object(), object()
    target_position = Mock()
    target_position.radec.return_value = ('ra', 'dec', object())
    target.__sub__.return_value.at.return_value = target_position
    reference = Mock()
    reference.separation_from.return_value = SimpleNamespace(arcseconds=lambda: arcseconds)
    separations = []
    capsys.readouterr()
    args = (target, observer, instant, reference, separations)
    result = namespace['target_check'](*args) if version == 'targetpos' else namespace['target_check'](*args, 10.0)
    if guard is not None:
        guard.assert_called_once()
    output = capsys.readouterr().out
    assert shared.call_count == int(np.isfinite(clock_value))
    if not np.isfinite(clock_value):
        assert result is None and separations == [] and namespace['L'] == [] and output == ''
        target_position.radec.assert_not_called()
    else:
        np.testing.assert_equal(separations, [arcseconds])
        accepted = arcseconds <= 10.0
        assert result is accepted
        expected = [f'Contaminated targets ra/dec : ra , dec',
                    f'Contamination difference angle  : {arcseconds}'] if accepted else []
        assert namespace['L'] == expected
        assert output == ''.join(f'{line}\n' for line in expected)
        assert target_position.radec.call_count == int(accepted)


@pytest.mark.parametrize('version', ['2', '3', '4', '4.1', '4.1.1', '4.1.2', '4.2 .2', '4.2.1', '4.2', '5', 'targetpos'])
@pytest.mark.parametrize('arcseconds', [5.0, 10.0, 11.0])
def test_historical_target_match_defers_missing_log(version, arcseconds, capsys):
    filename = ('skyfield_101224_positions_and_contamination_targetpos_funct.py' if version == 'targetpos'
                else f'skyfield_101224_positions_and_contamination_final_ver{version}.py')
    path = Path(__file__).parents[1] / filename
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    definition = next(node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name == 'target_check')
    imports = [node for node in tree.body if isinstance(node, ast.ImportFrom) and node.module in ('trail_recording', 'satellite_photometry')]
    namespace = {'time': SimpleNamespace(time=lambda: 0.0)}
    exec(compile(ast.Module(body=imports + [definition], type_ignores=[]), str(path), 'exec'), namespace)
    target = MagicMock()
    target_position = Mock()
    target_position.radec.return_value = ('ra', 'dec', object())
    target.__sub__.return_value.at.return_value = target_position
    reference = Mock()
    reference.separation_from.return_value = SimpleNamespace(arcseconds=lambda: arcseconds)
    separations = []
    capsys.readouterr()
    args = (target, object(), object(), reference, separations)
    if arcseconds <= 10.0:
        with pytest.raises(NameError, match='L'):
            namespace['target_check'](*args) if version == 'targetpos' else namespace['target_check'](*args, 10.0)
        assert capsys.readouterr().out == 'Contaminated targets ra/dec : ra , dec\n'
    else:
        result = namespace['target_check'](*args) if version == 'targetpos' else namespace['target_check'](*args, 10.0)
        assert result is False
        assert capsys.readouterr().out == ''
    assert separations == [arcseconds]


def test_shared_target_match_preserves_repeated_angle_reads():
    from trail_recording import record_target_match

    angle = SimpleNamespace(arcseconds=Mock(side_effect=[4.0, 5.0, 6.0, 7.0]))
    position = Mock()
    position.radec.return_value = ('ra', 'dec', object())
    calculate = Mock(return_value=(position, angle))
    emit = Mock()
    log = []
    separations = []
    target, observer, instant, reference = object(), object(), object(), object()

    assert record_target_match(target, observer, instant, reference, separations, 10.0,
                               log_factory=lambda: log, emit=emit, separation_calculator=calculate) is True
    calculate.assert_called_once_with(target, observer, instant, reference)
    assert angle.arcseconds.call_count == 4
    assert separations == [4.0]
    assert emit.call_args_list == [call('Contaminated targets ra/dec : ra , dec'),
                                   call('Contamination difference angle  : 6.0')]
    assert log == ['Contaminated targets ra/dec : ra , dec', 'Contamination difference angle  : 7.0']


@pytest.fixture
def trail_case():
    """Vary synthetic range and height independently to test the API, not an orbit."""
    case = SimpleNamespace(
        starlink=MagicMock(), observer=object(), position=Mock(),
        midnight=datetime(2026, 1, 1, tzinfo=timezone.utc), zone=timezone.utc,
        distance=1500 * units.km, height=500 * units.km,
        buffers={name: [] for name in ('sat_ra', 'sat_dec', 'sat_dist', 'sat_t', 'sat_al', 'sat_az', 'sat_hght')},
    )
    case.instant = SimpleNamespace(
        astimezone=lambda zone: datetime(2026, 1, 1, 1, 30, tzinfo=timezone.utc),
        to_astropy=lambda: Time('2026-01-01T01:30:00'),
    )
    case.starlink.__sub__.return_value.at.return_value = case.position
    case.position.radec.side_effect = lambda: (SimpleNamespace(hours=2.5), SimpleNamespace(degrees=-15.0), case.distance)
    case.position.altaz.side_effect = lambda: (SimpleNamespace(degrees=60.0), SimpleNamespace(degrees=120.0), case.height)
    return case


@pytest.mark.parametrize(('distance', 'limit_km', 'expected'), [
    (1999 * units.km, 2000, True), (2000000 * units.m, 2000, False),
    (2500 * units.km, 2000, False), (float('nan') * units.km, 2000, False),
    (500 * units.km, 500, False), (500 * units.km, 501, True),
])
def test_observer_range_preserves_strict_boundary_and_units(distance, limit_km, expected):
    assert bool(within_observer_range(distance, limit_km)) is expected


@pytest.mark.parametrize('height_km', [500.0, 1999.0, 2000.0, 2500.0, float('nan')])
@pytest.mark.parametrize('mode', ['trail', 'point', 'coordinates'])
def test_altitude_trail_helpers_preserve_geometry_and_selection(calculations, trail_case, height_km, mode):
    from satellite_photometry import guarded_callback

    assert calculations['guarded_callback'] is guarded_callback
    guard = Mock(wraps=guarded_callback)
    calculations['guarded_callback'] = guard
    trail_case.height = height_km * units.km
    shared = Mock(wraps=topocentric_altaz)
    calculations['topocentric_altaz'] = shared
    if mode == 'trail':
        result = calculations['trail_event'](trail_case.starlink, trail_case.observer, trail_case.instant,
                                              trail_case.buffers['sat_t'], trail_case.buffers['sat_al'],
                                              trail_case.buffers['sat_az'], trail_case.buffers['sat_hght'])
    else:
        result = calculations['point_trail_event'](trail_case.starlink, trail_case.observer,
                                                    trail_case.instant, None if mode == 'point' else 'coordinates')
    guard.assert_called_once()
    shared.assert_called_once_with(trail_case.starlink, trail_case.observer, trail_case.instant)
    if height_km < 2000:
        assert result == ((60.0, 120.0) if mode == 'coordinates' else trail_case.position)
        if mode == 'trail':
            assert trail_case.buffers['sat_t'] == [trail_case.instant]
            assert trail_case.buffers['sat_al'] == [60.0]
            assert trail_case.buffers['sat_az'] == [120.0]
            assert trail_case.buffers['sat_hght'] == [height_km * 1000]
    else:
        assert result is None
        assert all(not values for values in trail_case.buffers.values())
    trail_case.position.altaz.assert_called_once()


@pytest.mark.parametrize('mode', ['trail', 'point', 'coordinates'])
def test_altitude_trail_guard_skips_geometry_with_nonfinite_clock(calculations, trail_case, mode):
    from satellite_photometry import guarded_callback

    clock = Mock(side_effect=[0.0, float('nan')])
    calculations['time'] = SimpleNamespace(time=clock)
    guard = Mock(wraps=guarded_callback)
    calculations['guarded_callback'] = guard
    if mode == 'trail':
        result = calculations['trail_event'](trail_case.starlink, trail_case.observer, trail_case.instant,
                                              trail_case.buffers['sat_t'], trail_case.buffers['sat_al'],
                                              trail_case.buffers['sat_az'], trail_case.buffers['sat_hght'])
    else:
        result = calculations['point_trail_event'](trail_case.starlink, trail_case.observer,
                                                    trail_case.instant, None if mode == 'point' else 'coordinates')
    assert result is None
    assert clock.call_count == 2
    guard.assert_called_once()
    trail_case.starlink.__sub__.assert_not_called()
    assert all(not values for values in trail_case.buffers.values())


@pytest.fixture
def tracker_namespace():
    path = Path(__file__).parents[1] / 'src' / 'tracking' / 'satellite_tracker.py'
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    imports = [node for node in tree.body if isinstance(node, ast.ImportFrom)
               and node.module in ('trail_recording', 'satellite_photometry')]
    fields = next(node for node in tree.body if isinstance(node, ast.Assign)
                  and any(isinstance(target, ast.Name) and target.id == '_POSITION_FIELDS' for target in node.targets))
    tracker_class = next(node for node in tree.body if isinstance(node, ast.ClassDef) and node.name == 'SatelliteTracker')
    namespace = {'np': np, 'u': units, 'time': SimpleNamespace(time=lambda: 0.0)}
    exec(compile(ast.Module(body=imports + [fields, tracker_class], type_ignores=[]), str(path), 'exec'), namespace)
    return namespace


def test_tracker_initialization_preserves_field_order_and_independent_history(tracker_namespace):
    fields = ('alt', 'az', 'height', 'topocentric', 'time', 'satellite_name')

    class RecordingTracker(tracker_namespace['SatelliteTracker']):
        def __setattr__(self, name, value):
            if name != 'assignments':
                self.assignments.append((name, value))
            super().__setattr__(name, value)

        def __init__(self):
            self.assignments = []
            super().__init__()

    first, second = RecordingTracker(), RecordingTracker()
    expected_names = [f'{position}_{field}' for position in ('current', 'previous') for field in fields]
    assert [name for name, _ in first.assignments] == expected_names + ['position_history']
    assert all(value is None for _, value in first.assignments[:-1])
    assert first.assignments[-1][1] is first.position_history
    first.position_history.append('entry')
    assert second.position_history == []


def test_tracker_position_shift_preserves_assignment_order_and_identity(tracker_namespace):
    fields = ('alt', 'az', 'height', 'topocentric', 'time', 'satellite_name')

    class RecordingTracker(tracker_namespace['SatelliteTracker']):
        def __setattr__(self, name, value):
            if 'assignments' in self.__dict__ and name != 'assignments':
                self.assignments.append(name)
            super().__setattr__(name, value)

    tracker = RecordingTracker()
    original = {field: object() for field in fields}
    for field, value in original.items():
        setattr(tracker, f'current_{field}', value)
    tracker.assignments = []
    altitude, azimuth, position, instant, name = (object() for _ in range(5))

    tracker._update_positions(SimpleNamespace(degrees=altitude), SimpleNamespace(degrees=azimuth),
                              500 * units.km, position, instant, name)

    assert tracker.assignments == [f'previous_{field}' for field in fields] + [f'current_{field}' for field in fields]
    for field, value in original.items():
        assert getattr(tracker, f'previous_{field}') is value
    assert tracker.current_alt is altitude and tracker.current_az is azimuth
    assert tracker.current_height == 500000.0
    assert tracker.current_topocentric is position and tracker.current_time is instant
    assert tracker.current_satellite_name is name


@pytest.mark.parametrize('height_km', [500.0, 1999.0, 2000.0, 2500.0, float('nan')])
@pytest.mark.parametrize('mode', ['trail', 'point'])
def test_stateful_tracker_preserves_updates_and_altitude_selection(tracker_namespace, trail_case, height_km, mode):
    from satellite_photometry import guarded_callback

    namespace = tracker_namespace
    assert namespace['guarded_callback'] is guarded_callback
    guard = Mock(wraps=guarded_callback)
    namespace['guarded_callback'] = guard
    shared = Mock(wraps=namespace['topocentric_altaz'])
    namespace['topocentric_altaz'] = shared
    tracker = namespace['SatelliteTracker']()
    observe = Mock(wraps=tracker._observe_position)
    tracker._observe_position = observe
    tracker.current_alt = 12.0
    trail_case.starlink.name = 'synthetic satellite'
    trail_case.height = height_km * units.km
    if mode == 'trail':
        result = tracker.trail_event(trail_case.starlink, trail_case.observer, trail_case.instant,
                                     trail_case.buffers['sat_t'], trail_case.buffers['sat_al'],
                                     trail_case.buffers['sat_az'], trail_case.buffers['sat_hght'])
    else:
        result = tracker.point_trail_event(trail_case.starlink, trail_case.observer, trail_case.instant)
    guard.assert_called_once()
    observe.assert_called_once_with(trail_case.starlink, trail_case.observer, trail_case.instant)
    shared.assert_called_once_with(trail_case.starlink, trail_case.observer, trail_case.instant)
    assert tracker.previous_alt == 12.0
    assert tracker.current_alt == 60.0 and tracker.current_az == 120.0
    np.testing.assert_equal(tracker.current_height, height_km * 1000)
    assert tracker.current_topocentric is trail_case.position
    if height_km < 2000:
        assert result is trail_case.position
        if mode == 'trail':
            assert trail_case.buffers['sat_hght'] == [height_km * 1000]
            assert trail_case.buffers['sat_t'] == [trail_case.instant]
            assert len(tracker.position_history) == 1
    else:
        assert result is None
        assert all(not values for values in trail_case.buffers.values())
        assert tracker.position_history == []
    if mode == 'point':
        assert tracker.position_history == []
    trail_case.position.altaz.assert_called_once()


@pytest.mark.parametrize('mode', ['trail', 'point'])
def test_stateful_tracker_guard_preserves_existing_state(tracker_namespace, trail_case, mode):
    namespace = tracker_namespace
    clock = Mock(side_effect=[0.0, float('nan')])
    namespace['time'] = SimpleNamespace(time=clock)
    tracker = namespace['SatelliteTracker']()
    observe = Mock(wraps=tracker._observe_position)
    tracker._observe_position = observe
    tracker.current_alt = 12.0
    original = vars(tracker).copy()
    original['position_history'] = list(tracker.position_history)
    if mode == 'trail':
        result = tracker.trail_event(trail_case.starlink, trail_case.observer, trail_case.instant,
                                     trail_case.buffers['sat_t'], trail_case.buffers['sat_al'],
                                     trail_case.buffers['sat_az'], trail_case.buffers['sat_hght'])
    else:
        result = tracker.point_trail_event(trail_case.starlink, trail_case.observer, trail_case.instant)
    assert result is None
    assert clock.call_count == 2
    assert vars(tracker) == original
    observe.assert_not_called()
    trail_case.starlink.__sub__.assert_not_called()
    assert all(not values for values in trail_case.buffers.values())


@pytest.mark.parametrize('position', ['current', 'previous'])
@pytest.mark.parametrize('available', [False, True])
def test_tracker_brightness_preserves_position_dispatch(tracker_namespace, position, available):
    brightness = Mock(return_value=(12.3, 19.5))
    namespace = tracker_namespace
    namespace['point_brightness_calculation'] = brightness
    tracker = namespace['SatelliteTracker']()
    observation_time = object()
    observer, sun = object(), object()
    if available:
        setattr(tracker, f'{position}_alt', 60.0)
        setattr(tracker, f'{position}_az', 120.0)
        setattr(tracker, f'{position}_height', 500000.0)
        setattr(tracker, f'{position}_time', observation_time)
        assert getattr(tracker, f'brightness_calculation_{position}')(observer, sun) == (12.3, 19.5)
        brightness.assert_called_once_with(observer, observation_time, sun, [60.0], [120.0], 500000.0)
    else:
        with pytest.raises(ValueError, match=f'No {position} satellite position available'):
            getattr(tracker, f'brightness_calculation_{position}')(observer, sun)
        brightness.assert_not_called()


@pytest.mark.parametrize('position', ['current', 'previous'])
@pytest.mark.parametrize('height_kind', ['scalar', 'array', 'quantity'])
def test_tracker_position_accessors_preserve_missing_values_and_types(tracker_namespace, position, height_kind):
    tracker = tracker_namespace['SatelliteTracker']()
    altitude_name = 'get_altitude_azimuth' if position == 'current' else 'get_previous_altitude_azimuth'
    height_name = 'get_height_km' if position == 'current' else 'get_previous_height_km'
    altitude = object()
    azimuth = object()
    setattr(tracker, f'{position}_alt', altitude)
    setattr(tracker, f'{position}_az', azimuth)
    height = np.array([0., 500000.], dtype=np.float32)
    if height_kind == 'scalar':
        height = height[1]
    elif height_kind == 'quantity':
        height = height * units.m
    original = height.copy()
    setattr(tracker, f'{position}_height', height)
    state = vars(tracker).copy()

    actual_altitude, actual_azimuth = getattr(tracker, altitude_name)()
    actual_height = getattr(tracker, height_name)()

    assert actual_altitude is altitude and actual_azimuth is azimuth
    expected_height = height / 1000.0
    np.testing.assert_equal(actual_height, expected_height)
    assert type(actual_height) is type(expected_height)
    np.testing.assert_equal(height, original)
    assert vars(tracker) == state
    setattr(tracker, f'{position}_alt', None)
    delattr(tracker, f'{position}_az')
    setattr(tracker, f'{position}_height', None)
    assert getattr(tracker, altitude_name)() == (None, None)
    assert getattr(tracker, height_name)() is None


@pytest.mark.parametrize('position', ['current', 'previous'])
def test_tracker_position_snapshots_and_resets_remain_independent(position):
    path = Path(__file__).parents[1] / 'src' / 'tracking' / 'satellite_tracker.py'
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    fields = next(node for node in tree.body if isinstance(node, ast.Assign)
                  and any(isinstance(target, ast.Name) and target.id == '_POSITION_FIELDS' for target in node.targets))
    tracker_class = next(node for node in tree.body if isinstance(node, ast.ClassDef) and node.name == 'SatelliteTracker')
    namespace = {'np': np, 'u': units, 'time': SimpleNamespace(time=lambda: 0.0)}
    exec(compile(ast.Module(body=[fields, tracker_class], type_ignores=[]), str(path), 'exec'), namespace)
    tracker = namespace['SatelliteTracker']()
    fields = ('alt', 'az', 'height', 'topocentric', 'time', 'satellite_name')
    for prefix in ('current', 'previous'):
        for name in fields:
            setattr(tracker, f'{prefix}_{name}', object())
    tracker.position_history.append({'retained': True})
    original = {prefix: {name: getattr(tracker, f'{prefix}_{name}') for name in fields}
                for prefix in ('current', 'previous')}
    snapshot = getattr(tracker, f'get_{position}_position')()
    assert list(snapshot) == list(fields)
    for name in fields:
        assert snapshot[name] is original[position][name]
    assert tracker.get_both_positions() == original

    assert getattr(tracker, f'reset_{position}_position')() is None
    other = 'previous' if position == 'current' else 'current'
    assert getattr(tracker, f'get_{position}_position')() == dict.fromkeys(fields)
    assert getattr(tracker, f'get_{other}_position')() == original[other]
    assert snapshot == original[position] and tracker.position_history == [{'retained': True}]
    assert tracker.reset_all_positions() is None
    assert tracker.get_both_positions() == {'current': dict.fromkeys(fields), 'previous': dict.fromkeys(fields)}
    assert tracker.position_history == [{'retained': True}]


@pytest.mark.parametrize(
    ('range_km', 'height_km', 'accepted'),
    [(1500.0, 2500.0, True), (1999.0, 500.0, True), (2000.0, 500.0, False), (2100.0, 500.0, False), (float('nan'), 500.0, False)],
)
def test_legacy_radec_recorder_preserves_range_filter_units_and_time_origin(calculations, trail_case, range_km, height_km, accepted):
    trail_case.distance = range_km * units.km
    trail_case.height = height_km * units.km

    result = calculations['record_radec_trail'](
        trail_case.starlink, trail_case.observer, trail_case.instant,
        trail_case.midnight, trail_case.zone, **trail_case.buffers,
    )

    if accepted:
        assert result is trail_case.position
        assert trail_case.buffers == {
            'sat_ra': [2.5], 'sat_dec': [-15.0], 'sat_dist': [range_km * 1000],
            'sat_t': [1.5], 'sat_al': [60.0], 'sat_az': [120.0],
            'sat_hght': [height_km * 1000],
        }
    else:
        assert result is None
        assert all(not values for values in trail_case.buffers.values())
    trail_case.starlink.__sub__.assert_called_once_with(trail_case.observer)
    trail_case.starlink.__sub__.return_value.at.assert_called_once_with(trail_case.instant)


@pytest.mark.parametrize(('range_m', 'accepted'), [
    (1999.0, False), (2000.0, False), (2001.0, True), (2_100_000.0, True), (float('nan'), False),
])
def test_shared_radec_recorder_accepts_custom_range_predicate(trail_case, range_m, accepted):
    trail_case.distance = range_m * units.m
    predicate = Mock(side_effect=lambda distance: distance.to(units.m).value > 2000)
    result = record_radec_trail(trail_case.starlink, trail_case.observer, trail_case.instant,
                                trail_case.midnight, trail_case.zone, **trail_case.buffers,
                                distance_filter=predicate)
    predicate.assert_called_once_with(trail_case.distance)
    if accepted:
        assert result is trail_case.position
        assert trail_case.buffers['sat_dist'] == [range_m]
        assert trail_case.buffers['sat_t'] == [1.5]
    else:
        assert result is None
        assert all(not values for values in trail_case.buffers.values())


@pytest.mark.parametrize('range_m', [1999.0, 2000.0, 2001.0, 2_100_000.0, float('nan')])
@pytest.mark.parametrize('clock_value', [0.0, float('nan')])
def test_target_position_trail_preserves_original_rule(trail_case, capsys, range_m, clock_value):
    path = Path(__file__).parents[1] / 'skyfield_101224_positions_and_contamination_targetpos_funct.py'
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    definition = next(node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name == 'trail_event')
    imports = [node for node in tree.body if isinstance(node, ast.ImportFrom) and node.module == 'trail_recording']
    namespace = {'u': units, 'time': SimpleNamespace(time=Mock(side_effect=[0.0, clock_value, clock_value])),
                 'midnight': trail_case.midnight}
    exec(compile(ast.Module(body=imports + [definition], type_ignores=[]), str(path), 'exec'), namespace)
    assert namespace['record_radec_trail'] is record_radec_trail
    shared = Mock(wraps=record_radec_trail)
    namespace['record_radec_trail'] = shared
    trail_case.starlink.name = 'synthetic satellite'
    trail_case.distance = range_m * units.m
    capsys.readouterr()
    result = namespace['trail_event'](trail_case.starlink, trail_case.observer,
                                       trail_case.instant, trail_case.zone, **trail_case.buffers)
    output = capsys.readouterr().out
    if not np.isfinite(clock_value):
        assert result is None
        shared.assert_not_called()
        assert output == 'Task synthetic satellite is taking nan stopping.\n'
    elif range_m > 2000:
        shared.assert_called_once()
        assert result is trail_case.position
        assert trail_case.buffers == {'sat_ra': [2.5], 'sat_dec': [-15.0], 'sat_dist': [range_m],
                                      'sat_t': [1.5], 'sat_al': [60.0], 'sat_az': [120.0],
                                      'sat_hght': [500000.0]}
        assert output == ''
    else:
        shared.assert_called_once()
        assert result is None and output == ''
        assert all(not values for values in trail_case.buffers.values())


@pytest.mark.parametrize('range_m', [2000.0, 2001.0])
def test_target_position_trail_defers_missing_midnight(trail_case, range_m):
    path = Path(__file__).parents[1] / 'skyfield_101224_positions_and_contamination_targetpos_funct.py'
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    definition = next(node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name == 'trail_event')
    imports = [node for node in tree.body if isinstance(node, ast.ImportFrom) and node.module == 'trail_recording']
    namespace = {'u': units, 'time': SimpleNamespace(time=lambda: 0.0)}
    exec(compile(ast.Module(body=imports + [definition], type_ignores=[]), str(path), 'exec'), namespace)
    trail_case.distance = range_m * units.m
    if range_m > 2000:
        with pytest.raises(NameError, match='midnight'):
            namespace['trail_event'](trail_case.starlink, trail_case.observer,
                                     trail_case.instant, trail_case.zone, **trail_case.buffers)
        assert trail_case.buffers['sat_ra'] == [2.5] and trail_case.buffers['sat_t'] == []
    else:
        assert namespace['trail_event'](trail_case.starlink, trail_case.observer,
                                         trail_case.instant, trail_case.zone, **trail_case.buffers) is None
        assert all(not values for values in trail_case.buffers.values())


def test_older_pipeline_calls_the_range_selected_shared_recorder(calculations, trail_case):
    path = Path(__file__).parents[1] / 'scripts' / 'skyfield_sim.py'
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    call = next(node for node in ast.walk(tree) if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == 'record_radec_trail')
    namespace = {
        **calculations, **trail_case.buffers,
        'starlink': trail_case.starlink, 'rubin_obs': trail_case.observer,
        'ti': trail_case.instant, 'midnight': trail_case.midnight, 'zone': trail_case.zone,
    }

    result = eval(compile(ast.Expression(call), str(path), 'eval'), namespace)

    assert result is trail_case.position
    assert trail_case.buffers['sat_t'] == [trail_case.instant]


@pytest.mark.parametrize('range_km', [1500.0, 1999.0, 2000.0, 2100.0])
def test_range_selected_recorder_matches_historical_adapter(calculations, trail_case, range_km):
    path = Path(__file__).parents[1] / 'skyfield_101224_positions_and_contamination_final_ver3.py'
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    definition = next(node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name == 'trail_event')
    imports = [node for node in tree.body if isinstance(node, ast.ImportFrom) and node.module == 'satellite_photometry']
    namespace = {
        'u': units, 'time': SimpleNamespace(time=lambda: 0.0),
        'midnight': trail_case.midnight, 'record_radec_trail': record_radec_trail,
    }
    exec(compile(ast.Module(body=imports + [definition], type_ignores=[]), str(path), 'exec'), namespace)
    original_buffers = {name: [] for name in trail_case.buffers}
    trail_case.distance = range_km * units.km

    expected = namespace['trail_event'](
        trail_case.starlink, trail_case.observer, trail_case.instant,
        trail_case.zone, **original_buffers,
    )
    actual = calculations['record_radec_trail'](
        trail_case.starlink, trail_case.observer, trail_case.instant,
        trail_case.midnight, trail_case.zone, **trail_case.buffers,
    )

    assert actual is expected
    assert trail_case.buffers == original_buffers


def test_historical_position_plot_labels_match_recorded_units():
    import matplotlib.pyplot as plt

    path = Path(__file__).parents[1] / 'skyfield_101224_positions_and_contamination_final_ver3.py'
    tree = ast.parse(path.read_text())
    calls = [node for node in ast.walk(tree)
             if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
             and isinstance(node.func.value, ast.Name) and node.func.value.id == 'ax'
             and node.func.attr in {'set_xlabel', 'set_ylabel'}]
    assert len(calls) == 2
    program = ast.fix_missing_locations(ast.Module(
        body=[ast.Expr(value=node) for node in calls], type_ignores=[],
    ))
    figure, axis = plt.subplots()
    try:
        exec(compile(program, str(path), 'exec'), {'ax': axis})
        assert axis.get_xlabel() == 'RA [hh:mm:ss]'
        assert axis.get_ylabel() == 'Dec [deg]'
    finally:
        plt.close(figure)


@pytest.mark.parametrize('filename', [
    'skyfield_101224_positions_and_contamination_final_ver2.py',
    'skyfield_101224_positions_and_contamination_final_ver3.py',
    'skyfield_101224_positions_and_contamination_final_ver4.py',
    'skyfield_101224_positions_and_contamination_final_ver4.1.py',
    'skyfield_101224_positions_and_contamination_final_ver4.1.1.py',
    'skyfield_101224_positions_and_contamination_final_ver4.1.2.py',
    'skyfield_101224_positions_and_contamination_final_ver4.2.py',
    'skyfield_101224_positions_and_contamination_final_ver4.2.1.py',
    'skyfield_101224_positions_and_contamination_final_ver4.2 .2.py',
    'skyfield_101224_positions_and_contamination_final_ver5.py',
    'skyfield_101224_positions_and_contamination_targetpos.py',
    'skyfield_101224_positions_and_contamination_targetpos_funct.py',
    'scripts/skyfield_sim.py', 'scripts/skyfield_sim_new.py',
])
@pytest.mark.parametrize(('separations', 'expected'), [([], None), ([3.0, 1.5, 2.0], 1.5)])
def test_historical_daily_closest_distance_fits_header(filename, separations, expected):
    path = Path(__file__).parents[1] / filename
    tree = ast.parse(path.read_text())
    assignment = next(node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                      and any(isinstance(target, ast.Subscript)
                              and isinstance(target.slice, ast.Constant)
                              and target.slice.value == 'CLOSESTD'
                              for target in node.targets))
    hdu = fits.PrimaryHDU()
    exec(compile(ast.Module(body=[assignment], type_ignores=[]), str(path), 'exec'),
         {'position_hdu': hdu, 'daily_separation': separations, 'np': np})
    buffer = io.BytesIO()
    hdu.writeto(buffer)
    buffer.seek(0)
    with fits.open(buffer) as result:
        assert result[0].header['CLOSESTD'] == expected


@pytest.mark.parametrize('filename', ['skyfield_sim.py', 'skyfield_sim_new.py'])
@pytest.mark.parametrize(('targets', 'target_summary'), [
    ([], 'unavailable (no target samples)'), ([0], '0.0'), ([1, 3], '2.0'),
])
@pytest.mark.parametrize(('magnitudes', 'magnitude_summary'), [
    ([], 'unavailable (no trail candidate magnitudes)'), ([0.], '0.0'), ([2., 4.], '3.0'),
])
def test_skyfield_summary_handles_empty_samples(filename, targets, target_summary,
                                                magnitudes, magnitude_summary, capsys):
    import warnings

    path = Path(__file__).parents[1] / 'scripts' / filename
    tree = ast.parse(path.read_text())
    calls = [node for node in ast.walk(tree) if isinstance(node, ast.Expr)
             and isinstance(node.value, ast.Call)
             and any(isinstance(item, ast.Call) and isinstance(item.func, ast.Attribute)
                     and item.func.attr == 'mean'
                     and any(isinstance(arg, ast.Name)
                             and arg.id in {'filtered_targets', 'total_average_mag'}
                             for arg in item.args)
                     for item in ast.walk(node))]
    assert len(calls) == 3
    program = ast.fix_missing_locations(ast.Module(body=calls, type_ignores=[]))
    log = []
    with warnings.catch_warnings():
        warnings.simplefilter('error', RuntimeWarning)
        exec(compile(program, str(path), 'exec'), {
            'np': np, 'filtered_targets': targets, 'total_average_mag': magnitudes,
            'd': 0, 'L': log,
        })
    output = capsys.readouterr().out
    assert f'Average target number in the sky for the day 0 : {target_summary}' in output
    assert f'Average magnitude of all trail candidate events: {magnitude_summary}' in output
    assert log == [f'\n Average magnitude of all trail candidate events: {magnitude_summary}']


@pytest.mark.parametrize(('filename', 'start_name', 'step'), [
    ('skyfield_sim.py', 'obs_start', 4),
    ('skyfield_sim_new.py', 'local_start', 5),
])
@pytest.mark.parametrize('day_count', [0, 1, 3])
def test_skyfield_plot_uses_processed_day_positions(filename, start_name, step, day_count):
    import matplotlib.pyplot as plt
    from skyfield.api import load

    path = Path(__file__).parents[1] / 'scripts' / filename
    tree = ast.parse(path.read_text())
    append = next(node for node in ast.walk(tree) if isinstance(node, ast.Call)
                  and isinstance(node.func, ast.Attribute)
                  and isinstance(node.func.value, ast.Name)
                  and node.func.value.id == 'processed_days' and node.func.attr == 'append')
    dates = next(node for node in tree.body if isinstance(node, ast.Assign)
                 and any(isinstance(target, ast.Name) and target.id == 'dates'
                         for target in node.targets))
    bars = [node for node in tree.body if isinstance(node, ast.Expr)
            and isinstance(node.value, ast.Call) and isinstance(node.value.func, ast.Attribute)
            and isinstance(node.value.func.value, ast.Name) and node.value.func.value.id == 'plt'
            and node.value.func.attr == 'bar']
    assert len(bars) == 4
    start = load.timescale(builtin=True).utc(2025, 1, 1)
    namespace = {'np': np, 'processed_days': [], start_name: start, 'plt': plt}
    record = ast.fix_missing_locations(ast.Module(body=[ast.Expr(value=append)], type_ignores=[]))
    for index in range(day_count):
        namespace['t00'] = start + timedelta(days=step * index)
        exec(compile(record, str(path), 'exec'), namespace)
    exec(compile(ast.Module(body=[dates], type_ignores=[]), str(path), 'exec'), namespace)
    np.testing.assert_allclose(namespace['dates'], np.arange(day_count) * step, atol=1e-10, rtol=0)
    for name in ('a1', 'a2', 'a3', 'a4'):
        namespace[name] = np.arange(day_count)
    figure, axis = plt.subplots()
    try:
        exec(compile(ast.Module(body=bars, type_ignores=[]), str(path), 'exec'), namespace)
        assert len(axis.containers) == 4
        for container in axis.containers:
            centers = [bar.get_x() + bar.get_width() / 2 for bar in container]
            np.testing.assert_allclose(centers, namespace['dates'], atol=1e-10, rtol=0)
    finally:
        plt.close(figure)


@pytest.mark.parametrize('filename', ['skyfield_sim.py', 'skyfield_sim_new.py'])
@pytest.mark.parametrize(('counts', 'scale'), [
    (([], [], [], []), 'linear'),
    (([0, 0], [0, 0], [0, 0], [0, 0]), 'linear'),
    (([1, 2], [1, 2], [0, 1], [1, 2]), 'linear'),
    (([1, 2], [1, 2], [1, 2], [1, 2]), 'log'),
])
def test_skyfield_plot_scale_includes_zero_counts(filename, counts, scale):
    import warnings
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    path = Path(__file__).parents[1] / 'scripts' / filename
    tree = ast.parse(path.read_text())
    calls = [node for node in tree.body if isinstance(node, ast.Expr)
             and isinstance(node.value, ast.Call) and isinstance(node.value.func, ast.Attribute)
             and isinstance(node.value.func.value, ast.Name) and node.value.func.value.id == 'plt'
             and node.value.func.attr in {'bar', 'yscale'}][:5]
    assert [node.value.func.attr for node in calls] == ['bar', 'bar', 'bar', 'bar', 'yscale']
    namespace = {'np': np, 'plt': plt, 'dates': np.arange(len(counts[0]))}
    namespace.update({f'a{index}': np.asarray(values) for index, values in enumerate(counts, 1)})
    figure, axis = plt.subplots()
    try:
        with warnings.catch_warnings():
            warnings.simplefilter('error', UserWarning)
            exec(compile(ast.Module(body=calls, type_ignores=[]), str(path), 'exec'), namespace)
            FigureCanvasAgg(figure).draw()
        assert axis.get_yscale() == scale
        if counts[0] and scale == 'linear':
            assert axis.get_ylim()[0] <= 0 <= axis.get_ylim()[1]
        for container, values in zip(axis.containers, (counts[3], counts[1], counts[0], counts[2])):
            np.testing.assert_array_equal([bar.get_height() for bar in container], values)
    finally:
        plt.close(figure)


@pytest.mark.parametrize('version', ['2', '3', '4.1.1', '4.1.2', '4.1', '4.2 .2', '4.2.1', '4.2', '4', '5'])
@pytest.mark.parametrize('range_km', [1500.0, 1999.0, 2000.0, 2100.0, float('nan')])
@pytest.mark.parametrize('clock_value', [0.0, float('nan')])
def test_historical_trail_adapter_preserves_expected_values(trail_case, version, range_km, clock_value):
    from satellite_photometry import guarded_callback

    root = Path(__file__).parents[1]
    path = root / f'skyfield_101224_positions_and_contamination_final_ver{version}.py'
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    definition = next(node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name == 'trail_event')
    imports = [node for node in tree.body if isinstance(node, ast.ImportFrom) and node.module in ('trail_recording', 'satellite_photometry')]
    namespace = {'u': units, 'time': SimpleNamespace(time=lambda: clock_value), 'midnight': trail_case.midnight}
    exec(compile(ast.Module(body=imports + [definition], type_ignores=[]), str(path), 'exec'), namespace)
    assert namespace['guarded_callback'] is guarded_callback
    guard = Mock(wraps=guarded_callback)
    namespace['guarded_callback'] = guard
    assert namespace['record_radec_trail'] is record_radec_trail
    buffers = {name: [] for name in trail_case.buffers}
    trail_case.distance = range_km * units.km
    result = namespace['trail_event'](trail_case.starlink, trail_case.observer,
                                      trail_case.instant, trail_case.zone, **buffers)
    guard.assert_called_once()
    if np.isfinite(clock_value) and range_km < 2000:
        assert result is trail_case.position
        assert buffers == {'sat_ra': [2.5], 'sat_dec': [-15.0], 'sat_dist': [range_km * 1000],
                           'sat_t': [1.5], 'sat_al': [60.0], 'sat_az': [120.0],
                           'sat_hght': [trail_case.height.to_value(units.m)]}
    else:
        assert result is None
        assert all(not values for values in buffers.values())


@pytest.mark.parametrize('version', ['2', '3', '4.1.1', '4.1.2', '4.1', '4.2 .2', '4.2.1', '4.2', '4', '5'])
@pytest.mark.parametrize('range_km', [1500.0, 2000.0])
def test_historical_trail_adapter_defers_missing_midnight(trail_case, version, range_km):
    root = Path(__file__).parents[1]
    path = root / f'skyfield_101224_positions_and_contamination_final_ver{version}.py'
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    definition = next(node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name == 'trail_event')
    imports = [node for node in tree.body if isinstance(node, ast.ImportFrom) and node.module in ('trail_recording', 'satellite_photometry')]
    namespace = {'u': units, 'time': SimpleNamespace(time=lambda: 0.0)}
    exec(compile(ast.Module(body=imports + [definition], type_ignores=[]), str(path), 'exec'), namespace)
    buffers = {name: [] for name in trail_case.buffers}
    trail_case.distance = range_km * units.km
    if range_km < 2000:
        with pytest.raises(NameError, match='midnight'):
            namespace['trail_event'](trail_case.starlink, trail_case.observer,
                                     trail_case.instant, trail_case.zone, **buffers)
        assert buffers['sat_ra'] == [2.5] and buffers['sat_t'] == []
    else:
        assert namespace['trail_event'](trail_case.starlink, trail_case.observer,
                                         trail_case.instant, trail_case.zone, **buffers) is None
        assert all(not values for values in buffers.values())


@pytest.mark.parametrize('filename', ['skyfield_sim.py', 'skyfield_sim_new.py'])
@pytest.mark.parametrize('result_kind', ['timeout', 'empty_pair', 'success'])
def test_brightness_callers_check_failure_before_unpacking(filename, result_kind):
    path = Path(__file__).parents[1] / 'scripts' / filename
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    call = next(node for node in ast.walk(tree) if isinstance(node, ast.Assign) and isinstance(node.value, ast.Call) and isinstance(node.value.func, ast.Name) and node.value.func.id == 'brightness_calculation')
    body = next(node.body for node in ast.walk(tree) if isinstance(node, ast.If) and call in node.body)
    index = body.index(call)
    statements = body[index:index + 3]
    completed = ast.Assign(targets=[ast.Name(id='completed', ctx=ast.Store())], value=ast.Constant(True))
    loop = ast.For(
        target=ast.Name(id='iteration', ctx=ast.Store()),
        iter=ast.List(elts=[ast.Constant(0)], ctx=ast.Load()),
        body=statements + [completed], orelse=[],
    )
    module = ast.fix_missing_locations(ast.Module(body=[loop], type_ignores=[]))
    intensity = np.array([[1.0, 2.0]])
    magnitude = np.array([[3.0, 4.0]])
    result = None if result_kind == 'timeout' else ((None, None) if result_kind == 'empty_pair' else (intensity, magnitude))
    namespace = {
        argument.id: object() for argument in call.value.args if isinstance(argument, ast.Name)
    }
    namespace.update(
        brightness_calculation=Mock(return_value=result),
        trailcan_counter=2, starlink=SimpleNamespace(name='synthetic'), completed=False,
    )

    exec(compile(module, str(path), 'exec'), namespace)

    namespace['brightness_calculation'].assert_called_once()
    assert namespace['completed'] == (result_kind == 'success')
    assert namespace['trailcan_counter'] == (2 if result_kind == 'success' else 1)
    if result_kind == 'success':
        assert namespace['intensities'] is intensity
        assert namespace['ab_magnitudes'] is magnitude


@pytest.mark.parametrize('filename', ['skyfield_sim.py', 'skyfield_sim_new.py'])
def test_real_trail_calls_produce_equal_length_fits_columns_and_times(calculations, trail_case, filename):
    path = Path(__file__).parents[1] / 'scripts' / filename
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    helper_name = 'record_radec_trail' if filename == 'skyfield_sim.py' else 'trail_event'
    call = next(node for node in ast.walk(tree) if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == helper_name)
    namespace = {
        **calculations, **trail_case.buffers,
        'starlink': trail_case.starlink, 'rubin_obs': trail_case.observer,
        'ti': trail_case.instant, 'midnight': trail_case.midnight, 'zone': trail_case.zone,
        'fits': fits, 'Table': Table,
    }
    bounds = {
        target.id: node
        for node in ast.walk(tree) if isinstance(node, ast.Assign)
        for target in node.targets if isinstance(target, ast.Name) and target.id in {'s', 'f'}
    }
    exec(compile(ast.Module(body=[bounds['s']], type_ignores=[]), str(path), 'exec'), namespace)

    result = eval(compile(ast.Expression(call), str(path), 'eval'), namespace)

    exec(compile(ast.Module(body=[bounds['f']], type_ignores=[]), str(path), 'exec'), namespace)
    assert result is trail_case.position
    assert namespace['f'] - namespace['s'] == 1
    recorded = trail_case.buffers if filename == 'skyfield_sim.py' else {
        name: trail_case.buffers[name] for name in ('sat_t', 'sat_al', 'sat_az', 'sat_hght')
    }
    assert all(len(values) == 1 for values in recorded.values())
    selections = [
        node for node in tree.body
        if isinstance(node, ast.Assign) and any(isinstance(target, ast.Name) and target.id in {'sat_astrpytime', 'position_hdu'} for target in node.targets)
    ]
    if not selections:
        selections = sorted([
            node for node in ast.walk(tree)
            if isinstance(node, ast.Assign) and any(isinstance(target, ast.Name) and target.id in {'sat_astrpytime', 'position_hdu'} for target in node.targets)
        ], key=lambda node: node.lineno)
    assert len(selections) == 2
    exec(compile(ast.Module(body=selections, type_ignores=[]), str(path), 'exec'), namespace)
    artifact = io.BytesIO()
    namespace['position_hdu'].writeto(artifact)
    artifact.seek(0)
    restored = Table.read(artifact, format='fits', astropy_native=True)
    assert len(restored) == 1
    if filename == 'skyfield_sim.py':
        assert restored['RA'][0] == 2.5
        assert restored['Dec'][0] == -15.0
        assert restored['Distance'][0] == 1500000.0
    else:
        assert restored.colnames == ['Time', 'Azimuth', 'Altitude', 'Height']
    assert restored['Altitude'][0] == 60.0
    assert restored['Azimuth'][0] == 120.0
    assert restored['Height'][0] == 500000.0
    assert Time(restored['Time'])[0] == Time('2026-01-01T01:30:00')


def satellite_position(altitude, azimuth):
    return SimpleNamespace(altaz=lambda: (
        SimpleNamespace(degrees=altitude), SimpleNamespace(degrees=azimuth), object(),
    ))


def test_target_filter_includes_either_endpoint_without_changing_single_epoch_calls(calculations):
    current = SkyCoord(alt=[60.0, 60.0] * units.deg, az=[40.0, 80.0] * units.deg, frame='altaz')
    previous = SkyCoord(alt=[60.0, 60.0] * units.deg, az=[0.0, 80.0] * units.deg, frame='altaz')
    start, end = satellite_position(60.0, 359.0), satellite_position(60.0, 1.0)

    current_only = calculations['filter_targets'](current, end, start)
    both_epochs = calculations['filter_targets'](current, end, start, previous_targets_altaz=previous)

    np.testing.assert_array_equal(current_only, [False, False])
    np.testing.assert_array_equal(both_epochs, [True, False])


@pytest.mark.parametrize(('start_az', 'end_az'), [(359.0, 1.0), (1.0, 359.0)])
def test_target_filter_preserves_wraparound_and_inclusive_boundaries(calculations, start_az, end_az):
    azimuths = np.array([359.0, 359.5, 0.0, 0.5, 1.0, 1.5, 180.0])
    targets = SkyCoord(alt=np.full(azimuths.size, 60.0) * units.deg, az=azimuths * units.deg, frame='altaz')

    selected = calculations['filter_targets'](
        targets, satellite_position(60.0, end_az), satellite_position(60.0, start_az), 0.0,
    )

    np.testing.assert_array_equal(selected, [True, True, True, True, True, False, False])


def test_target_filter_rejects_unaligned_endpoint_lengths(calculations):
    with pytest.raises(ValueError, match='same length'):
        calculations['filter_targets']([], object(), object(), previous_targets_altaz=[object()])


def test_optimized_pipeline_passes_endpoint_coordinates_explicitly(calculations):
    path = Path(__file__).parents[1] / 'scripts' / 'skyfield_sim_new _optimized.py'
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    call = next(node for node in ast.walk(tree) if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == 'filter_targets')
    current = SkyCoord(alt=[60.0, 60.0] * units.deg, az=[40.0, 80.0] * units.deg, frame='altaz')
    previous = SkyCoord(alt=[60.0, 60.0] * units.deg, az=[0.0, 80.0] * units.deg, frame='altaz')
    tracker = Mock()
    tracker.get_targets_at_time.side_effect = lambda instant: {'skycoords': {'start': previous, 'end': current}[instant]}
    namespace = {
        **calculations, 'target_tracker': tracker, 'satellite_period': [('start', 'end')],
        'period_end_pos': satellite_position(60.0, 1.0), 'period_start_pos': satellite_position(60.0, 359.0),
    }

    selected = eval(compile(ast.Expression(call), str(path), 'eval'), namespace)

    np.testing.assert_array_equal(selected, [True, False])


def test_target_filter_preserves_altitude_and_azimuth_padding(calculations):
    targets = SkyCoord(
        alt=[60.0, 60.005, 60.01, 60.0] * units.deg,
        az=[120.015, 120.0, 120.0, 120.02] * units.deg,
        frame='altaz',
    )
    position = satellite_position(60.0, 120.0)

    selected = calculations['filter_targets'](targets, position, position, 30.0)

    np.testing.assert_array_equal(selected, [True, True, False, False])


@pytest.mark.parametrize('with_previous', [False, True])
def test_target_filter_preserves_empty_boolean_masks(calculations, with_previous):
    position = satellite_position(60.0, 120.0)
    kwargs = {'previous_targets_altaz': []} if with_previous else {}

    selected = calculations['filter_targets']([], position, position, **kwargs)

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
def test_shared_angular_separation_preserves_degree_and_arcsecond_units(calculations, first_longitude, first_latitude, second_longitude, second_latitude, expected_arcseconds):
    actual = calculations['manual_angular_separation'](
        first_longitude, first_latitude, second_longitude, second_latitude,
    )
    assert actual == pytest.approx(expected_arcseconds, rel=1e-10, abs=1e-8)


def test_angular_separation_remains_finite_for_antipodes_and_preserves_array_shapes(calculations):
    latitudes = np.linspace(-89.0, 89.0, 1001)
    with np.errstate(invalid='raise'):
        actual = calculations['manual_angular_separation'](
            np.zeros_like(latitudes), latitudes, np.full_like(latitudes, 180.0), -latitudes,
        )
    np.testing.assert_allclose(actual, 648000.0, rtol=1e-13)
    assert actual.shape == latitudes.shape
    broadcast = calculations['manual_angular_separation'](
        np.array([[0.0, 90.0], [180.0, 270.0]]), 0.0, np.array([0.0, 90.0]), 0.0,
    )
    np.testing.assert_allclose(broadcast, [[0.0, 0.0], [648000.0, 648000.0]], atol=1e-8)


def test_satellite_velocity_separation_passes_azimuth_before_altitude(calculations):
    path = Path(__file__).parents[1] / 'src' / 'tracking' / 'satellite_tracker.py'
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    call = next(node for node in ast.walk(tree) if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == 'manual_angular_separation')
    state = SimpleNamespace(previous_alt=80.0, previous_az=0.0, current_alt=80.0, current_az=1.0)
    first = SkyCoord(alt=80.0 * units.deg, az=0.0 * units.deg, frame='altaz')
    second = SkyCoord(alt=80.0 * units.deg, az=1.0 * units.deg, frame='altaz')

    actual = eval(compile(ast.Expression(call), str(path), 'eval'), {'self': state, **calculations})

    assert actual == pytest.approx(first.separation(second).arcsecond, rel=1e-12)


@pytest.fixture
def angular_velocity(calculations, monkeypatch):
    """Execute the real velocity method with its real numerical dependency only."""
    path = Path(__file__).parents[1] / 'src' / 'tracking' / 'satellite_tracker.py'
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    method = next(node for node in ast.walk(tree) if isinstance(node, ast.FunctionDef) and node.name == 'calculate_angular_velocity')
    dependency = ModuleType('_rubinsforge_velocity.utils.calculations')
    dependency.manual_angular_separation = calculations['manual_angular_separation']
    monkeypatch.setitem(sys.modules, dependency.__name__, dependency)
    namespace = {'__package__': '_rubinsforge_velocity.tracking'}
    exec(compile(ast.Module(body=[method], type_ignores=[]), str(path), 'exec'), namespace)
    return namespace['calculate_angular_velocity']


@pytest.mark.parametrize('seconds', [2.0, 0.0, -1.0])
def test_velocity_uses_arcseconds_per_second_and_rejects_nonpositive_intervals(angular_velocity, seconds):
    initial = datetime(2026, 1, 1, tzinfo=timezone.utc)
    state = SimpleNamespace(
        previous_alt=80.0, previous_az=0.0, current_alt=80.0, current_az=1.0,
        previous_time=SimpleNamespace(utc_datetime=lambda: initial),
        current_time=SimpleNamespace(utc_datetime=lambda: initial + timedelta(seconds=seconds)),
    )

    actual = angular_velocity(state)

    if seconds <= 0:
        assert actual is None
    else:
        first = SkyCoord(alt=80.0 * units.deg, az=0.0 * units.deg, frame='altaz')
        second = SkyCoord(alt=80.0 * units.deg, az=1.0 * units.deg, frame='altaz')
        assert actual == pytest.approx(first.separation(second).arcsecond / seconds, rel=1e-12)


def test_velocity_preserves_zero_motion_and_missing_position_returns(angular_velocity):
    initial = datetime(2026, 1, 1, tzinfo=timezone.utc)
    state = SimpleNamespace(
        previous_alt=80.0, previous_az=0.0, current_alt=80.0, current_az=0.0,
        previous_time=SimpleNamespace(utc_datetime=lambda: initial),
        current_time=SimpleNamespace(utc_datetime=lambda: initial.replace(second=1)),
    )
    assert angular_velocity(state) == 0.0
    state.previous_time = None
    assert angular_velocity(state) is None
    state.previous_alt = None
    assert angular_velocity(state) is None
