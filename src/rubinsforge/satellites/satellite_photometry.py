import numpy as np


def guarded_callback(calculate, *, clock, max_duration=60, pass_start=False):
    """Run a callback under the historical modulo-minute guard."""
    start = clock()
    if (clock() - start) % 60 < max_duration:
        return calculate(start) if pass_start else calculate()
    return None


def guarded_brightness_calculation(calculate, *, clock):
    """Run a brightness callback under the historical modulo-minute guard."""
    return guarded_callback(calculate, clock=clock)


def brightness_from_angular_grid(
    surfaces,
    heights,
    altitudes,
    azimuths,
    solar_altitude,
    solar_azimuth,
    *,
    intensity_calculator,
    magnitude_converter,
    include_sun=True,
    include_earthshine=False,
    earth_brdf=None,
):
    intensities = intensity_calculator(
        surfaces,
        heights,
        altitudes,
        azimuths,
        sun_altitude=solar_altitude,
        sun_azimuth=solar_azimuth,
        include_sun=include_sun,
        include_earthshine=include_earthshine,
        earth_brdf=earth_brdf,
    )

    return intensities, magnitude_converter(intensities)


def calculate_observer_brightness(
    observer,
    observation_time,
    sun,
    altitudes,
    azimuths,
    heights,
    *,
    surfaces,
    intensity_calculator,
    magnitude_converter,
    sample_slice=None,
    include_sun=True,
    include_earthshine=False,
    earth_brdf=None,
):
    """Evaluate photometry using degree angles and heights in meters."""

    apparent = observer.at(observation_time).observe(sun).apparent()
    sun_altitude, sun_azimuth, _ = apparent.altaz()

    solar_altitude = sun_altitude.degrees
    solar_azimuth = sun_azimuth.degrees

    if sample_slice is not None:
        altitudes = altitudes[sample_slice]
        azimuths = azimuths[sample_slice]
        heights = heights[sample_slice]

    satellite_altitudes, satellite_azimuths = np.meshgrid(
        altitudes, azimuths
    )

    return brightness_from_angular_grid(
        surfaces,
        heights,
        satellite_altitudes,
        satellite_azimuths,
        solar_altitude,
        solar_azimuth,
        intensity_calculator=intensity_calculator,
        magnitude_converter=magnitude_converter,
        include_sun=include_sun,
        include_earthshine=include_earthshine,
        earth_brdf=earth_brdf,
    )
