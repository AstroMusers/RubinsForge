from astropy import units as u
from skyfield.api import wgs84


def within_observer_range(distance, limit_km=2000):
    """Return whether the unit-bearing distance is strictly below the limit in km."""
    return distance.to(u.km).value < limit_km


def topocentric_altaz(starlink, observer, observation_time):
    """Return the topocentric position and its altitude, azimuth, and height."""
    return topocentric_altaz_from_difference(starlink - observer, observation_time, starlink)



def topocentric_altaz_from_difference(difference, observation_time, starlink):
    """Return a topocentric position and altitude, azimuth, and distancefrom a relative vector."""
    topocentric = difference.at(observation_time)
    altitude, azimuth, distance = topocentric.altaz()
    geocentric = starlink.at(observation_time)
    height = (wgs84.height_of(geocentric))
    return topocentric, altitude, azimuth, height, distance


def apparent_target_altaz(observer, target, observation_time):
    """Return the observed and apparent target positions and apparent alt-az coordinates."""
    topocentric = observer.at(observation_time).observe(target)
    apparent = topocentric.apparent()
    altitude, azimuth, distance = apparent.altaz()
    return topocentric, apparent, altitude, azimuth, distance


def refracted_altaz(apparent, *, temperature_C=12.0, pressure_mbar=750):
    """Return apparent alt-az coordinates using temperature [deg C] and pressure [mbar]."""
    return apparent.altaz(temperature_C=temperature_C, pressure_mbar=pressure_mbar)


def geocentric_radec_position(right_ascension, declination, observation_time, *, position_factory):
    """Return the geocentric position for the supplied Skyfield coordinates."""
    return position_factory(right_ascension, declination, t=observation_time, center=399)


def target_topocentric_separation(target, observer, observation_time, reference):
    """Return the target's topocentric position and separation from a reference."""
    position = (target - observer).at(observation_time)
    return position, reference.separation_from(position)


def record_target_match(target, observer, observation_time, reference, separations, threshold, *,
                        log_factory, emit, separation_calculator):
    """Record a target separation and report matches using supplied logging."""
    position, angle = separation_calculator(target, observer, observation_time, reference)
    separations.append(angle.arcseconds())
    if angle.arcseconds() <= threshold:
        right_ascension, declination, distance = position.radec()
        emit(f'Contaminated targets ra/dec : {right_ascension} , {declination}')
        log_factory().append(f'Contaminated targets ra/dec : {right_ascension} , {declination}')
        emit(f'Contamination difference angle  : {angle.arcseconds()}')
        log_factory().append(f'Contamination difference angle  : {angle.arcseconds()}')
        return True
    return False


def record_radec_trail(
    starlink, rubin_obs, ti, midnight, zone, sat_ra, sat_dec, sat_dist, sat_t,
    sat_al, sat_az, sat_hght, *, time_objects=False, midnight_factory=None,
    distance_filter=None,
):
    """Record trails with elapsed hours or time objects.

    By default, accept ranges below 2000 km. ``distance_filter`` may supply
    a different predicate on the original unit-bearing distance.
    """
    topocentric = (starlink - rubin_obs).at(ti)
    right_ascension, declination, distance = topocentric.radec()
    accepted = within_observer_range(distance) if distance_filter is None else distance_filter(distance)
    if not accepted:
        return None
    sat_ra.append(right_ascension.hours)
    sat_dec.append(declination.degrees)
    sat_dist.append(distance.to(u.m).value)
    altitude, azimuth, distance= topocentric.altaz()
    height = wgs84.height_of(starlink.at(ti))
    sat_al.append(altitude.degrees)
    sat_az.append(azimuth.degrees)
    sat_hght.append(height.to(u.m).value)
    if time_objects:
        sat_t.append(ti)
    else:
        elapsed = ti.astimezone(zone) - (midnight if midnight_factory is None else midnight_factory()).astimezone(zone)
        sat_t.append(elapsed.total_seconds() / 3600)
    return topocentric