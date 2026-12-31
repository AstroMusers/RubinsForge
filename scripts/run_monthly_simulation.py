"""Run a single RubinsForge simulation month using the shared configuration.

Install in Skyfield/scripts; run with the existing RubinsForge Python environment.
The original satellite propagation and contamination loop is retained.
"""
import os
import sys
from pathlib import Path

# Resolve the project root regardless of the launching directory.
PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

os.environ.setdefault("MPLBACKEND", "Agg")

import logging
import numpy as np
from astropy import units as u
from astropy.io import fits
from astropy.table import Table
from astropy.coordinates import SkyCoord, EarthLocation
import skyfield as sf
from skyfield.api import load, wgs84, EarthSatellite, N, W,S,E, Star, Angle
import datetime as dt
import time
from skyfield import almanac
from skyfield.framelib import galactic_frame
from skyfield.data import hipparcos
import lumos.calculator
from astropy.time import Time
import random
from rubinsforge.satellites.starlink_sat import *
from rubinsforge.utils.calculations import *
from rubinsforge.utils.plots import *
from rubinsforge.utils.utils import *
from rubinsforge.tracking.satellite_tracker import SatelliteTracker
from rubinsforge.tracking.target_tracker import TargetTracker
from rubinsforge.tracking.exposure_tracker import ExposureTracker
import lumos.plot
import lumos.brdf.library
from astropy.wcs import WCS
import matplotlib.pyplot as plt
import matplotlib
from matplotlib.ticker import FuncFormatter
import matplotlib.dates as mdates
from datetime import datetime, timedelta
from matplotlib import colors as mcolors
from astropy.visualization import quantity_support, time_support, wcsaxes
quantity_support()
from rubinsforge.utils.logging_stream import (
    StreamToLogger,
    format_utc_clock,
    split_elapsed_seconds,
)


import argparse
import hashlib
import json
import fcntl
from pytz import timezone
import yaml


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def resolve_path(root, path):
    return (root / path).resolve()


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--year", required=True, type=int)
    parser.add_argument("--month", required=True, type=int, choices=range(1, 13))
    parser.add_argument("--source", required=True, type=str.lower, choices=("opsim", "dp2"))
    parser.add_argument("--config",type=Path,default=PROJECT_ROOT / "config" / "monthly.yaml",)
    parser.add_argument("--overwrite", action="store_true", help="Recompute existing daily outputs in this month only.")
    return parser.parse_args()


def main():
    args = parse_args()
    with args.config.open() as stream:
        cfg = yaml.safe_load(stream)

    root = Path(cfg["root"]).expanduser().resolve()
    month_id = f"{args.year:04d}-{args.month:02d}"
    month_name = datetime(args.year, args.month, 1).strftime("%B%Y").lower()
    source_cfg = cfg["sources"][args.source]
    sim = cfg["simulation"]
    expected_source = {"opsim": "OpSim", "dp2": "DP2"}[args.source]
    expected_scale = {"opsim": "utc", "dp2": "tai"}[args.source]
    visits_file = resolve_path(root, source_cfg["visits_dir"]) / f"twilight_visits_{month_name}_extended.fits"
    ephemeris_path = resolve_path(root, cfg["ephemeris"])
    tle_path = resolve_path(root, cfg["tle_dir"])
    if not visits_file.is_file():
        raise FileNotFoundError(visits_file)
    if not ephemeris_path.is_file():
        raise FileNotFoundError(f"Set ephemeris to your existing de421.bsp: {ephemeris_path}")
    if not tle_path.is_dir():
        raise FileNotFoundError(tle_path)

    # Reject source/time-scale mismatches before any simulation work.
    with fits.open(visits_file) as hdul:
        header = hdul["Twilight_Visits"].header
        if str(header.get("DATASRC", "")).lower() != args.source:
            raise ValueError(f"Wrong DATASRC in {visits_file}: {header.get('DATASRC')!r}")
        visit_time_scale = str(header.get("MJDSCALE", "")).lower()
        if visit_time_scale != expected_scale:
            raise ValueError(f"Expected {expected_scale} MJD for {expected_source}, found {visit_time_scale!r}")
        if str(header.get("TWISCALE", "")).lower() != "utc":
            raise ValueError("Expected UTC twilight windows.")
        mjds = np.asarray(hdul["Twilight_Visits"].data["mjd"], dtype=float)
        if not len(mjds) or not np.isfinite(mjds).all():
            raise ValueError("Empty input or non-finite visit MJDs.")

    zone = timezone("Chile/Continental")
    start_date = zone.localize(dt.datetime(args.year, args.month, 1), is_dst=None)
    end_year, end_month = (args.year + 1, 1) if args.month == 12 else (args.year, args.month + 1)
    end_date = zone.localize(dt.datetime(end_year, end_month, 1), is_dst=None)
    lo = getattr(Time(start_date), visit_time_scale).mjd
    hi = getattr(Time(end_date), visit_time_scale).mjd
    if np.any((mjds < lo) | (mjds >= hi)):
        raise ValueError(f"Input contains visit starts outside {month_id}")
    del mjds

    if not (float(sim["step_seconds"]) > 0 and float(sim["threshold_arcsec"]) > 0
            and float(sim["max_tle_age_hours"]) > 0):
        raise ValueError("Sampling interval, threshold and TLE limit must be positive.")

    out = resolve_path(root, cfg["output_dir"]) / args.source / month_id
    out.mkdir(parents=True, exist_ok=True)

    # Linux advisory lock prevents two copies writing the same month.
    # The lock file itself may remain; the OS releases the lock on exit/crash.
    with (out / ".monthly.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError(f"Another process is already running {args.source} {month_id}") from exc

        # Fingerprint configuration, input and local implementation. TLE snapshots
        # and external dependencies must remain unchanged for reproducible resumption.
        manifest = {
            "month": month_id,
            "source": expected_source,
            "visit_time_scale": visit_time_scale,
            "config": cfg,
            "visits_file": str(visits_file),
            "visits_sha256": sha256_file(visits_file),
            "ephemeris_sha256": sha256_file(ephemeris_path),
            "runner_sha256": sha256_file(Path(__file__)),
            "src_sha256": {
                str(p.relative_to(PROJECT_ROOT)): sha256_file(p)
                for p in sorted((PROJECT_ROOT / "src").rglob("*.py"))
            },
        }
        run_hash = hashlib.sha256(json.dumps(manifest, sort_keys=True).encode()).hexdigest()
        manifest["run_hash"] = run_hash
        manifest_path = out / f"run_config_{run_hash[:16]}.json"
        if not manifest_path.exists():
            tmp = manifest_path.with_suffix(".tmp")
            tmp.write_text(json.dumps(manifest, indent=2, sort_keys=True))
            tmp.replace(manifest_path)

        logs = out / "logs"
        plots = out / "plots"
        logs.mkdir(exist_ok=True)
        plots.mkdir(exist_ok=True)
        now = datetime.now()
        log_filename = logs / f"simulation_{now:%Y%m%d_%H%M%S}_{os.getpid()}.log"
        logging.basicConfig(
            filename=log_filename,
            level=sim.get("log_level", "INFO").upper(),
            format="%(asctime)s - %(levelname)s - %(message)s",
            force=True,
        )
        logger = logging.getLogger(__name__)
        print(f"Running {expected_source} {month_id}; log: {log_filename}", flush=True)
        old_stdout, old_stderr = sys.stdout, sys.stderr
        try:
            sys.stdout = StreamToLogger(logging.getLogger("STDOUT"), logging.INFO)
            sys.stderr = StreamToLogger(logging.getLogger("STDERR"), logging.ERROR)
            run_month(args, cfg, root, visits_file, ephemeris_path, tle_path,
                      out, plots, expected_source, visit_time_scale,
                      start_date, end_date, now, run_hash, logger)
        except Exception:
            logger.exception("Simulation failed")
            raise
        finally:
            sys.stdout, sys.stderr = old_stdout, old_stderr
            logging.shutdown()


def run_month(args, cfg, root, visits_file, ephemeris_path, tle_path,
              out, plots, DATA_SOURCE, VISIT_TIME_SCALE,
              start_date, end_date, now, run_hash, logger):
    sim = cfg["simulation"]
    obs = cfg["observatory"]
    pathToFiles = str(out)
    pathToPlots = str(plots)
    pathToTLE = str(tle_path)
    exposures_file_path = str(visits_file)
    zone = timezone("Chile/Continental")
    ts = load.timescale()
    local_start = ts.from_datetime(start_date)
    local_end = ts.from_datetime(end_date)
    include_earthshine = bool(sim["include_earthshine"])
    # Original header value only; the actual brightness model is in rubinsforge.
    DEFAULT_EARTH_ALBEDO = 0.306
    threshold = float(sim["threshold_arcsec"])
    deltatime = dt.timedelta(seconds=float(sim["step_seconds"]))
    exposure_plot = bool(sim["exposure_plot"])
    eph = load(str(ephemeris_path))
    earth, sun = eph["earth"], eph["sun"]
    rubin_obs = wgs84.latlon(float(obs["latitude_deg"]), float(obs["longitude_deg"]),
                           elevation_m=float(obs["elevation_m"]))
    rubinobs_astr = earth + rubin_obs
    rubin_location_geocentric_astropy = (
        EarthLocation.from_geodetic(
            lon=float(obs["longitude_deg"]) * u.deg,
            lat=float(obs["latitude_deg"]) * u.deg,
            height=float(obs["elevation_m"]) * u.m,
        )
    )
    logger.info("Input: %s | source=%s | scale=%s | run=%s",
                exposures_file_path, DATA_SOURCE, VISIT_TIME_SCALE, run_hash)
    logger.info("Observation period: %s to %s", start_date, end_date)
    logger.info("TLE directory: %s | Earthshine: %s", pathToTLE, include_earthshine)
    logger.info("Starting monthly exposure initialization")

    month_start = time.perf_counter()
    init_start = month_start

    exposure_data, exposure_star_dict = load_monthly_exposures(
        exposures_file_path,
        visit_time_scale=VISIT_TIME_SCALE,
        step_seconds=deltatime.total_seconds(),
        progress_every=250,
    )

    logger.info(
        "Monthly initialization completed in %.2f seconds",
        time.perf_counter() - init_start,
    )
    schedule = list(exposure_data)
    logger.info("Number of days: %s; visits: %s", len(schedule),
                sum(len(exposure_data[day]) for day in schedule))
    exposure_counter = 0
    snapshot_index = build_snapshot_index(pathToTLE)
    if not len(snapshot_index):
        raise RuntimeError("No TLE snapshots found.")
    logger.info("TLE snapshot range: MJD %.8f -- %.8f",
                snapshot_index[0][0], snapshot_index[-1][0])
    tle_snapshot_cache = {}

    for day in schedule:
        day_start = time.perf_counter()
        fit_filename = os.path.join(pathToFiles, f"skyfield_data_visit_{day}.fits")

        if os.path.exists(fit_filename) and not args.overwrite:
            try:
                with fits.open(fit_filename) as previous:
                    complete = previous[0].header.get("COMPLETE", False) is True
                    matching = previous[0].header.get("RUNHASH") == run_hash
            except (OSError, ValueError):
                complete, matching = False, False
            if complete and matching:
                logger.info("Skipping complete day %s", day)
                continue
            raise RuntimeError(f"Existing output is incomplete or from a different run: {fit_filename}. Use --overwrite or a new output directory.")

        # Never publish a final filename until the entire day is finished.
        partial_filename = fit_filename + ".partial"
        hdu_pr = fits.PrimaryHDU()
        hdr = hdu_pr.header
        hdr["RUNDATE"] = now.strftime("%Y-%m-%d")
        hdr["OBSSTART"] = str(start_date.day)
        hdr["OBSEND"] = str((end_date.date() - dt.timedelta(days=1)).day)
        hdr["DATEBEG"] = start_date.isoformat()
        hdr["DATEEND"] = end_date.isoformat()
        hdr["THRSHLD"] = threshold
        hdr["DTIME"] = str(deltatime)
        hdr["ZONE"] = str(zone)
        hdr["TIMESYS"] = "UTC"
        hdr["DATASRC"] = DATA_SOURCE
        hdr["INPSCALE"] = VISIT_TIME_SCALE.upper()
        hdr["EARTHSH"] = include_earthshine
        hdr["EALBEDO"] = (DEFAULT_EARTH_ALBEDO, "Original metadata; see brightness model")
        hdr["RUNHASH"] = run_hash
        hdr["COMPLETE"] = False
        hdu_pr.writeto(partial_filename, overwrite=True)
        with fits.open(partial_filename, mode="update") as hdu:
           #L.append(f'\n Day #{day[0][0].astimezone(zone).day}')
            logger.info('Event day %s', day)



            for visit in list(exposure_data[day].values()):
                e_start = time.perf_counter()
                exposure_counter += 1
                exp = visit['window']

                expected_start = Time(
                    float(visit["mjd"]),
                    format="mjd",
                    scale=VISIT_TIME_SCALE,
                ).utc

                actual_start = exp[0].to_astropy().utc

                delta_s = (
                    actual_start - expected_start
                ).sec

                logger.info(
                    "TIME CHECK visit=%s | "
                    "input_scale=%s | "
                    "raw_mjd=%.12f | "
                    "expected_start_UTC=%s | "
                    "exp_start_UTC=%s | "
                    "exp_end_UTC=%s | "
                    "delta=%.9f s",
                    visit["visit_id"],
                    VISIT_TIME_SCALE.upper(),
                    float(visit["mjd"]),
                    expected_start.isot,
                    exp[0].utc_iso(places=6),
                    exp[-1].utc_iso(places=6),
                    delta_s,
                )

                if abs(delta_s) > 1e-3:
                    raise RuntimeError(
                        f"Exposure time mismatch for visit "
                        f"{visit['visit_id']}: "
                        f"{delta_s:.6f} s"
                    )

                snapshot_path, snapshot_mjd, snapshot_offset_hours, starlinks, tle_df = (
                    load_starlink_snapshot(
                        visit_time=exp[0],
                        snapshot_index=snapshot_index,
                        ts=ts,
                        max_age_hours=float(sim["max_tle_age_hours"]),
                        cache=tle_snapshot_cache,
                    )
                )
                tle_metadata = {
                    sat: {
                        "tle_quality": row.tle_quality,
                        "tle_epoch_mjd": float(row.tle_epoch_mjd),
                    }
                    for sat, row in zip(
                        starlinks,
                        tle_df.itertuples(index=False),
                    )
                }
                Nsats = len(starlinks)

                logger.info(
                    "Visit %s using TLE snapshot %s | "
                    "snapshot MJD %.8f | offset %.2f h | %d Starlinks",
                    visit["visit_id"],
                    snapshot_path.name,
                    snapshot_mjd,
                    snapshot_offset_hours,
                    Nsats,
                )


                logger.info('Visit ID: %s, Exposure from %s to %s, total %s time steps of %s seconds',
                        visit["visit_id"], exp[0].astimezone(zone), exp[-1].astimezone(zone), len(exp), deltatime.total_seconds())
                logger.info('Targets for visit %s: %s', visit["visit_id"], exposure_star_dict[visit['visit_id']])

                exposure_stars = exposure_star_dict[visit['visit_id']]
                targets, names = exposure_stars['stars'], exposure_stars['names']
                target_tracker = TargetTracker(targets, names, rubinobs_astr, rubin_location_geocentric=(rubin_location_geocentric_astropy))
                assert len(targets) == len(names)
                assert len(targets) == len(np.unique(visit["target_ids"]))

                visit["tle_snapshot"] = snapshot_path.name
                visit["tle_snapshot_mjd"] = snapshot_mjd
                visit["tle_snapshot_offset_hours"] = snapshot_offset_hours

                exposure = ExposureTracker(exposure_id=visit['visit_id'], start_time=exp[0], end_time=exp[-1], visit_info=visit, observer_location=rubin_location_geocentric_astropy)

                satellites_up, satellite_periods = (
                    SatelliteTracker.find_satellites_up(
                        starlinks,
                        rubin_obs,
                        exposure.start_time,
                        exposure.end_time,
                        altitude_degrees=float(sim["altitude_degrees"]),
                        check_sunlit=False,
                        eph=eph,
                        return_periods=True,
                    )
                )
                logger.info('Number of satellites up throughout the exposure: %s', len(satellites_up))


                if len(satellites_up) == 0:
                    logger.info('No satellites are up during exposure starting at %s, skipping', exposure.start_time.astimezone(zone))

                    for ext in exposure.create_fits_extensions():
                        hdu.append(ext)

                    continue


                satellite_trackers = {}
                for starlink in satellites_up:
                    satellite_trackers[starlink] = SatelliteTracker()

                visit_center_as_star = (
                    visit["visit_center_as_star"]
                )

                starlinks_path_over_visit = []
                for starlink in satellites_up:

                    satellite_period = satellite_periods[starlink]['combined_periods']
                    satellite_visible_duration = satellite_periods[starlink]['total_visible_duration']
                    exposure.increment_counters(total_events=int(satellite_visible_duration))

                    for period in satellite_period:

                        if not satellite_period_crosses_visit(
                                starlink,
                                rubin_obs,
                                rubinobs_astr,
                                period[0],
                                period[1],
                                exp,
                                visit_center_as_star,
                            ):
                            exposure.increment_counters(no_targets_skip=1)
                            logger.debug('Visit region does not cover path of %s for visible period index %s, skipping satellite',
                                         starlink.name, satellite_period.index(period))
                        elif starlink in starlinks_path_over_visit:
                            logger.debug('Satellite %s path already checked for visit crossing, proceeding', starlink.name)
                        else:
                            starlinks_path_over_visit.append(starlink)
                            logger.debug('Satellite %s path crosses visit region, proceeding', starlink.name)


                if len(starlinks_path_over_visit) == 0:
                    logger.info('No satellites pass over visit region during exposure starting at %s, skipping', exposure.start_time.astimezone(zone))
                    for ext in exposure.create_fits_extensions():
                        hdu.append(ext)

                    continue

                all_target_times = list(exp)

                for starlink in starlinks_path_over_visit:
                    for period_start, period_end in satellite_periods[
                        starlink
                    ]["combined_periods"]:
                        all_target_times.extend([
                            period_start,
                            period_end,
                        ])

                all_target_times = sorted(
                    set(all_target_times),
                    key=lambda t: t.tt,
                )

                targets_for_visit = target_tracker.calculate_targets_for_exposure(
                    all_target_times,
                    rubinobs_astr,
                    zone,
                )

                logger.info('Number of targets in the visit: %s names: %s', len(visit["target_ids"]), visit["target_ids"])

                for starlink in starlinks_path_over_visit:

                    satellite_periods_for_starlink = satellite_periods[
                        starlink
                    ]["combined_periods"]

                    satellite_tracker = satellite_trackers[starlink]

                    for period_start, period_end in satellite_periods_for_starlink:

                        satellite_tracker.reset_all_positions()
                        # Build sampling times for this visibility period
                        sample_times = [period_start]

                        # Add all exposure-grid times strictly inside the period
                        for ti in exp:
                            if period_start < ti < period_end:
                                sample_times.append(ti)

                        # Always include exact end boundary
                        sample_times.append(period_end)

                        # Optional but good: remove duplicates and keep sorted
                        sample_times = sorted(
                            set(sample_times),
                            key=lambda t: t.tt
                        )

                        for ti in sample_times:

                            topocentric = satellite_tracker.point_trail_event(
                                starlink,
                                rubin_obs,
                                ti
                            )

                            #print(f'\n Trail calculation for satellite {starlink.name} at time {ti.astimezone(zone)} for exposure starting at {exp[0].astimezone(zone)}')

                            if topocentric is None:
                                exposure.increment_counters(no_topo_skip=1)
                                logger.debug('Satellite %s could not be tracked at time %s, skipping to next time step', starlink.name, ti.astimezone(zone))
                                continue

                            satellite_data = {}
                            contamination_data = {}

                            exposure.increment_counters(trail_candidates=1)

                            if satellite_tracker.has_current_position():
                                current_position = satellite_tracker.get_current_position()

                                satellite_data[starlink.name] = {
                                    'alt': current_position['alt'],
                                    'az': current_position['az'],
                                    'height': current_position['height'],
                                    'distance': current_position['distance'],
                                    'time': current_position['time'],
                                    'intensity': np.nan,
                                    'ab_magnitude': np.nan,
                                }


                            # Previous position is the same satellite at ti-1
                            if satellite_tracker.has_both_positions():
                                # For sanity check, otherwise irrelevant. Delete later.

                                # # Calculate angular velocity for this specific satellite
                                velocity = satellite_tracker.calculate_angular_velocity()
                                satellite_data[starlink.name].update({'angular_velocity': velocity})
                                # print(f"Satellite {starlink.name} angular velocity: {velocity:.2f} arcsec/s")

                                # Use previous position for contamination analysis
                                prev_pos = satellite_tracker.get_previous_position()

                                # Calculate angular separation between current and previous positions
                                # difference_angle_sat = curr_pos['topocentric'].separation_from(prev_pos['topocentric'])
                                # print(f"Satellite {starlink.name} moved {difference_angle_sat.arcseconds():.2f} arcseconds")
                                # if difference_angle_sat.arcseconds() < threshold:
                                #     print(f"Satellite {starlink.name} moved less than {threshold} arcseconds, skipping contamination check")
                                #     ti_skip += 1
                                #     continue

                                # Get target positions for current and previous times
                                current_targets = target_tracker.get_targets_at_time(ti)
                                previous_time = prev_pos["time"]
                                previous_targets = target_tracker.get_targets_at_time(previous_time)

                                sunlit = []
                                earthshine_flags = []
                                event_times = []
                                contaminated_intensities = []
                                contaminated_ab_magnitudes = []
                                event_tle_ages_h = []

                                contamination, contaminated_targets, names, contaminated_t_closest, contaminated_separations, separations = calculated_target_check(
                                    current_targets,
                                    previous_targets,
                                    topocentric,
                                    prev_pos["topocentric"],
                                    threshold,
                                )

                                if contamination:

                                    for idx, fraction in enumerate(contaminated_t_closest):
                                        event_tt = (
                                            previous_time.tt
                                            + fraction * (
                                                ti.tt - previous_time.tt
                                            )
                                        )

                                        event_time = ts.tt_jd(event_tt)

                                        if not (
                                            exposure.start_time.tt
                                            <= previous_time.tt
                                            <= ti.tt
                                            <= exposure.end_time.tt
                                        ):
                                            raise RuntimeError(
                                                "Contamination segment outside exposure: "
                                                f"visit={visit['visit_id']} "
                                                f"satellite={starlink.name} "
                                                f"exp_start={exposure.start_time.utc_iso()} "
                                                f"previous={previous_time.utc_iso()} "
                                                f"current={ti.utc_iso()} "
                                                f"exp_end={exposure.end_time.utc_iso()}"
                                            )

                                        if not (
                                            exposure.start_time.tt
                                            <= event_time.tt
                                            <= exposure.end_time.tt
                                        ):
                                            raise RuntimeError(
                                                "Contamination event outside exposure: "
                                                f"visit={visit['visit_id']} "
                                                f"satellite={starlink.name} "
                                                f"fraction={fraction:.8f} "
                                                f"exp_start={exposure.start_time.utc_iso()} "
                                                f"event={event_time.utc_iso()} "
                                                f"exp_end={exposure.end_time.utc_iso()}"
                                            )

                                        is_sunlit = starlink.at(event_time).is_sunlit(eph)

                                        sunlit.append(is_sunlit)
                                        event_times.append(event_time)
                                        event_mjd = float(
                                            event_time.to_astropy().utc.mjd
                                        )

                                        event_tle_age_h = (
                                            abs(
                                                event_mjd
                                                - tle_metadata[
                                                    starlink
                                                ]["tle_epoch_mjd"]
                                            )
                                            * 24.0
                                        )

                                        event_tle_ages_h.append(
                                            event_tle_age_h
                                        )

                                        logger.info('Contamination event for satellite %s at time %s: sunlit=%s at height=%s and distance=%s', starlink.name, event_time.astimezone(zone), is_sunlit, current_position['height'], current_position['distance'])
                                        if is_sunlit or include_earthshine:
                                            try:
                                                intensity, ab_magnitude = (
                                                    satellite_tracker
                                                    .brightness_calculation_at_event_time(
                                                        starlink,
                                                        rubin_obs,
                                                        rubinobs_astr,
                                                        sun,
                                                        event_time,
                                                        include_sun=is_sunlit,
                                                        earthshine=include_earthshine
                                                    )
                                                )
                                                satellite_data[starlink.name].update({
                                                    'intensity': intensity,
                                                    'ab_magnitude': ab_magnitude
                                                })
                                                contaminated_intensities.append(intensity)
                                                contaminated_ab_magnitudes.append(ab_magnitude)
                                                earthshine_flags.append(intensity > 0 and include_earthshine and not is_sunlit)

                                                if not is_sunlit and include_earthshine:
                                                    logger.info('Brightness calculation (Earthshine only)  for %s at event time %s: intensity=%s, ab_magnitude=%s', starlink.name, event_time.astimezone(zone), intensity, ab_magnitude)
                                                else:
                                                    logger.info('Brightness calculation for %s at event time %s: intensity=%s, ab_magnitude=%s', starlink.name, event_time.astimezone(zone), intensity, ab_magnitude)

                                            except Exception as e:

                                                exposure.increment_counters(no_brightness_skip=1)
                                                if not is_sunlit and include_earthshine:
                                                    logger.warning('Brightness calculation (Earthshine only) failed for %s: %s', starlink.name, e)

                                                logger.warning('Brightness calculation failed for %s: %s', starlink.name, e)
                                                satellite_data[starlink.name].update({
                                                    'intensity': np.nan,
                                                    'ab_magnitude': np.nan
                                                })
                                                contaminated_intensities.append(np.nan)
                                                contaminated_ab_magnitudes.append(np.nan)
                                                earthshine_flags.append(False)
                                        else:
                                            satellite_data[starlink.name].update({
                                                    'intensity': np.nan,
                                                    'ab_magnitude': np.nan
                                                })
                                            contaminated_intensities.append(np.nan)
                                            contaminated_ab_magnitudes.append(np.nan)
                                            earthshine_flags.append(False)


                                    exposure.increment_counters(contaminations=1)
                                    contamination_data = {'contaminated_targets': contaminated_targets,
                                                        'contaminated_names': names,
                                                        'separations': separations,
                                                        'contaminated_t_closest': contaminated_t_closest,
                                                        'event_times': event_times,
                                                        'intensities': contaminated_intensities,
                                                        'ab_magnitudes': contaminated_ab_magnitudes,
                                                        'sunlit': sunlit,
                                                        'earthshine': earthshine_flags,
                                                        'contaminating_satellite': starlink.name,
                                                        'contaminated_separations': contaminated_separations,
                                                        'tle_age_event_h': event_tle_ages_h,
                                                        'tle_quality': tle_metadata[starlink]["tle_quality"],
                                                        }

                                    logger.info('Contamination detected for satellite %s at time %s with %s targets while %s sunlit, tle_ages: %s', starlink.name, ti.astimezone(zone), len(contaminated_targets), sum(sunlit), event_tle_ages_h)
                                else:
                                    contamination_data = {
                                        "separations": separations,
                                    }

                                    logger.debug(
                                        "No contamination detected for satellite %s "
                                        "at time %s with minimum separation %s",
                                        starlink.name,
                                        ti.astimezone(zone),
                                        np.min(separations) if separations else "N/A",
                                    )

                            # Update exposure with satellite and contamination data

                            target_data = target_tracker.get_targets_at_time(ti) if target_tracker.has_time_cached(ti) else {}
                            exposure.add_timestep_data(ti, satellite_data, target_data, contamination_data)

                            # if persecond_plot:
                            #     plt.figure(figsize=(10, 5))

                            #     ax = plt.subplot(111, projection='aitoff')
                            #     plt.grid(True)
                            #     sat_time = [t.to_astropy() for t in satellite_data['time']]
                            #     filtered_targets_altaz = SkyCoord(target_data['skycoords'])
                            #     ax.scatter(-filtered_targets_altaz.az.wrap_at(180 * u.degree).radian,
                            #     filtered_targets_altaz.alt.wrap_at(180 * u.degree).radian, s=2, c='green', alpha=0.7)
                            #     contaminated_tar = SkyCoord(contamination_data.get('contaminated_targets', []))
                            #     if len(contaminated_tar) != 0:
                            #         ax.scatter(-contaminated_tar.az.wrap_at(180 * u.degree).radian,
                            #         contaminated_tar.alt.wrap_at(180 * u.degree).radian, s=5, c='red', alpha=0.7, label='Contaminated targets')
                            #         plt.legend(loc='upper right')
                            #     sat_coord = SkyCoord(az=satellite_data['az'], alt=satellite_data['alt'], frame='altaz', unit='deg', obstime=sat_time, location=EarthLocation.of_site('rubin'))
                            #     scatter = ax.scatter(-sat_coord.az.wrap_at(180 * u.degree).radian, sat_coord.alt.radian, marker='o', c = satellite_data['height'], cmap = 'plasma')
                            #     plt.title(f'Starlink positions for {ti.astimezone(zone)}', y=1.08)
                            #     ax.set_xlabel('Azimuth (degrees)')
                            #     #fig.colorbar(scatter).set_label("Distance [km]")

                            #     # Dec is already in degrees, so just label it
                            #     ax.set_ylabel('Altitude (degrees)')
                            #     # ax.set_ylim(np.radians(30), np.radians(90))  # Set y-axis limits to show only altitudes above 30 degrees
                            #     plt.tight_layout()
                            #     plt.savefig(pathToPlots +   "/Satellite_positions_for_" + ti.utc_iso(delimiter='_') +  "_A.png")
                            #     plt.close()


                    satellite_tracker.clear_history()
                # After all time steps in the exposure are processed, compile and save exposure data
                target_tracker.print_cache_status()
                logger.info('Exposure summary:')
                exposure.print_summary()

                exposure_extensions = exposure.create_fits_extensions()
                for ext in exposure_extensions:
                    hdu.append(ext)

                logger.info('Exposure HDUs appended for %s', exposure_counter)
                logger.info("Exposure processed in %.2f seconds", time.perf_counter() - e_start,)

                if exposure_plot and exposure.total_events > 0:
                    # More sophisticated version with proper spherical geometry

                    def plot_fov_circle_polar(ax, center_alt, center_az, radius_deg):
                        """Plot accurate field of view circle on polar plot"""
                        center_alt_rad = np.radians(center_alt)
                        center_az_rad = np.radians(center_az)
                        radius_rad = np.radians(radius_deg)

                        # Generate points around the circle using spherical geometry
                        n_points = 100
                        angles = np.linspace(0, 2*np.pi, n_points)

                        circle_alt = []
                        circle_az = []

                        for angle in angles:
                            # Use spherical trigonometry to find points on circle
                            # This is approximate - for exact solution need full spherical geometry
                            delta_alt = radius_rad * np.cos(angle)
                            delta_az = radius_rad * np.sin(angle) / np.cos(center_alt_rad)

                            alt = center_alt + np.degrees(delta_alt)
                            az = center_az + np.degrees(delta_az)

                            # Handle wrapping
                            if az < 0:
                                az += 360
                            if az >= 360:
                                az -= 360

                            if alt >= 0:  # Only plot visible part
                                circle_alt.append(alt)
                                circle_az.append(az)

                        if circle_alt:
                            circle_theta = np.radians(circle_az)
                            circle_r = 90 - np.array(circle_alt)
                            ax.plot(circle_theta, circle_r, 'b-', linewidth=0.5, label='LSST FOV')

                    # Use in your plotting code
                    set_plot_style()
                    if exposure_plot and exposure.total_events > 0:
                        fig = plt.figure(figsize=(3.5,5))
                        ax = plt.subplot(111, projection='polar')

                        # Configure polar plot
                        ax.set_theta_zero_location('N')
                        ax.set_theta_direction(-1)       # Clockwise direction
                        ax.set_rlabel_position(135)      # Move radial labels away from plotted data
                        ax.set_ylim(0, 90)



                        # Plot exposure targets
                        filtered_targets_altaz_exp = SkyCoord(target_tracker.get_targets_at_time(exp[0])['skycoords'])
                        target_theta_exp = filtered_targets_altaz_exp.az.radian
                        target_r_exp = 90 - filtered_targets_altaz_exp.alt.degree
                        ax.scatter(target_theta_exp, target_r_exp, s=2, c='orange', alpha=0.2, label='Exposure Targets')

                        # Plot accurate FOV circle
                        if hasattr(exposure, 'get_visit_region_skycoord_object'):
                            visit_center = exposure.get_visit_region_skycoord_object()
                            plot_fov_circle_polar(ax, visit_center.alt.degree, visit_center.az.degree, 1.75)

                            # # Mark field center
                            # center_theta = visit_center.az.radian
                            # center_r = 90 - visit_center.alt.degree
                            # ax.scatter(center_theta, center_r, s=100, c='blue', marker='+',
                            #         linewidth=3, label='Field Center')

                        # Plot satellites with trails
                        if exposure.all_satellite_positions:
                            sat_alt = [pos['alt'] for pos in exposure.all_satellite_positions]
                            sat_az = [pos['az'] for pos in exposure.all_satellite_positions]
                            sat_heights = [pos['height']/1000 for pos in exposure.all_satellite_positions]

                            sat_theta = np.radians(sat_az)
                            sat_r = 90 - np.array(sat_alt)
                            ab_magnitudes = [pos['ab_magnitude'] for pos in exposure.all_satellite_positions]


                            # Plot satellites colored by height
                            scatter = ax.scatter(sat_theta, sat_r, c=ab_magnitudes, s=50,
                                            cmap='plasma', alpha=0.8, edgecolors='black',
                                            linewidth=0.5, label='Satellites')

                            # Colorbar
                            cbar = plt.colorbar(scatter, ax=ax, orientation='horizontal', pad=0.1, location='bottom')
                            cbar.set_label('AB Magnitude')
                            cbar.set_ticks(np.linspace(np.nanmin(ab_magnitudes), np.nanmax(ab_magnitudes), num=6))  # Set colorbar ticks
                            cbar.set_ticklabels([f'{tick:.1f}' for tick in cbar.get_ticks()])  # Format colorbar ticks

                            ax.set_theta_zero_location('N')  # Set 0 degrees to North
                            ax.set_theta_direction(-1)       # Clockwise direction
                            ax.set_rlabel_position(135)      # Move radial labels away from plotted data

                        # Plot contaminated targets
                        if len(exposure.all_contaminated_targets) != 0:
                            for contaminated_tar in [ct['position'] for ct in exposure.all_contaminated_targets]:
                                cont_theta = contaminated_tar.az.radian
                                cont_r = 90 - contaminated_tar.alt.degree
                                ax.scatter(cont_theta, cont_r, c='red', s=50, marker='X', edgecolors='black', label='Contaminated Target')

                        # Formatting
                        # ax.set_title(f'Polar Sky View\n{exp[0].astimezone(zone).strftime("%Y-%m-%d %H:%M")} to ' +
                        #             f'{exp[-1].astimezone(zone).strftime("%H:%M")} Chile Time',
                        #             y=1.1, fontsize=14)



                        # Format time on x-axis
                        def format_time(x, pos=None):
                            total_seconds = (x / (2 * np.pi)) * 86400  # Convert radians to seconds
                            hours = int(total_seconds // 3600)
                            minutes = int((total_seconds % 3600) // 60)
                            return f'{hours:02d}:{minutes:02d}'
                        plt.legend(bbox_to_anchor=(0.5, 1.0), ncols=2, markerscale=2)
                        ax.xaxis.set_major_formatter(FuncFormatter(format_time))
                        ax.set_yticks(ticks=np.radians([30, 60, 90]))  # Set y-ticks at specific altitudes
                        ax.set_yticklabels(['30°', '60°', '90°'], fontdict={'horizontalalignment': 'right'})  # Label y-ticks
                        ax.xaxis.set_tick_params(pad=5)

                        plt.tight_layout()
                        plt.savefig(pathToPlots + "/Satellite_visit_exposure_polar_advanced_" +
                                exp[0].astimezone(zone).strftime('%Y-%m-%d_%H-%M-%S') + ".png",
                                dpi=150, bbox_inches='tight')
                        plt.close()







            hdu[0].header["COMPLETE"] = True
            hdu.flush()

        os.replace(partial_filename, fit_filename)
        day_elapsed = time.perf_counter() - day_start
        month_elapsed = time.perf_counter() - month_start

        dh, dm, ds = split_elapsed_seconds(day_elapsed)
        mh, mm, ms = split_elapsed_seconds(month_elapsed)

        logger.info(
            "Completed day %s | UTC: %s | "
            "Daily runtime: %sh %sm %.2fs | "
            "Cumulative runtime: %sh %sm %.2fs",
            day,
            format_utc_clock(time),
            dh, dm, ds,
            mh, mm, ms,
        )


if __name__ == "__main__":
    main()
