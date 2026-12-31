"""Scientific summaries and FITS loaders for RubinsForge analysis."""
from pathlib import Path
import warnings
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from .utils import (
    hdu_to_dataframe, decode_object_columns, normalize_ids, parse_tle_elements,
    normalize_time_column, as_bool, utc_from_mjd, chile_local_night_date, normalize_satellite_names, tle_snapshot_mjd
)

EXTENSIONS = {"VISIT_INFO":"visits", "SATELLITE_DATA":"satellites",
              "CONTAMINATED_TARGETS":"contaminations", "SEPARATIONS":"separations"}
HEADER_KEYS = ["DATASRC","INPSCALE","TIMESYS","RUNID","THRSHLD","DTIME","EARTHSH","EALBEDO"]
ALIASES = {"contamianted_separation_arcsec":"contaminated_separation_arcsec",
           "tle_snapshot_offset_hours":"tle_snapshot_offset_h",
           "tle_age_event_hours":"tle_age_event_h"}
MIN_SCHEMA = {
    "visits":["visit_id","exp_start","exp_end","filter","tle_snapshot","tle_snapshot_mjd","tle_snapshot_offset_h"],
    "satellites":["visit_id","satellite_name","time","ab_magnitude","intensity"],
    "contaminations":["visit_id","target_name","target_id","time","event_time","target_alt","target_az",
                      "contaminating_satellite","sunlit","earthshine","ab_magnitude","intensity",
                      "t_closest","contaminated_separation_arcsec","tle_age_event_h","tle_quality"],
    "separations":["visit_id","separation_arcsec"]
}
TIME_COLS = ["time","event_time","exp_start","exp_end"]

def load_simulation_outputs(
    sim_dir,
    pattern="*.fits",
    expected_source="OpSim",
    expected_time_scale="UTC",
    allow_legacy_headers=False,
    allow_multiple_run_ids=True,
):

    files = sorted(Path(sim_dir).rglob(pattern))

    if not files:
        raise FileNotFoundError(f"No simulation FITS files in {sim_dir}")

    buckets = {k:[] for k in EXTENSIONS.values()}
    file_rows = []

    for path in files:
        with fits.open(path, memmap=True) as hdul:
            primary = hdul[0].header
            meta = {k.lower():primary.get(k) for k in HEADER_KEYS}
            row = {"source_file":path.name,"source_path":str(path),"n_hdus":len(hdul),**meta,"read_error":None}

            for k in ["visit","satellite","contamination","separation"]:
                row[f"n_{k}_hdus"]=0
                row[f"n_{k}_rows"]=0

            for i,hdu in enumerate(hdul[1:],1):
                ext=hdu.name.upper().strip()
                if ext not in EXTENSIONS:
                    continue

                key=EXTENSIONS[ext]
                short={"visits":"visit","satellites":"satellite","contaminations":"contamination","separations":"separation"}[key]
                row[f"n_{short}_hdus"]+=1

                if not isinstance(hdu, fits.BinTableHDU):
                    raise TypeError(f"{path}: {ext} is not a table")
                d=hdu_to_dataframe(hdu)
                row[f"n_{short}_rows"]+=len(d)

                if d.empty:
                    continue

                d=d.rename(columns={a:b for a,b in ALIASES.items() if a in d and b not in d})
                vid=hdu.header.get("VISITID")

                if "visit_id" not in d:
                    d["visit_id"]=vid if vid is not None else hdu.header.get("EXPID")

                if "exposure_id" not in d:
                    d["exposure_id"]=hdu.header.get("EXPID")

                if vid is not None and not pd.to_numeric(d["visit_id"],errors="raise").eq(int(vid)).all():
                    raise ValueError(f"{path} HDU {i}: header/table visit IDs disagree")

                d["source_file"]=path.name
                d["source_path"]=str(path)
                d["hdu_index"]=i
                d["run_id"]=meta["runid"]

                buckets[key].append(d)

            file_rows.append(row)
    manifest=pd.DataFrame(file_rows)

    for col, expected in {"datasrc":str(expected_source).strip().lower(),
                          "inpscale":str(expected_time_scale).strip().lower(),
                          "timesys":"utc"}.items():

        v=manifest[col].astype("string").str.strip().str.lower()

        if (v.notna() & v.ne(expected)).any() or (v.isna().any() and not allow_legacy_headers):

            raise ValueError(f"Expected {col}={expected}; found {v.unique()}. Check files; do not mix data sources.")

    for col in ["thrshld","dtime","earthsh","ealbedo"]:

        if manifest[col].dropna().nunique()>1:

            raise ValueError(f"Mixed simulation configurations: {col}={manifest[col].unique()}")

        if manifest[col].isna().any():

            warnings.warn(f"Missing {col} in some primary headers")

    if manifest.runid.dropna().nunique()>1 and not allow_multiple_run_ids:

        raise ValueError("Multiple RUNIDs; narrow SIM_PATTERN")

    result={}
    for key, parts in buckets.items():

        d=pd.concat(parts,ignore_index=True,sort=False) if parts else pd.DataFrame()
        if key=="contaminations":

            if "target_id" not in d and "target_name" in d:
                d["target_id"]=d["target_name"]

            if "target_name" not in d and "target_id" in d:
                d["target_name"]=d["target_id"]

        core={"visits":["visit_id","exp_start","exp_end"],"satellites":["visit_id"],
              "contaminations":["visit_id","target_id","event_time","sunlit"],"separations":["visit_id"]}[key]

        if len(d) and not set(core).issubset(d):

            raise ValueError(f"{key}: missing required fields {set(core)-set(d)}")
        for col in MIN_SCHEMA[key]:

            if col not in d:
                d[col]=pd.Series(index=d.index,dtype="object")
        normalize_ids(d)

        for col in TIME_COLS:
            if col in d:
                d[col]=pd.to_datetime(normalize_time_column(d[col]),utc=True,errors="coerce")

        for col in ["sunlit","earthshine"]:
            if col in d:
                d[col]=as_bool(d[col])

        for col in ["ab_magnitude","intensity","t_closest","target_alt","target_az",
                    "contaminated_separation_arcsec","separation_arcsec","tle_age_event_h",
                    "tle_snapshot_mjd","tle_snapshot_offset_h"]:
            if col in d:
                d[col]=pd.to_numeric(d[col],errors="coerce").replace([np.inf,-np.inf],np.nan)

        result[key]=d
    v=result["visits"]

    if v.empty:
        raise ValueError("No written VISIT_INFO rows")

    if v.visit_id.duplicated().any():

        print(v.loc[v.visit_id.duplicated(False),["visit_id","source_file","run_id"]].head(30).to_string(index=False))
        raise ValueError("Repeated visit IDs; select non-overlapping outputs rather than double-counting")

    for key in ["satellites","contaminations","separations"]:

        if not result[key].visit_id.isin(v.visit_id).all():
            raise ValueError(f"Orphan {key} rows")
        expected_source=result[key].visit_id.map(v.set_index("visit_id").source_file)

        if len(expected_source) and not expected_source.eq(result[key].source_file).all():
            raise ValueError(f"{key} rows belong to a different visit output file")

    result["files"]=manifest

    return result

def load_opsim_targets(
    path,
    pattern="*_extended.fits",
    *,
    expected_source="OpSim",
):

    path=Path(path)
    files=[path] if path.is_file() else sorted(path.glob(pattern))

    if not files:
        raise FileNotFoundError(f"No OpSim exposure files: {path}")

    parts=[]

    for f in files:
        with fits.open(f, memmap=True) as h:

            visit_hdu = h["Twilight_Visits"]

            src = str(
                visit_hdu.header["DATASRC"]
            ).strip().lower()

            scale = str(
                visit_hdu.header["MJDSCALE"]
            ).strip().lower()

            expected = expected_source.lower()

            expected_scale = {
                "opsim": "utc",
                "dp2": "tai",
            }[expected]

            if src != expected or scale != expected_scale:
                raise ValueError(
                    f"Unexpected source or time scale: {src}, {scale}"
                )

            d = hdu_to_dataframe(visit_hdu)

        d=d.rename(columns={a:b for a,b in {"observation_id":"visit_id","observation_start_mjd":"mjd","band":"filter"}.items() if a in d and b not in d})

        if "target_id" not in d and "target_name" in d:
            d["target_id"]=d["target_name"]

        req={"visit_id","target_id","mjd","filter","target_ra","target_dec"}

        if req-set(d):
            raise ValueError(f"{f}: missing {req-set(d)}")

        normalize_ids(d)

        if d.target_id.isna().any():
            raise ValueError(f"{f}: missing target IDs")

        d["target_name"]=d.target_id
        d["source_file"]=f.name
        d["source_path"]=str(f)
        parts.append(d)

    d=pd.concat(parts,ignore_index=True,sort=False)
    for col in ["mjd","target_ra","target_dec"]:
        d[col]=pd.to_numeric(d[col],errors="raise")

    d["filter"]=d["filter"].astype("string").str.strip()
    if d[["mjd","target_ra","target_dec","filter"]].isna().any().any():
        raise ValueError("Missing schedule metadata")

    if not np.isfinite(d[["mjd","target_ra","target_dec"]]).all().all():
        raise ValueError("Nonfinite schedule values")

    if not d.target_ra.between(0,360).all() or not d.target_dec.between(-90,90).all():
        raise ValueError("Invalid sky coordinates")

    dup=d[d.duplicated(["visit_id","target_id"],False)]

    if len(dup):
        fields=[c for c in ["mjd","filter","target_ra","target_dec","five_sigma_depth","exposure_time","seeing","sky_brightness"] if c in dup]

        if dup.groupby(["visit_id","target_id"])[fields].nunique(dropna=False).gt(1).any().any():
            raise ValueError("Conflicting repeated visit-target rows")

        print("Exact duplicate visit-target rows removed:",d.duplicated(["visit_id","target_id"]).sum())
        d=d.drop_duplicates(["visit_id","target_id"]).copy()

    # Within one visit, the schedule must agree on time and filter.
    if d.groupby("visit_id")[["mjd","filter"]].nunique(dropna=False).gt(1).any().any():
        raise ValueError("Conflicting time/filter within a visit")

    from astropy.time import Time

    d["exp_start_utc"] = pd.to_datetime(
        Time(
            d["mjd"].to_numpy(),
            format="mjd",
            scale=expected_scale,
        ).utc.to_datetime(),
        utc=True,
    )
    d["night_date"]=chile_local_night_date(d.exp_start_utc)

    return d.reset_index(drop=True)


def load_external_data(path):

    path=Path(path)

    if path.suffix.lower() in {".fits",".fit"}:

        with fits.open(path) as hdul:
            # Preserve original preference for catalog in HDU 2 if it is a table.
            i=2 if len(hdul)>2 and isinstance(hdul[2],fits.BinTableHDU) and hdul[2].data is not None else 1

            return decode_object_columns(Table(hdul[i].data).to_pandas())

    return pd.read_csv(path)

def load_castles_targets(castles_csv, castles_root):
        """Load the Castles lens catalog CSV, or build it from FITS headers if needed."""
        if castles_csv.exists():
            df = pd.read_csv(castles_csv)
        else:
            rows = []
            for fits_path in sorted(castles_root.rglob('*.fits')):
                lens_name = fits_path.parents[2].name
                camera = fits_path.parent.name
                with fits.open(fits_path, memmap=True) as hdul:
                    hdr = hdul[0].header
                    rows.append({
                        'target_id': lens_name,
                        'target_name': hdr.get('OBJECT') or lens_name,
                        'object_name': hdr.get('OBJECT'),
                        'target_ra': hdr.get('CRVAL1'),
                        'target_dec': hdr.get('CRVAL2'),
                        'date_obs': hdr.get('DATE-OBS'),
                        'instrument': hdr.get('INSTRUME'),
                        'telescope': hdr.get('TELESCOP'),
                        'filter': hdr.get('FILTER'),
                        'camera': camera,
                        'orientat_deg': hdr.get('ORIENTAT'),
                        'pa_v3_deg': hdr.get('PA_V3'),
                        'naxis1': hdr.get('NAXIS1'),
                        'naxis2': hdr.get('NAXIS2'),
                        'source_file': fits_path.name,
                        'source_path': str(fits_path),
                    })
            df = pd.DataFrame(rows)

        for col in ('target_ra', 'target_dec', 'orientat_deg', 'pa_v3_deg', 'naxis1', 'naxis2'):
            if col in df.columns:
                df[col] = pd.to_numeric(df[col], errors='coerce')

        if 'target_id' in df.columns:
            df['target_id'] = df['target_id'].astype(str).str.strip()
        if 'target_name' in df.columns:
            df['target_name'] = df['target_name'].astype(str).str.strip()

        if {'target_ra', 'target_dec'}.issubset(df.columns):
            df['RA'] = df['target_ra']
            df['DEC'] = df['target_dec']

        return df

def find_target_twilight_exposures(target_id, targets_df):
    """Return the history from the explicitly supplied scheduled or processed table."""
    d=targets_df

    return d[d.target_id.eq(str(target_id).strip())].sort_values("mjd").copy()

def enrich_contaminations(contamination_df,visits_df,opsim_targets_df):

    d=contamination_df.copy()
    keys=["visit_id","target_id"]
    keep=keys+[c for c in ["target_ra","target_dec","five_sigma_depth","seeing","sky_brightness","filter",
                           "field_ra","field_dec","mjd","night_date","exp_start_utc"] if c in opsim_targets_df and c not in d]
    d=d.merge(opsim_targets_df[keep],on=keys,how="left",validate="many_to_one",indicator="schedule_match")
    n=int(d.schedule_match.ne("both").sum())

    if n:
        print(d.loc[d.schedule_match.ne("both"),keys].head(20).to_string(index=False))
        raise ValueError(f"{n} events have no exact visit-target association")

    keep=["visit_id"]+[c for c in visits_df if c not in d and c not in ["source_file","source_path","hdu_index","run_id","exposure_id"]]
    d=d.merge(visits_df[keep],on="visit_id",how="left",validate="many_to_one")

    assert len(d)==len(contamination_df)

    d["event_offset_s"]=(d.time-d.event_time).dt.total_seconds()
    d["exposure_offset_s"]=(d.event_time-d.exp_start).dt.total_seconds()
    d["event_date"]=d.event_time.dt.date
    d["event_month"]=d.event_time.dt.tz_localize(None).dt.to_period("M").astype("string")
    d["has_brightness"]=np.isfinite(d.ab_magnitude)
    d["illumination"]=np.select([d.sunlit.eq(True).fillna(False).to_numpy(bool),
                                  d.sunlit.eq(False).fillna(False).to_numpy(bool)],["sunlit","shadowed"],default="unknown")
    d["brightness_state"]=np.select([(d.has_brightness & d.sunlit.eq(True).fillna(False)).to_numpy(dtype=bool),
        (d.has_brightness & d.sunlit.eq(False).fillna(False) & d.earthshine.eq(True).fillna(False)).to_numpy(dtype=bool),
        d.has_brightness.to_numpy(dtype=bool)],["sunlit modeled","earthshine-only modeled","finite other/unknown"],default="not available")

    return d


def find_possible_duplicate_events(
    df,
    tolerance_s=0.25,
):
    required = {"visit_id", "target_id", "contaminating_satellite", "event_time"}
    if df.empty or not required.issubset(df.columns):
        return pd.DataFrame()

    x = df.dropna(subset=list(required)).copy()
    x = x.sort_values(
        ["visit_id", "target_id", "contaminating_satellite", "event_time"]
    )

    group_cols = ["visit_id", "target_id", "contaminating_satellite"]
    x["previous_event_time"] = x.groupby(group_cols)["event_time"].shift()
    x["delta_from_previous_event_s"] = (
        x["event_time"] - x["previous_event_time"]
    ).dt.total_seconds()

    return x[
        x["delta_from_previous_event_s"].between(
            0,
            tolerance_s,
            inclusive="both",
        )
    ]

def count_group(d):
    return d.groupby("target_id").agg(n_visits=("visit_id","nunique"),n_nights=("night_date","nunique"))

def history_arrays(d,prefix):
    d=d.sort_values(["target_id","mjd","visit_id"],kind="stable")
    return d.groupby("target_id").agg(**{
        f"{prefix}visit_ids_per_target":("visit_id",list),
        f"{prefix}mjds_per_target":("mjd",list),
        f"{prefix}filter_per_target":("filter",list)})

def build_target_stats(scheduled,processed,events):

    keys=["visit_id","target_id"]
    pair=events[keys].drop_duplicates()
    contaminated=processed.merge(pair,on=keys,how="inner",validate="one_to_one")

    base=count_group(processed).rename(columns={"n_visits":"n_visits_total","n_nights":"n_nights_total"})
    base=base.join(count_group(scheduled).rename(columns={"n_visits":"n_visits_scheduled","n_nights":"n_nights_scheduled"}))
    base=base.join(processed.drop_duplicates("target_id").set_index("target_id")[["target_ra","target_dec"]].rename(columns={"target_ra":"ra","target_dec":"dec"}))

    states={"contaminated":events,"sunlit_contaminated":events[events.sunlit.eq(True).fillna(False)],
            "shadowed_contaminated":events[events.sunlit.eq(False).fillna(False)],
            "unknown_contaminated":events[events.sunlit.isna()],
            "earthshine_contaminated":events[events.earthshine.eq(True).fillna(False)&events.has_brightness&events.sunlit.eq(False).fillna(False)]}
    count_cols=[]

    for state,sub in states.items():

        pairs=processed.merge(sub[keys].drop_duplicates(),on=keys,how="inner",validate="one_to_one")
        cols={"n_visits":f"n_{state}_visits","n_nights":f"n_nights_{state}"}
        base=base.join(count_group(pairs).rename(columns=cols))
        count_cols+=list(cols.values())

    base=base.join(events.groupby("target_id").size().rename("n_contamination_events"))
    base[count_cols+["n_contamination_events"]]=base[count_cols+["n_contamination_events"]].fillna(0).astype(int)
    base["contaminated_visit_fraction"]=base.n_contaminated_visits/base.n_visits_total
    base["sunlit_visit_fraction"]=base.n_sunlit_contaminated_visits/base.n_visits_total
    base["sunlit_night_fraction"]=base.n_nights_sunlit_contaminated/base.n_nights_total.replace(0,np.nan)

    assert base.n_contaminated_visits.le(base.n_visits_total).all()
    assert base.n_nights_contaminated.le(base.n_nights_total).all()

    hit=base[base.n_contaminated_visits.gt(0)].copy()
    ids=hit.index
    hit=hit.join(history_arrays(contaminated,"")).join(history_arrays(scheduled[scheduled.target_id.isin(ids)],"all_")).join(history_arrays(processed[processed.target_id.isin(ids)],"processed_"))
    hit=hit.reset_index()
    hit["target_name"]=hit.target_id

    return base.reset_index(), hit

def build_visit_summary(visits,satellites,events,processed):
    """Build a summary of visit data.
    """
    out=visits.copy()
    out=out.merge(processed.groupby("visit_id").target_id.nunique().rename("n_targets").reset_index(),on="visit_id",how="left",validate="one_to_one")
    out=out.merge(satellites.groupby("visit_id").agg(satellite_samples=("visit_id","size"),unique_sampled_satellites=("satellite_name","nunique")).reset_index(),on="visit_id",how="left",validate="one_to_one")
    agg=events.groupby("visit_id").agg(contamination_events=("visit_id","size"),unique_contaminated_targets=("target_id","nunique"),unique_contaminating_satellites=("contaminating_satellite","nunique"))

    for state in ["sunlit","shadowed","unknown"]:
        agg=agg.join(events[events.illumination.eq(state)].groupby("visit_id").size().rename(state+"_contaminations"))

    agg=agg.join(events[events.brightness_state.eq("earthshine-only modeled")].groupby("visit_id").size().rename("earthshine_contaminations"))
    out=out.merge(agg.reset_index(),on="visit_id",how="left",validate="one_to_one")
    count_cols=["n_targets","satellite_samples","unique_sampled_satellites",*agg.columns]

    out[count_cols]=out[count_cols].fillna(0).astype(int)
    out["contaminated_target_fraction"]=out.unique_contaminated_targets/out.n_targets.replace(0,np.nan)
    out["night_date"]=chile_local_night_date(out.exp_start)

    return out

def build_time_summary(events,visit_table,processed,freq="D"):

    def period(s):
        return s.dt.to_period(freq).astype(str)

    v=visit_table.assign(period=period(visit_table.night_date))
    p=processed.assign(period=period(processed.night_date))
    x=events.assign(period=period(events.night_date))

    out=v.groupby("period").agg(processed_visits=("visit_id","nunique"))
    out=out.join(p.groupby("period").size().rename("processed_visit_target_pairs"))
    out=out.join(x.groupby("period").agg(contamination_events=("visit_id","size"),
              contaminated_visits=("visit_id","nunique"),unique_targets=("target_id","nunique"),
              unique_satellites=("contaminating_satellite","nunique"),
              minimum_separation_arcsec=("contaminated_separation_arcsec","min")))
    out=out.join(x.drop_duplicates(["visit_id","target_id"]).groupby("period").size().rename("contaminated_visit_target_pairs"))

    for state in ["sunlit","shadowed","unknown"]:
        out=out.join(x[x.illumination.eq(state)].groupby("period").size().rename(state+"_events"))

    out=out.join(x[x.brightness_state.eq("earthshine-only modeled")].groupby("period").size().rename("earthshine_events"))
    cols=[c for c in out if c!="minimum_separation_arcsec"]
    out[cols]=out[cols].fillna(0).astype(int)
    out["contaminated_visit_fraction"]=out.contaminated_visits/out.processed_visits.replace(0,np.nan)
    out["contaminated_pair_fraction"]=out.contaminated_visit_target_pairs/out.processed_visit_target_pairs.replace(0,np.nan)

    return out.reset_index()

def brightness_summary(df):


    x = df.copy()

    if "ab_magnitude" not in x.columns:
        raise KeyError(
            "No 'ab_magnitude' column found in the contamination data."
        )

    x["ab_magnitude"] = pd.to_numeric(
        x["ab_magnitude"],
        errors="coerce",
    )

    rows = []

    populations = {
        "all geometric contaminations": x,
    }

    if "sunlit" in x.columns:
        populations["sunlit"] = x[x["sunlit"] == True]
        populations["shadowed"] = x[x["sunlit"] == False]

    populations["unknown illumination"] = x[x.sunlit.isna()]
    populations["earthshine-only modeled"] = x[x.brightness_state.eq("earthshine-only modeled")]

    for label, y in populations.items():

        mags = y.loc[np.isfinite(y["ab_magnitude"]), "ab_magnitude"]

        rows.append({
            "population": label,
            "n_events": len(y),
            "n_with_brightness": len(mags),

            "brightness_fraction": (
                len(mags) / len(y)
                if len(y) > 0
                else np.nan
            ),

            "median_ab_mag": (
                mags.median()
                if len(mags) > 0
                else np.nan
            ),

            "min_ab_mag_brightest": (
                mags.min()
                if len(mags) > 0
                else np.nan
            ),

            "max_ab_mag_faintest": (
                mags.max()
                if len(mags) > 0
                else np.nan
            ),
        })

    return pd.DataFrame(rows)


def build_satellite_tle_history(satellite_names, tle_snapshot_dir):
    """
    Extract the complete available TLE history of selected satellites.

    Returns
    -------
    pd.DataFrame
        One row per satellite per TLE snapshot.
    """

    satellite_names = set(
        normalize_satellite_names(pd.Series(list(satellite_names)))
    )

    columns = [
        "satellite_name",
        "snapshot_file",
        "snapshot_mjd",
        "tle_epoch_mjd",
        "tle_quality",
        "inclination_deg",
        "orbital_altitude_km",
    ]

    all_tle_history_rows = []

    for snapshot_path in sorted(tle_snapshot_dir.glob("*.parquet")):

        snapshot_mjd = tle_snapshot_mjd(snapshot_path)
        tle_df = pd.read_parquet(snapshot_path)

        required = {"satellite_name", "tle_line1", "tle_line2"}

        if not required.issubset(tle_df.columns):
            continue

        tle_df["satellite_name"] = (
            tle_df["satellite_name"]
            .astype("string")
            .str.strip()
            .str.upper()
        )

        matched_tle = (
            tle_df.loc[
                tle_df["satellite_name"].isin(satellite_names)
            ]
            .drop_duplicates(subset="satellite_name")
        )

        for row in matched_tle.itertuples(index=False):

            inclination_deg, orbital_altitude_km = parse_tle_elements(
                row.tle_line1,
                row.tle_line2,
            )

            all_tle_history_rows.append({
                "satellite_name": row.satellite_name,
                "snapshot_file": snapshot_path.name,
                "snapshot_mjd": snapshot_mjd,
                "tle_epoch_mjd": getattr(row, "tle_epoch_mjd", np.nan),
                "tle_quality": getattr(row, "tle_quality", None),
                "inclination_deg": inclination_deg,
                "orbital_altitude_km": orbital_altitude_km,
            })

    return pd.DataFrame(all_tle_history_rows, columns=columns)

def summarize_satellite_tle_history(tle_history_df):

    return (
        tle_history_df
        .dropna(
            subset=["inclination_deg", "orbital_altitude_km"],
            how="all",
        )
        .groupby("satellite_name", as_index=False)
        .agg(
            n_tle_snapshots=("snapshot_file", "nunique"),
            n_tle_records=("snapshot_file", "size"),

            inclination_mean_deg=("inclination_deg", "mean"),
            inclination_median_deg=("inclination_deg", "median"),
            inclination_min_deg=("inclination_deg", "min"),
            inclination_max_deg=("inclination_deg", "max"),

            orbital_altitude_mean_km=("orbital_altitude_km", "mean"),
            orbital_altitude_median_km=("orbital_altitude_km", "median"),
            orbital_altitude_min_km=("orbital_altitude_km", "min"),
            orbital_altitude_max_km=("orbital_altitude_km", "max"),

            first_snapshot_mjd=("snapshot_mjd", "min"),
            last_snapshot_mjd=("snapshot_mjd", "max"),
        )
        .sort_values("n_tle_records", ascending=False)
        .reset_index(drop=True)
    )