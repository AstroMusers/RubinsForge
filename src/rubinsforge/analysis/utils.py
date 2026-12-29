"""Reusable FITS, time, TLE and catalog utilities for RubinsForge analysis."""
import re
import numpy as np
import pandas as pd
from astropy.table import Table
from astropy.time import Time
from astropy.coordinates import SkyCoord
from astropy import units as u

LOCAL_ZONE = "America/Santiago"
EARTH_EQUATORIAL_RADIUS_KM = 6378.137
EARTH_MU_KM3_S2 = 398600.4418

def snake_case(name):
    """Convert FITS column names to stable lowercase snake_case."""
    name = str(name).strip()
    name = re.sub(r"(?<=[a-z0-9])(?=[A-Z])", "_", name)
    name = re.sub(r"[^0-9A-Za-z]+", "_", name)
    return name.strip("_").lower()


def decode_object_columns(df):
    """Decode FITS byte strings without touching numeric columns."""
    out = df.copy()
    for col in out.select_dtypes(include=["object"]).columns:
        out[col] = out[col].map(
            lambda x: x.decode(errors="ignore").strip()
            if isinstance(x, (bytes, bytearray))
            else x
        )
    return out


def hdu_to_dataframe(hdu):
    """Convert a BinTableHDU into a pandas DataFrame."""
    if hdu.data is None:
        return pd.DataFrame()

    table = Table.read(hdu, astropy_native=True)
    for name in table.colnames:
        if isinstance(table[name], Time):
            table[name] = table[name].utc
    try:
        df = table.to_pandas()
    except (ValueError, TypeError):
        df = pd.DataFrame({
            name: (table[name].utc.isot if isinstance(table[name], Time) else np.asarray(table[name]).tolist())
            for name in table.colnames
        })

    df = decode_object_columns(df)
    df.columns = [snake_case(c) for c in df.columns]
    return df


def normalize_time_column(series):
    """
    Convert FITS/Astropy time columns into UTC pandas datetimes.

    Handles:
    - ISO-like strings,
    - scalar JD / MJD values,
    - Astropy FITS two-part JD values stored per row as [jd1, jd2].

    The last case is important because Astropy Time columns written to FITS
    are often represented internally as a two-element floating-point vector.
    """

    def parse_one(value):
        if value is None:
            return pd.NaT

        # Pandas / numpy missing values.
        try:
            if np.isscalar(value) and pd.isna(value):
                return pd.NaT
        except Exception:
            pass

        # Astropy FITS Time columns are commonly stored as [jd1, jd2].
        if isinstance(value, (list, tuple, np.ndarray)):
            arr = np.asarray(value).ravel()

            if arr.size == 0:
                return pd.NaT

            if arr.size == 1:
                return parse_one(arr[0])

            # Two-part Julian Date representation.
            try:
                vals = arr.astype(float)
                if vals.size == 2 and np.all(np.isfinite(vals)):
                    jd = float(vals[0] + vals[1])

                    if jd > 2_000_000:
                        return pd.Timestamp(
                            Time(vals[0], vals[1], format="jd", scale="utc").to_datetime(
                                timezone=None
                            )
                        ).tz_localize("UTC")

                    if jd > 30_000:
                        return pd.Timestamp(
                            Time(jd, format="mjd", scale="utc").to_datetime(
                                timezone=None
                            )
                        ).tz_localize("UTC")
            except Exception:
                pass

            # If it is some other vector representation, do not guess.
            return pd.NaT

        # Numeric scalar JD / MJD.
        if isinstance(value, (int, float, np.integer, np.floating)):
            try:
                x = float(value)
                if not np.isfinite(x):
                    return pd.NaT

                if x > 2_000_000:
                    return pd.Timestamp(
                        Time(x, format="jd", scale="utc").to_datetime(
                            timezone=None
                        )
                    ).tz_localize("UTC")

                if x > 30_000:
                    return pd.Timestamp(
                        Time(x, format="mjd", scale="utc").to_datetime(
                            timezone=None
                        )
                    ).tz_localize("UTC")
            except Exception:
                return pd.NaT

        # ISO-like strings or already datetime-like objects.
        try:
            return pd.to_datetime(value, utc=True, errors="coerce")
        except Exception:
            return pd.NaT

    # Fast path for native datetime columns (common after Astropy Time conversion).
    if pd.api.types.is_datetime64_any_dtype(series.dtype):
        return pd.to_datetime(series,utc=True,errors="coerce")
    return series.map(parse_one)

def as_bool(s):
    return s.astype("string").str.strip().str.lower().map(
        {"true":True,"false":False,"t":True,"f":False,"1":True,"0":False,"1.0":True,"0.0":False}
    ).astype("boolean")

def normalize_ids(df):
    if "visit_id" in df:
        df["visit_id"] = pd.to_numeric(df["visit_id"], errors="raise").astype("Int64")
        if len(df) and df["visit_id"].isna().any():
            raise ValueError("Missing visit_id")
    for k in ["target_id","target_name","satellite_name","contaminating_satellite"]:
        if k in df:
            df[k] = df[k].astype("string").str.strip().replace("",pd.NA)
    return df

def utc_from_mjd(s):
    x=pd.to_numeric(s,errors="coerce")
    # Offset from the MJD epoch, not Unix day zero.
    return pd.to_datetime(x-40587,unit="D",origin="unix",utc=True,errors="coerce")

def chile_local_night_date(s, local_zone=LOCAL_ZONE):
    local=pd.to_datetime(s,utc=True,errors="coerce").dt.tz_convert(local_zone).dt.tz_localize(None)
    return (local-pd.Timedelta(hours=12)).dt.normalize()

def parse_step_seconds(value):
    try: return float(value)
    except (ValueError,TypeError):
        try: return pd.Timedelta(str(value)).total_seconds()
        except (ValueError,TypeError): return np.nan

def parse_tle_elements(tle_line1,tle_line2):

    try:
        line2=str(tle_line2).strip()
        inc=float(line2[8:16]); motion=float(line2[52:63])
        if not np.isfinite(motion) or motion<=0: return inc,np.nan
        period=86400/motion

        return inc,(EARTH_MU_KM3_S2*(period/(2*np.pi))**2)**(1/3)-EARTH_EQUATORIAL_RADIUS_KM
    
    except (ValueError,TypeError): 

        return np.nan,np.nan

def tle_snapshot_mjd(path):

    q=pd.read_parquet(path,columns=["query_mjd"]).query_mjd.dropna().unique()

    return float(q[0]) if len(q)==1 else np.nan

def datetime_to_mjd(s):
    """Convert a pandas datetime series to Modified Julian Date (MJD)."""
    return (pd.to_datetime(s,utc=True,errors="coerce")-pd.Timestamp("1970-01-01",tz="UTC")).dt.total_seconds()/86400+40587

def name_match(df1,df2,col1="target_id",col2="Target_no"):

    x=df1.copy(); y=df2.copy()
    x[col1]=x[col1].astype("string").str.strip()
    y[col2]=y[col2].astype("string").str.strip()
    cols=[col2]+[c for c in ["SLEDName","RA","DEC"] if c in y]
    y=y[cols].dropna(subset=[col2]).drop_duplicates()

    if y[col2].duplicated().any(): 
        raise ValueError("Conflicting external catalog IDs")
    
    return x.merge(y,left_on=col1,right_on=col2,how="inner",validate="many_to_one")

def coordinate_match(left_df,right_df,left_ra,left_dec,right_ra,right_dec,right_name,tolerance_arcsec=1.,right_prefix="catalog",extra=None):

    left=left_df.copy().reset_index(drop=True); right=right_df.copy().reset_index(drop=True)

    for d,ra,dec in [(left,left_ra,left_dec),(right,right_ra,right_dec)]:

        for col in [ra,dec]: d[col]=pd.to_numeric(d[col],errors="coerce")
        
    lv=np.isfinite(left[left_ra])&np.isfinite(left[left_dec])&left[left_dec].between(-90,90)
    rv=np.isfinite(right[right_ra])&np.isfinite(right[right_dec])&right[right_dec].between(-90,90)
    out=left.copy()
    keys=[right_name]+list(extra or [])

    for k in keys: 
        out[f"{right_prefix}_{'name' if k==right_name else k}"]=pd.Series(pd.NA,index=out.index,dtype="object")

    out[f"{right_prefix}_matched"]=False
    out[f"{right_prefix}_match_sep_arcsec"]=np.nan

    if lv.any() and rv.any():

        l=SkyCoord(left.loc[lv,left_ra].to_numpy()*u.deg,left.loc[lv,left_dec].to_numpy()*u.deg)
        r=SkyCoord(right.loc[rv,right_ra].to_numpy()*u.deg,right.loc[rv,right_dec].to_numpy()*u.deg)
        idx,sep,_=l.match_to_catalog_sky(r)
        rows=left.index[lv]; good=sep.arcsec<=tolerance_arcsec
        out.loc[rows,f"{right_prefix}_match_sep_arcsec"]=sep.arcsec
        out.loc[rows[good],f"{right_prefix}_matched"]=True

        for k in keys:

            if k in right:

                out.loc[rows[good],f"{right_prefix}_{'name' if k==right_name else k}"]=right.loc[rv,k].iloc[idx[good]].to_numpy()

    return out

def angular_difference(a, b):
    return (a - b + 180) % 360 - 180

from pathlib import Path
from astropy.io import fits


def update_twilight_visit_files(
    exposures_dir,
    full_visit_stats_df,
    output_dir,
    pattern="*_extended.fits",
):
    exposures_dir = Path(exposures_dir)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    stats = full_visit_stats_df.set_index("target_id")

    columns = [
        "n_all_visits",
        "n_all_exposures",
        "n_all_nights",
    ]

    files = sorted(exposures_dir.glob(pattern))

    if not files:
        raise FileNotFoundError(exposures_dir)

    for file in files:

        with fits.open(file, memmap=False) as hdul:

            hdu = hdul[1]

            target_ids = pd.Series(
                hdu.data["target_id"]
            ).map(
                lambda x: x.decode().strip()
                if isinstance(x, bytes)
                else str(x).strip()
            )

            matched = stats.reindex(target_ids)

            if matched[columns].isna().any().any():
                raise ValueError(
                    f"Unmatched target IDs in {file.name}"
                )

            existing = {
                name.lower() for name in hdu.columns.names
            }

            if existing.intersection(columns):
                raise ValueError(
                    f"{file.name} already contains statistics columns"
                )

            new_columns = fits.ColDefs([
                fits.Column(
                    name=col,
                    format="K",
                    array=matched[col].to_numpy(
                        dtype=np.int64
                    ),
                )
                for col in columns
            ])

            hdul[1] = fits.BinTableHDU.from_columns(
                hdu.columns + new_columns,
                header=hdu.header.copy(),
                name=hdu.name,
            )

            hdul.writeto(
                output_dir / file.name,
                overwrite=False,
            )

        print(f"Updated: {file.name}")

def normalize_satellite_names(names):
    names = names.astype("string").str.strip().str.upper()
    
    return names.dropna().loc[lambda s: ~s.isin(["", "NAN", "NONE"])]
