def load_simulation_outputs(
    sim_dir,
    pattern="*.fits",
    expected_source="OpSim",
    expected_time_scale="UTC",
    allow_legacy_headers=False,
    allow_multiple_run_ids=True,
):

    files = sorted(Path(sim_dir).glob(pattern))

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

    for col, expected in {"datasrc":"opsim","inpscale":"utc","timesys":"utc"}.items():

        v=manifest[col].astype("string").str.strip().str.lower()
        
        if (v.notna() & v.ne(expected)).any() or (v.isna().any() and not ALLOW_LEGACY_HEADERS):

            raise ValueError(f"Expected {col}={expected}; found {v.unique()}. Check files; do not mix DP2.") 
        
    for col in ["thrshld","dtime","earthsh","ealbedo"]:

        if manifest[col].dropna().nunique()>1:

            raise ValueError(f"Mixed simulation configurations: {col}={manifest[col].unique()}")
        
        if manifest[col].isna().any(): 

            warnings.warn(f"Missing {col} in some primary headers")

    if manifest.runid.dropna().nunique()>1 and not ALLOW_MULTIPLE_RUN_IDS:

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

        display(v.loc[v.visit_id.duplicated(False),["visit_id","source_file","run_id"]].head(30))
        raise ValueError("Repeated visit IDs; select non-overlapping outputs rather than double-counting")
    
    for key in ["satellites","contaminations","separations"]:

        if not result[key].visit_id.isin(v.visit_id).all(): 
            raise ValueError(f"Orphan {key} rows")
        expected_source=result[key].visit_id.map(v.set_index("visit_id").source_file)

        if len(expected_source) and not expected_source.eq(result[key].source_file).all(): 
            raise ValueError(f"{key} rows belong to a different visit output file")
        
    result["files"]=manifest

    return result

def load_opsim_targets(path=exposures_dir, pattern="*_extended.fits"):

    path=Path(path)
    files=[path] if path.is_file() else sorted(path.glob(pattern))

    if not files: 
        raise FileNotFoundError(f"No OpSim exposure files: {path}")
    
    parts=[]

    for f in files:
        with fits.open(f,memmap=True) as h:

            src=str(h[0].header.get("DATASRC","OpSim")).strip().lower()
            scale=str(h[0].header.get("INPSCALE","UTC")).strip().lower()

            if src!="opsim" or scale!="utc": 
                raise ValueError(f"Not OpSim UTC: {f}")
            d=hdu_to_dataframe(h[1])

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
    
    d["exp_start_utc"]=utc_from_mjd(d.mjd)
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

def find_target_twilight_exposures(target_id, processed_only=False):

    d=processed_targets_df if processed_only else opsim_targets_df

    return d[d.target_id.eq(str(target_id).strip())].sort_values("mjd").copy()

def enrich_contaminations(contamination_df,visits_df,opsim_targets_df):

    d=contamination_df.copy()
    keys=["visit_id","target_id"]
    keep=keys+[c for c in ["target_ra","target_dec","five_sigma_depth","seeing","sky_brightness","filter",
                           "field_ra","field_dec","mjd","night_date","exp_start_utc"] if c in opsim_targets_df and c not in d]
    d=d.merge(opsim_targets_df[keep],on=keys,how="left",validate="many_to_one",indicator="schedule_match")
    n=int(d.schedule_match.ne("both").sum())

    if n:
        display(d.loc[d.schedule_match.ne("both"),keys].head(20))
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
    d["brightness_state"]=np.select([d.has_brightness & d.sunlit.eq(True).fillna(False),
        d.has_brightness & d.sunlit.eq(False).fillna(False) & d.earthshine.eq(True).fillna(False),
        d.has_brightness],["sunlit modeled","earthshine-only modeled","finite other/unknown"],default="not available")
    
    return d


def find_possible_duplicate_events(
    df,
    tolerance_s=DUPLICATE_TIME_TOLERANCE_S,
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