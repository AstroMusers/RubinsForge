# RubinsForge

Rubin's repeated views of the sky are a gift to time-domain astronomy and a challenge for anything that leaves a trail across an exposure. RubinsForge brings together our LSST image simulations and satellite-trail analyses, from modeled motion to contamination in survey images.

<!-- Our `paths.py` module reads `RUBINSFORGE_PATH`, which defaults to this checkout. It exposes local `data/` and `visuals/` directories. Git ignores both.

The path module uses TDpy's shared repository-path utility. Install its pinned version before running the notebooks or scripts.

```bash
python -m pip install "tdpy @ git+https://github.com/tansudaylan/tdpy.git@35df1703c6b63d6a62f7d44b12cf5928b5d355ed"
```

For OpSim notebooks, `RUBIN_SIM_DATA_DIR` can point to a Rubin simulation data tree elsewhere. If it is unset, the notebooks look in `data/rubin_sim_data/`. -->

The project combines observational schedules, astronomical target catalogues, satellite orbital propagation, contamination geometry, and satellite photometry to study how artificial satellites affect astronomical observations, with particular interest in strong gravitational lensing and time-domain astrophysics.

## Features

- Satellite orbit propagation using Skyfield and historical Two-Line Element (TLE) snapshots.
- Support for simulated OpSim observations and Rubin Data Preview 2 (DP2) observations.
- Time-dependent tracking of astronomical targets and satellites during individual visits.
- Identification of satellite trails passing within a configurable angular distance of astronomical targets.
- Estimation of closest-approach times and angular separations.
- Classification of sunlit and shadowed contaminations.
- Satellite brightness and Earthshine modelling using Lumos-Sat.
- Recording of TLE quality and age at contamination events.
- Daily FITS outputs containing visit, satellite, contamination, and separation data.
- Parallel execution of independent monthly simulations.
- Analysis and visualization tools for simulation results.
- Unit tests and scientific regression validation.

## Repository structure

```text
RubinsForge/
├── config/
│   └── monthly.yaml
├── misc/
│   ├── paths.py
│   └── relations.py
├── notebooks/
│   ├── generate_target_list.ipynb
│   ├── generate_twilight_windows.ipynb
│   ├── generate_twilight_visits.ipynb
│   ├── DP2_analysis.ipynb
│   ├── OpSim_analysis.ipynb
|
├── scripts/
│   ├── run_monthly_simulation.py
│   └── run_simulations.py
├── src/
│   └── rubinsforge/
│       ├── analysis/
│       ├── satellites/
│       ├── tracking/
│       └── utils/
├── examples/
│   ├── validation/
│   └── merge_validation.ipynb
├── tests/
├── tutorials/
├── pyproject.toml
└── README.md
```

## Installation

Clone the repository:

```bash
git clone https://github.com/AstroMusers/RubinsForge.git
cd RubinsForge
```

Creating a dedicated Conda environment is recommended. The development and validation of the reconstructed pipeline were performed using Python 3.13.

```bash
conda create -n rubinsforge python=3.13
conda activate rubinsforge
```

Install RubinsForge in editable mode, including development and analysis dependencies:

```bash
python -m pip install -e ".[dev,analysis]"
```

The core simulation pipeline uses NumPy, Pandas, Astropy, Skyfield, Lumos-Sat, Matplotlib, PyYAML, PyArrow, Seaborn, and pytz.

Additional dependencies are required for some notebooks, including Rubin simulation tools, Healpy, and the Rubin Science Pipelines. These depend on the intended analysis workflow and are not required for all satellite contamination simulations.

## Input data

Scientific input data are not distributed with this repository.

Running a simulation requires:

1. A planetary ephemeris file, such as `de421.bsp`.
2. Historical satellite TLE snapshots stored as Parquet files.
3. Monthly twilight visit FITS tables for the selected observation source.
4. Astronomical target positions associated with the visits.

Monthly visit tables follow the filename convention:

```text
twilight_visits_<month><year>_extended.fits
```

For example:

```text
twilight_visits_november2025_extended.fits
```

The input FITS files must contain a `Twilight_Visits` extension with the appropriate observation source and time-scale metadata.

| Observation source | Input time scale |
|--------------------|-----------------|
| OpSim              | UTC             |
| DP2                | TAI             |

Satellite snapshots must contain satellite identifiers, TLE lines, snapshot times, TLE epochs, and TLE quality information.

The pipeline selects the nearest available snapshot to each visit, subject to a configurable maximum snapshot time offset.

## Configuration

The monthly simulation configuration is stored in `config/monthly.yaml`.

Create a local copy and update all paths according to your machine and available data.

Example configuration:

```yaml
root: .
ephemeris: de421.bsp
tle_dir: data/tle_snapshots
output_dir: data/simulations

sources:
  opsim:
    visits_dir: data/twilight_visits/opsim
  dp2:
    visits_dir: data/twilight_visits/dp2

observatory:
  latitude_deg: -30.244633
  longitude_deg: -70.749417
  elevation_m: 2647

simulation:
  threshold_arcsec: 67.5
  step_seconds: 1.0
  altitude_degrees: 15.0
  max_tle_age_hours: 168.0
  include_earthshine: true
  exposure_plot: false
  log_level: INFO
```

Relative configuration paths are resolved against `root`. When using `root: .`, launch the scripts from the repository root.

The `max_tle_age_hours` setting limits the allowed time offset between the selected TLE snapshot and the visit. Individual TLE ages are recorded separately for contamination events.

Some current modules also load `de421.bsp` directly through Skyfield during import. Ensure the ephemeris is available in the working directory, particularly when running without network access.

## Running simulations

### Single month

Run a DP2 simulation for November 2025:

```bash
python scripts/run_monthly_simulation.py \
    --year 2025 \
    --month 11 \
    --source dp2 \
    --config config/monthly.yaml
```

For OpSim, replace `dp2` with `opsim`.

### Multiple months

Run an inclusive range of months in parallel:

```bash
python scripts/run_simulations.py \
    --source opsim \
    --start 2025-11 \
    --end 2026-01 \
    --max-parallel 3 \
    --config config/monthly.yaml
```

Alternatively, specify individual months:

```bash
python scripts/run_simulations.py \
    --source dp2 \
    --months 2025-11 2025-12 \
    --max-parallel 2 \
    --config config/monthly.yaml
```

Complete daily outputs from a matching run are skipped automatically. Use `--overwrite` only when intentionally recomputing existing results.

## Simulation outputs

Results are organized by observation source and simulation month:

```text
output_dir/
├── dp2/
│   └── 2025-11/
│       ├── skyfield_data_visit_2025-11-03.fits
│       ├── run_config_<hash>.json
│       ├── logs/
│       └── plots/
└── opsim/
```

Each daily FITS file may contain the following extensions for individual visits:

| Extension | Contents |
|-----------|----------|
| `VISIT_INFO` | Visit metadata, exposure timing, field coordinates, and TLE snapshot information |
| `SATELLITE_DATA` | Satellite positions, altitude, azimuth, height, observer distance, angular velocity, and available photometry |
| `CONTAMINATED_TARGETS` | Contaminated target identifiers, contaminating satellites, closest-approach times, angular separations, illumination flags, photometry, and TLE metadata |
| `SEPARATIONS` | Recorded angular separation values |

Satellite height and observer-to-satellite distance are distinct quantities and are both stored in metres.

Run manifests record configuration parameters, input visit file hashes, ephemeris hashes, and source-code hashes. Daily FITS files are marked complete only after successful processing.

For reproducibility, retain the original TLE snapshots and Python environment alongside the simulation outputs.

## Analysis and visualization

The analysis modules are located under:

```text
src/rubinsforge/analysis/
```

Simulation results can be loaded from Python:

```python
from rubinsforge.analysis.analysis import load_simulation_outputs

results = load_simulation_outputs(
    "data/simulations/dp2/2025-11",
    expected_source="DP2",
    expected_time_scale="TAI",
)

visits = results["visits"]
satellites = results["satellites"]
contaminations = results["contaminations"]
separations = results["separations"]
```

For OpSim results, use `expected_source="OpSim"` and `expected_time_scale="UTC"`.

The DP2 and OpSim analysis notebooks provide examples of contamination statistics, satellite photometry, TLE properties, and scientific visualizations.

## Data paths

The repository-local `misc/paths.py` utility reads the `RUBINSFORGE_PATH` environment variable and defaults to the repository root.

```bash
export RUBINSFORGE_PATH=/path/to/RubinsForge
```

The associated `data/` and `visuals/` directories are excluded from Git tracking.

Rubin simulation data may be stored separately using `RUBIN_SIM_DATA_DIR`. Review the notebook configuration cells and adjust machine-specific paths before execution.

## Testing

Run the complete unit test suite from the repository root:

```bash
python -m pytest
```

The reconstructed pipeline was validated with 353 passing tests and one documented expected failure.

## Scientific regression validation

The reconstructed pipeline was compared against the original `cont-improvement` implementation using identical visit data, ephemeris files, TLE snapshots, and simulation parameters.

The validation sample covered November 1–3, 2025.

| Quantity | DP2 | OpSim |
|----------|----:|------:|
| Matched visits | 72 | 197 |
| Matched satellite samples | 2,511 | 7,347 |
| Matched contamination records | 21 | 77 |

All 98 contamination records were reproduced, with identical minimum separations, event times, illumination classifications, and contamination photometry.

The validation notebook is available at:

```text
notebooks/merge_validation.ipynb
```

These results establish numerical reproducibility for the selected validation dataset, rather than absolute observational accuracy.


## Example dataset

A small scientific validation dataset is provided under
`examples/validation/`.

The dataset contains OpSim and DP2 simulation results for
November 1–3, 2025, including outputs generated before and after
the pipeline restructuring.

The example dataset includes:

- 269 observation visits
- 9,858 satellite position records per pipeline version
- 98 contamination records per pipeline version
- Input visit tables
- Simulation manifests
- Scientific regression reports

These files allow users to explore the analysis notebooks and
reproduce the numerical regression comparison without rerunning
the satellite propagation simulations.

Additional external scientific data may be required to reproduce
the full simulations or execute certain data-preparation notebooks.


## Known limitations

- Endpoint-only coarse filtering may miss a moving target that crosses a satellite trajectory between two sampling timestamps.
- Large-angle separation measurements require care when interpreted using local tangent-plane geometry.
- Satellite predictions depend on the quality and temporal coverage of available TLE snapshots.
- Satellite photometry depends on the adopted satellite surface and reflectance models.
