# NWRFC Autocalibration Framework

[![CI](https://github.com/NOAA-NWRFC/nwsrfs-hydro-autocalibration/actions/workflows/ci.yml/badge.svg)](https://github.com/NOAA-NWRFC/nwsrfs-hydro-autocalibration/actions/workflows/ci.yml)

> **Maintenance and Archival Status:** This repository is being prepared for an archival, maintenance-free state. The scripts remain functional as a standalone reference implementation of the NWRFC autocalibration workflow, while ongoing model and calibration development is moving into the R and Python model packages in [NOAA-NWRFC/nwsrfs-hydro-models](https://github.com/NOAA-NWRFC/nwsrfs-hydro-models):
>
> - **R (`nwsrfsr`):** [CRAN](https://cran.r-project.org/web/packages/nwsrfsr/index.html) | [GitHub source](https://github.com/NOAA-NWRFC/nwsrfs-hydro-models/tree/main/nwsrfsr) | [Documentation](https://noaa-nwrfc.github.io/nwsrfs-hydro-models/r/)
> - **Python (`nwsrfspy`):** [PyPI](https://pypi.org/project/nwsrfspy/) | [GitHub source](https://github.com/NOAA-NWRFC/nwsrfs-hydro-models/tree/main/nwsrfspy) | [Documentation](https://noaa-nwrfc.github.io/nwsrfs-hydro-models/python/)
>
> See [ARCHIVAL_NOTES.md](ARCHIVAL_NOTES.md) for a detailed record of the dependency reduction, bug fixes, optimizations, and validation performed for the archival release.

## Description

This repository contains the Northwest River Forecast Center (NWRFC) autocalibration tool for parameterizing National Weather Service River Forecast System (NWSRFS) models using an evolving dynamically dimensioned search (EDDS). NWSRFS, originally developed in the late 1970s, remains a core component of the NWS Community Hydrologic Prediction System (CHPS). This framework supports simultaneous calibration of a suite of NWSRFS models across multiple zones, including SAC-SMA, SNOW-17, Unit Hydrograph, LAG-K, CHANLOSS, and CONS_USE. See the [NWSRFS documentation](https://www.weather.gov/owp/oh_hrl_nwsrfs_users_manual_htm_xrfsdocpdf) for details on each model.

- **Language:** R
- **Direct Dependencies:** `nwsrfsr` (Apache 2.0, zero transitive dependencies) only. Pure base R otherwise — zero third-party, zero tidyverse, zero `ggplot2`, zero `data.table`, and zero GPL dependencies.

## Installation

### Option 1: Reproducible `renv` environment (recommended today)

1. Install [R](https://www.r-project.org/) (version 4.6.2 matches `renv.lock`, though R >= 4.1.0 works with Option 2). No compiler or system libraries are required when precompiled binaries are available.

2. Clone the repository and restore the pinned environment (2 packages total: `nwsrfsr` and `renv`, 100% Apache 2.0 / MIT):

```bash
# Sample data is included in the repo and archived on Zenodo:
# https://doi.org/10.5281/zenodo.18829935
git clone https://github.com/NOAA-NWRFC/nwsrfs-hydro-autocalibration.git
cd nwsrfs-hydro-autocalibration
Rscript -e "renv::restore()"
```

`renv::restore()` installs the exact package versions recorded in `renv.lock` into a project-local library from [Posit Public Package Manager](https://packagemanager.posit.co), leaving your system R library untouched. The first run bootstraps `renv` automatically.

### Option 2: Direct CRAN install (long-term fallback)

Because this repository is unmaintained after archival, future R versions may outlive the `renv.lock` binary snapshot. If `renv::restore()` cannot find binaries on a newer R release, install `nwsrfsr` directly from CRAN and run scripts with `Rscript --vanilla` (or remove `.Rprofile`):

```r
install.packages("nwsrfsr")
```

**Notes:**

- The code has been tested only with a 6-hour timestep. Use with other timesteps may require additional configuration and validation.
- All scripts resolve `R/` modules relative to their own file location, so they can be invoked from any working directory on Linux, macOS, and Windows.
- **Reproducing the 2026 JAWRA paper:** This archival release fixes an instantaneous-flow warmup slicing bug and multi-CU natural-flow aggregation, so calibrations using instantaneous-flow objectives (such as `lognse_kge`) can converge to different optimal parameters than the published study. To reproduce the paper results verbatim, check out the `paper-submission` tag.
- **Pinned `nwsrfsr` version:** `renv.lock` pins CRAN `nwsrfsr` 1.0.3 (the latest CRAN release at archival time), which predates the v1.1.0 CONSUSE and `duamel` fixes in `nwsrfs-hydro-models`. On `SFLN2` (the CONSUSE example basin), `nwsrfsr` 1.0.3 and 1.1.1 differ by up to 0.02 cfs in daily simulated flow (see [ARCHIVAL_NOTES.md](ARCHIVAL_NOTES.md)); `FSSO3` and `SAKW1` are bit-for-bit identical.

## Example Calibrations

Five basin directories are included under `runs/` to exercise all features of the autocalibration tool.

| NWSLI ID | Name | USGS # | Zones | Description |
| --- | --- | --- | --- | --- |
| FSSO3 | Nehalem at Foss, OR | 14301000 | 1 | Rain-dominated (CAMELS) |
| SAKW1 | Sauk nr Sauk, WA | 12189500 | 2 | Rain/Snow-dominated, LAG-K example (CAMELS) |
| SFLN2 | Salmon Falls nr San Jacinto, NV | 13105000 | 2 | Arid basin, CONS_USE and CHANLOSS example |
| WCHW1 | Sauk ab White Chuck, WA | 12186000 | 2 | Rain/Snow-dominated, routing reach to SAKW1 (CAMELS) |
| WGCM8 | MF Flathead nr W Glacier, MT | 12358500 | 2 | Snow-dominated (CAMELS) |

**Archived Sample Data:** [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.18829935.svg)](https://doi.org/10.5281/zenodo.18829935)

### Example Workflow

Complete at least 4 cross-validation folds in addition to the period-of-record run to evaluate calibration stability. On Windows, invoke scripts with `Rscript` (for example, `Rscript run-controller.R ...`).

```bash
# Period of record run
Rscript run-controller.R --dir runs/2zone --objfun lognse_kge --basin WGCM8

# Cross-validation folds
Rscript run-controller.R --dir runs/2zone --objfun lognse_kge --basin WGCM8 --cvfold 1
Rscript run-controller.R --dir runs/2zone --objfun lognse_kge --basin WGCM8 --cvfold 2
Rscript run-controller.R --dir runs/2zone --objfun lognse_kge --basin WGCM8 --cvfold 3
Rscript run-controller.R --dir runs/2zone --objfun lognse_kge --basin WGCM8 --cvfold 4

# Postprocessing
Rscript postprocess.R --dir runs/2zone --basins WGCM8

# Cross-validation summary plots
Rscript cv-plots.R --dir runs/2zone --basins WGCM8
```

Any of the example basins can be substituted into the same workflow. Pass `--seed <int>` to `run-controller.R` or `cv-plots.R` for deterministic replay.

## Repository Layout

The three workflow scripts live at the top level, shared modules live in `R/`, and automated tests live in `tests/`.

```text
run-controller.R        # 1. calibrate parameters via EDDS
postprocess.R           # 2. simulate, export tables, and plot optimal runs
cv-plots.R              # 3. compare CV folds against POR stationary bootstrap
ARCHIVAL_NOTES.md       # record of archival refactoring, benchmarks, and validation
R/
  ├── cli.R             # base-R CLI parser, path helpers, core resolver, NA fills
  ├── cluster.R         # worker cluster setup (FORK on Unix, sequential PSOCK on Windows)
  ├── cv_metrics.R      # CV summaries and sufficient-statistics water-year resampling
  ├── inputs.R          # shared basin time series and validation fold reader
  ├── metrics.R         # goodness-of-fit metrics (from published primary formulas)
  ├── obj_fun.R         # objective functions (edit this to add your own)
  ├── plots.R           # pure base-R diagnostic and CV summary plots
  └── optimizer.R       # candidate evaluation, EDDS, and DDS
tests/
  ├── run-tests.R       # standalone test suite runner (zero test framework deps)
  ├── test-metrics.R    # optional validation of R/metrics.R against hydroGOF
  ├── test-parallel.R   # check FORK / PSOCK worker cluster startup and RNG streams
  └── test-*.R          # CLI, metrics, obj_fun, optimizer, postprocess, CV, cwd tests
runs/                   # basin input data and (ignored) calibration output
```

## Required Calibration Directory Structure

Refer to the example basins under `runs/` for the expected directory structure and CSV formats.

```text
[LID]/
  ├── flow_daily_[LID].csv             # Daily average flow observations (required)
  ├── flow_instantaneous_[LID].csv     # Instantaneous flow observations (optional)
  ├── forcing_por_[LID]-[zone #].csv   # Local forcing for each runoff zone (omit for routing-only basins)
  ├── pars_default.csv                 # Default parameter file (-99 marks optimized parameters)
  ├── pars_limits.csv                  # Upper/lower limits for optimized parameters
  └── [optional files...]
```

**Optional Files:**

- `upflow_[RR LID].csv` supplies flow for each upstream LAG-K reach. Routing-only basins use the upstream timestamps as their simulation grid. Upstream records must be complete and aligned with each other and any local forcing.
- `validation_cv_[fold #].csv` or `forcing_validation_cv_[fold #]_[LID]-[zone #].csv` defines a validation fold. Period-of-record runs need neither file.

**Notes:**

- `LID`: 5-character alphanumeric basin ID (for example, `FSSO3`).
- `zone #`: Numeric zone ID (at least one required unless calibrating a routing-only reach).
- `fold #`: Numeric cross-validation fold ID starting at 1.
- `RR LID`: Upstream reach LID (for example, `WCHW1` routed into `SAKW1`).
- `flow_daily_[LID].csv` is required for calibration, postprocessing, and CV plots. `flow_instantaneous_[LID].csv` is optional unless `--objfun` includes an instantaneous flow component (anything other than `*_NULL`).

### Defining cross-validation folds

Any basin can use one timestamp-only file per fold, shared across zones. For example, `--cvfold 1` can use [SNAI1's validation_cv_1.csv](runs/routing_reach/SNAI1/validation_cv_1.csv). Its first day is shown below.

```csv
year,month,day,hour
1979,10,1,0
1979,10,1,6
1979,10,1,12
1979,10,1,18
```

List one row for each simulation timestamp to withhold. The model still runs the full record. Calibration withholds instantaneous observations at the listed hours and daily observations on every represented date. Keep the fold files with the basin inputs so `postprocess.R` can reproduce the same split.

Existing per-zone forcing files work unchanged. Only their timestamps are used. If multiple files define the same fold, including a mix of formats, their timestamp sets must agree. The scripts report conflicting files or timestamps outside the simulation grid.

## Autocalibration Steps

### 1. `run-controller.R`

Calibrates model parameters and writes `pars_optimal.csv`, optimization traces, run metadata, and convergence plots.

```text
usage: run-controller.R [--help] [--por] [--overwrite] [--lite]
       [--dir DIR] [--basin BASIN] [--objfun OBJFUN] [--cvfold CVFOLD]
       [--num_cores NUM_CORES] [--iterations ITERATIONS] [--seed SEED]

flags:
  -h, --help            show this help message and exit
  -p, --por             Do a period of record run [default]
  -ov, --overwrite      Don't create new results dir, overwrite the first existing one (_01)
  -l, --lite            Testing run with 1/2 the total optimizer iterations (2500)

optional arguments:
  -d, --dir             Input directory path [default: none]
  -b, --basin           Basin name [default: none]
  -o, --objfun          Objective function name [default: nselognse_NULL]
  -c, --cvfold          CV fold to run (positive integer) [default: none]
  -n, --num_cores       Number of cores to allocate for run, FULL uses all available cores - 2 [default: FULL]
  -i, --iterations      Override optimizer iteration count (for smoke tests only; not a usable calibration) [default: none]
  -s, --seed            Integer RNG seed for reproducible runs (default: random integer logged in run_settings.txt) [default: none]
```

**Example:**

```bash
Rscript run-controller.R --dir runs/1zone --objfun kge_NULL --basin FSSO3 --seed 42
```

**Notes:**

- One basin is calibrated per invocation. Multiple basins can run concurrently by passing `--num_cores <#>` to each process.
- Repeated runs write to sequentially numbered output directories (`results_por_01`, `results_por_02`, ...).
- `--overwrite` (or `-ov`) replaces only `_01` for the selected POR or CV fold. The controller backs up the previous directory immediately before replacement and restores it if the final rename fails. A forced shutdown can leave hidden `.tmp_results_*` or `.backup_results_*` directories. If `_01` is missing, inspect the matching backup and restore it before rerunning.
- `--seed <int>` sets deterministic, independent L'Ecuyer-CMRG streams across the master and all worker processes (matching `--seed` and `--num_cores` replays the exact run across FORK and PSOCK). When omitted, a random integer seed is generated and logged in `run_settings.txt` so any run can be replayed afterward.
- Standard calibration uses 5,000 iterations (2,500 with `--lite`). `--iterations` exists only for smoke testing and will not produce a converged calibration.
- Increasing `--num_cores` explores more candidate trajectories per check-in rather than reducing wall time linearly.

#### Objective Function Argument (`--objfun`)

Format: `<daily_metric>_<instant_metric>` (default: `nselognse_NULL`).

| `<daily_metric>_<instant_metric>` | Additional Options |
| --- | --- |
| `nselognse_NULL` | `lognse_r2` |
| `nsenpbias_NULL` | `kgelf_kge` |
| `kge_NULL` | `lognse_npbias95th` |
| `NULL_nselognse` | `kge_npbias2000q` |
| `NULL_kge` | `npbias050607m_kge` |
| `lognse_nse` | `nse.25wlognse.75w_npbias99th` |
| `lognse_kge` | `lognse.4W_nse1112010203m.6W` |

To define a custom objective function, add a `<name>_obj(results_daily, results_inst)` function to [R/obj_fun.R](R/obj_fun.R). Omit the trailing `_obj` suffix when passing `--objfun`.

### 2. `postprocess.R`

Simulates calibrated parameters (`pars_optimal.csv`) to generate timeseries CSVs, state tables, ADC/UH/LAG-K tables, and diagnostic plots under `<dir>/<basin>/<run>/plots` (and `plots_valid` for CV runs).

```text
usage: postprocess.R [--help] [--dir DIR] [--basins BASINS ...]
       [--run RUN ...]

optional arguments:
  -d, --dir             Input directory path containing basin directories [default: none]
  -b, --basins          Basins to run [default: none]
  -r, --run             Output directories to postprocess [default: none]
```

**Example:**

```bash
Rscript postprocess.R --dir runs/2zone --basins SFLN2 --run results_cv_3_01
```

If `--basins` or `--run` is omitted, all completed runs for all basins under `--dir` are processed.

### 3. `cv-plots.R`

Compares CV validation metrics against a water-year resampling envelope of the best POR run and writes `<basin>_CV_Plot.png` into `<dir>/cv_plots`.

```text
usage: cv-plots.R [--help] [--cleanup] [--dir DIR] [--basins BASINS ...]
       [--num_cores NUM_CORES] [--n_boot N_BOOT] [--seed SEED]

flags:
  -h, --help            show this help message and exit
  -c, --cleanup         Delete results directories that are not selected as best for CV analysis

optional arguments:
  -d, --dir             Input directory path containing basin directories [default: none]
  -b, --basins          Basins to run [default: none]
  -n, --num_cores       Number of worker cores (integer or FULL; FULL caps at 8) [default: FULL]
  --n_boot              Total stationary bootstrap iterations split across workers [default: 8000]
  -s, --seed            Integer RNG seed for reproducible bootstrap draws (default: random integer) [default: none]
```

**Example:**

```bash
Rscript cv-plots.R --dir runs/2zone --basins WGCM8 SAKW1 --seed 42
```

**Notes:**

- For each CV fold, the run with the highest combined sum of monthly NKGE across calibration and validation wins. An exact tie goes to the run with the higher calibration-period sum. If both sums tie, the first run in the directory listing wins.
- Resampling (labeled "Stationary Bootstrapping" on the CV plot to match the published figures) draws `x` distinct water years without replacement from POR (`x` = rounded mean CV fold length) for a fixed total of `--n_boot` draws (default 8,000), split evenly across workers so total draws do not vary with core count.

## Additional Info

### CHANLOSS Model

- Multiple CHANLOSS models can exist per basin; overlapping time ranges are averaged.
- Start/end months can span across calendar years (for example, Nov–Feb = `11`–`2`).
- `cl_type` must be `1` (VARP multiplier) or `2` (VARC subtraction).

### Forcings

Each zone requires MAP (Mean Areal Precipitation), MAT (Mean Areal Temperature), and PTPS (% Precipitation as Snow).

Forcing data is **end of timestep**; simulated flow is **start of timestep**. Observational time series may need shifting by one timestep to match.

### AdjustQ

For LAG-K calibration, upstream flows are derived using [AdjustQ](https://publicwiki.deltares.nl/display/FEWSDOC/AdjustQ). Equivalent utilities live in the [nwsrfsr](https://github.com/NOAA-NWRFC/nwsrfs-hydro-models/tree/main/nwsrfsr) (R) and [nwsrfspy](https://github.com/NOAA-NWRFC/nwsrfs-hydro-models/tree/main/nwsrfspy) (Python) packages under [NOAA-NWRFC/nwsrfs-hydro-models](https://github.com/NOAA-NWRFC/nwsrfs-hydro-models).

### Forcing Climatological Corrections

To disable climatological adjustments for MAT, MAP, PTPS, or PET:

1. Remove the corresponding lines in `pars_limits.csv` (for example, `mat_shift_[LID]`).
2. Set the following values in `pars_default.csv`:

```text
[forcing]_scale = 1
[forcing]_p_redist = 0
[forcing]_std = 10
[forcing]_shift = 0
```

In `pars_default.csv`, also set both monthly bounds, `[forcing]_upper_[month]`
and `[forcing]_lower_[month]`, to `-999` for all 12 months. Use two-digit month
numbers (`01` through `12`).

### Goodness of Fit Metrics

[R/metrics.R](R/metrics.R) implements all goodness-of-fit metrics directly from the published primary literature cited in its header, avoiding external GPL dependencies. Validate them against [hydroGOF](https://cran.r-project.org/package=hydroGOF) with:

```bash
Rscript -e "renv::install('hydroGOF')"
Rscript tests/test-metrics.R
```

## Testing

Three test entry points cover the parallel backend, unit/integration regressions, and metric validation:

```bash
Rscript tests/test-parallel.R         # platform default cluster backend (FORK on Unix, PSOCK on Windows)
Rscript tests/test-parallel.R PSOCK   # force the Windows PSOCK backend on any OS
Rscript tests/run-tests.R       # full unit, parity, determinism, cwd, and base-R plotting suite
Rscript tests/test-metrics.R     # optional 345-check numerical comparison against hydroGOF
```

Set `NWSRFS_CLUSTER_TYPE=PSOCK` to exercise the Windows PSOCK code path in `run-controller.R` or `cv-plots.R` on Linux or macOS.

The GitHub Actions workflow in [.github/workflows/ci.yml](.github/workflows/ci.yml) runs `tests/test-parallel.R` (default and forced `PSOCK`), `tests/run-tests.R`, and end-to-end smoke calibrations/postprocessing/CV plots (`FSSO3`, `SFLN2`, `SAKW1`) across Ubuntu, macOS, and Windows, plus a separate `tests/test-metrics.R` job against `hydroGOF`.

## Credits and References

Please cite the following publication when using this tool:

Walters, G., C. Bracken, B. Gillies, et al. 2026. "A Comprehensive Calibration Framework for the Northwest River Forecast Center." _JAWRA Journal of the American Water Resources Association_ 62, no. 2: e70112. [https://doi.org/10.1111/1752-1688.70112](https://doi.org/10.1111/1752-1688.70112)

If adapting this code, please credit this repository as the original source.

## Acknowledgments

The dynamically dimensioned search (DDS) step in [R/optimizer.R](R/optimizer.R) is an independent Apache-2.0 reimplementation of Equations 1–4 from:

Tolson, B. A., and C. A. Shoemaker. 2007. "Dynamically dimensioned search algorithm for computationally efficient watershed model calibration." _Water Resources Research_ 43, W01413. [https://doi.org/10.1029/2005WR004723](https://doi.org/10.1029/2005WR004723)

The goodness-of-fit metrics in [R/metrics.R](R/metrics.R) are implemented from the primary literature cited in that file and validated numerically against Mauricio Zambrano-Bigiarini's [hydroGOF](https://cran.r-project.org/package=hydroGOF) package.

## Legal Disclaimer

This is a scientific product and does not represent official communication from NOAA or the U.S. Department of Commerce. All code is provided "as is."

See full disclaimer: [NOAA GitHub Policy](https://github.com/NOAAGov/Information)

<img src="https://www.weather.gov/bundles/templating/images/header/header.png" alt="NWS-NOAA Banner">

[National Oceanographic and Atmospheric Administration](https://www.noaa.gov) | [National Weather Service](https://www.weather.gov/) | [Northwest River Forecast Center](https://www.nwrfc.noaa.gov/rfc/)
