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

Use R 4.6.2, the version recorded in [renv.lock](renv.lock). The workflow uses `nwsrfsr` 1.1.2 from the `nwsrfsr-1.1.2-rc1` GitHub pre-release tarball (built from `nwsrfs-hydro-models` commit `b9ffc45e20ca5c1034ed3ad54596db921d029b89`) and `renv` 1.2.4. Have the R build tools for your platform available, including a Fortran compiler, if the pinned package must be built from source.

```bash
git clone https://github.com/NOAA-NWRFC/nwsrfs-hydro-autocalibration.git
cd nwsrfs-hydro-autocalibration
Rscript -e "renv::restore()"
Rscript -e 'stopifnot(packageVersion("nwsrfsr") == "1.1.2"); renv::status()'
```

The project startup file bootstraps `renv` if needed. Restore uses the frozen Posit Package Manager snapshot for repository packages and downloads the pinned `nwsrfsr` 1.1.2 source tarball from the [nwsrfsr-1.1.2-rc1 GitHub pre-release](https://github.com/NOAA-NWRFC/nwsrfs-hydro-models/releases/tag/nwsrfsr-1.1.2-rc1) (to be switched to CRAN once `nwsrfsr` 1.1.2 is published). Run the examples with project startup enabled so they use the restored library.

For the published 2026 JAWRA workflow, use the `paper-submission` tag. Changes to warmup scoring, CONSUSE aggregation, and model inputs can change calibrated parameters in the archival workflow. Earlier version comparisons and their scope are recorded in [ARCHIVAL_NOTES.md](ARCHIVAL_NOTES.md).

## Example Calibrations

The eight example basins under [runs/](runs/) exercise these configurations.

| Basin | Name | USGS # | Timestep | Local zones | Configuration |
| --- | --- | --- | ---: | ---: | --- |
| DSBT2 | Sabana River near De Leon, TX | 08099300 | 3 hours | 1 | Rain only, supplied UH ordinates |
| FSSO3 | Nehalem at Foss, OR | 14301000 | 6 hours | 1 | RSnwElev precipitation typing, gamma UH |
| NRKW1 | Nooksack River at North Cedarville, WA | 12210700 | 6 hours | 2 | Supplied percent snow, individual gamma UHs, three upstream reaches |
| SAKW1 | Sauk nr Sauk, WA | 12189500 | 6 hours | 2 | RSnwElev precipitation typing and upstream LAG-K routing |
| SFLN2 | Salmon Falls nr San Jacinto, NV | 13105000 | 6 hours | 2 | CHANLOSS and CONSUSE |
| WCHW1 | Sauk ab White Chuck, WA | 12186000 | 6 hours | 2 | Shared gamma UH |
| WGCM8 | MF Flathead nr W Glacier, MT | 12358500 | 6 hours | 2 | Shared supplied UH ordinates |
| SNAI1 | Snake River at Blackfoot, ID | 13062500 | 6 hours | 0 | LAG-K routing only, timestamp-only CV folds |

**Archived Sample Data:** [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.18829935.svg)](https://doi.org/10.5281/zenodo.18829935)

### Example Workflow

Run these commands from the repository root after restoring the environment. The Bash example copies the input CSVs to a fresh temporary directory and leaves the results there for inspection. On Windows you can use Git Bash with `Rscript` on your PATH.

```bash
work=$(mktemp -d)
for source in runs/1zone/FSSO3 runs/1zone/DSBT2 runs/routing_reach/SNAI1; do
  basin=${source##*/}
  mkdir -p "$work/$basin"
  cp "$source"/*.csv "$work/$basin/"
done

# Six-hour period of record (POR), then all four supplied CV folds
Rscript run-controller.R --dir "$work" --basin FSSO3 --objfun kge_NULL --iterations 5 --num_cores 2 --seed 42
for fold in 1 2 3 4; do
  Rscript run-controller.R --dir "$work" --basin FSSO3 --objfun kge_NULL --iterations 5 --num_cores 2 --seed 42 --cvfold "$fold"
done
Rscript postprocess.R --dir "$work" --basins FSSO3
Rscript cv-plots.R --dir "$work" --basins FSSO3 --num_cores 2 --n_boot 20 --seed 42

# Three-hour rain-only POR, with historical local flow timing and adjustments disabled
Rscript run-controller.R --dir "$work" --basin DSBT2 --objfun kge_NULL --iterations 5 --num_cores 2 --seed 42 --shift_sf --forcing_adj none

# Routing-only CV using validation_cv_1.csv and upstream flow
Rscript run-controller.R --dir "$work" --basin SNAI1 --objfun kge_NULL --iterations 5 --num_cores 2 --seed 42 --cvfold 1
Rscript postprocess.R --dir "$work" --basins DSBT2 --run results_por_01
Rscript postprocess.R --dir "$work" --basins SNAI1 --run results_cv_1_01
```

FSSO3 produces `$work/cv_plots/FSSO3_CV_Plot.png`. DSBT2's `results_por_01` contains `optimal_3hr_inst.csv` and `uh_3hr_DSBT2-1.csv`. SNAI1's `results_cv_1_01` contains `validation_6hr_inst.csv` and `lagk_tables.csv`.

The small iteration and bootstrap counts exercise the workflow. Small partial water years strictly at the start or end of the eligible period-of-record grid (such as the 1-day leap-year warmup boundary on fold 1 or 1–2 missing trailing days on fold 4) are tolerated so all four FSSO3 folds participate in the bootstrap comparison. For a calibration, omit `--iterations` and use the full bootstrap draw count by omitting `--n_boot`. Use the folds supplied for your basin. DSBT2 supplies three folds and the other examples supply four each.

## Repository Layout

The three workflow scripts live at the top level, shared modules live in `R/`, and automated tests live in `tests/`.

```text
run-controller.R        # 1. calibrate parameters via EDDS
postprocess.R           # 2. simulate, export tables, and plot optimal runs
cv-plots.R              # 3. compare CV folds against POR stationary bootstrap
ARCHIVAL_NOTES.md       # record of archival refactoring, benchmarks, and validation
R/
  ├── cli.R             # base-R CLI parser, CSV/date utilities, core resolver, atomic publish
  ├── cluster.R         # worker cluster setup (FORK on Unix, sequential PSOCK on Windows)
  ├── cv_metrics.R      # CV summaries and sufficient-statistics water-year resampling
  ├── inputs.R          # shared basin time series and validation fold reader
  ├── metrics.R         # goodness-of-fit metrics (from published primary formulas)
  ├── model_run.R      # model initialization and replay through nwsrfsr
  ├── parameters.R     # bounds, ties, and complete parameter tables
  ├── reports.R        # replay diagnostics and CSV tables
  ├── run_settings.R   # saved model options and timestep filenames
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
  ├── pars_default.csv                 # Default parameter values and model configuration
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

### Model inputs and calibration parameters

- `nwsrfsr` reads the original basin inputs, detects the active components, and infers the timestep from the forcing or upstream records. Supply a complete, regularly spaced grid with exact agreement across zones and reaches. Correct gaps or mismatched timestamps in the source data before running. The workflow passes these records through without filling, trimming, or shifting their timestamps.
- Each row in `pars_default.csv` has a unique identifier formed as `name_zone`. Each `pars_limits.csv` entry must match exactly one identifier, with finite bounds and `lower <= upper`. Inclusion in the limits file makes a parameter eligible for optimization. Free parameters start at the midpoint for initialization, regardless of the placeholder in the defaults file. Fixed values come from the defaults file.
- Each CONSUSE zone inherits the corresponding zone 1 parameters, including scalar SAC `peadj`. The CU zone keeps its own area, monthly SAC `peadj_01` through `peadj_12`, and CONSUSE parameters. Omit inherited rows from `pars_limits.csv`. With `nwsrfsr` 1.1.2, use CU zone IDs ending in `-CU`, such as `SFLN2-CU`. Calibration and replay stop if CONSUSE rows are present but the package fails to activate the component, as with numbered names such as `SFLN2-CU1`.
- Keep supplied UH ordinates (`uh_0`, `uh_1`, and so on) in the defaults file. Limits for these ordinates are rejected for both individual and shared UHs. Gamma UH parameters can be calibrated.

### Observation cleanup and scoring

Outlet observations are cleaned in memory. Negative flows become missing, zero is valid, and duplicates retain the first nonmissing flow in file order together with its metadata. Affected files produce a summary warning. Source CSVs are left intact.

The model simulates the entire record. For scoring, calibration, replay checks, and CV use one cutoff 365 elapsed days after the start of the full model grid, including routing-only runs. If CONSUSE uses a later cutoff after its first 365 complete input days, scoring starts at that later cutoff. Daily flow uses the complete-day means returned by `nwsrfsr::sim_to_daily(..., obs = FALSE, spinup_years = 0L)` and only days starting on or after the cutoff are eligible. The same cutoff applies to calibration and validation. Diagnostic CSVs retain the full simulation across those periods.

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

Run `Rscript run-controller.R --help` for the argument list. The controller runs one basin per invocation. Use `--cvfold <number>` to withhold a fold. Omitting it runs the period of record.

- The controller writes the complete midpoint table to a private `.tmp_results_*` directory under the basin and initializes one in-memory model. DDS evaluates candidates against that baseline using `nwsrfsr::update_pars()`. The setup simulation is outside the trace and evaluation budget. On success the winner replaces the midpoint table, and the staged directory becomes a numbered results directory. On a handled error the stage is removed.
- Repeated runs write numbered directories such as `results_por_01`, `results_por_02`, or `results_cv_1_01`. `--overwrite` replaces only `_01` for the selected POR or fold. It backs up the previous directory before publishing and restores it if the final rename fails. A forced shutdown can leave hidden `.tmp_results_*` or `.backup_results_*` directories. If `_01` is missing, inspect the matching backup before rerunning.
- New runs use unshifted local UH flow by default. `--shift_sf` shifts local UH flow one model step later and repeats the first value at the start of the record. Upstream routed flows keep their original timing. The flag has no effect in routing-only runs.
- `--forcing_adj` defaults to `all` and accepts `none` or a case-insensitive comma-separated subset of `map,mat,pet,ptps`. See [Forcing Climatological Corrections](#forcing-climatological-corrections) for effective adjustments and exported values.
- `--seed` controls the random streams for a fixed worker count. The controller saves the seed, worker count, objective and model settings in `run_settings.txt`. The standard budget is 5,000 iterations (2,500 with `--lite`). More workers explore more candidate trajectories per check-in. Recognized candidate constraint violations and nonfinite scores consume attempts and are summarized in `run_summary.txt`.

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

Run `Rscript postprocess.R --help` for the argument list. Use `--basins` and `--run` to select one or more basin names and results directory names. Omitted selectors process all completed runs under `--dir`.

Postprocessing opens each winner from its own `pars_optimal.csv` and reuses the saved `shift_sf` and `forcing_adj` settings with the original basin inputs. Keep the original fold CSVs with CV runs. The inferred timestep must match the saved `dt_hours`. For older settings files, missing `dt_hours` means 6 hours, missing `forcing_adj` means `all`, and missing `shift_sf` defaults to `TRUE` with a warning. Keep the recorded package version with the results.

Flow, states, and component tables go in the run directory. Daily outlet filenames are `optimal_daily.csv` and, for CV, `validation_daily.csv`. Instantaneous outlet and local state filenames use the native timestep.

| Output | Filename pattern | Example at 3 hours |
| --- | --- | --- |
| Calibration instantaneous flow | `optimal_<dt>hr_inst.csv` | `optimal_3hr_inst.csv` |
| Validation instantaneous flow | `validation_<dt>hr_inst.csv` | `validation_3hr_inst.csv` |
| Calibration local states | `optimal_states_<dt>hr.csv` | `optimal_states_3hr.csv` |
| Validation local states | `validation_states_<dt>hr.csv` | `validation_states_3hr.csv` |
| Unit hydrograph | `uh_<dt>hr_<UH identifier>.csv` | `uh_3hr_DSBT2-1.csv` |

Reports follow the active model components. A shared UH gets one file for its identifier. The UH timestep is set by the model timestep (e.g. one-hour run gets `uh_1hr_*.csv`). Rain-only runs omit snow columns and ADC files. Routed flows, routing states, and `lagk_tables.csv` require upstream routing. CONSUSE states are written only when CONSUSE is active. Routing-only runs have outlet and routing reports. Standalone cold states are no longer exported. Diagnostic PDFs go into `plots/` and, for CV, `plots_valid/` when the observations support them.

### 3. `cv-plots.R`

Run `Rscript cv-plots.R --help` for the argument list. After postprocessing, compare CV validation metrics against a water-year resampling envelope from the selected POR run. The figure is written to `<dir>/cv_plots/<basin>_CV_Plot.png`.

- Before ranking, compare all complete POR and CV runs within each basin. The objective, native timestep, streamflow timing, effective forcing set, model configuration and identifiers, and recorded `nwsrfsr` version must agree. A conflict or insufficient metadata causes a warning and skips the basin while preserving every run, even with `--cleanup`. The script uses the legacy defaults above and requires recorded package metadata for compatibility. Gaps or overlaps in saved grids also prevent comparison and cleanup.
- For each fold, sum monthly normalized Kling–Gupta efficiency (NKGE) on eligible daily flows separately for calibration and validation. Select the highest finite combined sum. Exact ties go to higher calibration NKGE, then to the first directory in listing order. POR ranking uses the monthly NKGE sum on its eligible daily record.
- DDS fits using calibration observations alone. With multiple runs in a fold, the combined ranking uses validation performance to choose the winner, so reported validation scores can be optimistic. This selection effect does not arise with a single run per fold.
- Missing validation observations affect metrics individually. Available metrics are reported, and unavailable ones are `NA` with a warning that identifies the basin, fold, metric, usable count, and reason. Daily metrics can still be available when instantaneous high-flow metrics are unavailable.
- The resampling envelope, labeled “Stationary Bootstrapping” in the figure, uses complete October–September water years from POR. Each draw samples distinct years without replacement using the rounded mean length of the supported folds. Small partial water years strictly at the eligible POR start or end boundaries (up to 7 days) are tolerated; folds with internal gaps, no complete water years, or non-boundary partial water years are shown as CV only. If no folds support resampling, the plot still reports CV metrics. `--n_boot` controls the total draws across all workers and defaults to 8,000.
- `--cleanup` deletes complete, compatible runs that lost on finite scores only after a successful bootstrap comparison and plot. Incomplete or unrankable runs and all runs in a CV-only analysis are preserved.

## Additional Info

### CHANLOSS Model

- Multiple CHANLOSS models can exist per basin; overlapping time ranges are averaged.
- Start/end months can span across calendar years (for example, Nov–Feb = `11`–`2`).
- `cl_type` must be `1` (VARP multiplier) or `2` (VARC subtraction).

### Forcings

Supply MAP (mean areal precipitation) and MAT (mean areal temperature) for local runoff zones. The package prepares PET (potential evapotranspiration) from the basin's parameters and inputs. Snow configurations use supplied PTPS (percent precipitation as snow) or derive it from RSnwElev. Rain-only and routing-only runs require no supplied PTPS. Align observations with the simulation grid and use `--shift_sf` when the historical local UH timing convention applies.

### AdjustQ

For LAG-K calibration, upstream flows are derived using [AdjustQ](https://publicwiki.deltares.nl/display/FEWSDOC/AdjustQ). Equivalent utilities are documented for [nwsrfsr (R)](https://noaa-nwrfc.github.io/nwsrfs-hydro-models/r/reference/adjustq.html) and [nwsrfspy (Python)](https://noaa-nwrfc.github.io/nwsrfs-hydro-models/python/adjustq.html).

### Forcing Climatological Corrections

Use `--forcing_adj` to choose the monthly adjustments for a run. Rain-only and RSnwElev configurations omit monthly PTPS adjustment. RSnwElev still derives PTPS when adjustments are disabled. The controller warns about limits entries for disabled adjustments and excludes them from DDS and from the reported bounds.

For disabled adjustments the published `pars_optimal.csv` uses the neutral values below, with monthly forcing limits set to `-999`. If at least one adjustment is active, `fa_factors.csv` includes all four forcing factors. An inactive MAT factor is 0 and inactive MAP, PET, and PTPS factors are 1. When no monthly adjustment is active, the file is omitted.

To disable a forcing adjustment through the inputs themselves:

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

Set `NWSRFS_TEST_CONFIGURATIONS=1` when running `tests/run-tests.R` to include the eight-basin matrix. The [CI workflow](.github/workflows/ci.yml) is configured for the standard tests and end-to-end smoke cases on Ubuntu, macOS, and Windows, the full configuration matrix on Linux, and a separate comparison against `hydroGOF`.

Measured initialization, candidate, and controller timings for the pinned workflow are in the [benchmark results](benchmarks/README.md#measured-results). See [ARCHIVAL_NOTES.md](ARCHIVAL_NOTES.md#6-workflow-with-the-pinned-nwsrfsr-111) for remaining package gaps and the scope of verification.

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
