# Archival Release Preparation Notes

This document records the refactoring, dependency reduction, bug fixes, optimizations, and validation completed to prepare `nwsrfs-hydro-autocalibration` for a low-maintenance archival state as calibration functionality transitions to the R ([nwsrfsr](https://github.com/NOAA-NWRFC/nwsrfs-hydro-models/tree/main/nwsrfsr)) and Python ([nwsrfspy](https://github.com/NOAA-NWRFC/nwsrfs-hydro-models/tree/main/nwsrfspy)) packages.

Sections 1–5 record the earlier dependency reduction, fixes, benchmarks, and validation. The current workflow uses the pinned `nwsrfsr` 1.1.2 pre-release (`nwsrfsr-1.1.2-rc1`) and updated basin inputs. For current usage, see the [README](README.md), and for the scope of the latest verification, see [section 6](#6-workflow-with-the-pinned-nwsrfsr-112).

## 1. Dependency and License Audit

The lockfile shrank from **46 packages** (R 4.6.1, including 5 GPL packages) to **2 packages** (`nwsrfsr` and `renv` on R 4.6.2, **zero third-party and zero GPL packages** — 100% Apache 2.0 and MIT), pinned to a frozen Posit Package Manager snapshot (`2026-12-23`).

| Removed Direct Dependency | License | Replacement |
| --- | --- | --- |
| `argparser` | GPL (>= 3) | Base-R CLI parser in [R/cli.R](R/cli.R) (supports `-ov` alias, `--key=val`, multi-value `nargs`) |
| `ggthemes` | GPL-2 | Base `grDevices::palette.colors(8, "Okabe-Ito")` in [R/plots.R](R/plots.R) |
| `ggplot2` (pulled 16 transitive deps) | MIT | Pure base-R plotting (`graphics`, `grDevices`, `stats`) in [R/plots.R](R/plots.R) |
| `data.table` | MPL-2.0 | Base `read.csv()`/`write.csv()`, `rowsum()`, and O(n) date-key `merge_by_date()` in [R/cli.R](R/cli.R) |
| `readr` (pulled GPL `bit`, `bit64`, `clipr`) | MIT (+ GPL transitive) | Base `read_csv_df()` / `write_csv_df()` in [R/cli.R](R/cli.R) |
| `dplyr`, `tidyr`, `dtplyr`, `tibble` | MIT | Base R (`rowsum()`, `match()`, `aggregate()`, `data.frame`) |
| `stringr` | MIT | Base `grep()`, `grepl()`, `gsub()`, `sub()` |
| `vctrs` | MIT | Base-R `fill_na_locf()` / `fill_na_nocb()` in [R/cli.R](R/cli.R) |
| `rlang` | MIT | Base `stats::setNames()` and column renamer in [postprocess.R](postprocess.R) |
| `crayon` | MIT | Plain console output (avoids ANSI artifacts in redirected logs and Windows terminals) |
| `box` | MIT | Base `source()` / `sys.source()` resolved relative to each script's own path |

**Remaining direct dependency (1):** `nwsrfsr` (Apache 2.0, 0 deps), plus `renv` (MIT) in `renv.lock`.

**Independent `dds()` reimplementation:** Because the historical `dkneis/mcu` repository is no longer on GitHub and David Kneis's packages are typically GPL-licensed, `dds()` in [R/optimizer.R](R/optimizer.R) was independently reimplemented from Tolson & Shoemaker (2007) Equations 1–4 with preallocated trace storage. The previous `dds()` and `ep_dds()` implementations were verified against the reimplementation during refactoring and then removed from the archival tree (they remain in Git history and earlier tags).

## 2. Bug Fixes

The following describes the changes made during the earlier base-R refactor. The current model interface, scoring cutoff, and fold handling are described in the [README](README.md).

### Numerical / Scientific Fixes

- **Warmup exclusion ([R/optimizer.R](R/optimizer.R), [run-controller.R](run-controller.R)):** Fixed `[-(1:365 * 4)]` operator precedence (which previously dropped every 4th row `4, 8, ..., 1460` instead of the full first year) and switched both daily and instantaneous warmup exclusion to simulation-index filtering (`.day_idx > 365`, `.inst_idx > 365 * (24 / dt_hours)`), rejecting insufficient post-warmup observations for active objective components while allowing unused `NULL` components to remain empty. Because the `paper-submission` tag carried the `[-(1:365 * 4)]` bug, objectives using instantaneous flow (such as `lognse_kge`) now score differently and can calibrate to different optimal parameters; check out `paper-submission` to reproduce the published paper verbatim.
- **Multi-CU natural flow double-counting ([R/optimizer.R](R/optimizer.R), [postprocess.R](postprocess.R)):** Fixed multi-CU aggregation (which previously summed `qadj = qnat + qrfout - qdiv` across CU zones, multiplying `qnat` by the number of CU zones in daily flow while instantaneous flow subtracted net diversions only once) to sum net diversions `qdiv - qrfout` across CU zones and subtract them from the original daily `qnat` once. Single-CU basins (`SFLN2`) are unchanged.
- **Console progress metric slicing ([R/optimizer.R](R/optimizer.R)):** Removed the duplicate `[-(1:365 * 4)]` slice applied to already-daily progress simulations in `ep_dds()`.
- **KGE / KGElf weight forwarding ([R/obj_fun.R](R/obj_fun.R)):** Moved `s = s` inside `KGE(..., s = s)` and `KGElf(..., s = s)` (previously passed to `with()` and silently ignored).

### Correctness, Edge-Case, and Windows Fixes

- **CV scoring warmup ([cv-plots.R](cv-plots.R), [R/cv_metrics.R](R/cv_metrics.R)):** Run ranking, CV metrics, and bootstrap inputs use timestamps from the basin’s postprocessed period-of-record simulation. Daily scoring starts on simulation day 366 and six-hour scoring starts at step 1,461. The observed high-flow threshold uses the same eligible timestamps.
- **POR validation loop index ([cv-plots.R](cv-plots.R)):** Fixed `por_results_dir[i]` (stale index from the CV loop) to validate each POR directory independently.
- **Staged calibration output ([run-controller.R](run-controller.R), [R/cli.R](R/cli.R)):** Ordinary and overwrite runs stage files inside the basin and check for missing or empty outputs before publication. Overwrite moves the old run to a backup until the replacement succeeds. If rollback fails, the error identifies the retained backup.
- **Objective validation and sparse daily diagnostics ([R/optimizer.R](R/optimizer.R), [run-controller.R](run-controller.R)):** The preflight check uses the optimizer’s post-warmup observations with validation dates masked. The preflight, initial evaluation, and final best score must each produce a single finite numeric value. DDS skips nonfinite candidate scores and continues from the current best parameters. Instantaneous-only runs with fewer than two finite post-warmup daily pairs complete and publish normally, noting why daily diagnostics were unavailable.
- **Deterministic CV selection, `--cleanup`, and empty Q95 subsets ([cv-plots.R](cv-plots.R)):** Ranks CV folds by combined calibration and validation monthly NKGE (breaking exact ties by calibration NKGE, then directory order), guards `which.max()` when all candidate runs in a CV fold or POR have non-finite monthly KGE, defers `--cleanup` deletion until after bootstrap and plotting succeed, and sizes Q95 metadata columns (`period`, `run`, `fold`) to `nrow()` so zero-row high-flow subsets are omitted cleanly.
- **Windows drive-letter colons in `run_settings.txt` ([cv-plots.R](cv-plots.R)):** Replaced `read.table(..., sep = ":")` (which broke on `Input Directory: C:\...`) with anchored `^Objective Function:` line parsing.
- **Multiple `--run` values ([postprocess.R](postprocess.R)):** Fixed `if (!is.na(run_dirs))` (error on length > 1 in R >= 4.2) to `if (!all(is.na(run_dirs)))`.
- **CV forcing lookup ([run-controller.R](run-controller.R), [postprocess.R](postprocess.R)):** Replaced reliance on the leftover `zone` loop variable with explicit lookup of `^forcing_validation_cv_<fold>_.*\.csv$`.
- **Plot edge cases ([R/plots.R](R/plots.R), [postprocess.R](postprocess.R)):** Guarded burn-in slicing when `nrow(f_trace) <= 100`, zero-range parameters in `plot_param_trajectories()`, zero-row daily frames in `output_plots()`, all-zero flows in the `plot_daily_cyclical()` log panel, and non-finite monthly NSE/PBIAS in `plot_monthly()`.
- **Resource teardown & safety:** Added `on.exit(stopCluster(...))` in [R/optimizer.R](R/optimizer.R) and [cv-plots.R](cv-plots.R), `on.exit(dev.off())` on all graphics devices in [R/plots.R](R/plots.R), and `on.exit(sink())` in [run-controller.R](run-controller.R) so Windows never retains open file handles or orphaned PSOCK workers after an error.
- **Per-iteration worker seed check ([run-controller.R](run-controller.R)):** Checks worker RNG stream distinctness within each outer check-in instead of flattening across iterations.
- **Other cleanups:** Explicitly set `results_inst <- NULL` when `obs_inst` is absent; anchored results directory regexes (`^results_`); stopped creating empty `plots_valid/` directories on POR runs; fixed `resolve_num_cores()` so `--num_cores 1` is respected on 2-core CI runners; fixed `cv-plots.R` to always run a fixed total of `--n_boot` (default 8,000) draws split across workers instead of scaling total draws with core count; aligned `--overwrite` docs in [README.md](README.md) with actual `_01` overwrite behavior.

## 3. Performance Optimizations and Benchmarks

These historical timings use the earlier model wrapper, input records, and CRAN `nwsrfsr` 1.0.3. The pre-refactor and archival measurements here have a different scope from the [current benchmark](benchmarks/README.md#measured-results).

Three hot-loop bottlenecks were refactored without changing model physics or optimization trajectories (aside from the explicit warmup and multi-CU bug fixes in Section 2 relative to `paper-submission`):

1. **`dds()` / `ep_dds()` trace storage and IPC ([R/optimizer.R](R/optimizer.R)):** Preallocated numeric `p_trace` matrices and `f_trace` vectors per worker chunk, stopped shipping full trace history back and forth on every check-in, and exported the read-only model context once per run (major reduction in Windows PSOCK socket serialization).
2. **`model_wrapper()` precomputed context ([R/optimizer.R](R/optimizer.R)):** Precomputed integer index maps once before optimization (`prepare_model_context()`) for parameter updates, CU mirroring, daily `rowsum()` aggregation, and pre-aligned observed flows, removing per-iteration `merge.data.table()`, sorting, and tidyverse conversions.
3. **Vectorized water-year resampling ([R/cv_metrics.R](R/cv_metrics.R)):** Precomputed seven additive statistics (`n`, `sum_ds`, `sum_do`, `sum_ds2`, `sum_do2`, `sum_dso`, `sum_obs`) per water year (and per water-year × month) once before resampling (labeled "Stationary Bootstrapping" on the CV plot) so each draw evaluates `NNSE`, `NPBIAS`, `NKGE`, and `R2` directly from column sums instead of running 5 `dplyr`/`tidyr` pipelines per draw. Bootstrap subsets with zero total observed flow return `NA` for all four metrics. Using the uncentered observed total prevents rounding errors from producing extreme finite bias scores for dry periods.

### Measured Timings (Apple M5, R 4.6.2, `nwsrfsr` 1.0.3)

| Benchmark | Pre-refactor | Archival | Speedup |
| --- | ---: | ---: | ---: |
| `model_wrapper()` `FSSO3` (`kge_NULL`, 20-eval mean) | 30.8 ms/eval | 16.7 ms/eval | 1.84× |
| `model_wrapper()` `SFLN2` (`nselognse_NULL`, CU + CHANLOSS) | 69.8 ms/eval | 43.0 ms/eval | 1.62× |
| `model_wrapper()` `SAKW1` (`nselognse_NULL`, LAG-K) | 47.9 ms/eval | 38.0 ms/eval | 1.26× |
| `run-controller.R` `FSSO3` (100 iters, 2 cores) | 5.29 s | 3.17 s | 1.67× |
| `run-controller.R` `SFLN2` (100 iters, 2 cores) | 10.16 s | 6.11 s | 1.66× |
| `run-controller.R` `SAKW1` (100 iters, 2 cores) | 8.36 s | 5.45 s | 1.53× |
| `postprocess.R` `SAKW1` + `SFLN2` | 7.71 s | 5.25 s | 1.47× |
| `cv-plots.R` `FSSO3` (8,000 draws) | 27.14 s | 1.75 s | 15.51× |

On full 5,000-iteration calibrations, removing the quadratic `rbind.data.frame()` trace growth and repeated full-trace worker serialization provides additional savings beyond the 100-iteration smoke timings above.

## 4. Validation Summary

The earlier validation checks below ran against isolated scratch copies. The results apply to that refactor and those baseline runs.

- **Postprocessing parity (84 CSVs across 7 baseline runs):** All 52 CSVs for `FSSO3` (POR + CV folds 1–4), 15 CSVs for `SAKW1` (POR), and 17 CSVs for `SFLN2` (POR) matched pre-refactor outputs with **0 mismatches** and maximum relative difference `<= 1.0e-14` (`write.csv` vs `write_csv` 15-digit decimal formatting precision).
- **`model_wrapper()` parity:** Daily simulated flows and objective values matched pre-refactor baselines to `0.000e+00` across `FSSO3`, `SFLN2`, and `SAKW1`.
- **Independent `dds()` / `ep_dds()` parity:** Prior to removing the legacy harness from the repository, the reimplementation matched it bit-for-bit on synthetic objectives and within `1e-12` on real `FSSO3` NWSRFS calls under both `FORK` and forced `PSOCK`. [tests/test-optimizer.R](tests/test-optimizer.R) continues to test bounds, monotonic improvement, and `FORK`/`PSOCK` determinism directly.
- **Bootstrap parity:** Centered sufficient-statistics bootstrap matched direct `NSE`/`pbias`/`KGE`/`rPearson` calculation to `< 1e-12` across all 5 temporal groupings.
- **Metrics vs `hydroGOF`:** 345/345 checks passed with 0 mismatches (`tol = 1e-9`).
- **Parallel backend & Windows PSOCK:** [tests/test-parallel.R](tests/test-parallel.R) passed 9/9 checks under both `FORK` and forced `PSOCK`; `--seed` replay produced bit-for-bit identical `pars_optimal.csv` and `objfun_trace.csv` across `FORK` and forced `PSOCK`.
- **`nwsrfsr::nwsrfs_run()` compatibility:** Confirmed generated outputs load cleanly via `nwsrfsr::nwsrfs_run()`.

### CRAN `nwsrfsr 1.0.3` vs. GitHub `nwsrfsr 1.1.1`

The full test suite ([tests/run-tests.R](tests/run-tests.R), 37 tests) and [tests/test-parallel.R](tests/test-parallel.R) (`FORK` and `PSOCK`) passed completely on both CRAN `nwsrfsr 1.0.3` (44.5 s) and GitHub `nwsrfsr` tag `v1.1.1` (32.2 s). Direct model comparison on Aug 12 optimal parameters:

| Basin | `1.0.3` Obj | `1.1.1` Obj | Max Daily Flow Diff | Notes |
| --- | ---: | ---: | ---: | --- |
| `FSSO3` (`kge_NULL`) | -93.157100 | -93.157100 | `0.000e+00` | Bit-for-bit identical |
| `SAKW1` (`lognse_kge`) | -162.792607 | -162.792607 | `0.000e+00` | Bit-for-bit identical |
| `SFLN2` (`lognse_kge`) | -132.116644 | -132.165464 | `2.000e-02` cfs | Reflects v1.1.0 CONSUSE / `duamel` fixes |

Note on per-call timing: the local source build of `nwsrfsr 1.1.1` ran `fa_nwrfc` (15.0 ms vs 4.4 ms) and `sac_snow_uh` (22.7 ms vs 11.7 ms) slower per call on `FSSO3` than the CRAN `1.0.3` binary, while end-to-end `nwsrfs_run()` and the test suite ran faster on `1.1.1` due to vectorized date parsing.

## 5. Base-R Plotting

In the earlier plotting refactor, all 7 figures in [R/plots.R](R/plots.R) (`objfun_trace.pdf`, `trajectories_best.pdf`, `scatter.pdf`, `annual_hydrographs.pdf`, `daily_cyclical.pdf`, `monthly.pdf`, and `<basin>_CV_Plot.png`) were rendered directly with base R (`graphics`, `grDevices`, `stats`) using the Okabe-Ito palette (`grDevices::palette.colors()`). After side-by-side visual evaluation against the previous `ggplot2` outputs, `ggplot2` (plus its 16 transitive dependencies) and `data.table` were dropped, reducing `renv.lock` to 2 packages (`nwsrfsr` and `renv`) and making `cv-plots.R` 15.5× faster than the pre-refactor baseline.

## 6. Workflow with the pinned nwsrfsr 1.1.2

The [lockfile](renv.lock) targets R 4.6.2, `renv` 1.2.4, and `nwsrfsr` 1.1.2 from the `nwsrfsr-1.1.2-rc1` GitHub pre-release tarball (built from `nwsrfs-hydro-models` commit `b9ffc45e20ca5c1034ed3ad54596db921d029b89`; planned to move to CRAN once `nwsrfsr` 1.1.2 is released). Use the [restore instructions](README.md#installation) and [smoke workflow](README.md#example-workflow) to reproduce the archival setup. General CRAN installs may select a different model release.

In [R/optimizer.R](R/optimizer.R) and [R/parameters.R](R/parameters.R), `prepare_candidate_context()` builds an immutable `nwsrfsr::nwsrfs_prepare()` plan bound to the free and inherited-CU update rows plus a precomputed complete-day aggregation index verified once against `nwsrfsr::sim_to_daily(baseline)`. Each candidate evaluation calls `nwsrfsr::nwsrfs_eval()` with positional numeric values and aggregates only the calibration daily rows, avoiding per-candidate `nwsrfs_run` reconstruction and repeated `sim_to_daily()` data-frame merges while remaining bit-for-bit identical to `update_pars()` + `sim_to_daily()`. Worker processes receive the slimmed `nwsrfs_plan` without the full baseline or raw observation tables.

The eight-configuration regression run on macOS (Apple M5, R 4.6.2) with the pinned 1.1.2 package passed 114 checks in 270.5 s (down from 443.4 s on 1.1.1), covering all eight example configurations and 31 CV fold grids, `nwsrfs_eval()` vs `update_pars()` vs fresh-run parity, precomputed daily aggregator unit checks, saved-winner replay, and FORK and PSOCK agreement. The CI configuration includes Linux, macOS, and Windows with the lockfile R version.

The [measured benchmark](benchmarks/README.md#measured-results) reports initialization, prepared `nwsrfs_eval()`, `update_pars()`, `update_pars()` + `sim_to_daily()`, full scored candidate evaluation, and short end-to-end controller timings on the eight current basin records. Those measurements used one and two FORK workers on macOS.

### Package limitations and optional upstream improvements

- **Inverse SNOW-17 areal depletion curve.** The ADC export requires the inverse curve as `As` evaluated at fixed `We_Ai` points. The public `adc3()` evaluates the forward curve. The local report helper produces the 11-point inverse table. A public inverse data table would replace this calculation.
- **LAG-K lookup tables.** The public plotting function produces a plot. The local report helper constructs the discharge, lag, and K table for each reach. Public lookup data would let the report write those values directly.
- **CONSUSE states.** The high-level run omits the per-zone daily states computed by the model. The local report helper reconstructs them for the active CU zones. Exposing the package-computed tables would remove the duplicate diagnostic work. Zone IDs such as `SFLN2-CU1` can also fail to activate CONSUSE in 1.1.2. The workflow stops when it detects that mismatch.
- **Model initialization.** An in-memory initialization path (`nwsrfs_prepare(pars = ...)`) now exists in 1.1.2, while `run-controller.R` retains the staged midpoint CSV through `nwsrfs_run()` so baseline diagnostics and replay share one initialization path. Per-candidate updates now use `nwsrfs_prepare()` / `nwsrfs_eval()`.
- **Partial-record climatology.** The dormant partial-record climatology option is unavailable in this workflow. The high-level `nwsrfs_run()` interface in 1.1.2 exposes no `climo` argument.

The first three items affect diagnostics in [R/reports.R](R/reports.R). Calibration scores and outlet flow come from the public model result. The optional package changes are described in the [refactor plan](AUTOCALIBRATION_REFACTOR_PLAN.md#remaining-gaps-in-version-111).
