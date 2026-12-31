# Refactoring autocalibration around `nwsrfsr`

**Working draft for `archival-state-mod`.** The goal is to calibrate the configurations supported by `nwsrfsr` 1.1.1 using its public model interface. Decisions 1 through 22 are agreed. Decisions 14 and 15 also describe optional enhancements for the `nwsrfsr` maintainers.

## Proposed division of responsibilities

`nwsrfsr` detects the model configuration, infers the timestep, and runs the hydrologic model. Autocalibration owns parameter bounds and ties, DDS, parallel workers, observation alignment, warmup, cross-validation (CV), scoring, and calibration reports.

1. **Initialize once per calibration.** In [run-controller.R](run-controller.R), construct valid initial parameters from defaults and bounds, resolve parameter ties, and initialize a baseline run through `nwsrfs_run()`. Keep the baseline separate from the optimizer's best candidate.
2. **Evaluate each candidate.** In [R/optimizer.R](R/optimizer.R), map the candidate and dependent parameters to unique `p_name` and `value` pairs. Call `update_pars()` against the same baseline for each candidate. Score the resulting outlet flow using precomputed observation indices and masks. Do not apply CHANLOSS or CONSUSE a second time.
3. **Reproduce the selected result.** Save the complete winning parameter table to `pars_optimal.csv`. In [postprocess.R](postprocess.R), reopen that explicit run with `nwsrfs_run()` using the same settings. Follow the [postprocessing workflow](#postprocessing-workflow) to derive reports from the run. Update [cv-plots.R](cv-plots.R) alongside any output changes.

## Decision 1 — How should a calibration start?

**Agreed — Option C, use the existing public API with a temporary parameter file.** Update the 1.0.3 pin in [renv.lock](renv.lock) to a tested version supporting the 1.1.1 configurations. Initialization requires no changes to `nwsrfsr`. Let the package maintainers decide when to support in-memory initialization.

Isolate the file handling in one initialization helper in the controller process.

1. Build a complete, valid parameter table with unique `p_name` identifiers. Do this before replacing any existing results under `--overwrite`.
2. Create a unique temporary subdirectory under the basin using a prefix such as `.autocal-init-`. Version 1.1.1 joins `autocalb_dir` and `run_dir`, so a basin-relative directory lets the package read the original inputs without copying them. The prefix keeps it out of `results_*` discovery.
3. Immediately after successful directory creation, register `on.exit()` cleanup scoped to that directory. Write only the initial `pars_optimal.csv` there. Call `nwsrfs_run(autocalb_dir = basin_dir, run_dir = basename(init_dir), ...)` with explicit run settings.
4. Return the in-memory run. Remove the temporary directory as the helper exits, including on write or model errors. Workers use the in-memory baseline through `update_pars()`. Only the selected calibration result gets a persistent `pars_optimal.csv`.

**Acceptance checks.** Verify that updates still work after cleanup, concurrent initializations use distinct directories, and failed initialization preserves prior results. If a future public API accepts an in-memory table, replace just this helper.

**Performance.** Decision 14 describes an optional improvement to `update_pars()`. Initialization works with the existing public API in either case.

## Decision 2 — Which values go into the temporary table?

**Agreed — Option B, midpoint initialization for every calibratable parameter.** Use membership in `pars_limits.csv` to identify free parameters. Users may supply arbitrary placeholder numbers in `pars_default.csv`, including values that happen to fall within bounds.

1. Match each limits entry to exactly one `p_name` in the parameter table. Check for duplicate entries, missing matches, nonfinite bounds, and reversed bounds.
2. Set every matched value to `(lower + upper) / 2`, regardless of the supplied default. Preserve fixed values and resolve dependent parameters from their source values.
3. Validate the completed table before simulation. If a combination of midpoints is invalid, report the affected parameters and zones. Avoid guessing a replacement based on a placeholder value.
4. Exclude the setup simulation from scoring, the trace, and the DDS evaluation budget. Preserve [the existing seeded first draw](R/optimizer.R#L227) and supply all free and dependent values on every update.

**Acceptance checks.** Substituting `-99`, `-9999`, or an in-bounds number for a free parameter must produce the same initial table. For example, both SAKW1 zones should initialize `pxtemp` to 1.5 and `talr` to 0.6. Confirm that the first DDS candidate is unchanged for a fixed seed.

## Decision 3 — How should consumptive-use parameters inherit zone 1 values?

**Agreed — Option A, preserve the existing CU inheritance rules.** Autocalibration owns this parameter-sharing convention. It supplies complete values to `nwsrfsr`, which executes CONSUSE and adjusts outlet flow.

Follow the [current CU helper](R/optimizer.R#L25) for every CU zone. Copy the corresponding zone 1 values, including scalar SAC `peadj`. Keep each CU zone's own `zone_area`, monthly SAC `peadj_01` through `peadj_12`, and all rows of type `consuse`. These exceptions can have independent bounds in `pars_limits.csv`.

Build the mapping once from parameter names and zones, independent of placeholder values. Reject any limits entry for an inherited CU parameter before starting DDS. Identify both the conflicting entry and its zone 1 source in the error. Apply the same mapping after midpoint initialization, after assigning each DDS candidate, and when exporting the winner. Send updated dependent values to `update_pars()` under their CU identifiers.

**Acceptance checks.** For SFLN2, verify that `uztwm_SFLN2-CU` starts at the zone 1 midpoint of 128.5 and follows subsequent changes to `uztwm_SFLN2-1`. Confirm that `irr_eff_SFLN2-CU` and `rf_accum_rate_SFLN2-CU` remain independently calibratable. Test a conflicting CU limit and verify that reloading the winner preserves the ties and exceptions.

## Decision 4 — Should DDS adjust supplied unit hydrograph ordinates?

**Agreed — Option A, keep supplied ordinates fixed.** Support both individual and shared ordinate unit hydrographs (UHs). Preserve their supplied `uh_0`, `uh_1`, … values through initialization, candidate evaluation, and export. DDS can calibrate the basin's other eligible parameters. Gamma UH parameters remain eligible for calibration wherever bounds are supplied.

Before assigning midpoints, reject any limits entry that maps to a parameter of type `uh` whose name matches `^uh_[0-9]+$`. Identify the offending parameter and zone and direct the user to remove that entry from `pars_limits.csv` while retaining the ordinate in `pars_default.csv`.

**Acceptance checks.** Confirm all eight DSBT2 ordinates and all 16 shared WGCM8 ordinates remain unchanged after updating other parameters and reloading the winner. Test a limits entry for an individual ordinate and verify that it fails before DDS starts. Confirm that WCHW1 calibrates its shared `unit_shape` and `unit_toc_adj` once each.

## Decision 5 — How should local streamflow align with observations?

**Agreed — Option C, configure timing per run.** Add the boolean flag `--shift_sf` to [run-controller.R](run-controller.R). Pass the resolved value explicitly to `nwsrfs_run()` during initialization. Each call to `update_pars()` inherits it from the baseline.

| Controller invocation | Entry in the run's `run_settings.txt` | Local UH timing |
| --- | --- | --- |
| Omit the flag | `shift_sf: FALSE` | Use the unshifted `nwsrfsr` 1.1.1 default. |
| Include `--shift_sf` | `shift_sf: TRUE` | Shift local flow one model timestep later and repeat the first value at the start of the record, preserving historical autocalibration timing. |

Write the setting for every period-of-record and CV run. In [postprocess.R](postprocess.R), read the setting inside the results-directory loop before generating any outputs. Use that run's value for the winning simulation and any separately calculated local UH flows. Derive all tables, plots, and validation outputs from consistently timed flows. Never shift the combined outlet series or upstream LAG-K flow. Routing-only runs record the flag even though it has no effect on their flows.

**Proposed legacy behavior.** If an older settings file lacks the key, warn and use `TRUE` to reproduce the historical convention. Report malformed or duplicate entries with the settings file path before writing outputs for that run.

**Acceptance checks.** Postprocess two runs with opposite settings in one invocation and verify that each reproduces its corresponding calibration flows. Repeat for three-hour and six-hour inputs. Confirm that routing-only SNAI1 produces identical flows under both settings.

## Decision 6 — Which daily flows should enter the objective function?

**Agreed — Option A, use `nwsrfsr` as the authority for daily streamflow aggregation.** Use the following call for both calibration and postprocessing, regardless of the run's `shift_sf` setting.

```r
daily <- nwsrfsr::sim_to_daily(run, obs = FALSE, spinup_years = 0L)
```

Use the returned dates and `sim_cfs` values for outlet flow. Let the package omit incomplete boundary days. Retain the full instantaneous series for instantaneous scoring. Autocalibration applies the warmup cutoff, observation alignment, and CV masks separately. Any optimized aggregation in the DDS loop must reproduce the public helper's dates, missing values, and flows.

**Acceptance checks.** Before warmup or observation filtering, DSBT2's daily series should start on October 1, 2000, and end on September 29, 2025. The record starts at noon and ends at 21:00, leaving both boundary days incomplete. Verify daily outlet flow against the helper for both timing settings, including SFLN2 after CONSUSE and routing-only SNAI1.

## Decision 7 — Which model spin-up periods should be excluded from scoring?

**Agreed — match the exclusion to the input period used for model spin-up.** Run the full simulation. Exclude the period used to initialize model storage from the daily and instantaneous objective functions. Keep the Fortran routines unchanged and omit the proposed `--warmup_days` option.

- **SAC-SMA.** In `nwsrfsr` 1.1.1, `sac_snow.f90` uses the first `365 * (24 / dt_hours)` forcing steps for spin-up and then simulates from step 1. Exclude those steps from scoring. The first eligible instantaneous sample is step 2,921 at three-hour spacing or step 1,461 at six-hour spacing.
- **CONSUSE.** `consuse_run.f90` uses the first 365 daily inputs for return-flow storage spin-up. The high-level model prepares complete days for this operation. When both routines run, exclude the union of their spin-up periods. For a record starting mid-day, the CU period may end later. Overlapping days count only once.
- **Scoring.** Determine the cutoff once from the original simulation timeline, before matching observations or masking CV folds. Score instantaneous samples from the cutoff onward and complete daily means starting at or after the cutoff. Use the same eligibility rules for preflight checks, candidate scores, and the reproduced winning score. Retain the full simulation for diagnostics.

**Package behavior.** Keep `spinup_years = 0L` in Decision 6. In version 1.1.1, `sim_to_daily(..., spinup_years = 1L)` drops the first October–September water year, including a partial year. That boundary can fall before or after the end of the 365-day spin-up. Apply the model-based cutoff in R. A future package helper that exposes the actual spin-up interval could replace this calculation.

**Acceptance checks.** Compare the first eligible timestamps before observation and CV filtering. Test partial first days, a leap year, and overlapping SAC-SMA and CONSUSE spin-up periods.

| Basin | First eligible instantaneous sample | First eligible daily mean | First daily mean with `spinup_years = 1L` |
| --- | --- | --- | --- |
| DSBT2 | 2001-09-30 12:00 | 2001-10-01 | 2000-10-01 |
| FSSO3, NRKW1, SAKW1, SFLN2, WCHW1, WGCM8 | 1980-09-30 00:00 | 1980-09-30 | 1980-10-01 |

## Decision 8 — Should routing-only runs exclude an initial period?

**Agreed — Option B, retain the 365-day exclusion for routing-only runs.** Apply the same scoring convention across basins, even though routing-only configurations run neither the SAC-SMA nor the CONSUSE spin-up procedure. Simulate the entire upstream record. Calculate the cutoff from the first upstream timestamp and use the scoring rules in Decision 7. This requires no dummy forcing file or additional LAG-K spin-up.

**Acceptance check.** For SNAI1, exclude the first 1,460 six-hour samples. Before observation and CV filtering, the first eligible instantaneous sample is September 30, 1980 at 00:00 and the first eligible daily mean is September 30, 1980. Verify both `shift_sf` settings and replay the same cutoff in postprocessing.

## Decision 9 — How should upstream flow and forcing records be aligned?

**Agreed — Option A, rely on `nwsrfsr` for model input validation.** Require complete, aligned forcing and upstream records. Pass the original model inputs to `nwsrfs_run()` during initialization and replay. Remove automatic upstream reindexing and gap filling from [run-controller.R](run-controller.R) and [postprocess.R](postprocess.R). Do not trim records at runtime. Autocalibration still owns validation of the parameter bounds, observation coverage, and CV masks.

**Acceptance checks.** Surface package errors with the basin name before starting DDS or overwriting prior results. Test a mismatched timestamp and a missing upstream flow value on temporary copies. Verify that neither case changes the input files.

**NRKW1 example corrected.** Removed eight trailing six-hour records from each zone's period-of-record and fold 4 forcing files. Both zones now match all three upstream records across 62,820 timestamps from October 1, 1979 at 00:00 through September 29, 2022 at 18:00. The four validation folds in each zone reproduce that same timeline when concatenated.

## Decision 10 — How should basins define CV folds?

**Agreed — Option A, support timestamp-only validation files for every basin configuration.** A basin can supply one `validation_cv_<fold>.csv` per fold with the columns `year,month,day,hour`. Continue accepting existing `forcing_validation_cv_<fold>_<zone>.csv` files without requiring conversion. Period-of-record runs require no fold definitions.

[run-controller.R](run-controller.R) and [postprocess.R](postprocess.R) share the [fold reader](R/inputs.R). It checks that validation timestamps belong to the simulation grid, using upstream timestamps for routing-only basins. Both scripts match instantaneous observations by timestamp and daily observations by date. Calibration runs the full model record and applies the warmup and fold masks separately.

**Overlapping formats.** When multiple files define the same fold, they must identify the same set of timestamps. Row order and extra forcing columns do not matter. The reader reports conflicting filenames before calibration or postprocessing.

**SNAI1 example.** The four [timestamp-only files](runs/routing_reach/SNAI1/) use the same water-year boundaries as SFLN2, which shares the same record length. They include the full upstream grid, including the first 365 days excluded from scoring. Concatenating folds 1 through 4 must reproduce all 62,828 timestamps in `upflow_SHYI1.csv` exactly once and in order.

**Verification.** The timestamp-only masks matched the existing inputs for all 31 folds across eight basins. Short calibration and postprocessing runs passed for all four SNAI1 folds. With a fixed seed, SFLN2 fold 2 produced identical CSV outputs for both formats. [Regression tests](tests/test-inputs.R) cover the shared reader, conflicting definitions, and routing-only output splits.

## Decision 11 — How should output filenames identify the timestep?

**Agreed — Option A, include the model timestep in instantaneous flow and state filenames.** [run-controller.R](run-controller.R) will write the integer value of `run$dt_hours` to each period-of-record and CV run's `run_settings.txt`, alongside `shift_sf`. For example, a DSBT2 run will contain `dt_hours: 3` and a six-hour run will contain `dt_hours: 6`.

| Output | Existing six-hour filename | Three-hour example |
| --- | --- | --- |
| Calibration flow | `optimal_6hr_inst.csv` | `optimal_3hr_inst.csv` |
| Calibration states | `optimal_states_6hr.csv` | `optimal_states_3hr.csv` |
| Validation flow | `validation_6hr_inst.csv` | `validation_3hr_inst.csv` |
| Validation states | `validation_states_6hr.csv` | `validation_states_3hr.csv` |

[postprocess.R](postprocess.R) and [cv-plots.R](cv-plots.R) will use the same filename helper and read the timestep separately for each results directory. Use it for writing outputs, checking run completeness, and reading instantaneous flows for high-flow metrics. Keep `optimal_daily.csv`, `validation_daily.csv`, and existing filenames without a timestep unchanged.

**Backward compatibility.** Treat a missing `dt_hours` entry in a historical settings file as six hours. Report an invalid or duplicate entry with the settings path. During postprocessing, verify the saved timestep agrees with the model's inferred timestep before writing files.

**Acceptance checks.** Verify exact filename compatibility for a legacy six-hour run without the key and a new six-hour run with the key. Process a three-hour DSBT2 run and a six-hour run in the same invocation. Confirm that CV plots find each run's instantaneous flows and that an inconsistent timestep cannot silently relabel output.

## Decision 12 — How should unit hydrographs be exported?

**Agreed — Option A, write one file per UH identifier at the model timestep only.** For both gamma and supplied ordinate UHs, [postprocess.R](postprocess.R) will call `nwsrfsr::uh_ordinates(run)` on the winning run. The function defaults to `run$dt_hours`. Write each UH in `run$uh_zone_names` once as `uh_<dt_hours>hr_<UH identifier>.csv`, even when multiple runoff zones share it. Write `uh_1hr_*.csv` only when `run$dt_hours == 1L`. Routing-only runs have no UH exports.

| Basin | UH configuration | Expected files per run |
| --- | --- | --- |
| DSBT2 | Individual supplied ordinates | `uh_3hr_DSBT2-1.csv` |
| WCHW1 | Shared gamma | `uh_6hr_WCHW1.csv` |
| WGCM8 | Shared supplied ordinates | `uh_6hr_WGCM8.csv` |
| NRKW1 | Two individual gamma UHs | `uh_6hr_NRKW1-1.csv` and `uh_6hr_NRKW1-2.csv` |
| SNAI1 | Routing only | None |

**Acceptance checks.** Compare the complete set of UH filenames and the exported values with the winning run. Update [the FSSO3 postprocessing test](tests/test-postprocess.R) to expect only `uh_6hr_FSSO3-1.csv` for its UH. Add a one-hour test case and verify exactly one hourly file per UH.

## Decision 13 — How should reports handle inactive model components?

**Agreed — Option A, report only active components.** In [postprocess.R](postprocess.R), use the winning run's configuration flags for both period-of-record and CV outputs. Omit files devoted to inactive components. In mixed tables, omit the corresponding rows and columns. Preserve genuine missing values for active variables.

| Condition | Outputs to include |
| --- | --- |
| All runs | Daily and instantaneous outlet flows |
| `isTRUE(run$localflow_logic)` | SAC-SMA states, zone cold states, forcing adjustments where applicable, and UHs per Decision 12 |
| `isTRUE(run$snow17_logic)` | SNOW-17 states, snow water equivalent (SWE) in cold states, and areal depletion curve (ADC) files |
| `isTRUE(run$upflow_logic)` | Routed flows, routing states, and LAG-K tables |
| `isTRUE(run$consuse_logic)` | CONSUSE states |

**Acceptance checks.** Verify that `cold_states_DSBT2-1.csv` contains exactly `uztwc`, `uzfwc`, `lztwc`, `lzfsc`, `lzfpc`, and `adimc`. DSBT2 must have no snow columns or ADC files. Confirm that FSSO3 retains SWE and ADC outputs, SNAI1 retains outlet and routing outputs without local or snow files, and SFLN2 retains CONSUSE states. Check both calibration and validation tables where applicable.

## Decision 14 — Should the archival release require a faster `update_pars()`?

**Agreed — Option A, make the performance enhancement optional.** Implement calibration with the public `nwsrfsr::update_pars(run, new_pars)` in version 1.1.1. Verify all eight configurations and publish timings for the refactored workflow. Archival can proceed once the correctness checks pass, regardless of whether a faster package version is available. The [historical timings](ARCHIVAL_NOTES.md#3-performance-optimizations-and-benchmarks) used version 1.0.3 and earlier inputs. They provide context only.

### Optional changes to `nwsrfsr::update_pars()`

Version 1.1.1 already reuses the input data in memory. Each update calls `.run_model_chain()`, where the model and several component routines repeat timestamp checks and parameter searches. DDS changes parameter values thousands of times while the input records and parameter layout stay fixed.

1. **Reuse validated timestamps first.** During `nwsrfs_run()`, validate each forcing and upstream series, verify alignment, and retain the timestep and timestamp index. Pass that information through the model chain so repeated calls to `.validate_ts_list()` can reuse it. This includes checks inside forcing adjustment, RSnwElev, SAC-SMA, LAG-K, and CHANLOSS.
2. **Optionally reuse parameter row indices.** Resolve the required parameter names, types, zones, and reaches once. Have `.parameter_arrays()` use those indices to read the current candidate's values. Never cache the values themselves.
3. **Preserve the public behavior.** Keep the current two-argument call and full `nwsrfs_run` result. The package could offer an opt-in argument such as `reuse_validation = TRUE` for a baseline it prepared. This argument is illustrative and unavailable in 1.1.1. Keep the baseline read-only within each worker. Repeat full validation when inputs, parameter layout, or configuration change, or when the package cannot verify reuse is safe.

Continue validating candidate identifiers and values. Recompute all parameter-dependent results, including precipitation typing from `pxtemp` and `talr`, forcing adjustments, gamma UHs, routing, CHANLOSS, and CONSUSE. Keep the implementation in `nwsrfsr`. Autocalibration should use only its public API.

### Potential performance improvement

**Prioritize timestamp reuse.** In a local experiment it reduced median `update_pars()` time by 41–56% for basins with local runoff and 79% for routing-only SNAI1. Reusing parameter row indices saved another 1–12 ms per update. With both changes, the combined time for `update_pars()` and `sim_to_daily()` fell by **29–40%** across the eight configurations.

All times below are median elapsed milliseconds per candidate. The first three timing columns measure `update_pars()` alone. The last two columns include daily aggregation and compare the standard call with both changes.

| Basin | Standard | Reuse timestamps | Reuse timestamps and indices | Update time saved | Update + daily, standard → both | Combined time saved |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| DSBT2¹ | 83.0 | 42.0 | 38.5 | 54% | 132.0 → 87.5 | 34% |
| FSSO3 | 86.0 | 49.0 | 39.0 | 55% | 142.0 → 101.0 | 29% |
| NRKW1 | 190.0 | 83.5 | 79.0 | 58% | 278.0 → 166.5 | 40% |
| SAKW1 | 167.5 | 80.5 | 74.0 | 56% | 251.0 → 159.0 | 37% |
| SFLN2 | 238.5 | 138.5 | 129.0 | 46% | 291.5 → 180.5 | 38% |
| WCHW1 | 133.0 | 79.0 | 67.0 | 50% | 191.0 → 123.0 | 36% |
| WGCM8 | 125.5 | 72.0 | 66.0 | 47% | 179.5 → 122.0 | 32% |
| SNAI1 | 34.0 | 7.0 | 6.0 | 82% | 85.5 → 57.0 | 33% |

¹ **DSBT2 area corrected.** The benchmark used 697 km² in a temporary copy because the previous value of 269.2 km² failed the package's one-inch UH validation. The [current default](runs/1zone/DSBT2/pars_default.csv#L33) now specifies 697 km² and passes initialization with all eight supplied ordinates unchanged.

**Example projection.** NRKW1 saved 111.5 ms per update plus daily aggregation. At 5,000 serial evaluations that would save about 9.3 minutes if the measured difference holds. This projection excludes initialization, candidate preparation, objective scoring, parallel coordination, and file output. Total calibration time still needs to be measured.

**Method and limitations.** The experiment used R 4.6.1 on macOS arm64 and a temporary source build of `nwsrfsr` 1.1.1 from `nwsrfs-hydro-models` commit `88e34ab`. Two in-memory prototypes reused validated timestamps, with the second also reusing row indices. They assumed an unchanged baseline and did not measure the cost of detecting stale data in a production implementation.

- Use the full record, midpoint initialization, CU inheritance, `shift_sf = FALSE`, and `return_inst = TRUE`. Alternate two candidates at 40% and 60% of each parameter's range.
- Before timing, run A, B, then A again. Both prototypes returned R objects and daily tables identical to the standard call for these cases.
- Time 12 updates per variant and basin in one R process, rotating the order of the three variants. Call `sim_to_daily(run, obs = FALSE, spinup_years = 0L)` after each update. Take medians separately for the update and the combined operation.

**Before adopting an upstream optimization.** Verify timestamps, missing values, scoring masks, flows, and objective scores against the standard public call. Test changed inputs, invalid candidates, and both `shift_sf` settings. Measure initialization, time per scored candidate, and total calibration time on the same machine with identical inputs, candidates, settings, and worker counts.

## Decision 15 — Which postprocessing outputs should remain?

**Agreed — Option A, preserve the existing reports for active components.** Keep the CSV exports and four base R PDFs, subject to the timestep, UH, and component rules in Decisions 11–13. Use public `nwsrfsr` functions and results wherever available. Retain local helpers for CONSUSE states, inverse ADC tables, and LAG-K lookup tables. The archival release can proceed with version 1.1.1.

### Postprocessing workflow

**Use one winning run per results directory.** Replace the simulation branches in [postprocess.R](postprocess.R) with the following calls after reading that directory's settings. Convert the saved `forcing_adj` selection to the R value described in Decision 19.

```r
run <- nwsrfsr::nwsrfs_run(
  autocalb_dir = basin_dir, run_dir = results_dir,
  forcing_adj = forcing_adj, shift_sf = shift_sf, return_inst = TRUE
)
daily <- nwsrfsr::sim_to_daily(run, obs = FALSE, spinup_years = 0L)
```

Use the complete record for model calculations. Verify `run$dt_hours` against the settings, extract diagnostics for active components, then clean observations under Decision 16 before applying joins and CV masks. Retain the file conventions in Decisions 10–13. The following mapping describes the public interface in `nwsrfsr` 1.1.1.

| Report | Source and remaining work |
| --- | --- |
| Instantaneous and daily outlet flow | Use `run$sim` and `daily$sim_cfs`. Take timestamps from `run$forcings[[1L]]` or, for routing-only runs, `run$upflow[[1L]]`. Join `run$daily_flow` and optional `run$inst_flow` by timestamp, retaining the existing imputation flag and CSV column names. Never reapply CHANLOSS or CONSUSE to the outlet. |
| SAC-SMA and SNOW-17 states | Call `nwsrfsr::sac_snow_states(run$dt_hours, run$forcings, run$pars)` once. It reruns this component because the high-level result omits the full state history. Map numeric suffixes to `run$zone_names` and filter inactive fields. Take cold states from this same table at the first step after SAC spin-up, before splitting CV folds. |
| Local flow columns | For one UH, use `run$sacsnow_sf`. For several UHs, call `nwsrfsr::uh()` with `run$sacsnow_tci`, `sum_zones = FALSE`, and `start_of_timestep = shift_sf`. Preserve the returned UH identifiers. WCHW1 has two sets of soil states and a single `flow_WCHW1` column. |
| Routed flows and states | Call `nwsrfsr::lagk(run$dt_hours, run$upflow[run$upflow_names], run$pars, return_states = TRUE)` once. The `routed_*` columns supply the reach flows. Label them in the same reach order and verify their sum against `run$lagk_route`. |
| UH tables | `nwsrfsr::uh_ordinates(run)` reuses `run$uh` at the native timestep. Apply Decision 12. |
| Monthly forcing factors | Use `nwsrfsr::fa_adj_nwrfc()` on the original forcings in zone order, passing the active adjustments through `adjust` per Decision 19. For RSnwElev, first call `nwsrfsr::rsnwelev()` with `run$area_elev`. The monthly `run$peadj_table`, `run$consuse_peadj_table`, and `run$chanloss_table` describe different quantities and are available directly if needed. |

### Remaining gaps in version 1.1.1

- **CONSUSE states.** The package computes per-zone states but omits them from the returned run. To preserve the CSV, isolate a diagnostic helper that combines local and routed flow before CU, calls `chanloss()` on this intermediate series when active, and uses `sim_to_daily()` for complete days. Group each CU zone's adjusted PET using the package's one-hour timestamp offset and final sample convention. Call `consuse()` per zone and join the states by date. Keep these calculations separate from the outlet.
- **ADC and LAG-K lookup tables.** Keep two small CSV helpers for the existing 11-point tables. `adc3()` evaluates the forward curve, while the ADC file requires the inverse at fixed `We_Ai` values with a lower bound on `As`. `plot_lagk()` returns a plot. Avoid extracting data from plot objects or calling package internals.
- **Archival reports.** Keep run selection, settings, CV splits, output formatting, and the four existing base R PDFs local. Package plots require `ggplot2` and have different defaults for spin-up and reporting periods. The dormant partial-record climatology option also needs separate review because `nwsrfs_run()` has no `climo` argument.

### Optional future enhancements to `nwsrfsr` (Option C)

The following interfaces are suggestions for the package maintainers. None is available in 1.1.1 or required for archival. Each enhancement could replace one local helper independently.

1. **Expose daily CONSUSE states by zone.** An opt-in argument such as `nwsrfs_run(..., return_consuse_states = TRUE)` could retain the daily results already computed for each CU zone in `run$consuse_states`. Return a named list of dated tables with the fields from `consuse()`, including `qnat`, `qadj`, `qdiv`, `qrfout`, and `rfstor`. Request this only when replaying the winner so DDS workers need no additional state storage. This eliminates the second CU calculation. Postprocessing would format and split the tables into `optimal_consuse_states.csv` and `validation_consuse_states.csv` while continuing to take outlet flow from the run.
2. **Expose the inverse SNOW-17 depletion curve.** A public `adc_table(run)` could return each active snow zone's 11 pairs of `We_Ai` and `As`. Use the model's search and lower-bound convention at `We_Ai` values from 0 to 1 in steps of 0.1. This would replace the local inverse calculation for `adc_<zone>.csv` and leave the existing forward `adc3()` interface intact.
3. **Expose LAG-K lookup tables.** A public `lagk_tables(run)` could return the 11 discharge points (cfs), lag (hours), and K (hours) for each reach. Share the calculation with `plot_lagk()` so callers can obtain the values without installing `ggplot2`. Postprocessing would only need to arrange the reach columns and write `lagk_tables.csv`.

**Before replacing a helper**, compare the package output with the existing export for the same winning parameters. Check SFLN2 and a multi-zone CU case for dates, zone labels, and unchanged outlet flows. Check FSSO3 for all 11 ADC values and the lower bound, and NRKW1 for all three reaches, including the discharge endpoints and lag and K limits. Verify inactive components produce no files.

### Compatibility checks

**Multi-zone CU detection.** In the [two-zone regression fixture](tests/test-postprocess.R), 1.1.1 returns `consuse_logic = FALSE` for `SFLN2-CU1` and `SFLN2-CU2`. A temporary fixture using `SFLN2-1-CU` and `SFLN2-2-CU` activated CONSUSE. During initialization and replay, stop with the affected zone names if `type == "consuse"` rows are present but the package disables CONSUSE. Preserve a regression test for numbered names and raise the detection issue upstream. Do not silently rename user inputs.

**Feasibility check.** Tested the public calls on all eight midpoint configurations under both `shift_sf` settings using the temporary DSBT2 area in Decision 14. State-derived channel inflows matched `run$sacsnow_tci`, reach flows from routing states matched the separate routing call, and local and routed totals matched their run components. On SFLN2 the reconstructed CU state values differed from those computed inside the package by at most `1.82e-12`. Daily CU `qadj` differed from the aggregated outlet by up to 2.10 cfs. Test the outlet against `sim_to_daily(run, ...)` and the CU diagnostics separately. These checks cover the component calls. The refactored CSV and PDF workflow still needs end-to-end tests.

## Decision 16 — How should negative and duplicate streamflow observations be handled?

**Agreed — Option C, treat every negative observed flow as missing and remove duplicate observations with a warning.** Use one shared helper in [R/inputs.R](R/inputs.R) for calibration, postprocessing, and CV analysis, including the observations used for high-flow thresholds. Clean each observation series in memory before joining it to the model timeline, checking coverage, or applying warmup and CV masks. Leave source files unchanged. This rule applies only to observed outlet flows. Decision 9 still governs forcing and upstream inputs.

1. Replace every negative `flow_cfs` with `NA`, including `-999` and `-9999`. Preserve zero flows and existing missing values.
2. Keep one observation per `year,month,day` for daily data and per `year,month,day,hour` for instantaneous data. Preserve distinct hours on the same date.
3. **Tie-breaking assumption.** Keep the first nonmissing flow in file order after step 1, together with its source and imputation metadata. If all values for a timestamp are missing, retain one row with `NA`. Flag conflicting nonmissing values in the warning.
4. Issue one summary warning per affected input file when it is processed, outside the DDS loop. Identify the basin and filename, count negative values converted and extra rows removed, and include example affected dates or timestamps. Continue with the usual observation coverage checks.

**Acceptance checks.** Verify the March 7, 2017 [DSBT2 observation](runs/1zone/DSBT2/flow_daily_DSBT2.csv#L6003) is missing for all metrics. Test identical duplicates, conflicting valid values, a negative followed by zero, an all-missing group, and distinct hours on one day. Verify warning counts, one row per key, and identical observation selection across calibration, replay, and CV analysis. Clean inputs should produce no warning.

## Decision 17 — How should CV analysis apply the warmup cutoff?

**Agreed — Option B, derive warmup from the full simulation timeline.** Define `WARMUP_DAYS <- 365L` once in [R/inputs.R](R/inputs.R). Use a shared helper for calibration, postprocessing, and CV analysis. The duration stays fixed through leap years. No warmup argument or additional `run_settings.txt` entries are required.

1. **Establish the timeline.** During calibration and replay, use the full run before splitting folds. In [cv-plots.R](cv-plots.R), use the period-of-record timestamps or combine and sort the calibration and validation timestamps for each CV run at its saved `dt_hours`. Include timestamps with missing observations. Check for gaps and overlaps before computing the cutoff.
2. **Calculate eligibility once per run.** Exclude the first `WARMUP_DAYS * (24L %/% dt_hours)` instantaneous steps for SAC-SMA and routing-only runs. For CONSUSE, also exclude the first 365 complete daily inputs. Apply the later cutoff where spin-up periods overlap, as in Decisions 7–8. Only complete daily means starting at or after the cutoff are eligible.
3. **Apply the same cutoff to both periods.** Match eligibility by timestamp or date for run selection, calibration and validation metrics, high-flow thresholds, and bootstrap inputs. Remove the 366-row slices, the fold 1 special case, and the fixed 1981 water-year filter. Keep the full simulation in the diagnostic CSVs.

**Acceptance checks.** For SNAI1 fold 1, the first eligible validation date is September 30, 1980. The first calibration date, October 1, 1990, remains eligible because warmup is already over. Verify that renumbering the fold leaves these dates unchanged. Check the partial first day at DSBT2 against Decision 7 and verify that combining the eligible calibration and validation timestamps reproduces the eligible period-of-record grid.

## Decision 18 — How should DDS handle invalid candidates?

**Agreed — Option A, reject invalid candidates and continue.** Reject a trial when a recognized model constraint fails for that candidate's parameter values or the objective returns `NA`, `NaN`, `Inf`, or `-Inf`. Stop immediately on invalid inputs, failed midpoint initialization, configuration errors, programming errors, or any unrecognized model error.

1. **Establish the initial best.** Preserve the [first seeded draw](R/optimizer.R#L227) from Decision 2. If rejected, draw again from the same random stream without resetting the seed. Allow at most 10 attempts total, including the first draw. Count rejections against the iteration budget. If no valid candidate is found before either limit is reached, stop and report the basin, seed, attempt count, and rejection reasons.
2. **Continue the search.** Once a finite score exists, each rejected [DDS trial](R/optimizer.R#L533) consumes its scheduled iteration. Carry the previous best parameters and score into the trace and proceed to the next iteration. Do not draw a replacement for that step.
3. **Report rejections.** Aggregate counts by reason from the initial draws and every worker, including workers whose candidates did not win a parallel search interval. Write the totals and reasons to `run_summary.txt`.

**Acceptance checks.** Test recovery after a rejected first draw, success on attempt 10, and termination after 10 invalid draws. Exercise all four nonfinite scores and a recognized model constraint. Confirm that an unexpected error stops calibration. With a fixed seed and worker count, verify unchanged best values on rejected steps, correct rejection totals, and reproducible results under FORK and PSOCK.

## Decision 19 — Should forcing adjustments be configurable?

**Agreed — Option A, configure forcing adjustments per run.** Add `--forcing_adj` to [run-controller.R](run-controller.R). Pass the selection to `nwsrfsr::nwsrfs_run()` during initialization. Each `update_pars()` call inherits it from the baseline.

| Controller argument | Entry in `run_settings.txt` | Value passed to `forcing_adj` |
| --- | --- | --- |
| Omitted or `--forcing_adj all` | `forcing_adj: all` | `TRUE` |
| `--forcing_adj none` | `forcing_adj: none` | `FALSE` |
| `--forcing_adj map,mat,pet` | `forcing_adj: map,mat,pet` | `c("map", "mat", "pet")` |
| `--forcing_adj pet` | `forcing_adj: pet` | `"pet"` |

Accept any comma-separated subset of `map`, `mat`, `pet`, and `ptps`. Normalize case and ordering for consistent replay. Reject unknown names, empty selections, and combinations of `all` or `none` with individual types. Flag any `pars_limits.csv` entries for disabled adjustments before starting DDS.

**Configuration and replay.** Let `nwsrfsr` exclude PTPS adjustment for rain-only and RSnwElev runs. Disabling monthly adjustments leaves RSnwElev precipitation typing active. Save the requested selection for every period-of-record and CV run. Read it separately for each results directory in [postprocess.R](postprocess.R). Treat a missing key in historical settings as `all`. In `fa_factors.csv`, include only active adjustments and omit the file when none apply, including routing-only runs.

**Acceptance checks.** Compare the default with explicit `all`. Test DSBT2 with `none` and no FA parameter rows, FSSO3 with RSnwElev and no PTPS adjustment, and NRKW1 with a subset. Verify candidate updates and replay agree on outlet flow for each selection. Postprocess two runs with different settings in one invocation and check their factor files independently.

## Decision 20 — How should CV analysis handle runs with different settings?

**Agreed — Option A, require consistent settings within each basin.** Before ranking any runs, [cv-plots.R](cv-plots.R) will compare all complete period-of-record and CV runs for that basin. If any settings conflict, warn with the basin, affected results directories, setting names, and differing values. Skip analysis for that basin, preserve every results directory even with `--cleanup`, and continue to the next basin.

**Settings to compare.** Save the following in each run's `run_settings.txt` during calibration. Seeds, fold numbers, and optimized parameter values may differ.

| Setting | Comparison |
| --- | --- |
| Objective function | Same objective name |
| Model timestep and streamflow timing | Same `dt_hours` and `shift_sf` |
| Forcing adjustments | Same active set after applying Decision 19, independent of list order |
| Model configuration | Same active components, precipitation typing, UH type and sharing, zone and UH identifiers, and upstream reaches |
| Package version | Same recorded `nwsrfsr` version |

**Historical runs.** Apply the legacy defaults in Decisions 5, 11, and 19. If the remaining metadata cannot establish compatibility, the proposed fallback is to warn, skip the basin, and preserve its results. Never infer a historical package version from the current installation.

**Acceptance checks.** In [the CV tests](tests/test-cv-plots.R), vary one setting at a time between complete runs. Include a conflict between two runs of the same fold and a conflict between CV and period-of-record runs. With `--cleanup` enabled, verify the warning identifies the conflict, all directories survive, and a second compatible basin still produces a plot. Verify equivalent forcing lists in different orders pass.

## Decision 21 — How should CV analysis report incomplete validation coverage?

**Agreed — Option A, report available metrics.** Retain a fold when its calibration data support the requested objective. Apply the observation cleaning and warmup rules in Decisions 16 and 17 before assessing coverage for each validation metric.

1. **Report each metric independently.** In [R/cv_metrics.R](R/cv_metrics.R), retain a row for each requested metric in each fold. Calculate supported metrics and report unavailable values as `NA`. Warn with the basin, fold, metric, usable observation count, and reason. Keep daily results when instantaneous high-flow statistics are unavailable.
2. **Check bootstrap coverage separately.** In [cv-plots.R](cv-plots.R), use the eligible validation dates to check water-year coverage. Counting January 1 dates alone can misrepresent partial or discontinuous periods. Warn and skip only comparisons the water-year bootstrap cannot represent. Keep the observed validation statistics and any supported comparisons.

**Acceptance checks.** After warmup, NRKW1 folds 1 and 2 have 3,653 and 4,018 eligible daily observations, respectively. WGCM8 fold 1 has 3,288. All three have zero instantaneous observations. Verify that daily metrics remain available and requested instantaneous high-flow metrics return `NA` with a warning reporting zero usable observations. Test a partial year and a discontinuous fold alongside a complete fold to verify that unsupported comparisons do not suppress other results.

## Decision 22 — How should CV analysis select the winning run for each fold?

**Agreed — Option B, preserve the historical combined ranking.** After the compatibility check in Decision 20, [cv-plots.R](cv-plots.R#L171) will calculate monthly normalized Kling–Gupta efficiency (NKGE) from eligible daily flows separately for calibration and validation. Add the two sums of monthly scores and select the highest finite total within each fold. Use that winner for reporting and retention under `--cleanup`. Keep the existing period-of-record ranking.

**Interpretation.** Document in the [CV instructions](README.md#3-cv-plotsr) that DDS fits each run using calibration observations alone. When several runs compete within a fold, validation performance helps select the winner. Its reported validation scores may therefore be optimistic. This selection effect does not arise with a single run per fold.

**Acceptance checks.** Create two compatible runs for one fold where the calibration leader loses on the combined score. Verify that the combined winner appears in the report and survives `--cleanup`. Confirm that missing instantaneous high-flow metrics under Decision 21 leave the daily ranking unchanged.

## Verification using the updated basin inputs

These checks apply to the refactored workflow using the [example basins](runs/). The prototype timings in Decision 14 cover only model updates and daily aggregation.

| Basin | Configuration to exercise | Specific check |
| --- | --- | --- |
| DSBT2 | Three-hour, rain-only, supplied ordinates | Score at the inferred timestep without snow diagnostics. Discover the three supplied CV folds. |
| FSSO3 | RSnwElev and gamma UH | Change `pxtemp` and `talr` and verify that derived PTPS is recomputed. |
| NRKW1 | Supplied PTPS, two local zones, three upstream reaches | Match each reach to its upstream record. |
| SAKW1 | Two RSnwElev zones and upstream routing | Check zone-specific rain/snow parameters and routing together. |
| SFLN2 | CHANLOSS and CONSUSE | Resolve tied CU parameters and compare daily and instantaneous outlet flow with the agreed reference. |
| WCHW1 | Shared gamma UH | Route both local zones through one UH. |
| WGCM8 | Shared ordinate UH | Preserve the supplied ordinates and produce a single shared UH table. |
| SNAI1 | Routing only | Exercise all four timestamp-only folds against the upstream grid and verify the 365-day scoring exclusion. |

For each basin, compare candidate updates with a fresh full run at identical parameters and settings. Evaluate A, B, then A again to check for state carryover. Verify that reloading the winner reproduces its score with the same observation masks. Exercise serial and parallel execution, then measure initialization and repeated scoring separately on the same machine.
