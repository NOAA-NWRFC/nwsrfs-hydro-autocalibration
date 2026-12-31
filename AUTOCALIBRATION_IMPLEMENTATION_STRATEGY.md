	uerwt48  # Implementing the autocalibration refactor one Git commit at a time

Use this guide with [AUTOCALIBRATION_REFACTOR_PLAN.md](AUTOCALIBRATION_REFACTOR_PLAN.md) on `archival-state-mod`. The design plan defines the behavior. This guide proposes the commit boundaries, file layout, and checks. **Commit numbers and design decision numbers are independent.** For example, commit 16 preserves Decision 22’s ranking method and commit 22 documents it.

## How to use this guide

1. Start from the working tree that contains both Markdown files, the [shared fold reader](R/inputs.R), [fold tests](tests/test-inputs.R), and the [eight updated basins](runs/). Keep them available in any new checkout or worktree. Review and save outstanding work separately before building a clean series. A checkout of the earlier archival branch alone may lack these inputs.
2. Work down the table in order. Copy **one complete text block** into Codex from this repository. Each block works in a fresh conversation and directs Codex to the shared rules below. The Requires column identifies the specific earlier work that block uses. A range includes its endpoints.
3. By default Codex leaves one **uncommitted diff** for review. The commit map suggests a Git subject for each diff. If you prefer Codex to commit, append the following sentence to that block only. *After the checks pass, make one local commit of only this step’s changes using the subject from the commit map.* Review the result before pasting the next block.

## Execution rules

These rules apply to every prompt, including one pasted into a new session.

- **Scope.** Read this section, the requested commit and its table row, and the cited decisions in `AUTOCALIBRATION_REFACTOR_PLAN.md`. Inspect callers and tests as needed. Only implement the named work, even if another decision appears in the same design section. Each prompt lists every file it allows you to edit. Create listed files if needed. Change only relevant lines in shared files. If a prerequisite is missing or a fix needs another file, explain the dependency and stop at that boundary. Never implement a neighboring commit to make a test pass.
- **Preservation.** Check `git status --short`, staged and unstaged diffs, and untracked files before editing. Preserve existing work. Do not reset, stash, switch branches, or overwrite someone else's changes. If the change is already complete, verify it and stop. Leave both plans, repository basin data, user results, Fortran, Python, and the sibling repository untouched. You may inspect `../nwsrfs-hydro-models/nwsrfsr` as a read-only API reference. Use exported functions of the pinned package. The optional package changes in Decisions 14 and 15 are outside this series.
- **Code documentation.** Write enough comments in new and substantially revised code for a reader familiar with R to follow the workflow and understand the design choices from the source. Start each new module with a short overview of its purpose, how callers use it, and how data flows through it. At helper boundaries, document inputs, outputs, and assumptions that matter to callers. Add inline comments throughout the implementation wherever a branch, lookup, or transformation depends on a domain rule, a file format, a default, or historical behavior. Explain why the behavior matters and what the code must preserve. Use short section headings to organize longer modules. In tests, explain why a fixture or expected result matters when it exercises a particular design decision or regression. Keep these edits within the step's allowed files.
- **Testing.** Use existing base R conventions and [test helpers](tests/test-helpers.R). Copy basin CSVs into a temporary parent with `copy_basin_inputs()`. Only run calibration, postprocessing, CV, `--overwrite`, and `--cleanup` on disposable copies. Avoid changing real limits or forcing files to make a test pass. In `tests/run-tests.R`, only register modules and tests added by the current step. Use script-relative paths, including on workers. No new runtime dependencies.
- **Verification.** For code commits 02–19 run `Rscript tests/run-tests.R` from the repository root, check the relevant assertions were actually exercised, and run any extra checks in the block. Compare failures with the starting state or the results from 01. An unrelated or transitional failure must be reported with its command and affected step. Do not weaken tests or mark a failed suite as passed. Fix only in-scope failures. For 01 and 20–22 use the checks in their blocks.
- **Finish.** Run `git diff --check`, inspect the diff and new files against the starting state, and report changed paths, tests and results, any remaining blockers, and the suggested Git subject. Leave work unstaged unless the user explicitly requests a commit. If requested, commit only the verified change, isolating its hunks and excluding pre-existing edits and staged work. If isolation or verification fails, leave the diff for review. Never push. Stop after this step.

## Commit map

`D` refers to a design decision. The proposed modules separate parameter mapping (`R/parameters.R`), saved settings (`R/run_settings.R`), model initialization and replay (`R/model_run.R`), and diagnostics (`R/reports.R`). POR means period of record. CV means cross-validation. The sequencing keeps the existing entry points in place while the new helpers are tested. Commit 09 switches calibration, 14 switches postprocessing, and 15–18 update CV. Use the complete series for an archival run. In particular, the old postprocessor cannot reliably replay the new controller's settings between 09 and 14.

| Commit | Suggested Git subject | Requires | Decisions |
| --- | --- | --- | --- |
| [01](#01-pin-the-public-nwsrfsr-111-interface) | Pin the public nwsrfsr 1.1.1 interface | Starting tree | 1, 14, 15 |
| [02](#02-build-parameter-tables-for-initialization-updates-and-export) | Build parameter tables for initialization, updates and export | Starting tree | 2–4 |
| [03](#03-define-run-settings-and-timestep-filenames) | Define run settings and timestep filenames | Starting tree | 5, 11, 19, 20 |
| [04](#04-clean-observed-outlet-flows-before-alignment) | Clean observed outlet flows before alignment | Starting tree | 16 |
| [05](#05-derive-scoring-masks-from-the-full-model-timeline) | Derive scoring masks from the full model timeline | 04 | 6–8, 10, 16, 17 |
| [06](#06-initialize-and-reopen-explicit-high-level-model-runs) | Initialize and reopen explicit high-level model runs | 01–03 | 1, 5, 9, 11, 15, 19 |
| [07](#07-score-candidate-updates-against-one-immutable-baseline) | Score candidate updates against one immutable baseline | 01–06 | 1–10, 14, 16, 17, 19 |
| [08](#08-account-for-invalid-dds-candidates-across-workers) | Account for invalid DDS candidates across workers | 07 | 2, 18 |
| [09](#09-connect-the-controller-and-workers-to-the-high-level-model) | Connect the controller and workers to the high-level model | 01–08 | 1–11, 14–20 |
| [10](#10-prepare-full-outlet-series-for-replay) | Prepare full outlet series for replay | 09 | 5–11, 15–17, 19 |
| [11](#11-derive-local-and-routed-diagnostics-from-the-winning-run) | Derive local and routed diagnostics from the winning run | 10 | 5, 7, 13, 15 |
| [12](#12-reconstruct-consumptive-use-states-for-reports) | Reconstruct consumptive-use states for reports | 10 | 3, 13, 15 |
| [13](#13-prepare-native-uh-forcing-adc-and-lag-k-tables) | Prepare native UH, forcing, ADC and LAG-K tables | 10 | 11–13, 15, 19 |
| [14](#14-replace-postprocessing-branches-with-one-replay-per-winner) | Replace postprocessing branches with one replay per winner | 10–13 | 5–13, 15–17, 19 |
| [15](#15-guard-cv-selection-and-cleanup-with-per-run-metadata) | Guard CV selection and cleanup with per-run metadata | 03, 09, 14 | 5, 11, 19, 20 |
| [16](#16-apply-one-cv-warmup-and-preserve-combined-nkge-selection) | Apply one CV warmup and preserve combined NKGE selection | 05, 15 | 7, 8, 10, 16, 17, 22 |
| [17](#17-retain-validation-metrics-when-observations-are-incomplete) | Retain validation metrics when observations are incomplete | 16 | 16, 21, 22 |
| [18](#18-check-water-year-coverage-before-bootstrap-comparisons) | Check water-year coverage before bootstrap comparisons | 17 | 17, 21 |
| [19](#19-verify-update-and-replay-parity-across-eight-basins) | Verify update and replay parity across eight basins | 09, 14–18 | 1–22 |
| [20](#20-run-the-refactored-workflow-in-continuous-integration) | Run the refactored workflow in continuous integration | 19 | 1, 11–15, 18, 20–22 |
| [21](#21-measure-initialization-and-repeated-calibration-costs) | Measure initialization and repeated calibration costs | 19 | 14 |
| [22](#22-document-the-archival-workflow-and-its-limitations) | Document the archival workflow and its limitations | 19–21 | 1–22 |

## Foundation

### 01. Pin the public nwsrfsr 1.1.1 interface

```text
Implement only step 01 of AUTOCALIBRATION_IMPLEMENTATION_STRATEGY.md.
Follow its Execution rules, including verification and the stop after this step.
Read Decisions 1, 14, 15 in AUTOCALIBRATION_REFACTOR_PLAN.md.
Edit only renv.lock.

Record the installed R and nwsrfsr versions, then run Rscript tests/run-tests.R before
and after the dependency change. Keep a short list of failing tests in your reply. The
revised basin configurations can expose failures in the old low-level code.

Replace the 1.0.3 pin with a reproducible 1.1.1 source using renv.  Use package available 
on github (https://github.com/NOAA-NWRFC/nwsrfs-hydro-models) as 1.1.1 is not yet 
available on CRAN.  Verify the actual
source and restore into an isolated project library. If the frozen repository lacks the
version, use a verified immutable release source that restores the R subpackage and its
Fortran sources. Never pin a workstation path or hand-invent lock metadata. Keep
unrelated package records unchanged.

In the restored environment, verify packageVersion("nwsrfsr"), public exports and
arguments for nwsrfs_run, update_pars, sim_to_daily and the Decision 15 diagnostics.
Exercise a public example and an in-memory update. Report an unresolved restore as a
blocker. Leave CI, scripts and documentation alone.
```

### 02. Build parameter tables for initialization, updates and export

```text
Implement only step 02 of AUTOCALIBRATION_IMPLEMENTATION_STRATEGY.md.
Follow its Execution rules, including verification and the stop after this step.
Read Decisions 2–4 in AUTOCALIBRATION_REFACTOR_PLAN.md.
Edit only R/parameters.R, tests/test-parameters.R, tests/run-tests.R.

Build a reusable mapping from defaults and limits to a complete parameter table, a
midpoint table, and unique p_name/value candidate updates. Preserve limits order for
DDS, fixed values and bookkeeping rows for export. Match limits$name to paste0(name,
"_", zone) identifiers, validate uniqueness, matches, zones and finite ordered bounds,
and ignore free-parameter defaults. Reject bounded supplied UH ordinates before filling
midpoints. Keep n_clmods in full files when supplied, outside the update pairs. Preserve
individual and shared ordinates, and allow bounded gamma parameters.

Apply zone 1 inheritance at all three stages, including scalar peadj. Preserve CU
zone_area, monthly SAC peadj and consuse rows. Reject a bound on an inherited row with
the target and source identified. Include dependent CU identifiers on every update.

Test all D2–4 examples, including alternate placeholders, malformed bounds, SAKW1
midpoints, SFLN2 ties and exceptions, DSBT2 and WGCM8 ordinates, and WCHW1 sharing. Keep
existing entry points and legacy helpers intact. Do not run a model inside the mapping
helpers.
```

### 03. Define run settings and timestep filenames

```text
Implement only step 03 of AUTOCALIBRATION_IMPLEMENTATION_STRATEGY.md.
Follow its Execution rules, including verification and the stop after this step.
Read Decisions 5, 11, 19, 20 in AUTOCALIBRATION_REFACTOR_PLAN.md.
Edit only R/run_settings.R, tests/test-run-settings.R, tests/run-tests.R.

Provide functions to normalize the two new controller options, serialize settings, parse
a single run_settings.txt and build D11 flow and state filenames. New runs default to
shift_sf FALSE and forcing_adj all. Normalize valid subsets of map, mat, pet, ptps,
convert to the R argument in D19, and reject invalid or mixed selections. Keep requested
adjustments distinct from the effective set. Use a supplied run's flags and identifiers
to derive the effective set and all D20 comparison fields, recording the installed
package version on new runs only. Preserve the existing human-readable settings and
parameter-limits section.

Test round trips, Windows paths with colons, duplicate or malformed keys with paths,
case and order, legacy missing keys (shift_sf TRUE with warning, six hours, all),
unknown historical metadata and exact 3/6-hour names. Cover rain-only, RSnwElev and
routing-only effective sets. Use small synthetic run objects. Leave controller argument
registration, file discovery and cross-run comparison for later.
```

### 04. Clean observed outlet flows before alignment

```text
Implement only step 04 of AUTOCALIBRATION_IMPLEMENTATION_STRATEGY.md.
Follow its Execution rules, including verification and the stop after this step.
Read Decision 16 in AUTOCALIBRATION_REFACTOR_PLAN.md.
Edit only R/inputs.R, tests/test-inputs.R.

Add one in-memory cleaning helper for daily and instantaneous observed outlet series.
Convert negative flows to missing before resolving duplicate keys. Preserve zero,
distinct hours and the first nonmissing row in file order with its metadata. Keep one
missing row for an all-missing key. Warn once per affected file with basin, file,
counts, examples and conflicting valid values. Keep clean inputs quiet.

Exercise D16, including the DSBT2 March 7, 2017 observation, negative followed by zero,
conflicts, identical duplicates, all-missing groups, and distinct hours. Verify the
original input is unchanged. Preserve read_cv_fold and read_basin_series. Do not connect
any scripts, touch forcing or upstream validation, or implement warmup here.
```

### 05. Derive scoring masks from the full model timeline

```text
Implement only step 05 of AUTOCALIBRATION_IMPLEMENTATION_STRATEGY.md.
Follow its Execution rules, including verification and the stop after this step.
Read Decisions 6–8, 10, 16, 17 in AUTOCALIBRATION_REFACTOR_PLAN.md.
Edit only R/inputs.R, tests/test-inputs.R.

Define WARMUP_DAYS <- 365L once. Given the complete instantaneous grid, inferred
dt_hours, complete daily dates from the package, component flags, cleaned observations
and optional fold keys, return reusable indices and eligibility masks. Derive the cutoff
before filtering or splitting. Exclude WARMUP_DAYS * (24L %/% dt_hours) steps for local
and routing-only runs. For CU also exclude the first 365 complete CU input days,
applying the later cutoff once. Retain full diagnostic timelines.

Align daily observations by date and instantaneous observations by timestamp. Reuse
read_cv_fold for both formats, including agreement checks. Keep calibration coverage
checks specific to active objective components. Separate validation membership from
eligibility so fold numbering never affects warmup.

Test D7–8 and D17 timestamps, leap years, partial days, CU overlap, sparse or late
observations, short records, renumbered folds, POR without a fold and SNAI1 without
forcing. Preserve existing format tests. Do not reimplement daily aggregation or change
production callers.
```

## Model execution and calibration

### 06. Initialize and reopen explicit high-level model runs

```text
Implement only step 06 of AUTOCALIBRATION_IMPLEMENTATION_STRATEGY.md.
Follow its Execution rules, including verification and the stop after this step.
Read Decisions 1, 5, 9, 11, 15, 19 in AUTOCALIBRATION_REFACTOR_PLAN.md.
Edit only R/model_run.R, tests/test-model-run.R, tests/run-tests.R.

Create a controller-only initializer that writes the complete midpoint table including
unique p_name to pars_optimal.csv in a unique .autocal-init- directory directly under
the basin directory. Register scoped on.exit cleanup immediately after creating it. Use
a common runner for initialization and reopening a named winner. Call
nwsrfsr::nwsrfs_run with autocalb_dir, run_dir = basename(init_dir) for setup or the
explicit winner directory name for replay, resolved forcing_adj, shift_sf and
return_inst = TRUE. Only the initializer creates and removes a directory.

Expose the inferred timestep and grid from local forcings or routing-only upflow. Let
the package validate unmodified model inputs. Identify the basin and affected parameters
or zones in failures. Check saved versus inferred timestep on replay. Fail if CU rows
exist but CONSUSE is disabled. Check limits against active adjustments before DDS,
allowing replay from saved parameters without new bounds.

Test distinct concurrent directories, cleanup on success and write/model failure,
update_pars after cleanup, explicit selection among multiple runs, D9 bad inputs without
mutation, disabled limits and D15 CU names. Test on temporary copies only. Leave
controller overwrite logic, scoring, diagnostics and workers untouched.
```

### 07. Score candidate updates against one immutable baseline

```text
Implement only step 07 of AUTOCALIBRATION_IMPLEMENTATION_STRATEGY.md.
Follow its Execution rules, including verification and the stop after this step.
Read Decisions 1–10, 14, 16, 17, 19 in AUTOCALIBRATION_REFACTOR_PLAN.md.
Edit only R/optimizer.R, tests/test-candidates.R, tests/run-tests.R.

Add a new scoring context and evaluator beside the current wrapper. Prepare the
baseline, parameter indices, observation alignment, fold and warmup masks and objective
binding once. Reuse the prior helpers. Evaluate each candidate with
nwsrfsr::update_pars(baseline, new_pars), supplying all free and inherited rows. Use
run$sim and nwsrfsr::sim_to_daily(run, obs = FALSE, spinup_years = 0L) with sim_cfs.
Preserve the named objective result and daily return_flow interface for progress and
winner checks. Never shift the outlet, rerun CHANLOSS or CONSUSE, initialize from the
previous candidate, or access files inside an evaluation.

Test daily-only, instantaneous-only and combined objectives. Compare A, B, A updates
with fresh runs for DSBT2, FSSO3, SFLN2 and SNAI1, including D6 dates, PTPS recomputed
after changing pxtemp and talr, both timing values and unchanged baseline. Check that
CHANLOSS remains consistent on update and reload even though run$pars omits n_clmods.
Check preflight and score masks agree. Leave worker dispatch, controller, rejection
handling and old callers unchanged.
```

### 08. Account for invalid DDS candidates across workers

```text
Implement only step 08 of AUTOCALIBRATION_IMPLEMENTATION_STRATEGY.md.
Follow its Execution rules, including verification and the stop after this step.
Read Decisions 2, 18 in AUTOCALIBRATION_REFACTOR_PLAN.md.
Edit only R/optimizer.R, tests/test-optimizer.R.

Implement the D18 rejection rules in the candidate boundary, ep_dds and dds. Only
classify verified parameter-dependent constraints and nonfinite objective scores as
rejections. Propagate unexpected errors and setup failures. Preserve the first seeded
draw. Allow at most ten initial attempts total, bounded by the available budget. Charge
rejected attempts to that budget without changing the successful no-rejection
trajectory. Once a best exists, carry it forward on a rejected step without redrawing.
Never log a fabricated best before the first valid score.

Return reason counts for the master and every worker, including losing chains. Preserve
the generic objective path, bounds, synchronization and random streams. Test all D18
cases with controlled objectives, a small exhausted budget, unexpected errors,
first-draw recovery, all four nonfinite values and exact counts. Compare fixed-seed
traces under PSOCK and FORK where available. Defer run_summary.txt and switching the
controller to 09.
```

### 09. Connect the controller and workers to the high-level model

```text
Implement only step 09 of AUTOCALIBRATION_IMPLEMENTATION_STRATEGY.md.
Follow its Execution rules, including verification and the stop after this step.
Read Decisions 1–11, 14–20 in AUTOCALIBRATION_REFACTOR_PLAN.md.
Edit only run-controller.R, R/optimizer.R, tests/test-parallel.R, tests/test-optimizer.R,
tests/test-cli.R.

Wire the existing helpers into calibration only. Register --shift_sf and --forcing_adj.
Replace fixed timestep and manual model dispatch with a single midpoint initialization
and prepared scoring context. Complete input, fold, objective and active coverage checks
before spawning workers or replacing results. Keep initialization outside DDS draws,
traces and budget. Use the evaluator for master, workers, progress and final scores.

Source required modules by absolute path and bind the objective on each worker. Export
the immutable context once per worker. Avoid capturing it again in check-in closures.
Preserve generic DDS calls and RNG streams. Write the full winner to pars_optimal.csv
with p_name, fixed and tied rows and original bookkeeping. Write all D20 metadata,
shift_sf, dt_hours and forcing_adj to run_settings.txt for POR and CV. Put rejection
counts and reasons in run_summary.txt. Preserve traces and plots. Remove superseded
calibration branches. Retain helpers still needed by postprocess.R or its tests.

Migrate optimizer tests that call the old context directly. Keep their coverage,
including accepted and rejected multi-CU names. Test default versus explicit all, none
and a subset with compatible limits, shift_sf on and off, failing --overwrite with
sentinel results, exact first draw, fresh winner score, and seeded PSOCK/FORK parity.
Also run Rscript tests/test-parallel.R and Rscript tests/test-parallel.R PSOCK. Leave postprocessing
and CV untouched.
```

## Postprocessing

### 10. Prepare full outlet series for replay

```text
Implement only step 10 of AUTOCALIBRATION_IMPLEMENTATION_STRATEGY.md.
Follow its Execution rules, including verification and the stop after this step.
Read Decisions 5–11, 15–17, 19 in AUTOCALIBRATION_REFACTOR_PLAN.md.
Edit only R/reports.R, tests/test-reports.R, tests/run-tests.R.

Add a helper that takes a basin directory and one explicit results directory. Read
settings for that directory, resolve legacy defaults, reopen the saved winner once via
the shared runner, and check the inferred timestep and CU compatibility before any
output. Build complete instantaneous and daily outlet tables from run$sim and
sim_to_daily(run, obs = FALSE, spinup_years = 0L). Use the package's dates, cleaned
run$daily_flow and optional run$inst_flow, existing imputation field and CSV column
names. Keep missing observations, full diagnostics, fold membership and scoring
eligibility separate. Return the run and prepared tables and masks for reuse by later
report helpers.

Test two saved runs with different timing and forcing selections, legacy settings,
mismatch errors, DSBT2 boundaries, SNAI1 routing and SFLN2 outlet equivalence to direct
package replay. Use compatible temporary bounds for disabled adjustments. Do not
calculate component states, write reports or switch postprocess.R yet.
```

### 11. Derive local and routed diagnostics from the winning run

```text
Implement only step 11 of AUTOCALIBRATION_IMPLEMENTATION_STRATEGY.md.
Follow its Execution rules, including verification and the stop after this step.
Read Decisions 5, 7, 13, 15 in AUTOCALIBRATION_REFACTOR_PLAN.md.
Edit only R/reports.R, tests/test-reports.R.

Add in-memory helpers for active local and routed diagnostics only. Use one
sac_snow_states call, label states with run$zone_names, omit inactive snow columns and
take cold states at the first step after SAC spin-up on the unsplit record. For a single
UH use run$sacsnow_sf. For several use uh on run$sacsnow_tci with sum_zones = FALSE and
start_of_timestep = shift_sf. Label flow columns by UH identifier, including shared UHs.

Use one lagk call with return_states = TRUE in run$upflow_names order. Derive routed
flows from its routed columns and verify their sum against run$lagk_route. Avoid
shifting upstream or combined flow.

Test DSBT2's exact six cold-state fields, FSSO3 SWE, WCHW1's two state sets and single
flow, NRKW1's three reach labels and sums, and SNAI1's routing-only results. Verify both
timing values. Do not implement CU, lookup tables or file output.
```

### 12. Reconstruct consumptive-use states for reports

```text
Implement only step 12 of AUTOCALIBRATION_IMPLEMENTATION_STRATEGY.md.
Follow its Execution rules, including verification and the stop after this step.
Read Decisions 3, 13, 15 in AUTOCALIBRATION_REFACTOR_PLAN.md.
Edit only R/reports.R, tests/test-reports.R.

Implement only the local diagnostic helper for missing CONSUSE state histories. Skip
inactive runs. Reconstruct the pre-CU series from the local and routed components. Apply
chanloss once to this intermediate series only when active. Aggregate complete days
through sim_to_daily with spinup_years = 0L. Match the package's adjusted PET grouping,
one-hour offset and final sample convention. Call public consuse per CU zone, join
states by date and keep the existing zone suffixes. Never modify the winning outlet or
substitute qadj for its daily aggregation.

Test SFLN2 and a temporary recognized two-zone CU case with nonzero diversions. Compare
state values, dates and zone labels with explicit per-zone calls. Verify the original
outlet is unchanged. Retain a negative test for numbered CU names that 1.1.1 fails to
detect. Do not rename user data, write CSVs or edit the package.
```

### 13. Prepare native UH, forcing, ADC and LAG-K tables

```text
Implement only step 13 of AUTOCALIBRATION_IMPLEMENTATION_STRATEGY.md.
Follow its Execution rules, including verification and the stop after this step.
Read Decisions 11–13, 15, 19 in AUTOCALIBRATION_REFACTOR_PLAN.md.
Edit only R/reports.R, tests/test-reports.R.

Add the remaining in-memory report tables and their intended filenames. Call
uh_ordinates(run) once at native dt_hours and prepare one file per run$uh_zone_names
identifier. Preserve supplied ordinates and shared UHs. Restrict hourly outputs to
actual one-hour models. For fa_factors.csv use original forcing in zone order, rsnwelev
with area_elev when applicable, then fa_adj_nwrfc with effective adjust types. Omit
inactive adjustment outputs. Keep RSnwElev active when monthly adjustments are off.

Extract the existing inverse ADC and LAG-K table formulas as small local helpers.
Preserve the ADC lower bound, 11 points, discharge endpoints, units, reach order and
lag/K limits. Restrict tables to active components.

Test D12's filename and value matrix including a genuine or synthetic one-hour case, D19
forcing selections, FSSO3 ADC and NRKW1 LAG-K values. Verify routing-only omissions. Do
not change postprocess.R, plotting, component states or the package.
```

### 14. Replace postprocessing branches with one replay per winner

```text
Implement only step 14 of AUTOCALIBRATION_IMPLEMENTATION_STRATEGY.md.
Follow its Execution rules, including verification and the stop after this step.
Read Decisions 5–13, 15–17, 19 in AUTOCALIBRATION_REFACTOR_PLAN.md.
Edit only postprocess.R, R/reports.R, R/inputs.R, R/optimizer.R,
tests/test-postprocess.R, tests/test-cwd-and-plots.R.

Connect the report helpers to the existing results-directory loop. Keep CLI selection
and multiple --run values. Validate each run before writing. Split the full tables by
timestamp or date after diagnostics. Write only active files and columns, using the
shared timestep names, D12 exports and original CSV formatting. Keep the four existing
base R PDFs and graceful handling of empty daily pairs. Keep warmup rows in diagnostic
CSVs. Apply eligibility to performance statistics. Do not introduce a partial-record
climatology option. Flag the dormant unsupported path for documentation.

Remove superseded low-level branches. In inputs.R and optimizer.R remove only obsolete
helpers after checking all remaining callers. Migrate old postprocessing fixtures to the
new parameter helpers. Preserve negative numbered-CU coverage and add a working multi-CU
example with independent outlet and state checks.

Test both timing and forcing settings per directory in one invocation. Verify mixed
3/6-hour basins, exact file inventories including D12 names, no extra one-hour UH, POR
and CV splits, missing daily pairs and execution outside the repo. Do not edit
calibration behavior, plot styling or cv-plots.R.
```

## Cross-validation

### 15. Guard CV selection and cleanup with per-run metadata

```text
Implement only step 15 of AUTOCALIBRATION_IMPLEMENTATION_STRATEGY.md.
Follow its Execution rules, including verification and the stop after this step.
Read Decisions 5, 11, 19, 20 in AUTOCALIBRATION_REFACTOR_PLAN.md.
Edit only cv-plots.R, R/run_settings.R, tests/test-cv-plots.R.

Update discovery, completeness checks and instantaneous reads to use the shared per-run
settings and filename helpers. Continue skipping incomplete directories without deleting
them. Before ranking or cleanup, compare all complete POR and CV runs within each basin,
including competitors for the same fold. Check objective, dt_hours, shift_sf, effective
adjustments, component and precipitation flags, UH type and sharing, zone/UH/reach
identifiers and recorded package version. Allow different seeds, folds and fitted
values.

Apply legacy defaults. When settings conflict or compatibility cannot be verified, warn
with basin, directories, keys and values, preserve all directories even under --cleanup,
skip that basin and continue. Never supply an unknown historical version from the
current installation.

Test each comparison field, reordered equivalent adjustment sets, missing metadata,
Windows paths, incomplete runs and a second compatible basin. Update synthetic settings
so tests intended to reach ranking still reach it. Verify separate 3/6-hour basins.
Leave warmup, scoring formulas and bootstrapping unchanged.
```

### 16. Apply one CV warmup and preserve combined NKGE selection

```text
Implement only step 16 of AUTOCALIBRATION_IMPLEMENTATION_STRATEGY.md.
Follow its Execution rules, including verification and the stop after this step.
Read Decisions 7, 8, 10, 16, 17, 22 in AUTOCALIBRATION_REFACTOR_PLAN.md.
Edit only cv-plots.R, R/inputs.R, tests/test-cv-plots.R.

Use the shared observation and timeline helpers in CV analysis. Recover each full
instantaneous grid from POR or sorted calibration plus validation data, including
timestamps with missing observations. In R/inputs.R limit changes to recovering and
validating the full CV timeline. Check spacing, gaps and overlaps before ranking or
deleting anything. Apply a single cutoff by key to both periods, selection, metrics, Q95
thresholds and bootstrap inputs. Remove 366-row slices, fold-1 exceptions and fixed 1981
filters. Keep diagnostic files intact.

Preserve D22 Option B. Compute monthly NKGE separately by period on eligible daily data,
add both sums and choose the highest finite combined total per fold. Keep the POR
ranking, finite-winner protections and cleanup restricted to eligible losing runs. Do
not switch to calibration-only or DDS objective selection.

Correct the synthetic six-hour fixture that currently has one row per day. Test SNAI1
fold 1, renumbering, DSBT2, bad grids, duplicate raw observations, nonfinite winners and
two runs whose ranking reverses with validation. Assert the combined winner is reported
and retained under --cleanup. Leave metric reporting and resampling changes for 17–18.
```

### 17. Retain validation metrics when observations are incomplete

```text
Implement only step 17 of AUTOCALIBRATION_IMPLEMENTATION_STRATEGY.md.
Follow its Execution rules, including verification and the stop after this step.
Read Decisions 16, 21, 22 in AUTOCALIBRATION_REFACTOR_PLAN.md.
Edit only R/cv_metrics.R, cv-plots.R, R/plots.R, tests/test-cv-plots.R.

Change validation reporting only. In compute_cv_performance enumerate the requested
metrics for every retained fold, including those absent from the Q95 subset. Compute
supported values independently. Return NA for unavailable metrics, with a warning naming
basin, fold, metric, usable count and reason. Preserve the daily statistics when
instantaneous pairs are missing. Avoid silent drops, invented zeros, broad error
suppression and substitution of daily flow for an instantaneous statistic. Limit plot
edits to handling unavailable entries.

Test NRKW1 folds 1 and 2 and WGCM8 fold 1 against the D21 post-warmup counts (3,653,
4,018 and 3,288 daily observations respectively and no instantaneous pairs), using the
input masks before creating synthetic simulation pairs if needed. Check empty Q95,
partially undefined metrics, supported daily values and an unchanged combined winner.
Test a fully covered fold for regression. Leave bootstrap sampling, selection and
cleanup policy unchanged.
```

### 18. Check water-year coverage before bootstrap comparisons

```text
Implement only step 18 of AUTOCALIBRATION_IMPLEMENTATION_STRATEGY.md.
Follow its Execution rules, including verification and the stop after this step.
Read Decisions 17, 21 in AUTOCALIBRATION_REFACTOR_PLAN.md.
Edit only cv-plots.R, R/cv_metrics.R, R/plots.R, tests/test-cv-plots.R.

Use eligible validation dates and the actual POR water-year pool to determine which
comparisons the existing water-year bootstrap can represent. Replace the January 1
length estimate. Check October–September boundaries, leap days, gaps and partial years
separately from missing flow observations. Warn and omit only unsupported comparisons.
Keep all observed CV metrics and supported comparisons. Ensure incompatible periods
cannot distort the length used for supported folds. Handle no supported comparisons
without launching an invalid bootstrap or losing the CV report.

Preserve the existing stationary resampling algorithm, normalized metrics, centered
sufficient statistics and seeded worker setup. Limit plot changes to distinguishing
absent bootstrap comparisons. Test a complete fold alongside partial and discontinuous
periods, a leap year, the all-unsupported case, deterministic PSOCK execution and
existing direct-metric parity. Do not change ranking, cleanup or the calibration
workflow.
```

## Verification and archival documentation

### 19. Verify update and replay parity across eight basins

```text
Implement only step 19 of AUTOCALIBRATION_IMPLEMENTATION_STRATEGY.md.
Follow its Execution rules, including verification and the stop after this step.
Read Decisions 1–22 in AUTOCALIBRATION_REFACTOR_PLAN.md.
Edit only tests/test-configurations.R, tests/test-helpers.R, tests/run-tests.R.

Add an end-to-end test matrix following the design plan's final verification table. Use
temporary basin copies, small deterministic DDS budgets and all eight real
configurations. Exercise DSBT2 rain-only, FSSO3 derived PTPS, NRKW1's three reaches,
SAKW1's two snow zones and routing, SFLN2 losses and CU, WCHW1 shared gamma, WGCM8
shared ordinates and SNAI1 routing only. Check that the 31 supplied folds cover their
respective grids without gaps or overlap (three for DSBT2, four each elsewhere) and
exercise all four timestamp-only SNAI1 folds.

For each basin compare A, B, A updates against fresh full runs at matching parameters
and settings. Verify grids, missing values, active flags, flows, warmup masks and winner
score from a reloaded CSV. Check component-specific outputs. Exercise both timing
settings, single and multiple workers and backend reproducibility at fixed worker count.
Use exact checks for keys and masks and justify numerical tolerances.

Run the full matrix, Rscript tests/test-parallel.R and Rscript tests/test-parallel.R PSOCK. If the
matrix is opt-in for runtime, provide and run the exact command to enable it. Report
failures by basin and stage. This is a tests-only commit. Do not fix production code,
edit fixtures in runs/ or publish timings.
```

### 20. Run the refactored workflow in continuous integration

```text
Implement only step 20 of AUTOCALIBRATION_IMPLEMENTATION_STRATEGY.md.
Follow its Execution rules, including verification and the stop after this step.
Read Decisions 1, 11–15, 18, 20–22 in AUTOCALIBRATION_REFACTOR_PLAN.md.
Edit only .github/workflows/ci.yml.

Update CI only. Inspect how commit 19 registers the matrix and ensure CI actually
executes all eight configurations at least once. Keep the existing Linux, macOS and
Windows checks, platform-default and forced PSOCK coverage, hydroGOF comparison, and
useful failure artifacts. Use the pinned environment. Preserve end-to-end CLI selection,
POR, CV and report checks. Cover both 3-hour and 6-hour files, routing-only outputs,
active CU and expected omissions without requiring hourly UHs for other timesteps. Use
smoke-test budgets and avoid running an expensive matrix twice per job.

Validate YAML and workflow syntax with available tooling. Reproduce changed R commands
locally on disposable inputs, including the matrix enablement if needed. Distinguish
local validation from hosted jobs. Do not trigger a remote run, upgrade unrelated
actions, change tests or edit R sources.
```

### 21. Measure initialization and repeated calibration costs

```text
Implement only step 21 of AUTOCALIBRATION_IMPLEMENTATION_STRATEGY.md.
Follow its Execution rules, including verification and the stop after this step.
Read Decision 14 in AUTOCALIBRATION_REFACTOR_PLAN.md.
Edit only benchmarks/benchmark-autocalibration.R, benchmarks/README.md.

Create a reproducible base R benchmark and publish measured results in
benchmarks/README.md. Use only the pinned public implementation. For all eight basins
check A, B, A correctness before timing. Use full records and D14's 40/60 percent
candidates. Record initialization separately from update_pars, update plus sim_to_daily,
complete scored evaluations and total calibration elapsed time. Include actual
evaluation budgets, settings, seeds, repetitions, R and package versions, platform,
worker count and backend. Use comparable runs on the same machine, including one and
multiple workers. State which costs include startup and file output.

Run Rscript benchmarks/benchmark-autocalibration.R from the root with a bounded,
documented default workload and disposable outputs. Verify each published number against
that run. Label short runs and separate measurements from D14 prototypes and historical
1.0.3 timings. Mark unmeasured cases explicitly. Do not optimize code, require speed
thresholds, change CI or implement optional package work.
```

### 22. Document the archival workflow and its limitations

```text
Implement only step 22 of AUTOCALIBRATION_IMPLEMENTATION_STRATEGY.md.
Follow its Execution rules, including verification and the stop after this step.
Read Decisions 1–22 in AUTOCALIBRATION_REFACTOR_PLAN.md.
Edit only README.md, ARCHIVAL_NOTES.md.

Update user and archival instructions only. Preserve the existing archival notice and
historical benchmarks with their original context. Describe the tested dependency and
restore procedure, eight configurations, supported fold formats, parameter rules,
temporary initialization, authoritative model inputs, observation cleanup, fixed 365-day
exclusion, new flags and legacy defaults. Explain replay settings, native timestep
filenames, active-only diagnostics, CU naming limitation and missing-data warnings.
Document incompatible-run protection and combined monthly NKGE selection under
--cleanup. State the D22 selection-bias caveat and single-run exception.

Give tested CLI examples for POR, CV, postprocessing and comparison. Include a
three-hour and a routing-only example. Link the measured benchmark results, distinguish
optional future package improvements and remove outdated current-behavior claims. Avoid
claiming parity or speedups beyond the evidence.

Verify CLI examples against --help and run smoke versions in temporary directories.
Check links, exact filenames and settings against generated output. Report any
unresolved discrepancies or unverified environments. Do not edit code, tests, CI,
benchmarks, either plan or release metadata.
```
