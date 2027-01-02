# Autocalibration benchmark

From the repository root, restore the pinned environment and run:

```sh
Rscript -e 'renv::restore()'
Rscript benchmarks/benchmark-autocalibration.R
```

The script uses base R and the pinned `nwsrfsr` 1.1.2. It copies all eight example basins into a temporary directory, prints tab-separated results to stdout, and removes the copies on exit. The default workload uses the full basin records, three initialization and controller repeats per configuration, and 12 calls per candidate measurement. The controller runs use a short DDS budget of `--iterations 12` with one and two workers.

## Settings and correctness checks

All runs use the period of record, objective `kge_NULL`, `forcing_adj = "all"`, `shift_sf = FALSE`, and instantaneous model output. The effective monthly adjustments are MAP, MAT and PET for DSBT2, FSSO3 and SAKW1, all four types for NRKW1, SFLN2, WCHW1 and WGCM8, and none for routing-only SNAI1. The controller seed is 229 for every repeat and worker count. The script alternates the order of the two worker counts between repeats.

Before timing each basin, the script evaluates A, B, then A again against an immutable midpoint baseline. A and B use 40% and 60% of each free parameter range. It compares each update with a fresh model run from a complete parameter CSV. Timestamp keys, missing-flow positions, scoring masks and repeated A results are checked exactly. Flow values and scores use a relative tolerance of `1e-10` to allow for CSV decimal rounding.

## Measured results

These measurements used an Apple M5 with 32 GiB of memory and 10 logical CPUs, running macOS arm64 (Darwin 25.5.0). Local R was 4.6.2 (`aarch64-apple-darwin23`). The installed `nwsrfsr` was the lockfile's 1.1.2 pre-release (`nwsrfsr-1.1.2-rc2`, built from `nwsrfs-hydro-models` commit `f467992f79679dd608a81c695fd36585035e5d1a`; benchmarked on the identical R evaluator from `b9ffc45`). Both worker counts used FORK.

### Initialization and candidate evaluation

All times are median elapsed milliseconds.

- **Initialization** covers reading the parameter files, building the mapping, writing the midpoint CSV, opening the full model and removing the temporary stage. Observation alignment, plan preparation and objective preflight are outside this interval.
- **Prepared eval** covers `nwsrfs_eval()` on the prepared `nwsrfs_plan` with positional parameter values (the hot-path model call used by calibration).
- **Update** covers `update_pars()` with prepared parameter updates. **Update + daily** also includes `sim_to_daily(..., obs = FALSE, spinup_years = 0L)`.
- **Scored evaluation** covers candidate mapping, `nwsrfs_eval()`, precomputed complete-day aggregation matching `sim_to_daily()`, filling the prepared scoring rows and evaluating the objective. All four candidate columns use an existing in-memory baseline/plan and exclude worker startup and file output.

Scored evaluations are timed in separate calls. Small differences between their median and the prepared-eval median reflect mapping, precomputed daily aggregation, objective evaluation and runtime variability (0.5–1.5 ms overhead across all eight basins).

| Basin | Steps | Timestep (hours) | Initialization | Prepared eval | Update | Update + daily | Scored evaluation |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| DSBT2 | 73052 | 3 | 87 | 9.0 | 10.0 | 30.0 | 10.0 |
| FSSO3 | 62820 | 6 | 79 | 11.5 | 13.0 | 41.0 | 12.0 |
| NRKW1 | 62820 | 6 | 257 | 27.5 | 29.0 | 78.0 | 29.0 |
| SAKW1 | 62820 | 6 | 162 | 28.0 | 31.0 | 79.0 | 29.5 |
| SFLN2 | 62828 | 6 | 213 | 32.0 | 34.0 | 62.0 | 32.0 |
| WCHW1 | 62820 | 6 | 141 | 25.5 | 26.5 | 54.0 | 26.5 |
| WGCM8 | 62820 | 6 | 139 | 21.0 | 22.0 | 49.0 | 22.0 |
| SNAI1 | 62828 | 6 | 58 | 2.0 | 2.0 | 32.0 | 2.5 |

### Short controller runs

Each elapsed time is the median of three fresh `Rscript run-controller.R` invocations. It includes process and worker startup, initialization, observation alignment and objective preflight, DDS, progress diagnostics, winner evaluation, trace plots, and output publication. With one worker, the controller still starts a worker process.

Attempt counts include the initial draw and all worker trials, including rejected attempts. Each worker executes the remaining search budget, so the same `--iterations` value can result in more total attempts with two workers. Progress and winner diagnostic evaluations are included in elapsed time and excluded from the attempt counts.

Every timed run accepted the first initial draw and recorded zero rejections. The total was 13 search attempts per one-worker run and 25 per two-worker run.

| Basin | One worker (s) | Two workers (s) |
| --- | ---: | ---: |
| DSBT2 | 1.639 | 1.680 |
| FSSO3 | 1.586 | 1.620 |
| NRKW1 | 2.202 | 2.222 |
| SAKW1 | 2.120 | 2.190 |
| SFLN2 | 2.242 | 2.309 |
| WCHW1 | 1.945 | 2.003 |
| WGCM8 | 1.902 | 1.939 |
| SNAI1 | 1.414 | 1.394 |

For reference, the earlier `nwsrfsr` 1.1.1 baseline (Apple M1 Max, R 4.6.1, using `update_pars()` + `sim_to_daily()` on every candidate) measured 79.0–275.5 ms per scored evaluation and 2.479–6.138 s for the same short controller runs. On the same Apple M5 machine above, moving from `update_pars()` + `sim_to_daily()` to `nwsrfs_eval()` + precomputed daily aggregation reduces scored evaluation time by 1.9×–12.8× (`SFLN2` 62.0 → 32.0 ms, `FSSO3` 41.0 → 12.0 ms, `SNAI1` 32.0 → 2.5 ms).

## Scope of the measurements

These short runs characterize the shipped implementation and include startup and output costs in the controller totals. Calibration-length runs, held-out folds, postprocessing, CV bootstrapping, other objectives and timing settings, PSOCK, and other machines and operating systems were unmeasured here. The results are separate from the timestamp and parameter-index prototypes in [Decision 14](../AUTOCALIBRATION_REFACTOR_PLAN.md#decision-14--should-the-archival-release-require-a-faster-update_pars) and the [historical 1.0.3 benchmarks](../ARCHIVAL_NOTES.md#3-performance-optimizations-and-benchmarks).
