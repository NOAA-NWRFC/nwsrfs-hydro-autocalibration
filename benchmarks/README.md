# Autocalibration benchmark

From the repository root, restore the pinned environment and run:

```sh
Rscript -e 'renv::restore()'
Rscript benchmarks/benchmark-autocalibration.R
```

The script uses base R and the pinned `nwsrfsr` 1.1.1. It copies all eight example basins into a temporary directory, prints tab-separated results to stdout, and removes the copies on exit. The default workload uses the full basin records, three initialization and controller repeats per configuration, and 12 calls per candidate measurement. The controller runs use a short DDS budget of `--iterations 12` with one and two workers.

## Settings and correctness checks

All runs use the period of record, objective `kge_NULL`, `forcing_adj = "all"`, `shift_sf = FALSE`, and instantaneous model output. The effective monthly adjustments are MAP, MAT and PET for DSBT2, FSSO3 and SAKW1, all four types for NRKW1, SFLN2, WCHW1 and WGCM8, and none for routing-only SNAI1. The controller seed is 229 for every repeat and worker count. The script alternates the order of the two worker counts between repeats.

Before timing each basin, the script evaluates A, B, then A again against an immutable midpoint baseline. A and B use 40% and 60% of each free parameter range. It compares each update with a fresh model run from a complete parameter CSV. Timestamp keys, missing-flow positions, scoring masks and repeated A results are checked exactly. Flow values and scores use a relative tolerance of `1e-10` to allow for CSV decimal rounding.

## Measured results

These measurements used an Apple M1 Max with 32 GiB of memory and 10 logical CPUs, running macOS arm64 (Darwin 27.0.0). Local R was 4.6.1 (`aarch64-apple-darwin23`). The installed `nwsrfsr` was the lockfile's 1.1.1 source revision `5f65bc791f1fff420b1ab4cc19fa1dceb694c64e`. Both worker counts used FORK.

### Initialization and candidate evaluation

All times are median elapsed milliseconds.

- **Initialization** covers reading the parameter files, building the mapping, writing the midpoint CSV, opening the full model and removing the temporary stage. Observation alignment and objective preflight are outside this interval.
- **Update** covers `update_pars()` with prepared parameter updates. **Update + daily** also includes `sim_to_daily(..., obs = FALSE, spinup_years = 0L)`.
- **Scored evaluation** covers candidate mapping, the model update, daily aggregation, filling the prepared scoring rows and evaluating the objective. The three candidate columns use an existing in-memory baseline and exclude worker startup and file output.

Scored evaluations are timed in separate calls. Small differences between their median and the update-plus-daily median can reflect sampling and runtime variability.

| Basin | Steps | Timestep (hours) | Initialization | Update | Update + daily | Scored evaluation |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| DSBT2 | 73052 | 3 | 193 | 65.0 | 101.0 | 102.0 |
| FSSO3 | 62820 | 6 | 194 | 73.5 | 121.0 | 131.0 |
| NRKW1 | 62820 | 6 | 522 | 180.0 | 258.5 | 255.5 |
| SAKW1 | 62820 | 6 | 401 | 160.5 | 237.5 | 238.5 |
| SFLN2 | 62828 | 6 | 434 | 215.5 | 267.5 | 275.5 |
| WCHW1 | 62820 | 6 | 310 | 119.5 | 167.0 | 170.0 |
| WGCM8 | 62820 | 6 | 278 | 115.0 | 161.5 | 163.5 |
| SNAI1 | 62828 | 6 | 124 | 32.0 | 78.0 | 79.0 |

### Short controller runs

Each elapsed time is the median of three fresh `Rscript run-controller.R` invocations. It includes process and worker startup, initialization, observation alignment and objective preflight, DDS, progress diagnostics, winner evaluation, trace plots, and output publication. With one worker, the controller still starts a worker process.

Attempt counts include the initial draw and all worker trials, including rejected attempts. Each worker executes the remaining search budget, so the same `--iterations` value can result in more total attempts with two workers. Progress and winner diagnostic evaluations are included in elapsed time and excluded from the attempt counts.

Every timed run accepted the first initial draw and recorded zero rejections. The total was 13 search attempts per one-worker run and 25 per two-worker run.

| Basin | One worker (s) | Two workers (s) |
| --- | ---: | ---: |
| DSBT2 | 3.115 | 3.192 |
| FSSO3 | 3.321 | 3.397 |
| NRKW1 | 6.089 | 6.138 |
| SAKW1 | 5.621 | 5.745 |
| SFLN2 | 6.057 | 6.129 |
| WCHW1 | 4.309 | 4.344 |
| WGCM8 | 4.215 | 4.287 |
| SNAI1 | 2.479 | 2.517 |

## Scope of the measurements

These short runs characterize the shipped implementation and include startup and output costs in the controller totals. Calibration-length runs, held-out folds, postprocessing, CV bootstrapping, other objectives and timing settings, PSOCK, and other machines and operating systems were unmeasured here. The results are separate from the timestamp and parameter-index prototypes in [Decision 14](../AUTOCALIBRATION_REFACTOR_PLAN.md#decision-14--should-the-archival-release-require-a-faster-update_pars) and the [historical 1.0.3 benchmarks](../ARCHIVAL_NOTES.md#3-performance-optimizations-and-benchmarks).
