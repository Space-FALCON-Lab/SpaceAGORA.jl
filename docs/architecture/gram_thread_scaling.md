# Native GRAM under threads: the global lock and the isolated pool

Native GRAM calls normally serialize on `RuntimeServices.GRAM_LOCK`, which is
the same object as `SPICE_LOCK`; the shared lock protects the native GRAM and
CSPICE state. The isolated pool instead evaluates an eligible density batch
across workers, each with its own model copy and its own lock.

This page covers the current controls and how to test them. The original
measurements, and their limits, are kept in the lab's research records (see
[Record a result](../src/user/studies_benchmarks.md#record-a-result)). A
historical result does not establish performance or scientific equivalence at a
later revision.

## Configuration and eligibility

The settings are read in
`src/orchestration/simulation/callbacks/density_callbacks/config.jl`.

| Setting | Default | Meaning |
|---|---|---|
| `SPACEAGORA_GRAM_ISOLATED_POOL` | `auto` | `auto` times the pool against the locked route in the run (below) when the batch has at least two native items, the wind-history checks allow it and Julia has more than one thread. `off` keeps the locked route. `on` always pools and accepts independent instance histories. |

Under `auto` the callback keeps one `ParallelPolicy.TimedChoice` per
power-of-two bucket of native items. The sample for a route is the whole step:
the wall time from one callback entry to the next, so costs outside the batch
(clone construction, memory pressure) count. The first two samples after each
route switch are discarded (first calls on cold clones), then it takes five of
the locked route and five of the pool. The pool is kept only if its median is at
least 10% faster and the saving over the projected remaining steps repays three
times the pool's build time (measured when the pool is built; before that,
0.05 s per clone, measured on trx50). Before building the pool at all, the
trial requires the locked route's projected remaining time to be at least three
estimated builds; a run that cannot be projected (no end time) stays locked.
The projection is the mission-time rate so far extended to the end of the
integration span. Switching routes between steps changes no result: with
nominal winds and no history dependence the clones and the shared instance
return bit-identical values. The trial is not repeated after the decision, and a
run whose batch size crosses a bucket edge alternates between two verdicts. Each
extra instance holds its own native memory. Native items are counted, not
configured spacecraft: items that return vacuum or use the above-interface
density approximation do not justify building a native pool. The pooled native
call applies the same `-30.0` m altitude floor as the locked scalar path. The
look-ahead refresh path does not run the trial and keeps the locked route under
`auto`.

### Earned start of the process service

`SPACEAGORA_GRAM_PROCESS_POOL` defaults to `auto`. Once a bucket's trial has
decided, the callback projects the run's remaining GRAM time: the decided
route's median step time times the remaining batches, where remaining batches
are `(t_end - t) / (t - t_start)` times the batches so far in mission time. It
starts the process service in the background when that is at least 3 times the
estimated startup, and never waits for it. The estimate is 0 if the pool
already has the configured number of workers with this model installed, else
the last startup measured in the process for that width, else
`9.0 + 1.15 W` seconds, measured on trx50
(`data/raw/gram_pool_cold_start_20261211` in the paper repository; install is
sequential at about 1 s per worker). The width `W` is
`SPACEAGORA_GRAM_PROCESS_POOL_WORKERS`, capped by the memory model. When the
workers are ready the bucket's trial restarts with the decided route and
`:process`, timed on the same whole-step metric, and keeps the process service only if it is at least 10% faster.
Workers that lose stay up until exit. A short run never starts a pool. Values
are bit-identical on every route. `on`, `off` and a forced plan keep their
meaning; the per-stage RHS prefill follows the route of the step's trial (see
"Per-stage sampling").

Mars needs a libGRAM whose instances are safe to run concurrently. The library
proves it by exporting `gram_thread_safe_instances` returning 1;
`SPACEAGORA_GRAM_MARS_THREAD_SAFE_LIB=1` asserts it for a library that does
not. Other planets need nothing.

The density callback asks for the pool's width with `lock_free=true`. That
skips the 16-thread minimum budget the shared-lock path uses for native GRAM
(`SPACEAGORA_DENSITY_CALLBACK_AUTO_THREAD_MIN_BUDGET`), so the pool is
reachable with fewer than 16 threads. It is still bounded by the available
thread budget and its other eligibility checks.

## Wind history and identity

Under `auto`, the pool declines a batch that requests winds when the native core
reports history-dependent winds, before it builds or warms any worker. Unknown
cores are treated as history-dependent. The pinned GRAM wrapper's default wind
mode is perturbed, so wind queries reach the automatic pool only when nominal
winds are selected explicitly. Calls with `wind=false` stay eligible. The check
applies even when winds are requested only for diagnostics and the force model
does not use them.

`SPACEAGORA_GRAM_ISOLATED_POOL=on` bypasses the wind-history check. Separate
instances then follow separate stochastic histories, and winds and trajectories
can depend on pool width or thread count. It is not a speed switch that keeps
perturbed-wind runs reproducible. Routing never changes an atmosphere mode or
seed.

The recorded bit-identity comparisons cover specific nominal-wind cases. They
do not qualify perturbed winds, other model versions or later code without a
fresh comparison. Two tools in `benchmarks/studies/gram_thread_scaling/` support
one: `density_grid_parity.jl` compares exact floating-point bits on a density
grid, and `dump_states.jl` writes saved times and full spacecraft states for a
byte comparison.

## Which paths the pool can reach

| Path | Relationship to the pool |
|---|---|
| Density callback batch (`density_callbacks/runtime.jl`) | Evaluates eligible batches through the isolated pool, falling back to the locked route. |
| Vacuum-predicted look-ahead cache (`SPACEAGORA_VACUUM_GRAM_CACHE`) | Builds its own knots with scalar calls on the shared model. The callback's staged density batch is a separate operation. |
| GRAM track cache (`SPACEAGORA_GRAM_TRACK_CACHE`) | Its fallback can use the pool when the GRAM driver lacks a native `generate_trajectory`; the native trajectory path is a locked call. |
| Per-stage RHS prefill (`SPACEAGORA_DENSITY_FREEZE_PER_STEP=off`) | Batches every spacecraft's stage query and evaluates it on the route of the current step's trial: pool, process service, or serial. See "Per-stage sampling". |
| Constellation RHS aerodynamic sampling without a prefill | Uses the model chosen by `_density_model_for_sat`, not this pool. |

Two other instance-isolation controls serve different callers:

- `SPACEAGORA_GRAM_PER_SAT_INSTANCES` gives each spacecraft its own model for
  RHS sampling. Setup warms the fresh native instances one at a time.
- `SPACEAGORA_GRAM_LOCK_SCOPE` (default `model`; `global` opts out) makes
  scalar calls take the wrapper instance's lock instead of the global one. A
  single shared model still serializes on its one instance lock. The isolated
  pool supplies its own locks and ignores this setting. An instance's first
  native update after construction, cloning or reseeding takes the global lock
  whatever the scope (`first_update_pending`): GRAM's one-time initialization
  can reach CSPICE, which is not thread-safe. Warm-ups clear the flag; so does
  the first completed scalar density call.

The campaign router reads this scope. `OuterRouteFeatures.gram_lock_bound` is
true when native GRAM calls of the workload serialize on one lock; only then
does it force native GRAM Monte Carlo onto the process route, drop `:threads`
from the candidates and cap local slots at one. `campaign_route_features(args)`
sets it from `SPACEAGORA_GRAM_LOCK_SCOPE` and `_gram_concurrent_instances_safe`
(so Mars needs a library that reports thread-safe instances). The keyword
method has no model and defaults to lock-bound; pass `gram_lock_bound=false` to
declare otherwise. Without the flag, native GRAM routes like any other Monte
Carlo workload and the earned dispatch measures threads against the pool. On
sf3 (Mars, 2026-12-16) threaded samples used about 0.15 GB per extra concurrent
sample against about 2 GB per process worker, and ran 10-24% slower than
process workers.

Model-scoped scalar locks are not counted in the shared native-lock counters,
so a small shared-lock total does not by itself show a speedup.

## Per-stage sampling

With `SPACEAGORA_DENSITY_FREEZE_PER_STEP=off` every RHS evaluation queries
GRAM. The density callback still fires at each accepted step in this mode, so
its trial keeps running; it hands the step a route (`serial`, `pool`,
`process`) and its sample is the whole step, stages included. The RHS prefill
(`_rhs_gram_prefill_route`) reads that route, batches all spacecraft's stage
queries and evaluates them through the same entry
(`_gram_isolated_pool_batch_eval!` or the process service). On `serial`, or
when the pool is ineligible (history-dependent mean or winds, a library whose
instances are not concurrency-safe, per-satellite instances, track or vacuum
cache), each spacecraft queries GRAM from its own RHS as before. Results are
bit-identical across the routes.

Arms for the per-stage benchmark gate (all with
`SPACEAGORA_DENSITY_FREEZE_PER_STEP=off`):

| Arm | Settings |
|---|---|
| default | none (the trial chooses) |
| serial | `SPACEAGORA_GRAM_ISOLATED_POOL=off` and `SPACEAGORA_GRAM_PROCESS_POOL=off` |
| persat | `SPACEAGORA_GRAM_PER_SAT_INSTANCES=1`, pools off as above |
| prefill pool | `SPACEAGORA_GRAM_ISOLATED_POOL=on`, `SPACEAGORA_GRAM_PROCESS_POOL=off` |

The per-satellite instances stay until the prefill pool
is shown to match persat on Mars at 64, 256 and 1024 spacecraft.

## Benchmark configuration and interpretation

Before timing a GRAM case, check how many members actually call native GRAM,
whether they are inside the entry interface, and whether the intended cache is
built. Otherwise a large constellation can mostly measure vacuum or a density
approximation while keeping a GRAM case name.

The density traces of the parallelization benchmark (traces 4, 5 and 6) fly
`ppc_p6_gram_constellation` from
`benchmarks/studies/parallelization_performance/cases.jl`: members in a
300–480 km band, below the 600 km entry interface `PPC_P6_GRAM_EI_KM`, so every
member is inside the atmosphere from the first step. The three traces share that
constellation and differ only in the density model and its access path; trace
6 flies trace 5's members as one-spacecraft samples. Rows measured before
traces 4, 5 and 6 moved to this shared constellation describe different work and
must not be pooled with current rows; a case name alone does not identify
equivalent work.

For a new comparison, record the revision, wrapper and data versions, wind mode,
seed, density path (including `SPACEAGORA_DENSITY_FREEZE_PER_STEP`), the actual
number of native items and the pool width. Alternate the locked and pooled arms,
keep compilation and setup out of the timed region, and compare repeated
timings together with exact state dumps. Include a one-thread control, where
the pool must decline. Separate serial native work from lock wait: fewer lock
acquisitions do not prove that contention was the limiting cost. Keep the raw
rows and machine details with the study's record.

## Refresh de-phasing: not available

Cache horizons set where the interpolation knots fall. Jittering them changes
the positions and times queried from GRAM, and so the spline and the densities
the RHS reads; it is a scientific change, not a scheduling-only optimization.
Staggered refreshes are neither implemented nor qualified. Batching or
prefetching would need its own validation that the sampled points and state
ownership stay the same.

## Pool-worker memory growth

A Julia heap-size hint does not bound memory owned by a native atmosphere.
Changing the epoch of a GRAM model, or copying one, can build a new native image,
and dropping the small Julia wrapper does not free that image until its
finalizer runs. A sequence of discarded models can therefore grow native memory
with no comparable growth in the Julia heap.

The parallelization benchmark caches its GRAM model at `ppc_initial_time()`,
the epoch its configuration builder also uses, so the run's epoch alignment
returns the same model instead of rebuilding it. The GRAM extension
(`ext/SpaceAGORAGRAMSuiteExt.jl`) counts the native atmospheres it creates and
finalizes. `run_simulation` calls `collect_unreferenced_gram_atmospheres!()`
after every run, successful or not, and the extension requests a full
collection once the number of additional live atmospheres reaches
`SPACEAGORA_GRAM_NATIVE_COLLECT_LIMIT` (default `8`; `0` or `off` disables it).
This triggers a collection; it is not a hard limit on resident memory. Live
models stay owned by their callers, and the allocator can keep resident memory
high after objects are freed.

`worker_growth.jl` separates Julia allocations, native growth, model
construction and finalization, and its state dumps support forward and reverse
sample-order comparisons. `worker_rss.jl` runs explicit collections, which you
must account for when reading its numbers. The tests in
`test/unit/environment/gram_native_collect_tests.jl` and
`test/unit/environment/gram_isolated_pool_tests.jl` cover these contracts;
claims about native memory or trajectories still need the actual wrapper,
inputs and scenarios. See
[Collector settings](../../benchmarks/studies/heap_contention/FINDINGS.md#collector-settings)
for the separate Julia heap controls.
