# Parallel Execution

Use this page when you want a simulation, a Monte Carlo campaign or a
constellation ensemble to use more than one core.

Shortest successful command:

```text
julia --project=examples --threads=auto examples/AGORA_Earth_MonteCarlo.jl
```

This example runs its samples on a fixed number of worker tasks, one per Julia
thread up to the number of samples; with `SPACEAGORA_MC_PARALLEL=1` it lets the
policy described below choose instead.

What to read next:

- [Distributed and HPC](../distributed_hpc.md)
- [Configuring a Simulation](simulation_configuration.md)

## Parallel execution is the default

There is no switch to turn parallel execution on. SpaceAGORA decides how to use
the threads Julia was started with, and serial execution is one of the
outcomes of that decision, not a setting. A single run threads its callbacks,
effectors and right-hand side where its adaptive policy expects threading to
help. A campaign starts on threads, one sample per thread, and starts a pool of
worker processes in the background when the rest of the campaign is long enough
to repay the pool's startup: at once for workloads that prefer processes (native
GRAM point density), otherwise once its first samples have measured the
campaign. A pool starts only if samples will still be queued when it is ready.
Many concurrently allocating samples in one process spend their time in garbage
collection, so the coordinator runs at most eight samples at once when the
workload prefers processes. On Julia 1.12.5 and later the router sizes its pool
by trading the start-up of each extra process against the garbage collection
of each extra thread per process: for 128 samples on 64 cores it starts 8
workers of 8 threads. On Julia 1.12.0 to 1.12.4, whose multi-threaded processes
can stall in garbage collection (JuliaLang/julia#59861), the pool is
single-thread workers, one per core, with several threads per worker only when
memory limits the number of processes. The workers then join the same queue, and the pool is
kept only if the campaign runs faster with it. A short campaign therefore never pays for a
pool, and a pool already running from an earlier campaign is used at once.
Nothing needs configuring:

```julia
using SpaceAGORA

run_simulation(args)

result = run_constellation_ensemble(args; return_solution=true)

result = run_monte_carlo(1:100) do seed
    run_simulation(make_config_for_seed(seed))
end
```

In this fragment `args` is your configuration and `make_config_for_seed` is
your own function.

Requirements and behavior:

- Start Julia with threads, for example `julia --threads=auto`. With a single
  thread a campaign can only use process workers, and says so once.
- A single run may use fewer threads than you gave Julia: a solve that takes more
  than a few seconds tries thread counts while it runs and keeps the fastest.
  The search costs up to a few percent of the solve and does not change results.
- Give Julia one collector thread for every eight threads, and never fewer than
  two: `julia --threads=64 --gcthreads=8`, or `julia --threads=8 --gcthreads=2`.
  Julia's own default is one collector thread per compute thread, which slows
  runs that allocate a lot on many threads. SpaceAGORA cannot change this once
  Julia is running.
- The policy's decisions apply only for the duration of the call. Nothing is
  left in the process environment afterwards, also when the run throws or when
  several runs overlap on different tasks.
- `run_monte_carlo` does not send samples to process workers unless you
  describe the workload with `route_features`. A process worker is a separate
  Julia process: a function defined in your script, anything it reaches in your
  script's `Main`, and SPICE kernels you furnished yourself exist there only if
  you load them there, so pass `route_features` only once the workers are
  prepared. A constellation ensemble derives its features from its
  configuration and can use process workers. A configuration that holds types
  or functions defined in your script needs the same preparation, or a fixed
  worker count through `MonteCarloSpec(threads=N)`.
- A run or campaign started inside another campaign's worker keeps the
  enclosing campaign's thread budget rather than claiming the whole machine
  again.
- The machine limits are the only environment controls:
  `SPACEAGORA_CORE_BUDGET` caps the cores the policy may use, and
  `SPACEAGORA_MEMORY_BUDGET_GB` the memory it assumes. Set them on a shared
  node or inside a container that reports more than you were given.

Settings from earlier releases are ignored. `SolverConfig(parallel=)`,
`run_monte_carlo(...; parallel=, threads=)`,
`run_constellation_ensemble(...; threads=)` and the removed
`SPACEAGORA_*` parallelism variables (`SPACEAGORA_PARALLEL_PROFILE`, the
`*_PARALLEL` surface modes, the predictive-planner and route variables, the
minimum thread budgets, and the GRAM pool thresholds) still run, but warn once per process, naming each, and
have no effect. To compare against exactly serial execution, run with
`julia --threads=1`.

Parallel runs are not bit-for-bit reproducible across thread counts in every
configuration. Validate a study against a single-thread run before relying on
it.

## Monte Carlo campaigns

Use `run_monte_carlo` to run many independent simulations from an example
script or a study without writing your own orchestration. The runner
parallelizes across samples: each worker task calls your function with one
seed. By default the planner chooses (above); this section describes a fixed
worker count instead, given through `MonteCarloSpec`.

Start Julia with the number of threads you want available:

```bash
julia --project=examples --threads=8 examples/AGORA_Earth_MonteCarlo.jl
```

Then pin the campaign runner to that thread count or fewer. As above,
`make_config_for_seed` stands for your own function:

```julia
using SpaceAGORA

spec = MonteCarloSpec(seeds=1:100, threads=8)
result = run_monte_carlo(spec) do seed
    args = make_config_for_seed(seed)
    sol = run_simulation(args; return_solution=true)
    (seed=seed, retcode=sol.retcode, final_state=sol.u[end])
end

println("successful samples: $(length(result.successful))")
println("failed samples: $(length(result.failed))")
```

`threads` does not create Julia threads at runtime. If the spec asks for
more Monte Carlo threads than Julia was started with, the runner throws an
`ArgumentError` that says how many threads are available.

A spec can also carry the failure policy:

```julia
spec = MonteCarloSpec(seeds=1001:1100, threads=8, fail_fast=false)

result = run_monte_carlo(spec) do seed
    args = make_config_for_seed(seed)
    run_simulation(args)
end
```

The result keeps every sample's return value until the campaign ends, so a
sample function should return a small summary rather than the whole
`run_simulation` result, which holds that sample's solution history. To keep
only the end state, call `run_simulation(args; return_solution=true,
save_trajectory=false)`.

By default, failed samples are collected in `result.failed` and do not stop
the rest of the campaign. Set `fail_fast=true` to have the runner rethrow the
first failure instead.

### Cores the process pool may use

When a campaign uses worker processes, the pool may use every usable physical
core, whatever `--threads` says: Julia's thread count sizes the coordinator, not
the pool. The usable cores are the machine's cores less those the process's
affinity mask or its cgroup quota excludes. A campaign that is about to use more
cores than Julia has threads logs one line (an `@info`, silenced like any other
log message) with the core count. To keep a campaign to fewer cores, set
`SPACEAGORA_PERF_PROCS` to the number you want, start Julia under `taskset`, or
run it in a cgroup with a CPU quota.

### Process-backend outer parallelism

When a campaign starts the process pool, or when you want to control it
directly, campaigns dispatch to `SpaceAGORA.ParallelProcess`, a small worker
pool built on `Distributed`:

```julia
pool = campaign_process_pool()
worker_ids = ensure_process_workers!(pool, 8)
```

- `campaign_process_pool()` returns the process-global `ProcessPool` that
  parallel campaigns share. Reusing it means each worker is started and
  bootstrapped once per session rather than once per call.
- `ensure_process_workers!(pool, n; threads_per_worker=nothing, warmup_fn=nothing)` grows the pool to at
  least `n` workers, starting only the shortfall with `addprocs`. It loads
  `SpaceAGORA`, `GRAMSuite` (when it can) and the default SPICE kernel set on
  each new worker, and returns the current worker ids. `warmup_fn` is a
  zero-argument closure that mirrors the real per-sample call; the pool runs
  it on each new worker before the first real dispatch, so that compilation
  and initialization for that call happen there. How much it covers depends on
  the workload, the argument types, the Julia environment and the cache state,
  so later calls can still compile.
  Calling it, or `adopt_process_workers!`, marks the pool as sized by you: the
  campaign router then uses exactly those workers and never adds more, since
  the workers it would add lack whatever you loaded on yours. Leave the pool
  alone and the router grows it to what a campaign can use.
- `shutdown_process_pool!(pool)` removes every worker with `rmprocs` and
  clears the pool. It is mainly useful in tests: campaign code leaves the
  process-global pool running between calls on purpose.

Each process worker is started with `--threads=1` unless the pool was grown
with `threads_per_worker=T`, so it does not share the coordinator's Julia
thread pool, and thread-based parallelism inside a worker's own
`run_simulation` call does not depend on how many process workers are active.
Each worker also gets `--gcthreads=max(2, T ÷ 8)`, so its collector threads are
one eighth of its compute threads and never fewer than two. If you set
`JULIA_NUM_GC_THREADS` in the environment, SpaceAGORA passes no `--gcthreads`
flag and your value applies to every worker.
With `T > 1` (a processes-by-threads hybrid) every worker runs up to `T`
samples of a campaign at once, one per thread. The router never sets `T`: a
caller pre-starts the pool, for example
`ensure_process_workers!(campaign_process_pool(), 16; threads_per_worker=4)`,
and later calls without the keyword keep that value. A pool has one thread
count; asking for a different one on a non-empty pool is an `ArgumentError`
until `shutdown_process_pool!`. A campaign that uses a non-default SPICE kernel
directory, or a mission around another body whose kernels are not in the
default set, must furnish its own kernels on the pool's workers before
dispatching, for example with `remotecall_wait` on the ids that
`ensure_process_workers!` returns.

### Starting the pool early

A cold campaign starts its worker pool inside `run_monte_carlo`, and each
worker then compiles its first sample. Do not warm the coordinator up with a
solve of its own before such a campaign: when the router starts a pool it runs
no samples on the coordinator while the pool starts or once the pool fills the
cores, so a warm-up only adds serial time before the call. For the same reason,
start a campaign that runs on the pool (native GRAM point density) with
`julia -t 1`: a coordinator with idle threads still slows its pool's start (on a
64-core machine, 128 Mars samples took 223.7 s end to end at `-t 64` and 221.7 s
at `-t 1`, against 220.8 s for a hand-set pool of 8 workers of 8 threads). A
campaign that runs on threads (analytic density) still wants `-t` set to the
cores. A script that does
other setup first (building the scenario) can also hide the pool's start by
starting it at the top, with the same description of the campaign it will pass
to `run_monte_carlo`:

```julia
features = SpaceAGORA.SimulationCampaigns.campaign_route_features(samples=length(seeds), n_sats=8)
start_campaign_pool(features; warmup=() -> sample(first(seeds)))  # returns at once
# ... build the scenario ...
run_monte_carlo(sample, seeds; route_features=features)           # finds the pool warm
```

The call is optional: without it, or when it returns `nothing` (the campaign
would run on threads, or the pool already exists), `run_monte_carlo` behaves as
before. A warm pool the call started runs beside the coordinator's own samples, as a
pool that joins a running campaign does. The pool stays the router's. `warmup` takes the place of
[`PROCESS_WARMUP`](@ref), which a background start cannot see.

### GRAM atmosphere models in threaded campaigns

By default SpaceAGORA serializes native GRAM calls on each model instance
only, so threaded Monte Carlo samples that build their own
`GRAMAtmosphereModel` (or receive their own `deepcopy`) are not held behind one
lock. This rests on the same premise as the isolated-pool batch path
(`SPACEAGORA_GRAM_ISOLATED_POOL`): distinct GRAM model instances may run
concurrently as long as each single instance is serialized. An instance's first
update, which runs GRAM's one-time initialization, still takes the process-wide
lock. To serialize every native call through that one lock instead, set:

```bash
export SPACEAGORA_GRAM_LOCK_SCOPE=global
```

With per-instance locks the campaign router no longer forces native GRAM
campaigns onto processes when the library allows concurrent instances; it
chooses between threads and processes like any other Monte Carlo workload.
`SPACEAGORA_GRAM_LOCK_SCOPE=global` restores the process-only route.

Process-based campaigns (separate workers started with
`addprocs`) each have their own lock and are unaffected.

GRAM's epoch-level ephemeris (solar longitude, subsolar point, orbital radius)
for Earth, Mars and Venus is answered from a table sampled from SPICE every
1800 s and interpolated, so a query takes no SPICE lock once its span is built.
The values differ from the exact SPICE ones by up to about 3e-9 deg (subsolar
longitude, which is SPICE's own epoch rounding) and by less in the other
quantities. A start epoch whose estimated error is above the target, or whose
kernel coverage ends within the table's nodes, uses the exact path.
`SPACEAGORA_GRAM_EPHEMERIS_TABLE=off` selects the exact path, as does
`SPACEAGORA_GRAM_EPHEMERIS_CACHE=off`, which also disables the one-entry cache.

### Automatic native GRAM pooling and wind histories

The density callback's isolated pool, which spreads native GRAM queries across
separate model instances, is a candidate under `auto` only when Julia has more
than one thread and one callback batch holds at least two native-GRAM queries.
The run then times the locked route and the pool on real batches (three each,
per power-of-two batch size) and keeps the pool only if its median is at least
10% faster; its width is the callback's thread allotment. When a batch requests winds,
automatic selection also requires nominal winds. The GRAM wrapper's wind mode
(`SPACEAGORA_GRAM_WIND_MODE`) defaults to `auto`, which resolves to nominal
winds. `perturbed` winds depend on each model instance's query history, so
such batches keep the locked route, including look-ahead cache sampling.
Density-only queries (`wind=false`,
including every query of a run with `EnvironmentModel.wind = false`) stay
eligible.

Setting `SPACEAGORA_GRAM_ISOLATED_POOL=on` explicitly allows separate
stochastic histories. With perturbed winds it can change wind diagnostics and
trajectories as the pool width or the thread count changes. Routing never
switches the requested wind mode or seed to run faster.

### Real GRAM without the vacuum-predicted cache

`SPACEAGORA_VACUUM_GRAM_CACHE`, off by default, answers density queries from
splines of log density and temperature fitted along a predicted drag-free
(two-body plus J2) trajectory, and rebuilds them when the actual trajectory
strays from the prediction. Its knot count, look-ahead and deviation threshold
are `SPACEAGORA_VACUUM_GRAM_CACHE_NPOINTS` (default 20),
`SPACEAGORA_VACUUM_GRAM_CACHE_HORIZON_S` (default 600 s) and
`SPACEAGORA_VACUUM_GRAM_CACHE_DEVIATION_M` (default 5000 m). It supports
per-satellite GRAM queries at constellation scale. Without the freeze below
(`SPACEAGORA_DENSITY_FREEZE_PER_STEP=0`), the dynamics query native GRAM at every stage, about seven times per accepted step
with the default explicit solver, and native GRAM then dominates the run.

`SPACEAGORA_DENSITY_FREEZE_PER_STEP` freezes native point GRAM
(`GRAMAtmosphereModel`) to one sample per accepted step by default and keeps
per-stage sampling for every other model. On the full Mars Odyssey MarsGRAM reconstruction, freezing cut native
GRAM calls 6.0x and wall time 3.1x, while apoapsis and periapsis RMSE moved by
0.04 km or less; in a 1200 s LEO constellation it moved final positions by at
most 4 cm. For Venus-GRAM the freeze is also needed for a well-posed
right-hand side: its mean density depends on the previous query position (up
to 45% at the measured point, nominal winds), so per-stage results would
depend on the order the stages were queried in. Set `0` or `off` to return to
per-stage sampling. Set `auto` to freeze only when the run's density model has
history-dependent winds (with `environment_model.wind` true) or a
history-dependent mean. Set `1` or `on` to freeze every density model,
including analytic ones. Perturbed GRAM winds are frozen with the rest of the
native sample; with per-stage sampling they make the right-hand side depend on
how often it was evaluated, and the adaptive solver collapses its step size.

The isolated GRAM pool does not serve Venus-GRAM, for the same reason: each
worker instance keeps its own previous position. Automatic routing keeps the
locked route, and `SPACEAGORA_GRAM_ISOLATED_POOL=on` is an error for Venus.

Separate native instances may run concurrently only if the GRAM library is safe
for it. Stock Mars-GRAM is not: it calls CSPICE on every update, and a second
thread aborts the process. A library built from the GRAM 2.2.0 sources that
`GRAMSuite.jl` targets reports `gram_thread_safe_instances`, and SpaceAGORA
then pools Mars like the other planets. Without that report, Mars keeps the
process-wide lock, and `SPACEAGORA_GRAM_ISOLATED_POOL=on` warns once and
declines. `SPACEAGORA_GRAM_MARS_THREAD_SAFE_LIB=1` asserts that the library is
safe, which is normally unnecessary. Setting it with a stock library is unsafe:
it can abort the process.

Under explicit `auto`, a `GRAMAtmosphereModelSurrogate` counts as native GRAM
only when it has a configured `point_fallback_below_m`, below which it queries
native GRAM point by point. The default Earth, Mars and Venus surrogates have
none, so a surrogate run answered from its grid keeps per-stage sampling and a
threaded density callback. A query outside the grid, which falls back to
native GRAM on a path that warns once, does not change that.

```bash
# Explicitly choose frozen sampling for history-dependent winds.
export SPACEAGORA_DENSITY_FREEZE_PER_STEP=auto
```

`run_simulation` runs a density callback once per accepted solver step. With
freezing enabled, the right-hand side uses that sample at every stage of the
step instead of requesting atmosphere values at each stage time.

Holding an atmosphere sample over a step adds a numerical approximation. The
adaptive solver's local error estimate does not measure that sampling error,
so tightening the tolerances alone does not establish accuracy. Check the
outputs your application needs while reducing the step-size limits.

`dt_max_atmosphere` applies from the start whenever any active spacecraft is
inside `EnvironmentModel.EI`, and stays in force until every active spacecraft
is outside. Outside that boundary, `dt_max_orbit` sets the maximum step. A
frozen sample is still held outside the boundary, so refining only the
atmospheric cap can leave an error contribution from the orbital cap. Check
the actual step sizes and refine both limits when needed.

With nominal winds, a per-stage reference and step refinement can separate
the hold approximation from integration error. With perturbed winds, changing
the number or order of native queries changes the random-wind sequence, even
at the same seed, so a same-seed comparison of frozen and per-stage sampling
includes both effects, and the spread between a few seeds is not an accuracy
acceptance limit. Establish application-specific limits on position,
velocity, apsides and thermal outputs before accepting a sampling policy; a
check made for one mission configuration or phase policy does not establish
limits for another.

Native GRAM runs freeze by default, so their trajectories and thermal outputs
differ slightly from per-stage sampling, even at the same seed. Set
`SPACEAGORA_DENSITY_FREEZE_PER_STEP=0` to return to per-stage sampling.

A freeze in effect takes precedence over the vacuum-predicted cache
(`SPACEAGORA_VACUUM_GRAM_CACHE=1`): the right-hand side then reads the
once-per-step sample rather than interpolating the look-ahead spline at every
stage, and only the per-step density callback can consult or rebuild the
spline. This is deliberate. A cache rebuild is a burst of native queries, and
rebuilds issued from threaded right-hand-side stages would advance GRAM's
perturbed-wind walk in thread-scheduling order. Under explicit `auto` this
applies only to runs whose winds are history-dependent (below); with nominal
winds, or with `0`, the right-hand side interpolates the spline at each stage.

### Reproducible perturbed winds

GRAM's perturbed winds are a correlated random walk that advances on every
native query of an atmosphere instance, so the winds a query returns depend on
every earlier query on that instance. Initialization and the explicit
sampling choice affect reproducibility:

- A run with history-dependent winds reseeds its GRAM models (the configured
  model, per-satellite instances and isolated-pool instances) with their
  configured `seed` immediately before the solve, after every pre-solve probe
  (right-hand-side calibration and contention probe), and clears the GRAM track and look-ahead caches. Reseeding
  puts native GRAM back into its first-update state, whose one-time
  initialization is not safe to run concurrently on several instances, so
  each reseeded model is then warmed with one serial query before the solve
  starts. This removes the dependence on earlier probes and previous runs, but
  does not by itself fix a query order that changes with thread scheduling.
  Runs without history-dependent winds are not reseeded.
- With history-dependent winds, the per-step density callback evaluates the
  spacecraft serially, in index order, whatever the run's parallel policy
  chooses. Freezing (the default for native GRAM) also makes that callback
  supply the dynamics' native atmosphere samples, so per-stage right-hand-side
  queries, which would otherwise advance the walk in thread-scheduling order
  and in a number that depends on the solver route, read that sample instead.
  The results are then independent of the thread count.
- Native Earth-GRAM loads part of its wind-variability tables lazily and reads
  them before loading them on the first atmosphere update in a process. The
  GRAMSuite extension therefore loads them once per process before any model
  is used.

Per-stage sampling (`SPACEAGORA_DENSITY_FREEZE_PER_STEP=0`, or any model other
than native GRAM) keeps the dependence on query history and thread scheduling
for perturbed winds. The repository's thread-count reproducibility tests cover
only the frozen route. Custom guidance
or control code that issues additional native queries must preserve their
order too; thread safety alone does not make the winds reproducible.

## Constellation ensembles

For multi-satellite configurations whose members do not interact (no
inter-satellite links, no coordinated GNC), `run_constellation_ensemble`
splits the constellation into independent single-satellite propagations and
runs them in parallel across satellites, as a Monte Carlo campaign runs its
samples:

```julia
result = run_constellation_ensemble(args; return_solution=true)
solutions = [s.value for s in result.successful]
```

Compared with propagating the constellation as one coupled state vector, each
satellite goes to a worker once for its whole propagation, instead of the
satellites being dispatched across threads at every time step, and each
satellite keeps its own adaptive step size instead of following the smallest
step of the whole constellation.

On the `:process` outer route each member runs in a worker process with its
own environment variables, GRAM lock and thread pool, so members share no
process-global state. The planner can pick
`:process` itself and start a `Distributed` worker pool with
`ensure_process_workers!`; no manual `addprocs` call or cluster setup is
needed for this path. See
[Process-backend outer parallelism](#Process-backend-outer-parallelism)
above. Multi-node and scheduler launches for benchmark and study scripts are
a separate path with explicit `addprocs`; see
[Distributed and HPC](../distributed_hpc.md).

The runner refuses a configuration with interlinks, with externally
propagated spacecraft, or with configuration-level guidance, navigation or
control effectors, because effectors that coordinate satellites cannot act
across ensemble members. If every configuration-level effector acts on each
satellite on its own (`spacecraft_scope` `AllSpacecraft()`), opt in with
`allow_gnc_effectors=true`; GNC for one satellite is declared on its
`SpacecraftModel` and needs no flag. A dynamic effector bound to one
spacecraft by its run position, such as `ReactionWheelMomentumModel`, is
refused as well, because every member runs its spacecraft alone at position 1.
Keep the single `run_simulation` path for coupled constellations (RPO,
formation control).

## Optional native GRAM density workers

`SPACEAGORA_GRAM_PROCESS_POOL` defaults to `auto`: a run starts a separate pool
of density worker processes only when its projected remaining native GRAM time
is at least three times the pool's startup (about `9 + 1.15 W` seconds for `W`
workers on the 64-thread workstation where it was measured). The pool starts in
the background, the run continues meanwhile, and the pool is kept only if it
times at least 10% faster than the in-process route. Short runs never start it.
`on` uses it from the first batch; `off` never.
`SPACEAGORA_GRAM_PROCESS_POOL_WORKERS` defaults to half the logical CPU count,
with a minimum of one; set it explicitly to control memory use and the number
of processes. This service does not apply to surrogate models, and it declines
work inside an outer parallel run.

Each worker process owns its own native GRAM instance, so the wind-history
rule of the in-process isolated pool
([Automatic native GRAM pooling and wind histories](#Automatic-native-GRAM-pooling-and-wind-histories))
applies here too. Under `auto`, a run that requests winds while they depend on
query history (the pinned wrapper's default perturbed mode) keeps local
evaluation; runs with `EnvironmentModel.wind = false` or
`SPACEAGORA_GRAM_WIND_MODE=nominal` stay eligible. `on` is an explicit opt-in
to separate stochastic histories: with perturbed winds it changes the winds,
and so the trajectory, relative to local evaluation, and the result can
depend on the worker count.

Workers rebuild the model from its saved constructor settings, including the
epoch and the resolved data paths, and reuse a model only while that recipe
matches. Each batch carries the recipe, so overlapping requests use the right
configuration. Workers whose model setup fails are excluded, and the remaining
workers can still serve the batch. If no worker is usable or a query fails,
the batch falls back to local evaluation. A model wrapped directly from a
native core has no saved recipe and uses local evaluation without starting
density workers. A failed replacement clears the worker's cache, so the next
valid request rebuilds its native model.

GRAM construction does not transfer the coordinator's SPICE kernel pool. The
process bootstrap loads the default Earth kernels; missions around other
bodies, or custom kernel sets, need the caller to furnish the kernels on the
density workers before dispatch, and unavailable ephemerides cause local
fallback. A recipe whose worker setup or batch fails is remembered for the
rest of the session, and later batches with the same settings fall back
locally at once, without rebuilding native models on every worker. Recovery
is explicit: change the configuration (a different recipe is tried again),
call `SpaceAGORA.ParallelProcess.clear_density_service_failures!()` after
correcting the worker setup, or restart the pool with
`SpaceAGORA.ParallelProcess.shutdown_density_workers!()`, which also forgets
remembered failures. `SpaceAGORA.ParallelProcess.density_service_failures()`
lists them.

The workers reproduce the construction settings, not a random stream that has
already advanced or manual changes to a native handle. Runtime environment
settings such as `SPACEAGORA_GRAM_WIND_MODE` are not part of the recipe: set
them before the workers start. Identical recipes can share worker state
across requests; this pool does not isolate stochastic streams by
simulation. Compare your results against local evaluation before using it
for a study. Per-satellite model instances and stateful interpolation caches
keep their existing exclusions.

## When not to use parallelism

- **Debugging**: start Julia with `--threads=1` to rule out concurrency as a
  source of non-determinism.
- **Single-satellite no-GRAM runs**: a simple orbit-only scenario has little
  work for inner parallelism to split. Start serial and compare.
- **Correctness validation**: run the same scenario with `--threads=1` and
  with more threads before relying on the parallel result.

## HPC and process worker setup

For multi-node or process-worker execution, see
[Distributed and HPC](../distributed_hpc.md) for the `SPACEAGORA_PERF_PROCS`,
`SPACEAGORA_PERF_WORKER_PROJECT` and `SPACEAGORA_PERF_MACHINE_LABEL`
environment variables.

## Internal and benchmark controls

The planner's routes are forced only through an internal scoped plan
(`SpaceAGORA.ParallelProfiles.with_forced_plan`), used by tests and the
benchmark harness; there are no environment variables for it. It is not a
supported interface and may change without notice. It is documented for
contributors in the repository, in `docs/contributing/parallel_internals.md`.
