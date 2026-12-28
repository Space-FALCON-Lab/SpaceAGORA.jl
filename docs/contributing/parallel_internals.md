# Parallel runtime internals

This page documents the machinery behind the default parallel policy: the
routing and policy settings and the scoped plan that pins them. They are kept
for the paper benchmark harness, which needs fixed routes to reproduce its
measurements, and for diagnosing performance. None of it is a supported
interface, and it may change without notice; users should start from
[Parallel Execution](../src/user/parallel_execution.md). The routing functions
are not exported; reach them as `SpaceAGORA.ParallelProfiles.<name>`.

## Runtime controls

Parallel execution is the default and there is no flag. The runtime decides
along these axes, and each can be pinned only by a forced plan
(`ParallelProfiles.with_forced_plan`), never by an environment variable:

| Axis | Forced-plan field | Purpose |
|---|---|---|
| Outer route | `campaign` | Whether campaign or constellation work runs serially, on Julia threads, or on process workers |
| Callback and effector modes | `density`, `control`, `thermal`, `multibody`, `effector`, `rhs_batch` (`:off`, `:auto`, `:on`) | Inner parallelism of the density, control and thermal callbacks, the multibody work, the dynamic effectors and the batched RHS terms |
| RHS execution mode | `rhs_mode`, `rhs_width` | The dominant threading strategy of the right-hand side and its width |
| Inner scheduler | `scheduler` (`:static`, `:dynamic`) | Fixed worker assignment or dynamic work stealing |
| Adaptive policy | `adaptive` | `false` turns off the measured adjustment of worker counts and route choices |
| Enclosing split | `outer_active` | Pretend the run sits inside an outer split |
| GRAM route, trial, machine | `gram_route`, `trial`, `cores`, `memory_gb` | The GRAM route, the pre-solve trial on or off, and a pretend machine |

`ParallelProfiles.serial_plan()` returns the exactly serial plan: serial RHS,
width one, every inner mode off, the adaptive policy and the pre-solve trial
off. It is the harness's `serial` mode, and the baseline the default policy is
compared against.

Two environment variables bound the policy, because they describe the machine
and not a route: `SPACEAGORA_CORE_BUDGET` and `SPACEAGORA_MEMORY_BUDGET_GB`.
The other `SPACEAGORA_*` parallelism variables of earlier releases
(`SPACEAGORA_PARALLEL_PROFILE`, the `*_PARALLEL` surface modes,
`SPACEAGORA_RHS_EXECUTION_MODE`, `SPACEAGORA_PARALLEL_POLICY_*`, the
`SPACEAGORA_PREDICTIVE_*` tuning, the outer-route, regret and GRAM pool
threshold variables) are removed. They warn once per process, naming each, and
are ignored; the list is in `routing/removed_settings.jl`.

## How a run is told what to do

Parallelism decisions travel in the run, not in the process environment:

- With nothing forced, every inner mode is `auto`, the adaptive policy is on,
  the inner scheduler is `static` and no outer split is assumed, whatever the
  shell exported.
- A campaign that runs samples side by side declares an outer split to them
  (`ParallelProfiles.with_outer_split`): each sample sees an active split and
  an inner thread budget of at most its share of the thread pool. A process
  worker, and any run inside a split, counts as inside an outer split
  (`ParallelProfiles.inside_outer_split`).
- The benchmark harness and tests force a plan with
  `ParallelProfiles.with_forced_plan`. The plan is inherited by the tasks the
  run spawns and is gone when the run returns. The harness's static baselines
  (`outer_threads`, `outer_process`, `inner_only`, `outer_inner_static`) run
  the default RHS plan with the adaptive policy and the trial forced off.

`R4`, `R5` and `R6`, the earlier adaptive generations (the outer-route bandit,
persistent hints with a measured-reward width chooser, and the V2 switch on
top of them), were removed together with those layers, and the named profiles
`R1` to `R3` with the environment overlay that carried them. Measurements
recorded under them stay valid as history but cannot be reproduced from this
source.

The spin barrier covers every RHS region. `SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER`
(the name predates this) forces the arm `on` or `off`; under `auto` each solve's
`SpinBarrierTuner` compares the two. With the arm on, `_rhs_foreach_worker`
sends the aero and harmonics pre-passes, the reduction, the effector queue, the
atmosphere sampling and the assembly to the one spin pool (keyed
`:rhs_harmonics_batch`) instead of the channel pool, so no region pays the
channel wake-up. The solve's callback regions (thermal, density, control) and
the GRAM batch follow the same arm through `_callback_foreach`, so one solve
never mixes the pools. A region body must never open another region: the spin
dispatch holds the pool's run lock while its workers run. For that reason the
GRAM track-cache refresh, which runs inside the per-satellite density region,
stays on the channel pool.

Under `auto` a solve starts on the arm the previous auto solve in the process
ended on (the first starts off), and the probe still corrects a wrong start.

An auto solve with nothing carried over takes a quick look before the full probe: a
few calls with the barrier off, then the barrier on. The barrier loses early
when even its fastest call is slower, and wins once a full span of calls beats
the barrier-off reference by 5%. If neither happens, the full probe decides.

#### The route and thread count of a solve

A solve that has the process to itself searches its RHS route and its thread
count while it runs (`policy/solve_width.jl` decides, `engine/solve_width.jl`
times the accepted steps and applies the choice). It starts on the rules' plan
at the full budget. Each block of about 40 ms runs one arm, a route with a
thread count, and blocks alternate between the best arm so far and a
challenger. Step times are compared only between steps of the same kind (the
same callback regions and number of force evaluations). The counts are the
budget, its halvings down to 1 and their midpoints. The search tries no new
arm once its estimated loss reaches 1% of the projected solve, and then it
stays only on an arm in at least four comparisons. A solve shorter than about
5 s cannot afford a try and keeps the starting plan. Nothing is stored for the
next solve.

The choice moves work between threads and leaves the arithmetic alone, so the
final state is bit for bit the same whatever the search picks.
`solve_width_tests.jl` (gravity and drag) and `interlink_tests.jl` (harmonics,
third bodies, solar radiation pressure and laser links) check this on solves that
change route and thread count on the way. Everything that reads
`effective_inner_thread_budget` follows the chosen count. A callback region's
width trial and the GRAM route trial carry on from the trial of another count
instead of starting again.

The search is off, and the pre-solve calibration below runs instead, when:

- the budget is fixed: a forced plan with a width, or
  `SPACEAGORA_INNER_THREAD_BUDGET` above 0;
- the solve is a sample of a threaded campaign, or another solve is running in
  the process;
- the run has a contact runtime;
- `SPACEAGORA_SOLVE_WIDTH_TRIAL=0`.

Three settings exist for benchmarks. `SPACEAGORA_SOLVE_WIDTH_FORCE=8` holds 8
threads for the whole solve, and a list such as `16,2/8` cycles through arms
(`route/count`). `SPACEAGORA_SOLVE_WIDTH_LOG=path` writes one line per accepted
step. `SPACEAGORA_REGION_WIDTH_TRACE=1` prints the arms a solve tried and the
one it ended on. `SpaceAGORA.reset_policy_memory!()` makes the next solve in a
process start with nothing learned, so that a benchmark can compile in one
solve and time a first solve in the next. It deletes the calibration store only
when `SPACEAGORA_RHS_CALIBRATION_PATH` names one; the default store stays, with a
warning.

The search's constants were chosen by replaying logged step times
(`SPACEAGORA_SOLVE_WIDTH_LOG`) of laser-linked, Mars and 4096-spacecraft solves
through `SolveWidthTrial`. That replay harness (`bench.jl`) and its logs are not in
this repository. `solve_width_tests.jl` drives the search the same way, with
made-up step times.

First solves against the best thread count held fixed, on one 64-core machine
with 64 threads, December 2026:

| Workload | Solves per arm | Search, mean | Best fixed count, mean | Behind |
| --- | --- | --- | --- | --- |
| Mars mixed-regime constellation | 8 | 86.14 s | 85.90 s (48 threads) | 0.28% |
| The same with a faster guidance package | 9 and 12 | 75.60 s | 75.14 s (56 threads) | 0.61% |
| Laser-linked constellation | 12 | 31.78 s | 31.06 s (8 threads) | 2.3% |
| Laser-linked, flight four times longer | 6 | 122.08 s | 121.10 s (8 threads) | 0.8% |

The laser-linked searches cost 0.73 s on the short flight and 0.98 s on the
long one, so most of the cost is paid once per solve. One of the eight
searches in the first row ended on 32 threads and took 87.64 s. The nine in the
second row all ended on 48.

#### Pre-solve calibration

Where the search is off, pre-solve RHS plan calibration runs, unless
`SPACEAGORA_RHS_CALIBRATE=off`, on every run with more than one inner thread,
some dynamic effectors and at least two active spacecraft
(`_calibrate_rhs_plan_if_needed!` in `engine/rhs_calibration.jl`), and reuses
a cached result when one exists. The sweep ranks candidate plans by successive
halving, then compares the winner with the runtime heuristic in ABBA-ordered
pairs of blocks (`ParallelCost.paired_ci_compare`). It pins the winner only
when the sign-test confidence interval for the log cost ratio lies wholly
below zero, so a pinned plan is slower than the heuristic with probability at
most 5%, and it spends at most 5% of the solve's estimated cost on the
comparison. A comparison that does not decide keeps the heuristic.

### The default policy

The default policy includes the V2 behaviours below; the harness's static modes
force `adaptive=false`, so a paired comparison of `outer_inner_static` against
`predictive` includes them. Under it:

- A Monte Carlo campaign defaults to the outer route that finishes it in fewer
  rounds of concurrent samples. The process route counts its affordable
  workers plus the coordinator's spare threads, which it also fills with
  samples (mixed dispatch, which a forced `adaptive=false` turns off); the threads route counts the thread budget. `SPACEAGORA_PERF_PROCS`
  caps the pool. A campaign too small to amortize a dispatch round stays on
  threads, and native GRAM point density takes the process route, as it does
  without the switch.
- The process pool is sized by memory as well as cores. Each worker is
  charged the coordinator's own resident set (never under 2 GiB) plus a
  per-spacecraft term for native GRAM (2 MiB by default, nothing for the
  offline surrogate), against the machine's memory or its cgroup limit, less
  a reserve and less what the coordinator already holds. The process route is
  offered only when at least two workers fit. `SPACEAGORA_MEMORY_BUDGET_GB`,
  `SPACEAGORA_PERF_WORKER_MEMORY_GB` and `SPACEAGORA_GRAM_SAT_MEMORY_MB`
  override the three terms. The per-spacecraft default comes from short
  missions that did not return their solutions
  ([GRAM memory footprint](../architecture/gram_memory_footprint.md)); for
  longer missions, denser saving or samples that return their solutions it
  can be too low, so on a tight memory budget measure a worker and set the
  overrides.
- A cached "the heuristic won" verdict from RHS plan calibration is honoured
  on long solves instead of re-running the sweep in every process.
- Callback and effector widths take the static `min(items, budget)`, and an
  inner split nested under an outer split is declined when its budget cannot
  cover the items. The density callback also gets a short pre-solve width
  sweep, and a narrower width is pinned only if the same paired
  confidence-interval comparison shows it faster than the static one.
- The coordinator collects garbage before dispatching a campaign, so a
  threaded campaign's heap does not stall the next campaign's process
  dispatch.

Whether these are faster than the static modes depend on the workload, the
launch configuration and the machine; the lab's recorded comparisons include
slower cases as well as faster ones. Compare the routes for your workload and
machine with `scripts/calibration/paired_profile_probe.jl` and
`scripts/calibration/paired_campaign_probe.jl --src-runner --profile=full`,
and keep the source revision, configuration, calibration state, the cold or
warm distinction and the run records with any timing you report. Use paired
measurements and their observed spread rather than a single number.

### Threads first, a process pool when it earns its startup

A parallel campaign runs a campaign's first wave of samples on this process's threads, one
sample per thread. The process pool starts, in the background, once the threaded
time spent by campaigns that could have used it since it last started reaches
one startup price: earlier campaigns, this one so far, and its queued samples at
the rate the first wave measured. Against the best plan in hindsight this costs
at most twice, whatever the pool's speed turns out to be. The count runs across
campaigns within one Julia process, so a run of short campaigns buys a pool for
the later ones; it is not persisted between runs. The pool's workers then join
the same queue. After every worker has finished a sample, the mixed rate over
one more round is compared with the threads-only rate, and the pool is withdrawn
if it is more than 10% slower. Nothing is calibrated per machine. The dispatcher
is `src/orchestration/simulation/campaigns/earned_dispatch.jl`.

## Pinning a route for validation

The remaining controls are read when `run_simulation` starts. To force an
exactly serial baseline for validation, run under the serial plan:

```julia
using SpaceAGORA
SpaceAGORA.ParallelProfiles.with_forced_plan(; SpaceAGORA.ParallelProfiles.serial_plan()...) do
    run_simulation(args)
end
```

In automatic mode the effector loop runs serially while at most one satellite
is active, which avoids per-step task overhead. Threaded and serial evaluation
give bit-identical results, also between RHS execution routes: the flat
constellation route evaluates its batched terms with the arithmetic of the
per-satellite kernels, keeps each effector's contribution apart and sums them in
effector order, as the serial loop does.

To run several scenarios with different settings in one process, scope the
variables that remain with `withenv`. The parallelism and cache settings are
read once, when `run_simulation` starts, into a run-scoped snapshot (together
with any active `SimulationEngineConfig` overrides), so the right-hand side and
the callbacks never read `ENV` during integration. Wrap the whole
`run_simulation` call in `withenv`; changing a variable while a run is in flight
does not affect that run.

Per-step solution storage is kept only when something reads the trajectory:
`return_solution=true`, or the gravity-backbone split mode. Otherwise the
solver runs with `save_everystep=false` and `save_on=false` and keeps only the
endpoints. Writing results does not need it, because the results come from
the run's saving callback. Skipping the storage reduces memory use; how much
depends on the workload. Explicit `SPACEAGORA_SOLVER_SAVE_EVERYSTEP` and
`SPACEAGORA_SOLVER_SAVE_ON` values override this default in either
direction. With storage on, a run holds one copy of the state (plus the
interpolant stages) per accepted step, and the before and after saves of
continuous events; the per-step housekeeping callbacks (planet frame, density
and thermal samples, quaternion projection) add no saves of their own.

## Adaptive campaign routing

The campaign runners use the dispatcher described above by default; a fixed
width is available through `MonteCarloSpec(threads=N)`. In the fragment below,
`make_config_for_seed` and `args` stand for your own configuration code:

```julia
result = run_monte_carlo(1:100;
                         route_features=SpaceAGORA.SimulationCampaigns.campaign_route_features(
                             samples=100, n_sats=1,
                             density_family="exponential",
                             mission_time_s=5400.0
                         )) do seed
    run_simulation(make_config_for_seed(seed); return_solution=true)
end

# Constellation ensembles derive their features from the configuration itself:
result = run_constellation_ensemble(args; return_solution=true)
```

`SpaceAGORA.SimulationCampaigns.campaign_route_features` describes the
campaign shape (sample count, satellites per sample, density-model family,
mission length); its `SimulationConfiguration` method derives those fields
from the configuration. What the dispatcher does depends on the workload
and the machine; nothing guarantees it picks the fastest route. These
names are internal: they are not exported and may change without notice.

While the adaptive route runs threaded workers, the runner declares an outer
split to its samples with an inner thread budget of `nthreads() ÷ workers`
(or the budget you exported in `SPACEAGORA_INNER_THREAD_BUDGET`, if narrower), so
per-sample inner threading and the outer campaign split the thread pool instead of
oversubscribing it. A `run_constellation_ensemble` solve of one spacecraft takes a budget
of 1 instead of that share, unless the budget was set by hand (a forced plan with a
width, or `SPACEAGORA_INNER_THREAD_BUDGET` above 0); a solve of several spacecraft keeps
the share. Such a campaign, whether the all-at-once default or a forced `threads@wK+b1` plan, runs on `K` worker tasks pinned to their own threads while the other default-pool threads wait in a GC-safe semaphore until it ends (never the interactive pool or the calling thread), because idle threads scanning the scheduler queue slowed busy solves by 2.6 to 4.4% on one 64-core machine; a budget set by hand, a nested campaign or fewer than three threads run unparked. The split is a scoped value, not an environment variable: only
the samples of that campaign see it. The inner budget is also never wider than the
machine's physical cores, whatever `-t` or the exported budget says: on an SMT
machine a region wider than the cores runs sibling threads on one core, and its
barrier waits for the slower sibling. An automatic width (no forced plan, no
split share, `SPACEAGORA_INNER_THREAD_BUDGET` unset) is further capped at the
physical cores of one socket. On a 2 x 64-core node (SDSC Expanse job 56584173,
one 4096-spacecraft solve, no collections, six timed solves per arm) the median
solve took 1.228 s on 64 threads of one socket and 2.073 s on 128 threads, and
the 128-wide and 64-wide RHS calibration candidates cost the same per call
(0.552 against 0.552 ms, 0.537 against 0.535 ms): the second socket bought
nothing and the full node added stalls. The cause of those stalls is not
settled. The slowest 128-thread solve had 2,198 involuntary context switches
against 437 for the fastest, which points to preemption of a fully subscribed
node more than to socket-link traffic. A 32 + 32 split ran as fast as one socket
in its first round (1.145 to 1.260 s) and 2.7 to 4.3 s in its second, with
72,500 to 180,836 voluntary context switches against fewer than 8,700 in every
other timed solve, so its slow round was threads parking, not memory placement.
Memory placement does matter: 64 threads on one socket with their memory on the
other took a median 1.586 s. When the affinity mask holds cores on several sockets, the cap is
the largest per-socket share: a job holding 32 cores on each of two sockets runs
one solve 32 wide, not 64. That case (32 on one socket against 32 + 32) is
unmeasured. An explicit budget is capped only
at the node's physical cores. A nested adaptive campaign (a campaign
running inside another campaign's worker, or under a forced `outer_active=true`) yields to the enclosing split: it runs serially.

The spherical-harmonics gravity SIMD batch runs on every right-hand-side
evaluation rather than once per sample, and its own nested worker batch
contends with outer workers. It therefore runs serially whenever outer
parallelism is active. `SPACEAGORA_HARMONICS_BATCH_ALLOW_WITH_OUTER=1` lets it
split the thread budget with the outer workers; set it only after measuring
that this is faster for your workload.

## Pinning threads to cores

`SPACEAGORA_PIN_THREADS=1` pins the process's default-pool Julia threads, one
per physical core, in (package, NUMA node, core) order, and logs the mapping once
at startup. Unpinned 64-thread runs on a 64-core, single-socket machine with eight L3 caches
were bimodal (24.9 s
to 31.3 s for the same arc, where pinning every thread with
`JULIA_EXCLUSIVE=1` gave 24.4 s to 24.7 s). It is read once when SpaceAGORA loads, on the coordinator
only. With it unset or `0` nothing runs and behavior is unchanged.

It is off by default because it cannot be made safe to leave on: two SpaceAGORA
processes on one machine would both pin to the same first cores, the kernel
cannot move pinned threads apart, and both would run at half speed. A process
cannot see another's pins. Turn it on only for a job that owns the machine.

- Linux and Windows only. On macOS, and when the topology cannot be read, it
  warns once and runs unpinned. On Windows only machines with at most 64 logical
  CPUs (one processor group) are pinned.
- More default threads than physical cores pins nothing: two threads on one core
  are slower than free ones.
- Process-pool workers are pinned from the coordinator, each to its own block of
  `threads_per_worker` cores counted back from the last core, while the
  coordinator takes the first cores. Workers never share a core with each
  other; they overlap the coordinator only when both do not fit (the
  coordinator mostly waits while workers run). If the workers alone do not fit,
  they stay unpinned.
- Interactive and GC threads are never pinned.

`SPACEAGORA_PIN_THREADS=core` is a whole-core variant of the same switch. Each
default thread may run on every hardware thread (SMT sibling) of its own core
that the process is allowed to use, and the solver's calling thread is pinned to
the first core, with the default threads on the cores after it. When there are
as many default threads as cores, the last one shares the solver's core; a
caller that is itself default thread 1 (`julia -t N,0`) takes the first core and
nothing wraps. Julia 1.12 runs a script on an extra interactive thread, so
`-t 64` is 65 threads on 64 cores, and left unpinned that thread lands on a core
another thread uses. Process workers get the same whole-core treatment on their
own blocks of cores and are started with the process's original CPU affinity
(a child inherits the mask of the thread that forks it, so a pinned caller would
confine every worker to its core). On a 64-core machine this placement took a
laser-linked case from 34.67 to 31.71 s and a 4096-spacecraft vacuum solve from
0.624 to 0.590 s. With `1` too, workers start with the original affinity on
Linux, since their collector threads would otherwise share the caller's single
CPU; otherwise `1` behaves as described above. The limits listed above
(platforms, more threads than cores) apply to `core` too. Windows is untested.

## Auditing active controls

For reproducible studies, record the `SPACEAGORA_*` controls that define the
route and inner-policy behaviour:

```julia
for key in sort(collect(keys(ENV)))
    if startswith(key, "SPACEAGORA_")
        println("$key = $(ENV[key])")
    end
end
```

## Optional direct derivative assembly

For a performance experiment on a translational constellation in vacuum, you
can enable direct writes into the derivative buffer (`args` is your
configuration):

```julia
withenv("SPACEAGORA_RHS_FINAL_ASSEMBLY_DIRECT_LAYOUT" => "1") do
    run_simulation(args)
end
```

The option is off by default. It changes only the final assembly step, and only
when the run already uses the flat constellation-effector route; it does not
select that route. It supports the standard position, velocity, mass and
heat-load layout with contiguous `Float64` storage, a `NoAtmosphereModel`, and
no attitude propagation, control effectors or robot arm. Other configurations
and custom layouts take the usual assembly path. The option changes neither the
force calculation nor its accumulation order.

Keep it off for the baseline, then compare results, elapsed time and
allocations with it on, on the same warmed-up workload; the correctness tests
do not measure its effect on run time. Set the value to `"0"` or remove the
variable to restore the default. As with the other runtime controls, set it
before the simulation starts.
