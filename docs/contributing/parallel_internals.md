# Parallel runtime internals

This page documents the machinery that `SolverConfig(parallel=true)` drives:
the routing and policy settings and the environment variables behind them.
They are kept for the paper benchmark harness, which needs fixed routes to
reproduce its measurements, and for diagnosing performance. None of it is a supported interface, and it may
change without notice; users should start from
[Parallel Execution](../src/user/parallel_execution.md). The routing functions
are not exported; reach them as `SpaceAGORA.ParallelProfiles.<name>`.

## Runtime controls

The parallel runtime is controlled along these axes:

| Axis | Values | Set with | Purpose |
|---|---|---|---|
| Outer route | `none`, `threads`, `process`, `auto` | the campaign runner's `threads` keyword (an integer or `:auto`) or `parallel=true`; `SPACEAGORA_PERF_PARALLEL_BACKEND` for the benchmark harness | Whether campaign or constellation work runs serially, on Julia threads, or on process workers |
| Callback and effector modes | `off`, `auto`, `on` | `SPACEAGORA_DENSITY_CALLBACK_PARALLEL`, `SPACEAGORA_CONTROL_CALLBACK_PARALLEL`, `SPACEAGORA_THERMAL_CALLBACK_PARALLEL`, `SPACEAGORA_MULTIBODY_PARALLEL`, `SPACEAGORA_EFFECTOR_PARALLEL` | Inner parallelism of the density, control and thermal callbacks, the multibody work and the dynamic effectors |
| RHS execution mode | `auto`, `serial`, `satellite`, `per_satellite`, `flat` | `SPACEAGORA_RHS_EXECUTION_MODE` | The dominant threading strategy of the right-hand side |
| Inner scheduler | `static`, `dynamic` | `SPACEAGORA_PARALLEL_POLICY_INNER_SCHEDULER` | Fixed worker assignment or dynamic work stealing |
| Adaptive policy | `0`, `1` | `SPACEAGORA_PARALLEL_POLICY_ADAPTIVE` | Lets measured run times adjust worker counts and route choices |

`SPACEAGORA_PERF_PARALLEL_BACKEND` is read only by the benchmark harness
(`benchmarks/studies/performance_runtime_analysis/`). The package itself takes the outer route from the campaign runners'
keywords.

On a machine with many cores running a multi-satellite campaign, start with
`auto` outer routing, `auto` inner modes and the default `auto` RHS execution
mode. Check the results against a forced serial run before using them in a
performance study.

## How a run is told what to do

Parallelism decisions travel in the run, not in the process environment:

- `SolverConfig(parallel=true)` sets a scoped policy
  (`ParallelProfiles.with_flag_policy`) around one run or campaign. Under it
  every inner mode is `auto`, the adaptive policy and
  `SPACEAGORA_PARALLEL_POLICY_V2` are on, the inner scheduler is `static` and
  no outer split is assumed, whatever the shell exported. The policy is
  inherited by the tasks the run spawns and is gone when the run returns.
- A campaign that runs samples side by side declares an outer split to them
  (`ParallelProfiles.with_outer_split`): each sample sees an active split and
  an inner thread budget of at most its share of the thread pool.
- The benchmark harness and tests force a plan with
  `ParallelProfiles.with_forced_plan` (campaign route and width, RHS mode and
  width, GRAM route, the pre-solve trial on or off, a pretend machine). The
  harness's static baselines (`outer_threads`, `outer_process`, `inner_only`,
  `outer_inner_static`) run the default RHS plan with the trial forced off.

Outside those scopes the `SPACEAGORA_*` variables in the tables above are read
as before. Setting `SPACEAGORA_PARALLEL_PROFILE=R0` forces a serial
right-hand side; any other value only names the run in the telemetry.

`R4`, `R5` and `R6`, the earlier adaptive generations (the outer-route bandit,
persistent hints with a measured-reward width chooser, and the V2 switch on
top of them), were removed together with those layers, and the named profiles
`R1` to `R3` with the environment overlay that carried them. Measurements
recorded under them stay valid as history but cannot be reproduced from this
source.

Pre-solve RHS plan calibration runs, unless
`SPACEAGORA_RHS_CALIBRATE=off`, on every run with more than one inner thread,
some dynamic effectors and at least two active spacecraft
(`_calibrate_rhs_plan_if_needed!` in `engine/rhs_calibration.jl`), and reuses
a cached result when one exists.

### The V2 switch

`SolverConfig(parallel=true)` turns on `SPACEAGORA_PARALLEL_POLICY_V2`; the
harness's static modes leave it off, so a paired comparison of
`outer_inner_static` against `predictive` includes the switch. Under it:

- A Monte Carlo campaign defaults to the outer route that finishes it in fewer
  rounds of concurrent samples. The process route counts its affordable
  workers plus the coordinator's spare threads, which it also fills with
  samples (mixed dispatch; `SPACEAGORA_PARALLEL_MIXED_DISPATCH=0` turns that
  off); the threads route counts the thread budget. `SPACEAGORA_PERF_PROCS`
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
  sweep, and a narrower width is pinned only if it beats the static one by the
  calibration margin.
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
sample per thread. From that wave's rate it prices the rest of the campaign on
threads. If that time is at least three times what starting the process pool
costs, the pool starts in the background and its workers join the same queue.
After every worker has finished a sample, the mixed rate over one more round is
compared with the threads-only rate, and the pool is withdrawn if it is more
than 10% slower. Short campaigns therefore never pay for a pool. The decision
uses only this campaign's own measurements; nothing is calibrated per machine or
persisted between runs. The dispatcher is
`src/orchestration/simulation/campaigns/earned_dispatch.jl`.

## Environment variables

For CLI runs or scripted batches, set the controls before Julia starts. The
examples run in the examples environment; prepare it once with
`julia --startup-file=no examples/setup.jl`. In a POSIX shell:

```bash
export SPACEAGORA_DENSITY_CALLBACK_PARALLEL=auto
export SPACEAGORA_CONTROL_CALLBACK_PARALLEL=auto
export SPACEAGORA_THERMAL_CALLBACK_PARALLEL=auto
export SPACEAGORA_MULTIBODY_PARALLEL=auto
export SPACEAGORA_EFFECTOR_PARALLEL=auto
export SPACEAGORA_RHS_BATCH_PARALLEL=auto
export SPACEAGORA_RHS_EXECUTION_MODE=auto
export SPACEAGORA_RHS_CALIBRATE=auto
export SPACEAGORA_PARALLEL_POLICY_ADAPTIVE=1
julia --project=examples examples/AGORA_Basic_Quickstart.jl
```

In PowerShell write each line as `$env:SPACEAGORA_EFFECTOR_PARALLEL = "auto"`,
and in `cmd.exe` as `set SPACEAGORA_EFFECTOR_PARALLEL=auto`.

To force a serial baseline for validation:

```bash
export SPACEAGORA_DENSITY_CALLBACK_PARALLEL=off
export SPACEAGORA_CONTROL_CALLBACK_PARALLEL=off
export SPACEAGORA_THERMAL_CALLBACK_PARALLEL=off
export SPACEAGORA_MULTIBODY_PARALLEL=off
export SPACEAGORA_EFFECTOR_PARALLEL=off
export SPACEAGORA_RHS_BATCH_PARALLEL=off
export SPACEAGORA_RHS_EXECUTION_MODE=serial
export SPACEAGORA_RHS_CALIBRATE=off
export SPACEAGORA_PARALLEL_POLICY_ADAPTIVE=0
julia --project=examples examples/AGORA_Basic_Quickstart.jl
```

In automatic mode the effector loop runs serially while at most one satellite
is active, which avoids per-step task overhead.
`SPACEAGORA_EFFECTOR_PARALLEL=on` forces threading when the remaining
eligibility checks allow it. Threaded and serial evaluation give bit-identical
results either way.

That guarantee holds within one RHS execution route. The flat constellation
route (`SPACEAGORA_RHS_EXECUTION_MODE=flat`, also one of the candidates the
start-up calibration sweep may pick for two or more satellites) evaluates the
batched gravity terms through SIMD kernels and sums the contributions in a
different order, so its trajectories agree with the serial and per-satellite
routes to rounding, not bit for bit. For runs that must be reproducible across
machines and thread counts, pin the route and skip the sweep:

```bash
export SPACEAGORA_RHS_CALIBRATE=off
export SPACEAGORA_RHS_EXECUTION_MODE=per_satellite   # or serial
```

To run several scenarios with different settings in one process, scope the
variables with `withenv`. The parallelism and cache settings are read once,
when `run_simulation` starts, into a run-scoped snapshot (together with any
active `SimulationEngineConfig` overrides), so the right-hand side and the
callbacks never read `ENV` during integration. Wrap the whole `run_simulation`
call in `withenv`; changing a variable while a run is in flight does not
affect that run.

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

## Adaptive campaign routing (`threads=:auto`)

`parallel=true` passes `threads=:auto` to the campaign runners.
Passed directly, without the flag, `threads=:auto` uses the same dispatcher
(see the section above). In the fragment below,
`make_config_for_seed` and `args` stand for your own configuration code:

```julia
result = run_monte_carlo(1:100; threads=:auto,
                         route_features=SpaceAGORA.SimulationCampaigns.campaign_route_features(
                             samples=100, n_sats=1,
                             density_family="exponential",
                             mission_time_s=5400.0
                         )) do seed
    run_simulation(make_config_for_seed(seed); return_solution=true)
end

# Constellation ensembles derive their features from the configuration itself:
result = run_constellation_ensemble(args; threads=:auto, return_solution=true)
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
oversubscribing it. The split is a scoped value, not an environment variable: only
the samples of that campaign see it. A nested adaptive campaign (an `:auto` campaign
running inside another campaign's worker, or under
`SPACEAGORA_OUTER_PARALLEL_ACTIVE=1`) yields to the enclosing split: it runs serially.

The spherical-harmonics gravity SIMD batch runs on every right-hand-side
evaluation rather than once per sample, and its own nested worker batch
contends with outer workers. It therefore runs serially whenever outer
parallelism is active. `SPACEAGORA_HARMONICS_BATCH_ALLOW_WITH_OUTER=1` lets it
split the thread budget with the outer workers; set it only after measuring
that this is faster for your workload.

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
