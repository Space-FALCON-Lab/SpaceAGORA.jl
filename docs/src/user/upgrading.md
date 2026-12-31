# Upgrading

Use this page when you move a checkout, or a project that uses SpaceAGORA, to a
newer release. Each section lists what you must change for that release.

Renamed and retired extension hooks have their own page,
[Migrating Extension Hooks](../reference/migrating_extension_hooks.md), and
[Public API and Compatibility](../public_api_policy.md) describes the
deprecation rules.

## 0.8.0

0.8.0 changes defaults, removes settings and moves some results, so a project
pinned to `SpaceAGORA = "0.7"` does not pick it up until you raise the bound.

### Merged constellation runs choose their own split

`run_constellation_ensemble(args; merge_results=true)` now defaults to
`split=:auto`. Each spacecraft gets a solve of its own and the solves run at
once; the whole constellation stays one shared solve when something couples the spacecraft
or only one spacecraft is present. A shared solve writes the whole run's results
in `results_directory`, with no member folders, and when it fails every
spacecraft in it is recorded as failed (with `fail_fast=true` the error is
rethrown). The result gains `split_reason`, and its `constellation` table a
`solve` column. Pass `split=:always` to keep the 0.7 behavior. Calls without
`merge_results=true` are unchanged. See [Constellations](constellations.md).

### Results move where the physical models were corrected

- Each body's gravitational parameter comes from its gravity file, or else from
  the GM kernel of the loaded ephemeris, so orbits built from the same elements
  propagate with a slightly different GM than in 0.7.
- The Moon's orientation kernels and body-fixed frame follow the loaded
  planetary ephemeris instead of always using the DE421 pair.
- The GRAM density process service applies the same vacuum and polyfit rule as
  the in-process path, so spacecraft above the entry interface get the polyfit
  density there too.

Rerun any result you compare across the two releases.

### User callbacks read the state through `state_view`

The solver now holds every run's state as a plain vector, so its compiled code
no longer depends on the spacecraft count. A callback passed in
`extra_callbacks` or `priority_callbacks` therefore gets `u` and
`integrator.u` without names: replace `integrator.u.sc[i]` with
`state_view(integrator).sc[i]`, and `u.sc[i]` in a condition with
`state_view(u, integrator.p).sc[i]`. The view writes through to the solver's
state. Returned solutions, `sol(t)` and model hooks still see the named state.

### No parallel flag; removed variables warn

Parallel execution is the default and serial is a policy outcome, so there is
nothing to switch on:

- `SolverConfig(parallel=)`, `run_monte_carlo(...; parallel=, threads=)` and
  `run_constellation_ensemble(...; threads=)` are removed. Scripts that still
  pass them run, with one warning per process, and the keyword is ignored. For a
  fixed worker count use `MonteCarloSpec(threads=N)`; for exactly serial runs
  start Julia with `--threads=1`.
- `SPACEAGORA_PARALLEL_PROFILE` (including the `R0` serial switch), the
  per-surface `SPACEAGORA_*_PARALLEL` modes, `SPACEAGORA_RHS_EXECUTION_MODE`,
  the `SPACEAGORA_PARALLEL_POLICY_*` and `SPACEAGORA_PREDICTIVE_*` variables,
  the outer-route and regret variables, and the GRAM pool threshold variables
  are no longer read. If one is set, the first run warns once, naming it.
- The fixed minimum thread budgets are removed:
  `SPACEAGORA_AUTO_THREAD_MIN_BUDGET`, the density, lock-free density and
  thermal variants of it, and `SPACEAGORA_EFFECTOR_FLAT_MIN_THREAD_BUDGET`.
  They kept a site that had not yet measured its work from threading below 4
  threads (16 for native GRAM density and thermal callbacks). The measured work
  and the region trials choose widths now, so those sites can thread at any
  budget above one. The cap of the inner width at the physical cores is
  unchanged and keeps its own floor of 4.
  `SPACEAGORA_CORE_BUDGET` and `SPACEAGORA_MEMORY_BUDGET_GB` remain.

- `ParallelConfig`, and the `parallel=` field of `SimulationEngineConfig` that
  carried it, are removed. Its profile and per-surface mode settings have no
  replacement: parallel execution is the default, and the runtime policy picks
  the route for each run.

### GRAM process service defaults to `auto`

`SPACEAGORA_GRAM_PROCESS_POOL` now defaults to `auto`. A long native-GRAM run
can start background worker processes, about 1.6 GB each, when the run's
projected remaining GRAM time repays their startup. The pool is used only if
timing shows it is faster than the in-process route. Set
`SPACEAGORA_GRAM_PROCESS_POOL=off` to restore the previous behavior, which
starts no worker processes.

### Machine calibration constants are no longer measured

The predictive campaign planner is removed, and with it the per-machine cost
constants only it read. Campaigns start on threads and start the process pool once
the threaded time spent by campaigns that could use it, counted across campaigns
within one Julia process, reaches one startup (it is not persisted between runs),
so there is nothing to calibrate:

- A run no longer measures constants on its first run,
  and `scripts/calibration/calibrate_machine.jl` is deleted. Existing
  `output/parallel_policy_state/cost_constants_*.toml` files are ignored and can
  be removed.
- `SPACEAGORA_COST_CONSTANTS_PATH`, `SPACEAGORA_CAMPAIGN_CORRECTIONS`,
  `SPACEAGORA_CAMPAIGN_CORRECTIONS_PATH`, the
  `SPACEAGORA_CAMPAIGN_CORRECTION_*` variables, the `SPACEAGORA_PREDICTIVE_*`
  tuning variables, `SPACEAGORA_PREDICTIVE_FORCE_PLAN` and
  `SPACEAGORA_INNER_CURVE_SUPERLINEAR_SLACK` are no longer read.
- `PredictivePlannerConfig`, `PredictivePlan`, `PredictivePlanning` and
  `predictive_plan` are no longer exported from `SimulationCampaigns`.

### RHS calibration knobs removed

The pre-solve plan sweep no longer reads these variables, all of which were off
or had no effect at their defaults: `SPACEAGORA_RHS_CALIBRATE_SEED_TOPK`,
`..._SEED_DISAGREE_MARGIN`, `..._SEED_ACCEPT_WINNER`, `..._TIE_MARGIN`,
`..._INTERLEAVE`, `..._SCORE`, `..._SKIP_RATIO`, `..._PIN_MARGIN`,
`..._HEURISTIC_VOTES`, `..._CACHE_HEURISTIC`, `SPACEAGORA_RHS_LOCK_WIDTH_CAP`
and `SPACEAGORA_RHS_LOCK_CAP_FLOOR_RHO`. The sweep is unchanged at defaults.
Setting one warns once per process and is ignored. Calibration stores that
carry the `sweep_seeded` field still load; the field is not written again.

### Per-region width search removed

The opt-in search for a thread count per parallel region of the right-hand
side is gone; it lost to the static routes in measurement.
`SPACEAGORA_RHS_REGION_WIDTH` and `SPACEAGORA_RHS_REGION_WIDTH_TRACE` warn once
per process and are ignored.

### A solve finds its own thread count

A solve that has the process to itself now tries thread counts and right-hand
side routes while it runs, and keeps the fastest. Before, it always used every
thread you gave Julia. It replaces the pre-solve calibration sweep for these
solves. Results do not change. Setting `SPACEAGORA_INNER_THREAD_BUDGET` still
fixes the count.

### RHS calibration decides with a confidence interval

The sweep no longer pins a plan that beats the heuristic by a fixed 10%.
`SPACEAGORA_RHS_CALIBRATE_OVERRIDE_MARGIN` is removed (it warns once and is
ignored). The winner and the heuristic are timed in alternating pairs, and the
winner is pinned only when the confidence interval for its cost ratio (5%
error over the whole comparison) lies wholly below one. A gain smaller than 10% can now be pinned, and a plan that
only looked 10% faster by chance no longer is (at most 5% of the time). The
comparison spends at most
5% of the solve's estimated RHS time, so a very short solve keeps the
heuristic. Stores written before this change are not replayed: the cache key
carries a new code token, so every shape is swept again once.

### The density callback width sweep is removed

The pre-solve sweep that timed the density callback at several widths and
pinned one is gone, along with `SPACEAGORA_CALLBACK_WIDTH_CALIBRATE`,
`..._CALIBRATE_N_TIMED` and `..._CALIBRATE_MIN_STEPS`. It timed the callback at
the first state, where only staging runs, but the pinned width also set the
atmosphere prefill inside the right-hand side, which is heavy, and a pin of 1
made that prefill serial. The callback and the prefill now run at the static
width. The policy telemetry snapshot loses `callback_width_density` and
`callback_width_density_static`.

### Plan confirmation is a confidence interval over whole solves

Under the adaptive policy a freshly pinned plan is still checked on real
solves before it is kept, but the check no longer has settings.
`SPACEAGORA_RHS_CALIBRATE_CONFIRM`, `..._CONFIRM_SOLVES` and
`..._CONFIRM_MARGIN` are removed (each warns once and is ignored), and
confirmation can no longer be switched off; a script that needs a fixed plan
without confirmation forces the plan. The solves of a pinned shape alternate
pin, heuristic, heuristic, pin, and so on. The plan is kept when the
confidence interval for the pin's cost ratio lies wholly below one after 8, 16,
32, 64 or 128 solve pairs (5% error over the whole check), and is demoted to
the heuristic when the interval lies wholly above 0.95 or no look decides. So
a confirmation takes at least 16 solves, where it took 4. The ratios are kept
in the calibration store (`confirm_log_ratios`), so a confirmation carries on
across processes instead of starting over. The `rhs_confirm_*` fields of
`policy_telemetry_snapshot` are now `rhs_confirm_state` and
`rhs_confirm_pairs`.

### Cached RHS verdicts are re-verified on one rule

A cached calibration verdict, a plan or the heuristic, is now honoured until
the solve time run on it reaches 20 times the cost of the last sweep of that
shape (the sweep may spend 5% of the time the verdict serves; the same 5% the
decision tolerates). `SPACEAGORA_RHS_CALIBRATE_SWEEP_NS_FLOOR`,
`..._REVERIFY_SHARE` and `..._MIN_SOLVE_S` are removed (each warns once and is
ignored). Three things follow. A solve shorter than a second no longer honours
a verdict forever: it re-verifies, rarely, on the same rule. A solve longer
than a second no longer re-sweeps on every solve under a non-adaptive plan,
and the stored sweep cost is the last sweep's, so after the first
re-verification the period shrinks from the cold sweep's, which includes
compilation, to the warm sweep's. A plan pinned by one sweep is honoured at
once, and two sweeps that pin different plans no longer fall back to the
heuristic: each pin already carries its own 5% error bound. Stores keep
loading; the `plan_votes` and `heuristic_votes` fields are ignored and not
written again.

### The `outputs_in_scope` conformance check is required

The conformance kit's `outputs_in_scope` check, added in 0.7.0, was advisory in
0.7 and is required from 0.8.0: a control model whose output reaches a
spacecraft outside its scope now fails its conformance report instead of
reporting `:advisory_fail`. Declare a scope that names every spacecraft the
model acts on, or return zeros outside it.

## 0.7.1

### Retained history integrity

New checkpoints record a SHA-256 checksum of the part of
`simulation_checkpoint.interlinks.bin` that belongs to the checkpoint. Resume
checks it before reading the history. On a mismatch the run warns and records
history only from the resume time; the original file is kept under a
`.before_resume_at_<t>s` name before the first replacement checkpoint is
written. Bytes written to the file after the checkpoint are outside the
checksum.

Checkpoints written by 0.7.0 have no history checksum. Their readable history
is still restored, with a warning, but earlier corruption cannot be detected.
The next checkpoint adds a checksum over the retained bytes and the new
history; it does not verify the older record after the fact. Clearing a
checkpoint also removes the active history file, and leaves the renamed
copies in place.

### Maneuver corrections

These corrections are new in 0.7.1.

Flight-scaled campaign guidance keeps the accepted Δv and direction fixed for
the maneuver's source orbit, so changes to the osculating apoapsis after
acceptance do not request a second burn. This latch reads the scheduler's
saved request history, including when resuming a checkpoint written by
0.7.0. It preserves a burn window that was already accepted, but it cannot
undo an extra burn that 0.7.0 executed or scheduled before writing the
checkpoint. Restart affected flight-scaled campaigns from their initial
conditions to get a history without those duplicate requests. Custom guidance
can still issue a new request with a changed Δv or direction.

The control period also sets solver stopping times for the burn scheduler,
even while it is idle. Planning ticks add no extra solver-state saves before
or after them; result rows keep their configured output schedule, and burn
edges keep their exact times. Because the stopping times changed, runs that
use the scheduler are not in general bitwise identical to runs made with
0.7.0.

### Retained relay-scoring policy

0.7.1 keeps the backlog policy's carried receiver-outflow rule from 0.7.0. The
credit is evaluated separately for each incoming candidate and does not
subtract the receiver's own production. In relay networks, a high-scoring link
can displace locally produced data or leave a better direct path unused; it
does not guarantee more delivery to the final destination. The actual flow
limits still apply. The backlog scoring limits are described in
[Interlinks](interlinks.md).

### Documentation and installation guidance

The companion installation instructions name the source revisions that core
records rather than the older companion tags (see
[Set up the companion sources recorded by the updated core](#Set-up-the-companion-sources-recorded-by-the-updated-core)).
The 0.7.0 notes on this page also cover directed terminal selection and the
choice of control period. The published 0.7.0 tag and release are unchanged.

## 0.7.0

### Resume retains the recorded interlink history

A checkpoint keeps the earlier recorded link activity in
`simulation_checkpoint.interlinks.bin` beside it. Keep that file with the
checkpoint, and resume with the same `record_available` and `record_terms`
(weighted-term recording) settings; a resume with different settings is
refused. A missing or unusable file cannot reconstruct the earlier activity:
the run warns and records only the resumed interval, and a resume that
integrates nothing returns no history. With the same configuration,
checkpoint schedule and deterministic models whose complete run state is
restored, the resumed history matches the uninterrupted checkpointed run. A
run without checkpoints can take different adaptive steps and record
different scheduling samples. See [Simulation Outputs](outputs.md#Checkpointing).

The checkpoint also saves the previous active matching, separately from the
history file. With backlog scheduling, an older checkpoint without this
matching warns and starts with zero receiver-outflow credit.

Backlog scheduling counts a full receiving store's carried outflow as room for
incoming data, using the links already active when scheduling begins.
Transfers remain subject to the runtime flow limits: a full store accepts no
more than it sends and cannot overfill. A full store with no carried outflow
still has no room.

### Automatic terminals respect directed hardware roles

Automatic interlink registration selects hardware that supports the requested
link and its transmitter or receiver role, and skips virtual terminals when
the link requires physical hardware. A 0.6 configuration with mixed directed
hardware can therefore select different terminals, because the 0.6 selection
could assign hardware to a role it could not perform. Check the registered
endpoints when upgrading such a configuration.

An interlink checkpoint whose saved terminal assignments differ from the new
configuration is refused as a configuration mismatch. Resume it with the
version that wrote it, or start a new run with the corrected assignments.

### Maneuver requests follow the control schedule

`BaseThrusterModel` processes new maneuver requests at its configured
`control_rates`, after any guidance due at the same time. It does not call
guidance or plan a new burn at solver startup or atmosphere exit, as 0.6 did.
`control_rates` entries are periods in seconds: set the period no longer than
the delay your mission can tolerate between a request becoming available and
its next control tick. A smaller solver step does not make requests run more
often, and atmosphere exit does not force immediate acceptance. The period
governs when a request is considered, not the ignition time of a burn already
accepted. An accepted burn keeps its window through checkpoint segments and
resume, and is consumed once. Explicit `BurnPlanFamily` plans keep their own
ignition times, including times between control ticks.

A guidance request is identified by its Δv, direction and source orbit, so a
new source orbit permits another request with the same Δv. A configured Δv is
used once unless it changes. Checkpoints written before 0.7.0 for any run
containing `BaseThrusterModel` lack the consumed-request state this policy
needs, even when no burn was configured, and are refused before any result
stream changes. Resume them with the SpaceAGORA version that wrote them, or
start a new run. [Simulation Outputs](outputs.md#Checkpointing) lists the
recorded state and its limits.

These changes also affect runs that do not checkpoint. Compared with the 0.6
scheduling at atmosphere exit, a periapsis-raise request can be accepted an
orbit earlier, and it no longer repeats because of the scheduler's own Δv
write. Campaign requests for later orbits can execute even when the
atmosphere model produces no exit events. A fixed configured Δv is one
explicit request, not a request to repeat after each atmosphere pass; use
guidance to request repeated maneuvers.

### A GNC model's hooks follow its spacecraft scope

During the run, a guidance, navigation or control model's output hooks
(`control_wrench`, `control_propellant_rate`, `control_wheel_torque`), its
levels (`actuator_levels`, `control_thruster_levels`) and
`atmosphere_transition!` are called only for the spacecraft its
`spacecraft_scope` names, as its ticks already were. Before the run,
`control_thruster_levels` is still asked for every spacecraft, to size the
result columns (see the table linked below). A model that returns zeros or
`nothing` outside its scope, as the documentation asked, runs as before.

- A model that acts on a spacecraft outside its declared scope, such as a
  `CoupledSpacecraft` model that pushes its partners, must declare a scope
  that names that spacecraft, or `AllSpacecraft()`.
- The scope is fixed once the run-start initializers have run, and a scope
  that changes during the run stops it with an `ArgumentError`. Set a model's
  spacecraft before the run: in the model, in `bind_spacecraft` or in an
  initializer.
- A `SpacecraftSelection` scopes guidance, navigation and control models too.
  Keep it in the model and return that object at every call.
- The conformance kit's advisory `outputs_in_scope` check reports a control
  model whose output reaches a spacecraft outside its scope.

[Migrating Extension Hooks](../reference/migrating_extension_hooks.md#Changed-in-0.7.0)
has the table of hooks.

### Ensembles refuse configuration-level GNC bound to run positions

`run_constellation_ensemble(args; allow_gnc_effectors=true)` refuses, with an
`ArgumentError`, a configuration-level guidance, navigation or control model
whose `spacecraft_scope` is a `BoundSpacecraft`, a `CoupledSpacecraft` or a
`SpacecraftSelection`. Each member runs its spacecraft alone, at run position
1, so in 0.6 such a model acted on every member or failed in some. Declare the
model on the spacecraft it acts on (`SpacecraftModel(...; control=...)`), and
each member binds it to its own spacecraft.

### Bound copies that act on every spacecraft warn

A model declared on a spacecraft whose `bind_spacecraft` copy still declares
`AllSpacecraft()` acts on every spacecraft. Each run warns once for each such
type, naming the run position and id of the spacecraft; in an ensemble, each
member's run warns. Return `BoundSpacecraft((k,))` from the copy's
`spacecraft_scope`, for the copy bound to run position `k`. The two maneuver
guidance models, `ApoapsisTargetPeriapsisRaiseGuidanceModel` and
`AerobrakingCampaignPropulsiveManeuverGuidanceModel`, can be declared on a
spacecraft from 0.7.0.

### Load HYPR directly

The `SpaceAGORAHYPR` compatibility loader is removed. In a project that uses
the optional planner, replace `using SpaceAGORAHYPR` with:

```julia
using SpaceAGORA, HYPR
```

Both load orders activate the same HYPR extension. SpaceAGORA alone still does
not load HYPR, and planner preflight still refuses an unavailable or
incompatible provider. The external HYPR repository and its immutable pin are
kept; the standalone pin is in `packages/HYPRSource.toml`.

- Run the HYPR setup helper again for an existing environment. It removes the
  retired loader's dependency and source entries and keeps unrelated project
  settings. In a project you maintain yourself, remove the loader dependency
  and declare HYPR directly.
- The loader's `RPO`, `RobotArm`, `SwarmPolicy` and `PlannerAdapter` module
  aliases are removed with it. Code that reached HYPR's own helpers through
  `SpaceAGORAHYPR.RPO.<name>` or `SpaceAGORAHYPR.RobotArm.<name>`, the 0.6.0
  route, now has one route, the extension's namespaces:
  `Base.get_extension(HYPR, :HYPRSpaceAGORAExt).RPO.<name>` or
  `Base.get_extension(HYPR, :HYPRSpaceAGORAExt).RobotArm.<name>`. The extension
  exists after `using SpaceAGORA, HYPR` has activated HYPR; before that, or
  after a refused activation, `Base.get_extension` returns `nothing`.
  `hypr_iteration_weights`, `hypr_material_improvement` and
  `hypr_protected_particle_mask` are HYPR's exported functions
  ([Versioned HYPR service contract](../reference/hypr_services.md#Changes-from-contract-2.0.0)).
- Application code should use the public planner interfaces, and companion
  code the documented `HYPRServices` contract. Removing the loader does not
  narrow that service contract.

### Set up the companion sources recorded by the updated core

After updating core, run the optional-package setup again for each companion
you use (`hypr`, `edg` or `mujoco`), from that core checkout, into a new
environment outside the source directories. For example:

```text
julia --startup-file=no scripts/optional_packages.jl setup edg /path/to/edg-07-env
```

Setup verifies an existing companion checkout and refuses an older or
modified one; it does not update or reset it. If you already initialized that
submodule, keep any local work and update the clean checkout to the revision
core records before running setup. For EDG:

```text
git submodule update --init --checkout -- packages/gnc/SpaceAGORAEDG.jl
```

Use `packages/robotics/HYPR.jl` or `packages/robotics/SpaceAGORAMuJoCo.jl` for
the other companions. The [optional-package commands](installation_environment.md#Optional-package-commands)
describe the source checks and which environment owns what.

The [companion source table](installation_environment.md#0.7-companion-sources)
records the exact revisions. Their package versions stay at HYPR 0.5.0,
SpaceAGORAEDG 0.5.1 and SpaceAGORAMuJoCo 0.5.0, and the existing tags at those
versions do not contain the core-0.7 compatibility metadata. Build the paired
environment from the sources the core checkout records. A companion's own
default core pin still identifies its earlier verification pair.

### Research studies moved out of core

Paper and mission campaign scripts moved out of core, so commands that use
their old core paths need updating. The [research repository mapping](studies_benchmarks.md#Research-repositories)
names the Atmosphere, Parallelization, Mission Reconstructions and RPO
projects. Use the matching project's setup instructions, environment and
recorded core pin; core's examples environment does not prepare it. These
repositories are private, and collaborators or students without access need
an invitation. Moving a study does not establish scientific equivalence, and
it does not require changing the study's recorded historical core pin to 0.7.

### Update readers when selecting long output

The default is still `results_layout=:wide`. If you select `:long`, update
your readers for manifest schema 2 and the separate spacecraft and run tables,
with their new filenames and spacecraft identity columns. Follow the current
manifest's file list: wide files that an earlier run left in the same
directory do not belong to the new long-layout result.
[Long layout for many spacecraft](outputs.md#Long-layout-for-many-spacecraft)
describes the tables, the reserved columns and the checkpoint streams.

## 0.6.1

### Resume checkpoints with the matching release or newer

Resume a checkpoint written by SpaceAGORA 0.6.1 with 0.6.1 or a compatible
later version, using the Julia version that wrote it. The 0.7.0 burn-scheduler
change described above refuses older scheduler checkpoints explicitly.
Earlier SpaceAGORA versions can silently ignore the restored maneuver, orbit
and atmosphere-entry state and resume with their older counting behavior;
loading the file without an error does not establish compatibility.

### Machine calibration constants are measured again

Superseded: machine calibration constants are no longer used. See
[0.8.0](#Machine-calibration-constants-are-no-longer-measured).

### SpaceAGORA calls the EDG companion only through its two decisions

SpaceAGORA reaches SpaceAGORAEDG only through `guidance_decision!` and
`control_decision!`, as it already did at run time. The EDG helpers it also
forwarded, for tests only, are gone: their forwarders in the internal
`SimulationModel.EDGAlgorithms`, the eight model-typed EDG wrappers, the
helper bindings in `ControlHooks` and `GuidanceHooks`, and the private list
`EDGServices.COMPATIBILITY_FUNCTIONS`. None of them was exported or part of
the `EDGServices` contract, which stays at 3.0.0, and EDG results do not
change.

- Code that called an EDG helper through one of those modules stops with an
  `UndefVarError`. The helpers' tests live in SpaceAGORAEDG.
- This release installs SpaceAGORAEDG 0.5.1, whose tests use the decision
  route. SpaceAGORAEDG 0.5.0 runs unchanged with it, but its own lease test
  calls a removed helper.

## 0.6.0

### The examples run in the examples environment

Plots and Roots are no longer dependencies of SpaceAGORA. The examples, the
plotting scripts and the benchmark studies run in the examples environment,
`examples/Project.toml`, which takes SpaceAGORA from the checkout and adds the
packages they use. SpaceAGORA's own functions are unchanged.

After updating a checkout, install it and prepare the examples environment.
Terminal, from the repository root:

```text
julia --project=. -e "using Pkg; Pkg.instantiate(julia_version_strict=true)"
julia --startup-file=no examples/setup.jl
```

Then:

- Run the examples with `--project=examples`, for example
  `julia --project=examples examples/AGORA_Basic_Quickstart.jl`. An example
  that includes `examples/common.jl` and is started with `--project=.`
  switches to the examples environment once it is prepared, and otherwise
  stops with the setup command. The others, such as the cloth-panel and
  solar-panel demos, need `--project=examples`.
- The command-line tool still runs with `--project=.`. Its `run`, `telemetry`
  and `benchmark` commands start their scripts in the examples environment,
  and stop with the setup command until it is prepared.
- Scripts of your own that you ran with `--project=.` and that use Plots or
  Roots: run them with `--project=examples`, or move them to a project of
  your own that declares those packages (`Pkg.add("Plots")`).
- Run `examples/setup.jl` again after a pull that changes the root
  `Manifest.toml`, so the examples follow the versions it records.
- Contributors: the tests start example and CLI children in the examples
  environment, so prepare it beside the test environment
  (`julia --startup-file=no test/setup.jl`).

[Installation & Environment](installation_environment.md#Examples-environment)
describes the environment.

### The RPO Plotly figures need `using PlotlyJS`

PlotlyJS is no longer a dependency of SpaceAGORA. The RPO Plotly figures,
`rpo_path_plot`, `rpo_tracking_plot` and the planner-comparison plots and
their HTML reports, come from a PlotlyJS package extension, which loads when
PlotlyJS does. SpaceAGORA 0.5.1 announced the change the first time a script
made one of these figures.

- In a project of your own, add PlotlyJS and load it before making a figure.
  Julia REPL, in that project:

  ```julia
  using Pkg
  Pkg.add("PlotlyJS")
  using SpaceAGORA, PlotlyJS
  ```

  The order of the two packages does not matter. The examples environment
  already provides PlotlyJS, and the RPO examples load it.
- Without PlotlyJS loaded, the figure functions throw
  `PlotlyJSUnavailableError`, whose message gives both steps. So does a
  planner comparison asked for figures: `rpo_run_planner_comparison_batch`
  refuses before it plans anything, and `rpo_write_planner_comparison_outputs`
  before it writes anything.
- To write a planner comparison's CSV without figures and without PlotlyJS,
  set both `write_plotly_outputs=false` and `write_failed_path_outputs=false`
  in `RPOPlannerComparisonConfig`, or pass them to
  `rpo_write_planner_comparison_outputs`.
- The qualified module bindings `GuidanceHooks.PlotlyJS` and
  `GuidanceHooks.RPOComparisonReports.PlotlyJS` are gone: use `PlotlyJS`
  itself.
- The full sysimage (`build/build_sysimage.jl`) no longer includes PlotlyJS.

### Runs with guidance, navigation or control models do not resume 0.5.1 checkpoints

A checkpoint records which spacecraft each guidance, navigation and control
model acts on, and a resumed run refuses one whose models act on other
spacecraft, or whose groups hold a different number of models. A checkpoint
written by SpaceAGORA 0.5.1 or earlier holds no such record, so a run with any
guidance, navigation or control model refuses it with an `ArgumentError`
before anything is restored.

- Finish such a run with SpaceAGORA 0.5.1, or run it again from the start
  after updating.
- A run without those models resumes from a 0.5.1 checkpoint as before.
  Because that checkpoint holds no results rows, the resume warns that the
  earlier rows cannot be included and writes its results to
  `resumed_at_<t>s` inside `results_directory`, leaving the earlier files as
  they were.

[Simulation Outputs](outputs.md#Checkpointing) lists what a checkpoint records
and what a resumed run refuses.

### Machine calibration constants are measured again

Superseded: machine calibration constants are no longer used. See
[0.8.0](#Machine-calibration-constants-are-no-longer-measured).

### Interlink scheduling policies are types

The scheduling policies chosen by a symbol are removed, without a deprecation
period. Give the run a policy value instead, with
`SimulationConfiguration(scheduling_policy_model=policy)`. The default is
still `SemimajorAxisRatePolicy()`, the old `:gve_sma`, so a run that never set
a policy is unchanged.

- A call with a symbol throws an `ArgumentError` that names its typed
  replacement, also under `julia --depwarn=error`: for example
  `SemimajorAxisRatePolicy(targets=[31, 32])` for
  `SchedulingPolicyModel(:gve_sma; target_indices=[31, 32])`.
  [Interlinks](interlinks.md#Removed-in-0.6.0) lists every replacement.
- The keywords and properties `target_index` and `target_indices` are removed
  with them, and so are the older names `target_idx` and `target_idxs`, which
  0.5.0 deprecated with removal planned for 1.0. Reading or setting
  `scheduler.policy` or a target property throws, naming `.objective` or
  `.objective.targets`.
- Interlink checkpoints written by 0.4 and 0.5 resume under the typed policy
  that schedules the same way, and a run moved to the typed policies gives the
  same results.
- A policy of your own subtypes `AbstractSchedulingPolicy` and implements
  `candidate_score` ([A custom policy](interlinks.md#A-custom-policy)). 0.6.0
  also adds [energy balancing](interlinks.md#Energy-balancing) and
  [weighted mixes](interlinks.md#Weighted-mixes) of policies.

### The interlink states are `interlink_dv` and `interlink_delta_sma`

In a run with interlinks, the two states every spacecraft carries are renamed,
because they hold the effect of every link kind: `laser_dv` is now
`interlink_dv`, and `laser_delta_sma` is now `interlink_delta_sma`.

- A script that reads `u.sc[i].laser_dv` or `u.sc[i].laser_delta_sma`, from a
  solution, an integrator or a save-field getter, stops with the state's own
  lookup error, which does not name the replacement: the name of a state
  cannot warn. Read `interlink_dv` and `interlink_delta_sma` instead.
- The results gain `scN_interlink_dv_1` .. `scN_interlink_dv_3` and
  `scN_interlink_delta_sma`. The `scN_laser_*` columns and the `:laser_dv` and
  `:laser_delta_sma` save fields stay beside them, with the same values, until
  1.0. A column cannot warn either, so search your analysis code for the old
  names. Terminal, in its folder:

  ```text
  grep -rnE "laser_dv|laser_delta_sma" .
  ```

- In a run with interlinks, every column after the quaternion block moves four
  places per spacecraft. Code that selects those columns by position needs
  updating.
- Checkpoints keep the old names inside: interlink checkpoints written by 0.5
  resume, and 0.5.1 resumes one written by 0.6.0.

[Output Columns](output_columns.md#Interlinks) lists the columns.

### The companion packages are 0.5.0

SpaceAGORA 0.6.0 provides `HYPRServices` and `EDGServices` at contract 3.0.0,
and pins HYPR 0.5.0, SpaceAGORAEDG 0.5.0 and SpaceAGORAMuJoCo 0.5.0. The 0.4.0
companions do not install with 0.6.0, and HYPR 0.5.0 and SpaceAGORAEDG 0.5.0
refuse SpaceAGORA 0.5.1. `ExternalPropagationServices` stays at contract
2.0.0.

- Set up each companion you use again after updating, from a Git clone of
  SpaceAGORA. Terminal, from the repository root (likewise with `mujoco` or
  `edg`):

  ```text
  julia --startup-file=no scripts/optional_packages.jl setup hypr /path/to/hypr-env
  ```

  [Installation & Environment](installation_environment.md#Optional-package-commands)
  describes the commands.
- 75 RPO and robot-arm helpers that only HYPR's extension called became HYPR's
  own functions, among them `rpo_path_cost`, `rpo_retime_path` and
  `rpo_retimed_reference`. In 0.6.0, code that reached one through
  `HYPRServices` or SpaceAGORA's internal modules used
  `SpaceAGORAHYPR.RPO.<name>` or `SpaceAGORAHYPR.RobotArm.<name>`
  ([Versioned HYPR service contract](../reference/hypr_services.md#Changes-from-contract-2.0.0)).
  0.7.0 removes `SpaceAGORAHYPR`; see [Load HYPR directly](#Load-HYPR-directly)
  for the route that replaces it.
- `_edg_planet_frame_lpi` and `_edg_sample_prediction_atmosphere` leave
  `EDGServices`; SpaceAGORA keeps both calculations for its own prediction
  code ([EDG package boundary](../reference/edg_adapter_boundary.md#Changes-from-contract-2.0.0)).
- `RPOStationGeometry` and `RPOCubeSatGeometry` are public SpaceAGORA names.
