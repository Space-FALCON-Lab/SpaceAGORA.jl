import ..SimulationModel
using ..SimulationModel: SimulationConfiguration, SimulationSettings, DynamicsModel, SpacecraftModel
import ..SimulationEngine
import LinearAlgebra
using ..SimulationModel.SimConfig: _with_configuration, _with_fields
using ..SimulationModel.DynamicEffectors: PlumeSurfaceInteraction

function _ensemble_member_settings(settings::SimulationSettings, member_tag::String)::SimulationSettings
    # Checkpoints can be read or written whenever checkpointing OR resume is on,
    # and an empty checkpoint_directory falls back to results_directory/checkpoints —
    # so that fallback case must split results_directory even when results=false.
    checkpoint_active = settings.checkpoint_enabled || settings.resume_from_checkpoint
    explicit_checkpoint_dir = !isempty(strip(settings.checkpoint_directory))
    needs_results_split = settings.results || (checkpoint_active && !explicit_checkpoint_dir)
    needs_checkpoint_split = checkpoint_active && explicit_checkpoint_dir
    if !needs_results_split && !needs_checkpoint_split
        return settings
    end
    return _with_fields(settings;
        results_directory=needs_results_split ?
            joinpath(settings.results_directory, member_tag) : settings.results_directory,
        checkpoint_directory=needs_checkpoint_split ?
            joinpath(settings.checkpoint_directory, member_tag) : settings.checkpoint_directory,
    )
end

# The folder of ensemble member `index` of `count`: its index, zero-padded to the
# digits of `count` so the folders sort in member order, and its spacecraft id.
_ensemble_member_tag(index::Integer, count::Integer, id::Integer) =
    "sat_$(lpad(index, ndigits(count), '0'))_id_$(id)"

function _ensemble_member_configuration(
    args::SimulationConfiguration,
    spacecraft::SpacecraftModel,
    member_tag::String;
    effectors::Tuple=args.dynamics_model.dynamic_effectors,
    position::Integer=1,
)::SimulationConfiguration
    settings = _with_fields(_ensemble_member_settings(args.simulation_settings, member_tag);
        spacecraft_position_offset=args.simulation_settings.spacecraft_position_offset + position - 1)
    return _with_configuration(args;
        simulation_settings=settings,
        dynamics_model=DynamicsModel([spacecraft], effectors),
    )
end

# The dynamic effectors of ensemble member `index`, from a configuration whose
# effector scopes are resolved (SimulationEngine._resolve_effector_scopes): every
# effector without a table, otherwise the effectors whose scope holds the member's
# position in the constellation. The member runs them unscoped.
function _ensemble_member_effectors(args::SimulationConfiguration, index::Integer)::Tuple
    scopes = args.dynamics_model.effector_scopes
    effectors = args.dynamics_model.dynamic_effectors
    scopes === nothing && return effectors
    applies = SimulationModel.SpacecraftModels._effector_applies
    return Tuple(e for (j, e) in enumerate(effectors) if applies(scopes, j, Int(index)))
end

# The configuration of ensemble member `index` of `count`. Checkpoints of an
# ensemble of ten or more members written before the folders were zero-padded
# (SpaceAGORA 0.4 and earlier) are under the unpadded name, `sat_1_id_1`: on
# resume, a member whose padded folder has no checkpoint and whose unpadded one
# has resumes there, and goes on writing there.
function _ensemble_member_configuration(args::SimulationConfiguration, spacecraft::SpacecraftModel,
                                        index::Integer, count::Integer)::SimulationConfiguration
    tag = _ensemble_member_tag(index, count, spacecraft.id)
    effectors = _ensemble_member_effectors(args, index)
    config = _ensemble_member_configuration(args, spacecraft, tag; effectors=effectors, position=index)
    unpadded = "sat_$(index)_id_$(spacecraft.id)"
    (args.simulation_settings.resume_from_checkpoint && unpadded != tag) || return config
    isfile(SimulationEngine._checkpoint_paths(config).data) && return config
    earlier = _ensemble_member_configuration(args, spacecraft, unpadded; effectors=effectors, position=index)
    return isfile(SimulationEngine._checkpoint_paths(earlier).data) ? earlier : config
end

# The run positions a dynamic effector is bound to, by the fields the engine
# reads as spacecraft indices: `spacecraft_index` (the robot-arm reaction and
# reaction-wheel effectors) and `chaser_index`/`target_index`.
function _ensemble_effector_bindings(effector)
    bindings = Pair{Symbol, Int}[]
    index = SimulationEngine._effector_spacecraft_index(effector)
    index isa Integer && push!(bindings, :spacecraft_index => Int(index))
    for name in SimulationEngine._CROSS_SATELLITE_INDEX_FIELDS
        hasproperty(effector, name) || continue
        index = getproperty(effector, name)
        index isa Integer && push!(bindings, name => Int(index))
    end
    return bindings
end

# Every ensemble member runs its spacecraft alone, at run position 1, with the
# parent's whole dynamic effector tuple. An effector bound to a run position
# therefore keeps its meaning only in a one-member ensemble bound to position 1:
# bound to k > 1 it never acts in member k, and bound to 1 it acts on every
# member. A plume carries thrust and state for the parent's spacecraft count,
# while each member's plume check needs a count of one. Both are refused rather
# than remapped, so no effector silently moves to another spacecraft.
function _validate_ensemble_dynamic_effectors(args::SimulationConfiguration)
    spacecraft = args.dynamics_model.spacecraft
    n_members = length(spacecraft)
    # run_constellation_ensemble refuses an empty constellation before this check.
    n_members == 0 && return nothing
    member(k) = "member $(k) (spacecraft id $(spacecraft[k].id))"
    for (position, effector) in enumerate(args.dynamics_model.dynamic_effectors)
        problem = nothing
        for (field, index) in _ensemble_effector_bindings(effector)
            problem = if !(1 <= index <= n_members)
                "its $(field)=$(index) names no member of this $(n_members)-member ensemble"
            elseif index != 1
                "its $(field)=$(index) binds it to $(member(index)), whose spacecraft runs alone at " *
                "position 1, so it would never act there"
            elseif n_members > 1
                "its $(field)=1 binds it to $(member(1)), but every member's spacecraft runs alone at " *
                "position 1, so it would also act on $(member(2))"
            else
                nothing
            end
            problem === nothing || break
        end
        if problem === nothing && effector isa PlumeSurfaceInteraction.PlumeSurfaceInteractionModel
            thrusts = PlumeSurfaceInteraction._control_spacecraft_count(effector.control)
            problem = if thrusts != 1
                "it carries thrust and state for $(thrusts) spacecraft, but each member runs one, so " *
                "its plume check would fail in $(member(1))"
            elseif n_members > 1
                "it carries thrust and state for one spacecraft, but every member would run it, so it " *
                "would also act on $(member(2))"
            else
                nothing
            end
        end
        problem === nothing || throw(ArgumentError(
            "run_constellation_ensemble cannot split dynamic_effectors[$(position)] " *
            "($(nameof(typeof(effector)))) across its members: $(problem). Each member gets the whole " *
            "dynamic effector tuple, and spacecraft indices are not remapped. Use run_simulation for " *
            "the whole constellation, or one configuration per spacecraft with its own effectors."
        ))
    end
    return nothing
end

# With allow_gnc_effectors, every member receives the configuration-level guidance,
# navigation and control models unchanged and runs its spacecraft alone at run
# position 1. A model whose scope names run positions (a BoundSpacecraft, a
# CoupledSpacecraft or a SpacecraftSelection) would then act on every member, or
# fail in some, so it is refused, pointing to declaring it on its spacecraft. An
# ensemble of one runs its spacecraft at position 1 as the whole run would, so there
# a scope that names that position alone is kept, as for the dynamic effectors.
function _validate_ensemble_gnc_scopes(args::SimulationConfiguration)
    GNC = SimulationEngine.GNCRuntime
    spacecraft = args.dynamics_model.spacecraft
    groups = ((:guidance, args.guidance_model.guidance_effectors),
        (:navigation, args.navigation_model.navigation_effectors), (:control, args.control_model.control_effectors))
    for (group, models) in groups, (j, model) in enumerate(models)
        scope = GNC.spacecraft_scope(model)
        scope isa GNC.AllSpacecraft && continue
        length(spacecraft) == 1 && _ensemble_scope_positions(scope, spacecraft) == [1] && continue
        throw(ArgumentError(
            "run_constellation_ensemble: the configuration's $(SimulationEngine._gnc_scope_owner(group, j, model)) " *
            "declares spacecraft_scope $(SimulationModel.SimulationCallbacks._scope_text(scope)), but each " *
            "ensemble member runs its spacecraft alone, at run " *
            "position 1, with the configuration-level models unchanged, so it would act on every member or fail in " *
            "some. Declare it on the spacecraft it acts on (the SpacecraftModel's $(group) keyword), where each " *
            "member binds it to its own spacecraft, or give it AllSpacecraft() to act on every member."))
    end
    return nothing
end

# The run positions a GNC scope names among `spacecraft`, or `nothing` when it names
# one the run does not have.
_ensemble_scope_positions(scope::SimulationEngine.GNCRuntime.CoupledSpacecraft, spacecraft) =
    sort!(unique!([scope.primary; collect(scope.partners)]))
function _ensemble_scope_positions(scope, spacecraft)
    try
        return SimulationModel.resolve_spacecraft_scope(scope, spacecraft)
    catch err
        err isa ArgumentError || rethrow()
        return nothing
    end
end

function _validate_ensemble_uncoupled(args::SimulationConfiguration, allow_gnc_effectors::Bool)
    args.interlink_model === nothing || throw(ArgumentError(
        "run_constellation_ensemble cannot split an interlinked constellation into independent spacecraft. Use run_simulation instead."))
    _validate_ensemble_dynamic_effectors(args)
    allow_gnc_effectors && return _validate_ensemble_gnc_scopes(args)
    coupled_surfaces = String[]
    isempty(args.guidance_model.guidance_effectors) || push!(coupled_surfaces, "guidance_effectors")
    isempty(args.navigation_model.navigation_effectors) || push!(coupled_surfaces, "navigation_effectors")
    isempty(args.control_model.control_effectors) || push!(coupled_surfaces, "control_effectors")
    isempty(coupled_surfaces) && return nothing
    throw(ArgumentError(
        "run_constellation_ensemble requires an uncoupled constellation, but the configuration has " *
        "non-empty $(join(coupled_surfaces, ", ")). GNC effectors may couple satellites (for example " *
        "RPO planners or coordinated maneuvers), and each ensemble member propagates alone. If every " *
        "configuration-level effector acts on each satellite on its own (spacecraft_scope AllSpacecraft()), " *
        "opt in with allow_gnc_effectors=true. Declare GNC for one satellite on its SpacecraftModel instead, " *
        "which needs no flag; otherwise use the monolithic run_simulation path."
    ))
end

# Why `args` must run as one shared solve under `split=:auto`, or `nothing` when
# its spacecraft can be split. `args` has its effector scopes resolved.
function _auto_split_coupling(args::SimulationConfiguration)::Union{Nothing, String}
    args.interlink_model === nothing ||
        return "it has an interlink model, which couples the spacecraft"
    isempty(args.contact_models) ||
        return "it has contact models, which couple the spacecraft"
    isempty(args.external_propagators) ||
        return "it has externally propagated spacecraft, which are bodies of one scene"
    any(!isempty, (args.guidance_model.guidance_effectors, args.navigation_model.navigation_effectors,
                   args.control_model.control_effectors)) &&
        return "it has configuration-level guidance, navigation or control effectors, which may couple the spacecraft"
    SimulationEngine._config_has_cross_satellite_coupling(args) &&
        return "an effector couples the spacecraft"
    # Its scope names positions of the whole run, which a solve of one spacecraft lacks.
    any(e -> !(SimulationEngine.GNCRuntime.spacecraft_scope(e) isa SimulationEngine.GNCRuntime.AllSpacecraft),
        args.dynamics_model.dynamic_effectors) &&
        return "a dynamic effector declares its own spacecraft_scope, which names positions of the whole run"
    try
        _validate_ensemble_uncoupled(args, false)
    catch err
        err isa ArgumentError || rethrow()
        return err.msg
    end
    length(args.dynamics_model.spacecraft) > 1 || return "it has one spacecraft"
    return nothing
end

# The solves of `run_constellation_ensemble(args; split=:auto)`: `(groups, reason)`,
# each group the run positions of the spacecraft one solve runs. Every spacecraft
# runs alone, vacuum ones included, unless the configuration couples them, which
# makes one group of every spacecraft. `args` has its effector scopes resolved.
#
# Measured on a 64-core machine in one 64-thread process (file order, medians of
# 3): one solve per spacecraft on 1 thread each, all at once, took 3.45 s on 1
# aerobraking + 63 vacuum spacecraft against 5.27 s for sharing one solve among
# the vacuum ones (that shared solve was the longest); 6.64 against 6.32 s on 8+56
# and 29.83 against 29.60 s on 32+32. All at once also beat 32 at a time on every
# layout (3.45 vs 3.71, 6.64 vs 6.76, 29.83 vs 29.88 s). One machine, Mars
# aerobraking constellations only.
function _auto_split_groups(args::SimulationConfiguration)
    n = length(args.dynamics_model.spacecraft)
    coupling = _auto_split_coupling(args)
    coupling === nothing || return ([collect(1:n)], coupling)
    return ([[k] for k in 1:n], "each of the $(n) spacecraft runs alone")
end

# The route tuning of an automatic split. The caller did not ask for a split, so it
# did not prepare process workers: a member whose models need a package loaded only
# in this process (the energy-depletion provider, SpaceAGORAEDG) fails on a fresh
# worker. The split stays in this process, as `run_monte_carlo` does for a sample
# function it knows nothing about, unless the caller passes its own `route_tuning`.
_auto_split_route_tuning(route_tuning) =
    route_tuning === nothing ? _monte_carlo_tuning(nothing, nothing) : route_tuning

# The configuration of each solve of `groups`, each one spacecraft.
_ensemble_solve_configurations(args::SimulationConfiguration, groups) = [
    _ensemble_member_configuration(args, args.dynamics_model.spacecraft[group[1]], group[1],
                                   length(args.dynamics_model.spacecraft))
    for group in groups]

"""
    run_constellation_ensemble(args::SimulationConfiguration; fail_fast=false,
                               allow_gnc_effectors=false, merge_results=false,
                               split=(merge_results ? :auto : :always),
                               run_kwargs...) -> MonteCarloResult or ConstellationEnsembleResult

Propagate each spacecraft of a multi-satellite `SimulationConfiguration` as an
independent single-satellite simulation, parallelized across satellites with the
[`run_monte_carlo`](@ref) worker-task runner.

For constellations whose members do not interact dynamically, this outer-level split
replaces the monolithic coupled state vector, which has two costs: per-timestep thread
dispatch across satellites (whose overhead dominates when per-satellite work is light),
and a shared adaptive timestep that forces every satellite to the global minimum step.
Each ensemble member instead dispatches to a worker once for its entire propagation and
keeps its own adaptive step size.

Sample `i` of the returned [`MonteCarloResult`](@ref) holds the `run_simulation` return
value for spacecraft `i` (in `args.dynamics_model.spacecraft` order) in `value`. When
result saving, checkpointing, or checkpoint resume is enabled, each member uses
per-satellite `sat_<index>_id_<spacecraft id>` subdirectories so members do not read or
clobber each other's files. The index is zero-padded to the digits of the member count
(`sat_01` to `sat_12` for twelve members), so the folders sort in member order. On resume,
a member with a checkpoint only under its unpadded folder (written by SpaceAGORA 0.4 or
earlier, `sat_1_id_1`) resumes from that folder and keeps writing to it.

# Parallel execution

The ensemble starts its members on threads and adds process workers only when
the remaining work earns their startup, exactly as [`run_monte_carlo`](@ref)
does; with one member or one thread and no worthwhile pool it runs serially:

```julia
result = run_constellation_ensemble(args; return_solution=true)
solutions = [sample.value for sample in result.successful]
```

The `threads` keyword was removed. It is still accepted: it is ignored, with a
one-time warning. While more than one worker is active the runner declares an
outer split so inner thread policies yield to it, and an ensemble started inside
another campaign's worker yields to the enclosing split.

Isolation: when more than one worker is active, each member solves a `deepcopy` of its
configuration taken inside its worker task, because model state such as
`environment_model.planet.L_PI` is mutated during a solve and must never be shared
between concurrent members. The copy replaces (not adds to) `run_simulation`'s own
`isolate_state` copy, so the total cost matches a plain isolated run; an explicit
`isolate_state=false` is ignored under parallel execution.

`route_tuning` drives the internal routing machinery the benchmark harness
measures (see `SpaceAGORA.ParallelProfiles`); it is not needed to parallelize an
ensemble.

The configuration must be uncoupled: `interlink_model` must be `nothing`, and configuration-level guidance, navigation, and control
effector tuples must be empty, because effectors that coordinate several satellites cannot
act across ensemble members. If every configuration-level effector acts on each satellite on
its own, with `spacecraft_scope` `AllSpacecraft()`, pass `allow_gnc_effectors=true` to opt in;
the effectors are passed to every member unchanged, so spacecraft indices are not remapped,
and a configuration-level model whose `spacecraft_scope` names run positions
(`BoundSpacecraft`, `CoupledSpacecraft` or a `SpacecraftSelection`) is refused with an
`ArgumentError` (since SpaceAGORA 0.7.0): it would act on every member, or fail in some,
unless the ensemble has one member and the scope names position 1 alone. A model that
picks its spacecraft by an index field of its own without declaring `spacecraft_scope`
is not detected. GNC declared on a `SpacecraftModel` (its `guidance`,
`navigation` and `control` keywords) always travels with that spacecraft, is bound to index 1
in its member run, and needs no flag.

Every member runs its spacecraft alone at run position 1 with the whole dynamic effector
tuple, so a dynamic effector bound to a spacecraft by run position cannot be split:
one with a `spacecraft_index`, `chaser_index` or `target_index` (such as
`RobotArmReactionEffector` and `ReactionWheelMomentumModel`), and the per-spacecraft
`PlumeSurfaceInteractionModel`. The ensemble refuses such an effector with an
`ArgumentError` naming it and the member, with or without `allow_gnc_effectors`, unless
the ensemble has one member and the effector is bound to position 1.

# Merged results

With `merge_results=true` the call returns a [`ConstellationEnsembleResult`](@ref):
the `MonteCarloResult` as `campaign`, plus a `members` table with every member's
saved rows and its identity (`spacecraft`, `spacecraft_id`, `plane`, `slot`, in
the long layout's columns, see [`long_table`](@ref)) and a `constellation` table
with one row per member: its identity, folder, status and last saved row. With
`results=true` it also writes `constellation_members.feather` (and `.csv` with
`save_csv`) and `constellation_summary.csv` in `results_directory`, beside the
member folders. Each member's own files, solve and sample `value` are what they
are without the keyword. The merged tables hold every saved row in memory;
`SPACEAGORA_RESULTS_THIN_STRIDE` and `SPACEAGORA_RESULTS_FINAL_ONLY` thin each
member's rows. With `merge_results=true` the default `split=:auto` may run fewer solves
than members (see Automatic splitting below); the result
has the same form. `merge_results=true` with `return_solver_metadata=true` is
refused before any member runs, and so is a run-wide save field whose column
prefix is a per-spacecraft field's.

Save fields passed with `save_fields` run in each member, which has one
spacecraft: build them from a member's configuration, not from the whole
constellation's, whose default fields are sized for every spacecraft.

```julia
res = run_constellation_ensemble(args; merge_results=true)
plane_two = res.members[coalesce.(res.members.plane .== 2, false), :]
res.constellation[:, [:spacecraft, :spacecraft_id, :success, :time]]
```

# Automatic splitting

`split=:auto`, the default with `merge_results=true`, chooses how many solves
run the constellation, and returns a [`ConstellationEnsembleResult`](@ref)
whatever it chooses. Only the merged result holds every outcome, so without
`merge_results=true` the default is `split=:always`, and passing `split=:auto` is
an `ArgumentError`.

Each spacecraft runs in a solve of its own, on one inner thread, and the solves
run at once, as many as there are members up to the thread count, unless a forced
campaign plan or an enclosing campaign decides otherwise. A solve of its own costs
a little setup but never waits on another spacecraft's step.

Any coupling keeps the whole constellation in one shared solve, not only the
spacecraft it links: an interlink, contact models, external propagators,
configuration-level guidance, navigation or control effectors, a cross-satellite
effector, a dynamic effector that declares its own `spacecraft_scope`, any other
configuration the split refuses, or a single spacecraft. A
coupled configuration is never an error under `:auto`, and neither is a
spacecraft whose solve the split cannot build: `:auto` then keeps one shared solve
too. Configuration-level guidance, navigation or control keeps one solve even with
`allow_gnc_effectors=true`; pass `split=:always` to split it. An effector that
declares its own `spacecraft_scope` names positions of the whole run, so it keeps
one shared solve; wrap it in `scoped` to let the constellation split.

The choice is logged with its reason and stored: the result's `split_reason` holds the reason, and the `constellation` table's `solve` column gives the index of
the solve that ran each spacecraft. `campaign` has one sample per solve. A
solve of one spacecraft writes its results and checkpoints in `sat_<index>_id_<id>`
under the results directory. A failed solve fails the spacecraft it ran (or throws
with `fail_fast=true`).
`split=:never` (also with `merge_results=true`) always runs the one shared solve
and returns it in the same form, as a baseline for `:auto`; `split=:always` runs
one solve per spacecraft.
An automatic split runs its solves in this process, on threads, and starts no
process workers, which would lack packages loaded only here (such as
SpaceAGORAEDG); pass `route_tuning` to let the router choose the process pool.

Remaining keyword arguments are forwarded to [`run_simulation`](@ref) (for example
`return_solution=true`).
"""
function run_constellation_ensemble(
    args::SimulationConfiguration;
    threads=nothing,
    fail_fast::Bool=false,
    allow_gnc_effectors::Bool=false,
    merge_results::Bool=false,
    split::Symbol=(merge_results ? :auto : :always),
    route_tuning::Union{Nothing, OuterRouteTuning}=nothing,
    run_kwargs...
)
    # min_atmospheric (removed before 0.8.0 was tagged) would otherwise pass silently to run_simulation.
    haskey(run_kwargs, :min_atmospheric) && throw(ArgumentError(
        "run_constellation_ensemble: min_atmospheric was removed; split=:auto now gives each spacecraft " *
        "its own solve."))
    split in (:always, :auto, :never) || throw(ArgumentError(
        "run_constellation_ensemble: split must be :always, :auto or :never; got :$(split)."))
    split !== :always && !merge_results && throw(ArgumentError(
        "run_constellation_ensemble with split=:$(split) requires merge_results=true, so that the split and the " *
        "one-solve case return the same ConstellationEnsembleResult."))
    # Under :auto and :never, external propagators keep one solve, not an error.
    split !== :always || isempty(args.external_propagators) || throw(ArgumentError(
        "run_constellation_ensemble does not support externally propagated spacecraft (args.external_propagators): " *
        "the owned spacecraft are coupled bodies of one scene and cannot be split into independent members."))
    spacecraft = args.dynamics_model.spacecraft
    isempty(spacecraft) && throw(ArgumentError(
        "run_constellation_ensemble requires at least one spacecraft in args.dynamics_model.spacecraft."
    ))
    # Scoped effectors are resolved against the whole constellation first, so the
    # checks below see the effectors themselves; each member then keeps the
    # effectors whose scope holds its position, unscoped.
    whole = args
    args = SimulationEngine._resolve_effector_scopes(args)
    # Refused here rather than by every member.
    args.simulation_settings.results_layout in (:wide, :long) || throw(ArgumentError(
        "SimulationSettings.results_layout must be :wide or :long; got :$(args.simulation_settings.results_layout)."))
    if merge_results
        # run_simulation refuses this pair with return_results, which every
        # member of a merged ensemble runs with.
        get(run_kwargs, :return_solver_metadata, false) === true && throw(ArgumentError(
            "run_constellation_ensemble with merge_results=true cannot return solver metadata: each member runs " *
            "with return_results=true, which run_simulation refuses with return_solver_metadata=true."))
        _validate_merged_save_fields(run_kwargs)
    end
    # The keyword checks above hold for every outcome of :auto.
    split === :never && return _run_constellation_one_solve(whole, run_kwargs, fail_fast, "split=:never")
    groups = [[k] for k in eachindex(spacecraft)]
    reason = "split=:always, one solve per spacecraft"
    member_configs = nothing
    if split === :auto
        groups, reason = _auto_split_groups(args)
        if length(groups) > 1
            try
                member_configs = _ensemble_solve_configurations(args, groups)
            catch err
                # A solve the split cannot build is not an error under :auto, as a coupled
                # configuration is not: the run keeps one shared solve.
                err isa ArgumentError || rethrow()
                groups, reason = [collect(eachindex(spacecraft))], "its spacecraft cannot be split: $(err.msg)"
            end
        end
        @info "run_constellation_ensemble split=:auto: $(length(groups)) " *
              "$(length(groups) == 1 ? "solve" : "solves") because $(reason); groups of run positions: $(groups)"
        length(groups) == 1 && return _run_constellation_one_solve(whole, run_kwargs, fail_fast, reason)
    end
    _validate_ensemble_uncoupled(args, allow_gnc_effectors)
    SimulationEngine._warn_repeated_spacecraft_ids(args)
    member_configs === nothing && (member_configs = _ensemble_solve_configurations(args, groups))

    warn_removed_campaign_keywords("run_constellation_ensemble", nothing, threads)
    SimulationEngine._note_single_thread_once()
    ParallelProfiles.warn_removed_env_once()
    # A caller's own route_tuning keeps the router's choice of concurrency.
    all_at_once = split === :auto && route_tuning === nothing
    split === :auto && (route_tuning = _auto_split_route_tuning(route_tuning))
    campaign = _run_constellation_members(args, member_configs, fail_fast,
                                          route_tuning, run_kwargs, merge_results; all_at_once)
    merge_results || return campaign
    return _constellation_ensemble_result(args, member_configs, campaign, reason)
end

# Whether the caller set the inner thread budget by hand: a forced plan with a
# width, or SPACEAGORA_INNER_THREAD_BUDGET above 0 (0 means automatic).
_inner_budget_set_by_hand() =
    ParallelProfiles.forced_plan().rhs_width !== nothing ||
    something(tryparse(Int, strip(get(ENV, "SPACEAGORA_INNER_THREAD_BUDGET", "0"))), 1) > 0

# A solve of one spacecraft runs on one inner thread. Measured on a 64-core
# machine with heavy aerobraking singles only: one alone took 22.05 s on 1
# thread, 22.30 on 8 and 22.46 on 21, and 64 at once in a 64-thread process took
# 29.46 s (median of 3) on the router's 2-thread share against 28.92 s on 1.
# A budget set by hand wins.
function _with_member_inner_budget(f, config::SimulationConfiguration)
    (length(config.dynamics_model.spacecraft) == 1 && !_inner_budget_set_by_hand()) || return f()
    return ParallelProfiles.with_outer_split(f, 1)
end

function _run_constellation_members(args::SimulationConfiguration, member_configs, fail_fast::Bool,
                                    route_tuning, run_kwargs, merge_results::Bool=false;
                                    all_at_once::Bool=false)
    # The planner may route this campaign to threaded execution, so members must
    # be isolated: a per-member deepcopy inside the worker replaces
    # run_simulation's own isolate_state copy (cost-equivalent when the route is
    # serial, required when it is threaded).
    adaptive_kwargs = Dict{Symbol, Any}(pairs(run_kwargs))
    adaptive_kwargs[:isolate_state] = false
    run_member_isolated = idx -> _with_member_inner_budget(member_configs[idx]) do
        _constellation_member_run(deepcopy(member_configs[idx]), adaptive_kwargs, merge_results)
    end
    # A member propagates one satellite.
    features = campaign_route_features(args; samples=length(member_configs), n_sats=1)
    tuning = route_tuning === nothing ? _campaign_route_tuning() : route_tuning
    # Every member at once on threads, bounded by the thread count. A forced
    # campaign plan, an enclosing campaign or a single thread leave the router in charge.
    width = min(length(member_configs), Base.Threads.nthreads())
    # A member with several spacecraft may run a Polyester `@batch` on more than one thread, and
    # that needs the idle threads free: parked, it would spin with no helper to run its batch.
    park_width = all(c -> length(c.dynamics_model.spacecraft) == 1, member_configs) ?
                 _parked_campaign_width(length(member_configs), all_at_once) : 0
    if park_width > 0 && Base.Threads.atomic_cas!(_PARKED_CAMPAIGN, false, true) == false
        try
            return _run_parked_threads(run_member_isolated, length(member_configs), park_width, fail_fast)
        finally
            _PARKED_CAMPAIGN[] = false
        end
    end
    if all_at_once && width > 1 && _forced_campaign_plan(length(member_configs)) === nothing &&
       !ParallelPolicy.outer_parallel_active()
        plan = (route=:threads, threads=width, inner_thread_budget=1, local_slots=0, gc_first=false)
        return _run_campaign_with_route_env(
            run_member_isolated, MonteCarloSpec(seeds=collect(1:length(member_configs)), threads=width, fail_fast=fail_fast), plan)
    end
    return _run_campaign_adaptive(
        run_member_isolated,
        1:length(member_configs);
        fail_fast=fail_fast,
        features=features,
        tuning=tuning
    )
end

# Idle default-pool threads spin in the scheduler's queue scan and slow the busy
# solves beside them. Measured on one 64-core machine with Mars constellations
# (trx50, 3 rounds): parking the unused threads of a 64-thread process in a
# GC-safe wait made 16 solves 8.39 s instead of 9.09 s, 64 solves 29.62 s
# instead of 30.93 s, and 8 solves 6.22 s instead of 6.52 s, 1.3 to 3.7% faster
# than a separate `-t W` process. Not measured on other machines or workloads.
#
# Parking applies to a campaign of single-thread solves on the threads route:
# the all-at-once default, or a forced `threads@wN+b1` plan. It never parks the
# interactive pool or the calling thread, and the calling thread never works:
# once the workers drain the queue the caller needs a thread to resume on, and
# a default-pool thread that stays free also serves tasks a solve spawns
# (timers, I/O, the GRAM process service). A caller on the interactive thread
# (a REPL, or the default Julia layout for interactive work) leaves every
# default-pool thread for solves; one on a default-pool thread costs one.
# Without three threads, with a budget set by hand, or inside another
# campaign, it does not apply.

# One parked campaign at a time. outer_parallel_active is task-scoped, so a second campaign
# from another task would pin its workers onto the same threads and each could wait behind the
# other's parked worker; it runs unparked instead.
const _PARKED_CAMPAIGN = Base.Threads.Atomic{Bool}(false)

# The last parked campaign, for tests. It keeps counts, never the tasks: a finished task still
# references its closure, which would keep every sample of that campaign alive.
const _LAST_PARK = Ref((threads=0, all_done=true))

# The default-pool threads that may run solves: all but the caller's.
_park_worker_tids() = filter(!=(Base.Threads.threadid()), Base.Threads.threadpooltids(:default))

function _parked_campaign_width(n::Int, all_at_once::Bool)::Int
    (Base.Threads.nthreads() >= 3 && !_inner_budget_set_by_hand() &&
     !ParallelPolicy.outer_parallel_active()) || return 0
    forced = _forced_campaign_plan(n)
    want = if forced === nothing
        all_at_once ? min(n, Base.Threads.nthreads()) : 0
    else
        forced.route === :threads && forced.inner_thread_budget == 1 ? forced.threads : 0
    end
    width = min(want, length(_park_worker_tids()))
    return width > 1 ? width : 0
end

# A uv_sem_t is 32 bytes on Linux, but its size is platform-specific and Julia
# does not expose it, so allocate generously.
const _UV_SEM_BYTES = 128

# Runs `n` members on `width` worker tasks, each pinned to its own default-pool
# thread, and parks the remaining worker-eligible threads in a GC-safe
# semaphore wait until the campaign ends, workers included once the queue is empty.
function _run_parked_threads(run_member, n::Int, width::Int, fail_fast::Bool)::MonteCarloResult
    order = _park_worker_tids()
    parked_tids = order[(width + 1):end]
    sem = Ptr{Cvoid}(Libc.malloc(_UV_SEM_BYTES))
    ccall(:uv_sem_init, Cint, (Ptr{Cvoid}, Cuint), sem, 0) == 0 || (Libc.free(sem); error("uv_sem_init failed"))
    tasks = Task[]
    samples = Vector{Union{Nothing, MonteCarloSampleResult}}(nothing, n)
    next = Base.Threads.Atomic{Int}(0)
    stop = Base.Threads.Atomic{Bool}(false)
    drained = Channel{Nothing}(width)
    function start(tid, body)
        t = Task(body)
        t.sticky = true
        ccall(:jl_set_task_tid, Cint, (Any, Cint), t, tid - 1)
        push!(tasks, t)
        schedule(t)
    end
    park() = @ccall gc_safe=true uv_sem_wait(sem::Ptr{Cvoid})::Cint
    started = time_ns()
    try
        with_outer_split_share(1) do
            for tid in parked_tids
                start(tid, park)
            end
            for tid in order[1:width]
                start(tid, () -> begin
                    # A worker that throws still reports drained, or the caller would wait forever.
                    try
                        while !stop[]
                            index = Base.Threads.atomic_add!(next, 1) + 1
                            index > n && break
                            sample = _stamp_finished(_run_monte_carlo_sample(run_member, index, index))
                            samples[index] = sample
                            if fail_fast && !sample.success
                                stop[] = true
                            end
                        end
                    finally
                        put!(drained, nothing)
                    end
                    park()
                end)
            end
            for _ in 1:width
                take!(drained)
            end
        end
    finally
        stop[] = true
        for _ in tasks
            ccall(:uv_sem_post, Cvoid, (Ptr{Cvoid},), sem)
        end
        foreach(wait, tasks)
        ccall(:uv_sem_destroy, Cvoid, (Ptr{Cvoid},), sem)
        Libc.free(sem)
        _LAST_PARK[] = (threads=length(parked_tids), all_done=all(istaskdone, tasks))
    end
    elapsed_s = (time_ns() - started) / 1.0e9
    completed = MonteCarloSampleResult[s for s in samples if s !== nothing]
    fail_fast && _throw_first_monte_carlo_failure(completed)
    _GC_DEBT[] = true
    return MonteCarloResult(completed, elapsed_s, width)
end
