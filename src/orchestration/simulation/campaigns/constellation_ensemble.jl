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

# Whether a spacecraft with initial condition `ic` starts inside the atmosphere:
# its osculating periapsis radius is below `boundary`, the planet's radius plus
# the entry interface altitude, in meters. `mu` is the planet's gravitational
# parameter (m^3/s^2). The periapsis is `h^2 / (mu (1 + e))`, valid for every
# conic, so an orbit that is hyperbolic or parabolic is judged by the periapsis
# it would pass. A condition that gives no periapsis (zero angular momentum, a
# zero or non-finite state, an unknown initial-condition type) is not
# atmospheric; this function never throws.
function _starts_in_atmosphere(ic, mu::Real, boundary::Real)::Bool
    periapsis = _initial_periapsis_radius(ic, mu)
    return isfinite(periapsis) && 0 < periapsis < boundary
end

_initial_periapsis_radius(ic, mu) = NaN
function _initial_periapsis_radius(ic::SimulationModel.InitialCondition, mu)
    (ic.a > 0 && 0 <= ic.e < 1) || (ic.a < 0 && ic.e > 1) || return NaN
    return ic.a * (1 - ic.e)
end
function _initial_periapsis_radius(ic::SimulationModel.CartesianInitialCondition, mu)
    r, v = ic.pos, ic.vel
    h2 = sum(abs2, LinearAlgebra.cross(r, v))
    rnorm = sqrt(sum(abs2, r))
    (isfinite(h2) && h2 > 0 && isfinite(rnorm) && rnorm > 0 && mu > 0) || return NaN
    evec = ((sum(abs2, v) - mu / rnorm) .* r .- LinearAlgebra.dot(r, v) .* v) ./ mu
    return h2 / (mu * (1 + sqrt(sum(abs2, evec))))
end

# The number of spacecraft of `args` that start inside the atmosphere.
function _atmospheric_count(args::SimulationConfiguration)::Int
    environment = args.environment_model
    boundary = environment.planet.Rp_e + 1e3 * environment.EI
    return count(sc -> _starts_in_atmosphere(sc.initial_condition, environment.planet.μ, boundary),
                 args.dynamics_model.spacecraft)
end

# Whether `run_constellation_ensemble(args; split=:auto)` splits `args` into
# independent members: `(split, reason)`. A configuration the split cannot
# represent, or one that starts too few spacecraft in the atmosphere to repay
# the per-member solves, stays one shared solve. `args` has its effector scopes
# resolved.
function _auto_split_decision(args::SimulationConfiguration, min_atmospheric::Integer)
    args.interlink_model === nothing ||
        return (false, "it has an interlink model, which couples the spacecraft")
    isempty(args.contact_models) ||
        return (false, "it has contact models, which couple the spacecraft")
    isempty(args.external_propagators) ||
        return (false, "it has externally propagated spacecraft, which are bodies of one scene")
    any(!isempty, (args.guidance_model.guidance_effectors, args.navigation_model.navigation_effectors,
                   args.control_model.control_effectors)) &&
        return (false, "it has configuration-level guidance, navigation or control effectors, which may couple the spacecraft")
    SimulationEngine._config_has_cross_satellite_coupling(args) &&
        return (false, "an effector couples the spacecraft")
    try
        _validate_ensemble_uncoupled(args, false)
    catch err
        err isa ArgumentError || rethrow()
        return (false, err.msg)
    end
    spacecraft = args.dynamics_model.spacecraft
    length(spacecraft) > 1 || return (false, "it has one spacecraft")
    atmospheric = _atmospheric_count(args)
    atmospheric >= min_atmospheric ||
        return (false, "$(atmospheric) of $(length(spacecraft)) spacecraft start in the atmosphere, fewer than min_atmospheric=$(min_atmospheric)")
    return (true, "$(atmospheric) of $(length(spacecraft)) spacecraft start in the atmosphere, at least min_atmospheric=$(min_atmospheric)")
end

# The route tuning of an automatic split. The caller did not ask for a split, so it
# did not prepare process workers: a member whose models need a package loaded only
# in this process (the energy-depletion provider, SpaceAGORAEDG) fails on a fresh
# worker. The split stays in this process, as `run_monte_carlo` does for a sample
# function it knows nothing about, unless the caller passes its own `route_tuning`.
_auto_split_route_tuning(route_tuning) =
    route_tuning === nothing ? _monte_carlo_tuning(nothing, nothing) : route_tuning

"""
    run_constellation_ensemble(args::SimulationConfiguration; fail_fast=false,
                               allow_gnc_effectors=false, merge_results=false,
                               split=(merge_results ? :auto : :always), min_atmospheric=4,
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
member's rows. With `merge_results=true` the default `split=:auto` may run one
shared solve instead of the members (see Automatic splitting below); the result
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

`split=:auto`, the default with `merge_results=true`, chooses between the split
described above and one shared [`run_simulation`](@ref) of the whole
constellation, and returns a [`ConstellationEnsembleResult`](@ref) either way.
Only the merged result holds both outcomes, so without `merge_results=true` the
default is `split=:always`, the split, and passing `split=:auto` is an
`ArgumentError`. Pass `split=:always` to split a merged run whatever the
decision would be. The split
pays when most spacecraft spend the run in the atmosphere, where a shared solve
forces every spacecraft to the smallest step; it does not pay when most are in
vacuum. The call keeps one shared solve when the spacecraft are coupled (an
interlink, contact models, external propagators, configuration-level guidance,
navigation or control effectors, a cross-satellite effector, or any other
configuration the split refuses), when there is one spacecraft, or when fewer
than `min_atmospheric` spacecraft start in the atmosphere, meaning an initial
osculating periapsis radius below the planet's equatorial radius plus the entry
interface altitude. A coupled configuration is never an error under `:auto`.
Each decision is logged with its reason. Configuration-level guidance,
navigation or control keeps one solve even with `allow_gnc_effectors=true`; pass
`split=:always` to split it. A failed shared solve fails every member (or throws
with `fail_fast=true`). In the one-solve case, `campaign` has
one sample holding the run (and `elapsed_s` of every row of `constellation` is
the whole run's), and `members` and `constellation` have the columns the split
gives. The default `min_atmospheric=4` comes from a one-orbit Mars set of
aerobrakers and vacuum spacecraft at 16 threads, the split on a 16-worker
process pool: with 1 aerobraker and 63 in vacuum the shared solve took 6.0 s
and the split 9.5 s; with 4 aerobrakers alone, 32.8 s against 16.2 s; with 8
aerobrakers and 56 in vacuum, 50.8 s against 13.7 s. The split wins only when
the campaign runner runs its members in parallel: in an earlier run of the same
set whose runner ran the 4 members serially, the split lost (82.3 s against
73.0 s). Counts of 2 and 3 are unmeasured, hence the keyword.
`split=:never` (also with `merge_results=true`) always runs the one shared solve
and returns it in the same form, as a baseline for `:auto`.
An automatic split runs its members in this process, on threads, and starts no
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
    min_atmospheric::Int=4,
    route_tuning::Union{Nothing, OuterRouteTuning}=nothing,
    run_kwargs...
)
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
    # The keyword checks above hold for both outcomes of :auto.
    split === :never && return _run_constellation_one_solve(whole, run_kwargs, fail_fast)
    if split === :auto
        splits, reason = _auto_split_decision(args, min_atmospheric)
        @info "run_constellation_ensemble split=:auto: " *
              "$(splits ? "one solve per spacecraft" : "one shared solve") because $(reason); " *
              "$(_atmospheric_count(args)) spacecraft start in the atmosphere, min_atmospheric=$(min_atmospheric)"
        splits || return _run_constellation_one_solve(whole, run_kwargs, fail_fast)
    end
    _validate_ensemble_uncoupled(args, allow_gnc_effectors)
    SimulationEngine._warn_repeated_spacecraft_ids(args)

    member_configs = [
        _ensemble_member_configuration(args, sc, idx, length(spacecraft))
        for (idx, sc) in enumerate(spacecraft)
    ]

    warn_removed_campaign_keywords("run_constellation_ensemble", nothing, threads)
    SimulationEngine._note_single_thread_once()
    ParallelProfiles.warn_removed_env_once()
    split === :auto && (route_tuning = _auto_split_route_tuning(route_tuning))
    campaign = _run_constellation_members(args, member_configs, fail_fast,
                                          route_tuning, run_kwargs, merge_results)
    merge_results || return campaign
    return _constellation_ensemble_result(args, member_configs, campaign)
end

function _run_constellation_members(args::SimulationConfiguration, member_configs, fail_fast::Bool,
                                    route_tuning, run_kwargs, merge_results::Bool=false)
    # The planner may route this campaign to threaded execution, so members must
    # be isolated: a per-member deepcopy inside the worker replaces
    # run_simulation's own isolate_state copy (cost-equivalent when the route is
    # serial, required when it is threaded).
    adaptive_kwargs = Dict{Symbol, Any}(pairs(run_kwargs))
    adaptive_kwargs[:isolate_state] = false
    run_member_isolated = idx -> _constellation_member_run(
        deepcopy(member_configs[idx]), adaptive_kwargs, merge_results
    )
    # Each ensemble member propagates one satellite, so the routed workload
    # is single-sat per sample regardless of the constellation size.
    features = campaign_route_features(args; samples=length(member_configs), n_sats=1)
    tuning = route_tuning === nothing ? _campaign_route_tuning() : route_tuning
    return _run_campaign_adaptive(
        run_member_isolated,
        1:length(member_configs);
        fail_fast=fail_fast,
        features=features,
        tuning=tuning
    )
end
