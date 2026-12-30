# Never inlined: the serial tuple loop and the threaded/flat closures would
# otherwise each get their own compilation of the effector kernels, and LLVM's
# per-context fusion of StaticArrays' `muladd` products can round differently.
@noinline function _evaluate_dynamic_effector(
    effector,
    sc_view,
    state_sample,
    p,
    sat_idx::Int,
    t::Float64,
)::Tuple{SVector{3, Float64}, SVector{3, Float64}}
    if _wrench_method_available(effector)
        state_sample === nothing && error("wrench-based effector evaluation requires a typed StateSample.")
        req = SimulationModel.environment_requirements(effector)
        env = sample_environment_with_reusable_buffers(req, effector, sc_view, p, sat_idx, t)
        return SimulationModel.wrench_caching!(effector, state_sample, env, t, p, sat_idx)
    end
    return _force_torque_without_wrench(effector, sc_view, p, sat_idx)
end

# Models evaluated without `wrench`: the harmonics model, which has `wrench` but
# is evaluated here, through its kernel with preallocated workspaces (see
# `_wrench_method_available`). The pre-run check refuses any other model without
# `wrench`, except a per-link model in a run that applies live-pose loads to
# articulated spacecraft, which reaches it only through `link_wrench`.
_force_torque_without_wrench(effector, sc_view, p, sat_idx::Int) = throw(ArgumentError(
    "$(nameof(typeof(effector))) has no method wrench(model, x::StateSample, env::EnvironmentSample, t::Float64)."))
@inline function _force_torque_without_wrench(effector::SimulationModel.GravitationalHarmonicsModel, sc_view, p, sat_idx::Int)
    prefilled = _prefilled_harmonics_force(effector, p, sat_idx)
    prefilled === nothing || return (prefilled, SVector{3, Float64}(0.0, 0.0, 0.0))
    return SimulationModel.DynamicEffectors.PerturbationEffectors._harmonics_force_torque(effector, sc_view, p, sat_idx)
end

# The force `_prefill_harmonics_forces!` computed for spacecraft `sat_idx`, or
# `nothing` outside its window or for a model it did not compute.
@inline function _prefilled_harmonics_force(effector, p, sat_idx::Int)
    p === nothing && return nothing
    model_id, eff_idx = p.shared_buffers.rhs_harmonics_prefill[]
    model_id == objectid(effector) || return nothing
    forces = p.shared_buffers.rhs_harmonics_prefill_forces[]
    return @inbounds SVector{3, Float64}(forces[1, eff_idx, sat_idx], forces[2, eff_idx, sat_idx], forces[3, eff_idx, sat_idx])
end

# One effector's force on spacecraft `sat_idx` in the inertial frame, by the
# route `_evaluate_dynamic_effector` takes (`wrench`, or the harmonics kernel),
# for callbacks that read it, such as the accelerometer. Neither the right-hand
# side's environment buffers nor the effector's caches are written.
function _effector_force_ii(effector, sc_view, state_sample, p, sat_idx::Int, t::Float64)::SVector{3, Float64}
    if _wrench_method_available(effector)
        env = sample_environment(SimulationModel.environment_requirements(effector), effector, sc_view, p, sat_idx, t;
            write_buffers=false)
        force, _ = SimulationModel.wrench(effector, state_sample, env, t)
        return SVector{3, Float64}(force)
    end
    force, _ = _force_torque_without_wrench(effector, sc_view, p, sat_idx)
    return SVector{3, Float64}(force)
end

@inline function _solver_partition_validated(effector)::Symbol
    partition = SimulationModel.solver_partition(effector)
    if partition === :implicit || partition === :explicit
        return partition
    end
    throw(ArgumentError(
        "solver_partition($(nameof(typeof(effector)))) must return :implicit or :explicit, got $(repr(partition))."
    ))
end

@inline _effector_in_partition(effector, partition::Symbol)::Bool =
    _solver_partition_validated(effector) === partition

@inline function _partition_needs_state_sample(
    dynamic_effectors::Tuple,
    partition::Symbol,
)::Bool
    return _any_effector(e -> _effector_in_partition(e, partition) && _wrench_method_available(e), dynamic_effectors)
end

@inline function _partition_selected_count(
    dynamic_effectors::Tuple,
    partition::Symbol,
)::Int
    return _count_effectors(e -> _effector_in_partition(e, partition), dynamic_effectors)
end

# `any(f, dynamic_effectors)` and `for effector in dynamic_effectors` copy each
# effector that is a struct with reference fields into a new heap object, for the
# same reason as the chain below. This peels the tuple the same way: `f` sees each
# effector at its concrete type, and the first `true` stops the walk.
@inline _any_effector(f, ::Tuple{}) = false
@inline _any_effector(f, effs::Tuple) = f(first(effs)) || _any_effector(f, Base.tail(effs))
@inline _count_effectors(f, ::Tuple{}) = 0
@inline _count_effectors(f, effs::Tuple) = Int(f(first(effs))) + _count_effectors(f, Base.tail(effs))

# Type-stable replacement for `for effector in dynamic_effectors`.
#
# `dynamic_effectors` is a heterogeneous tuple whose eltype is the abstract
# AbstractForceTorqueModel, so iterating it leaves the loop variable abstract:
# _evaluate_dynamic_effector becomes a dynamic dispatch and the force/torque it
# returns are inferred as Any, which boxes on every accumulate. Measured
# directly: 240 bytes per iteration for the 3-effector (gravity + SRP + aero)
# mix, versus 0 bytes for a homogeneous 1-tuple. That per-satellite,
# per-RHS-call cost is a large part of why the atmosphere constellation cases
# allocate ~30 GB per solve while the single-effector vacuum cases allocate
# ~1.6 GB, and allocation is what caps their thread scaling.
#
# Peeling one element at a time via Base.tail gives every recursion level a
# concretely typed `first(effs)`, so the chain unrolls at compile time and stays
# allocation-free. Effector tuples are small (1-5 entries), so recursion depth is
# not a concern.
@inline _accumulate_effector_chain!(
    forces::MVector{3, Float64},
    torques::MVector{3, Float64},
    ::Tuple{},
    sc_view,
    state_sample,
    p,
    sat_idx::Int,
    t::Float64,
)::Nothing = nothing

@inline function _accumulate_effector_chain!(
    forces::MVector{3, Float64},
    torques::MVector{3, Float64},
    effs::Tuple,
    sc_view,
    state_sample,
    p,
    sat_idx::Int,
    t::Float64,
)::Nothing
    force, torque = _evaluate_dynamic_effector(first(effs), sc_view, state_sample, p, sat_idx, t)
    # Broadcast, matching the loop this replaced: the type-stability win comes
    # from peeling the tuple, not from rewriting the accumulate, and keeping the
    # original expression avoids gratuitously perturbing floating-point rounding.
    forces .+= force
    torques .+= torque
    return _accumulate_effector_chain!(
        forces, torques, Base.tail(effs), sc_view, state_sample, p, sat_idx, t
    )
end

# Per-effector result slots for the threaded effector reduce.
#
# The two call sites below used to build
# `Vector{Tuple{SVector{3,Float64},SVector{3,Float64}}}(undef, n_effectors)`
# fresh on every invocation -- once per satellite per RHS call, on a path that
# fires for every stage of every step. The slot count is a property of the
# effector tuple's *type*, so it is known at compile time and the storage can
# live on the stack instead of the heap: nothing here outlives the call, so no
# workspace has to be threaded through `shared_buffers` and no buffer is shared
# between satellites, samples or solves.
#
# Do not read more into this than it is worth. The vector header is not where
# this path's allocation lives: measured on 8 spacecraft with three effectors
# at 12 threads, the threaded reduce costs 340928 B per RHS call against a
# serial 216713 B, and the slot change accounts for 384 B of that 124215 B gap
# (48 B per satellite, 0.3%). The remaining 99.7% is the per-call task spawn
# inside `threaded_collect!`, which is not a buffer at all. Routing the same
# call through the persistent worker pool instead was measured worse on both
# axes -- 605377 B and 782.7 us per call against 340928 B and 444.3 us -- the
# channel round trip costing more than the spawn it replaces for three items.
# What actually removes the cost is not taking the path: see the nesting guard
# at the `:per_satellite_effector_reduce` fallthrough in setup.jl.
#
# The collect-then-sum contract is unchanged: workers only write their own
# index, the caller sums in effector order on one thread, and the result stays
# bit-identical to the serial chain.
@inline function _effector_contribution_slots(dynamic_effectors::Tuple)
    return MVector{
        length(dynamic_effectors),
        Tuple{SVector{3, Float64}, SVector{3, Float64}}
    }(undef)
end

@inline function _accumulate_dynamic_effectors!(
    forces::MVector{3, Float64},
    torques::MVector{3, Float64},
    sc_view,
    p,
    sat_idx::Int,
    t::Float64,
    dynamic_effectors::Tuple,
    effector_decision
)
    # Only pay the time_ns() syscall overhead when telemetry is actually needed.
    #
    # Under V2 that is once per RHS call, not once per satellite. This body runs
    # on every Polyester worker of the satellite_batch loop, and the observation
    # it records takes the solve's context lock -- under V2 one context is
    # captured at setup and shared by all of them, so a 32-spacecraft sample on
    # 12 threads contended on that lock ~1.5 million times per solve. The
    # per-satellite observation feeds only the telemetry totals, which no
    # width rule reads; the one reading V2 does use, the effector cost model, is
    # fed from satellite 1 alone (see
    # below). Measured on B15 mcgrid_32sat_4mc, four concurrent samples at 12
    # threads, RHS route held fixed: 5.06 s per sample with the per-satellite
    # observation, 3.20 s for the same route without any policy observation.
    penv = _policy_env_config(p)
    needs_timing = effector_decision.policy_applied &&
        (penv === nothing || !penv.policy_v2 || sat_idx == 1)
    effector_started_ns = needs_timing ? time_ns() : UInt64(0)
    n_effectors = length(dynamic_effectors)
    needs_state_sample = _any_effector(_wrench_method_available, dynamic_effectors)
    state_sample = if needs_state_sample
        spacecraft = p.args.dynamics_model.spacecraft[sat_idx]
        build_state_sample(sc_view, spacecraft, p.args.mission_configuration.orientation_sim, sat_idx)
    else
        nothing
    end
    # Deterministic by construction: the workers only evaluate effectors into
    # per-effector slots; the sum happens below, in effector order, on this
    # thread, with exactly the statements of the serial loop. The thread
    # count, the scheduler and the runtime policy decision therefore change
    # timing only, never bits.
    scopes = _effector_scopes(p)
    if scopes !== nothing
        _accumulate_scoped_effectors!(
            forces, torques, scopes, sc_view, state_sample, p, sat_idx, t, dynamic_effectors, effector_decision
        )
    elseif effector_decision.use_threads
        contributions = _effector_contribution_slots(dynamic_effectors)
        SimulationModel.ParallelPolicy.threaded_collect!(contributions, n_effectors, effector_decision.allotment) do eff_idx
            effector = dynamic_effectors[eff_idx]
            force, torque = _evaluate_dynamic_effector(effector, sc_view, state_sample, p, sat_idx, t)
            return (SVector{3, Float64}(force), SVector{3, Float64}(torque))
        end
        @inbounds for eff_idx in 1:n_effectors
            force, torque = contributions[eff_idx]
            forces .+= force
            torques .+= torque
        end
    else
        _accumulate_effector_chain!(
            forces, torques, dynamic_effectors, sc_view, state_sample, p, sat_idx, t
        )
    end
    if needs_timing
        elapsed_ns = Int64(time_ns() - effector_started_ns)
        if sat_idx == 1
            _update_effector_cost_model!(p.shared_buffers, n_effectors, elapsed_ns, effector_decision.allotment)
        end
        # This runs per satellite inside the satellite_batch `@batch` body, i.e.
        # on a Polyester worker task, so the context must be passed explicitly.
        SimulationModel.ParallelPolicy.record_policy_observation!(
            :dynamic_effectors;
            mode=effector_decision.mode,
            num_items=n_effectors,
            use_threads=effector_decision.use_threads,
            elapsed_ns=elapsed_ns,
            env=penv,
            ctx=SimulationModel.ParallelPolicy.policy_context_hint(p)
        )
    end
    return nothing
end

@inline function _accumulate_dynamic_effectors_partitioned!(
    forces::MVector{3, Float64},
    torques::MVector{3, Float64},
    sc_view,
    p,
    sat_idx::Int,
    t::Float64,
    dynamic_effectors::Tuple,
    effector_decision,
    partition::Symbol,
)
    selected_count = _partition_selected_count(dynamic_effectors, partition)
    selected_count == 0 && return nothing

    state_sample = if _partition_needs_state_sample(dynamic_effectors, partition)
        spacecraft = p.args.dynamics_model.spacecraft[sat_idx]
        build_state_sample(sc_view, spacecraft, p.args.mission_configuration.orientation_sim, sat_idx)
    else
        nothing
    end

    scopes = _effector_scopes(p)
    if scopes !== nothing
        return _accumulate_scoped_effectors_partitioned!(
            forces, torques, scopes, sc_view, state_sample, p, sat_idx, t, dynamic_effectors, effector_decision,
            partition, selected_count,
        )
    end

    # Same collect-then-sum pattern as _accumulate_dynamic_effectors!; the
    # serial sum skips effectors outside the partition exactly as the serial
    # loop below does.
    if effector_decision.use_threads && selected_count > 1
        n_effectors = length(dynamic_effectors)
        zero3 = SVector{3, Float64}(0.0, 0.0, 0.0)
        contributions = _effector_contribution_slots(dynamic_effectors)
        SimulationModel.ParallelPolicy.threaded_collect!(contributions, n_effectors, effector_decision.allotment) do eff_idx
            effector = dynamic_effectors[eff_idx]
            _effector_in_partition(effector, partition) || return (zero3, zero3)
            force, torque = _evaluate_dynamic_effector(effector, sc_view, state_sample, p, sat_idx, t)
            return (SVector{3, Float64}(force), SVector{3, Float64}(torque))
        end
        @inbounds for eff_idx in 1:n_effectors
            _effector_in_partition(dynamic_effectors[eff_idx], partition) || continue
            force, torque = contributions[eff_idx]
            forces .+= force
            torques .+= torque
        end
        return nothing
    end

    @inbounds for effector in dynamic_effectors
        _effector_in_partition(effector, partition) || continue
        force, torque = _evaluate_dynamic_effector(effector, sc_view, state_sample, p, sat_idx, t)
        forces .+= force
        torques .+= torque
    end
    return nothing
end

@inline function _accumulate_dynamic_effectors!(
    forces::MVector{3, Float64},
    torques::MVector{3, Float64},
    sc_view,
    p,
    sat_idx::Int,
    dynamic_effectors::Tuple,
    effector_decision
)
    t = if p === nothing
        0.0
    else
        Float64(p.shared_buffers.current_time[])
    end
    return _accumulate_dynamic_effectors!(forces, torques, sc_view, p, sat_idx, t, dynamic_effectors, effector_decision)
end

# The summers above for a run with scoped effectors (`scopes`, an EffectorScopes
# table): an effector whose scope leaves spacecraft `sat_idx` out is not
# evaluated and adds nothing. The in-scope effectors are summed with the same
# statements, in the same order, so spacecraft `sat_idx` gets the bits of the
# tuple without the effectors outside its scope. (Skipping and adding a zero are
# the same bits: the sums start at +0.0 and are never -0.0.)
function _check_scoped_tuple(scopes, dynamic_effectors::Tuple)
    length(dynamic_effectors) == length(scopes.masks) || throw(ArgumentError(
        "Scoped dynamic effectors reached a filtered effector tuple ($(length(dynamic_effectors)) of " *
        "$(length(scopes.masks)) effectors), whose positions the scopes cannot follow."))
    return nothing
end

@inline _accumulate_scoped_effector_chain!(
    forces::MVector{3, Float64},
    torques::MVector{3, Float64},
    ::Tuple{},
    scopes,
    eff_idx::Int,
    sc_view,
    state_sample,
    p,
    sat_idx::Int,
    t::Float64,
)::Nothing = nothing

@inline function _accumulate_scoped_effector_chain!(
    forces::MVector{3, Float64},
    torques::MVector{3, Float64},
    effs::Tuple,
    scopes,
    eff_idx::Int,
    sc_view,
    state_sample,
    p,
    sat_idx::Int,
    t::Float64,
)::Nothing
    if _effector_applies(scopes, eff_idx, sat_idx)
        force, torque = _evaluate_dynamic_effector(first(effs), sc_view, state_sample, p, sat_idx, t)
        forces .+= force
        torques .+= torque
    end
    return _accumulate_scoped_effector_chain!(
        forces, torques, Base.tail(effs), scopes, eff_idx + 1, sc_view, state_sample, p, sat_idx, t
    )
end

function _accumulate_scoped_effectors!(
    forces::MVector{3, Float64},
    torques::MVector{3, Float64},
    scopes,
    sc_view,
    state_sample,
    p,
    sat_idx::Int,
    t::Float64,
    dynamic_effectors::Tuple,
    effector_decision,
)::Nothing
    _check_scoped_tuple(scopes, dynamic_effectors)
    n_effectors = length(dynamic_effectors)
    if effector_decision.use_threads
        zero3 = SVector{3, Float64}(0.0, 0.0, 0.0)
        contributions = _effector_contribution_slots(dynamic_effectors)
        SimulationModel.ParallelPolicy.threaded_collect!(contributions, n_effectors, effector_decision.allotment) do eff_idx
            _effector_applies(scopes, eff_idx, sat_idx) || return (zero3, zero3)
            effector = dynamic_effectors[eff_idx]
            force, torque = _evaluate_dynamic_effector(effector, sc_view, state_sample, p, sat_idx, t)
            return (SVector{3, Float64}(force), SVector{3, Float64}(torque))
        end
        @inbounds for eff_idx in 1:n_effectors
            _effector_applies(scopes, eff_idx, sat_idx) || continue
            force, torque = contributions[eff_idx]
            forces .+= force
            torques .+= torque
        end
    else
        _accumulate_scoped_effector_chain!(
            forces, torques, dynamic_effectors, scopes, 1, sc_view, state_sample, p, sat_idx, t
        )
    end
    return nothing
end

function _accumulate_scoped_effectors_partitioned!(
    forces::MVector{3, Float64},
    torques::MVector{3, Float64},
    scopes,
    sc_view,
    state_sample,
    p,
    sat_idx::Int,
    t::Float64,
    dynamic_effectors::Tuple,
    effector_decision,
    partition::Symbol,
    selected_count::Int,
)::Nothing
    _check_scoped_tuple(scopes, dynamic_effectors)
    n_effectors = length(dynamic_effectors)
    if effector_decision.use_threads && selected_count > 1
        zero3 = SVector{3, Float64}(0.0, 0.0, 0.0)
        contributions = _effector_contribution_slots(dynamic_effectors)
        SimulationModel.ParallelPolicy.threaded_collect!(contributions, n_effectors, effector_decision.allotment) do eff_idx
            effector = dynamic_effectors[eff_idx]
            (_effector_in_partition(effector, partition) && _effector_applies(scopes, eff_idx, sat_idx)) ||
                return (zero3, zero3)
            force, torque = _evaluate_dynamic_effector(effector, sc_view, state_sample, p, sat_idx, t)
            return (SVector{3, Float64}(force), SVector{3, Float64}(torque))
        end
        @inbounds for eff_idx in 1:n_effectors
            _effector_in_partition(dynamic_effectors[eff_idx], partition) || continue
            _effector_applies(scopes, eff_idx, sat_idx) || continue
            force, torque = contributions[eff_idx]
            forces .+= force
            torques .+= torque
        end
        return nothing
    end
    @inbounds for (eff_idx, effector) in enumerate(dynamic_effectors)
        _effector_in_partition(effector, partition) || continue
        _effector_applies(scopes, eff_idx, sat_idx) || continue
        force, torque = _evaluate_dynamic_effector(effector, sc_view, state_sample, p, sat_idx, t)
        forces .+= force
        torques .+= torque
    end
    return nothing
end

@inline function _accumulate_control_effectors!(
    forces::MVector{3, Float64},
    torques::MVector{3, Float64},
    rw_torque_body::MVector{3, Float64},
    sc_view,
    p,
    sat_idx::Int,
    t::Float64,
    debug_control::Bool
)::Float64
    # SimulationConfiguration stores ControlModel without its tuple parameter.
    # Cross that type-erased boundary once per spacecraft, rather than boxing
    # all three hook results for every controller during every RHS evaluation.
    # Pass the ControlModel itself, which an abstractly typed field already
    # holds by reference; reading its tuple out here would box the tuple.
    #
    # With no control effectors there is nothing to add, and the dispatch alone
    # costs a boxed argument per spacecraft per evaluation. A type check on the
    # field allocates nothing, so the empty model returns before the boundary.
    p.args.control_model isa SimulationModel.ControlModel{Tuple{}} && return 0.0
    return _accumulate_control_effectors_from_model!(
        forces, torques, rw_torque_body, sc_view, p, sat_idx, t, debug_control,
        p.args.control_model, _control_members(p, sat_idx),
    )
end

# The control models acting on spacecraft `sat_idx` (positions in the control
# tuple, in configuration order), from the run's GNC scopes; `nothing` when every
# control model acts on every spacecraft, or before the run starts. A model left
# out returns zeros or `nothing` from its output hooks there, so leaving it out
# adds nothing to the sums, which start at +0.0 and are never -0.0.
@inline function _control_members(p, sat_idx::Int)
    (hasproperty(p, :shared_buffers) && hasproperty(p.shared_buffers, :gnc_scopes)) || return nothing
    scopes = p.shared_buffers.gnc_scopes[]
    scopes === nothing && return nothing
    members = scopes.control_members
    return members === nothing ? nothing : members[sat_idx]
end

# Control effectors for one spacecraft of the RHS assembly: the mass rate and
# the body-frame wheel torque. The wheel accumulator is created only when there
# are controllers. Passed into the runtime-dispatched controller call it
# escapes and is heap-allocated, so creating it unconditionally cost one
# allocation per spacecraft per evaluation even with no controllers (about
# 0.87 GB per solve on a 4096-spacecraft constellation).
@inline function _control_effectors_with_wheels!(
    forces::MVector{3, Float64},
    torques::MVector{3, Float64},
    sc_view,
    p,
    sat_idx::Int,
    t::Float64,
    debug_control::Bool,
)::Tuple{Float64, SVector{3, Float64}}
    if p.args.control_model isa SimulationModel.ControlModel{Tuple{}}
        # Nothing commands the mounted wheels or CMGs: clear the rates a
        # previous run on the same spacecraft may have left.
        _clear_mounted_rates!(p.args.dynamics_model.spacecraft[sat_idx].root.rw_assembly)
        return (0.0, SVector{3, Float64}(0.0, 0.0, 0.0))
    end
    rw_torque_body = MVector{3, Float64}(0.0, 0.0, 0.0)
    mass_rate = _accumulate_control_effectors!(forces, torques, rw_torque_body, sc_view, p, sat_idx, t, debug_control)
    return (mass_rate, SVector{3, Float64}(rw_torque_body))
end

_accumulate_control_effectors_from_model!(
    forces, torques, rw_torque_body, sc_view, p, sat_idx::Int, t::Float64, debug_control::Bool,
    control_model::SimulationModel.ControlModel, members,
)::Float64 = _accumulate_control_effectors_from_tuple!(
    forces, torques, rw_torque_body, sc_view, p, sat_idx, t, debug_control,
    control_model.control_effectors, members,
)

function _accumulate_control_effectors_from_tuple!(
    forces::MVector{3, Float64},
    torques::MVector{3, Float64},
    rw_torque_body::MVector{3, Float64},
    sc_view,
    p,
    sat_idx::Int,
    t::Float64,
    debug_control::Bool,
    control_effectors::CE,
    ::Nothing,
)::Float64 where {CE <: Tuple}
    mass_rate = 0.0
    # The mounted wheels' momentum rates and the CMGs' gimbal rates are rebuilt by every evaluation.
    wheels = p.args.dynamics_model.spacecraft[sat_idx].root.rw_assembly
    _clear_mounted_rates!(wheels)
    @inbounds for control_effector in control_effectors
        mounted = SimulationModel.actuation_mode(control_effector) === :mounted
        # Each hook is called through a call-site `@noinline`, so it is compiled
        # on its own, as a run-time-dispatched hook is, and LLVM fuses its
        # StaticArrays arithmetic the same way in every caller (see
        # `_evaluate_dynamic_effector`). A mounted effector's own checks of the
        # state run before the sample is built.
        if mounted
            control_force, control_torque, control_mass_rate, _ = _mounted_control_effect(control_effector, sc_view, p, sat_idx, t)
            x = _control_state_sample(sc_view, p, sat_idx)
        else
            x = _control_state_sample(sc_view, p, sat_idx)
            control_force, control_torque = @noinline SimulationModel.control_wrench(control_effector, x, p, t)
            control_mass_rate = @noinline SimulationModel.control_propellant_rate(control_effector, x, p, t)
        end
        rw_torque = @noinline SimulationModel.control_wheel_torque(control_effector, x, p, t)
        # A mounted wrench holds only the mounted actuators; a wheel torque the
        # effector reports is still applied to the body, as in ideal actuation.
        (mounted && rw_torque !== nothing) && (control_torque = control_torque + SVector{3, Float64}(rw_torque))
        if debug_control && (norm(control_force) > 0.0 || norm(control_torque) > 0.0)
            println("Applying control effect for spacecraft $sat_idx at time $t seconds:")
            println("  Control force: $control_force")
        end
        forces .+= control_force
        torques .+= control_torque
        rw_torque === nothing || (rw_torque_body .+= rw_torque)
        # The hooks return the propellant used; the mass derivative is its negative.
        mass_rate -= isfinite(control_mass_rate) ? control_mass_rate : 0.0
    end
    return mass_rate
end

# The control models acting on the spacecraft only (`members`), in configuration
# order. The loop body is the one above, statement for statement, and written out
# again rather than shared: a shared helper changes how LLVM fuses the mounted
# wrench's StaticArrays arithmetic once inlined, and with it the last bits of a
# mounted run.
function _accumulate_control_effectors_from_tuple!(
    forces::MVector{3, Float64},
    torques::MVector{3, Float64},
    rw_torque_body::MVector{3, Float64},
    sc_view,
    p,
    sat_idx::Int,
    t::Float64,
    debug_control::Bool,
    control_effectors::CE,
    members::Vector{Int},
)::Float64 where {CE <: Tuple}
    mass_rate = 0.0
    # The mounted wheels' momentum rates and the CMGs' gimbal rates are rebuilt by every evaluation.
    wheels = p.args.dynamics_model.spacecraft[sat_idx].root.rw_assembly
    _clear_mounted_rates!(wheels)
    @inbounds for j in members
        control_effector = control_effectors[j]
        mounted = SimulationModel.actuation_mode(control_effector) === :mounted
        # Each hook is called through a call-site `@noinline`, so it is compiled
        # on its own, as a run-time-dispatched hook is, and LLVM fuses its
        # StaticArrays arithmetic the same way in every caller (see
        # `_evaluate_dynamic_effector`). A mounted effector's own checks of the
        # state run before the sample is built.
        if mounted
            control_force, control_torque, control_mass_rate, _ = _mounted_control_effect(control_effector, sc_view, p, sat_idx, t)
            x = _control_state_sample(sc_view, p, sat_idx)
        else
            x = _control_state_sample(sc_view, p, sat_idx)
            control_force, control_torque = @noinline SimulationModel.control_wrench(control_effector, x, p, t)
            control_mass_rate = @noinline SimulationModel.control_propellant_rate(control_effector, x, p, t)
        end
        rw_torque = @noinline SimulationModel.control_wheel_torque(control_effector, x, p, t)
        # A mounted wrench holds only the mounted actuators; a wheel torque the
        # effector reports is still applied to the body, as in ideal actuation.
        (mounted && rw_torque !== nothing) && (control_torque = control_torque + SVector{3, Float64}(rw_torque))
        if debug_control && (norm(control_force) > 0.0 || norm(control_torque) > 0.0)
            println("Applying control effect for spacecraft $sat_idx at time $t seconds:")
            println("  Control force: $control_force")
        end
        forces .+= control_force
        torques .+= control_torque
        rw_torque === nothing || (rw_torque_body .+= rw_torque)
        # The hooks return the propellant used; the mass derivative is its negative.
        mass_rate -= isfinite(control_mass_rate) ? control_mass_rate : 0.0
    end
    return mass_rate
end

# The field source of mounted torque rods: the run's MagneticTorqueRodModel, or
# its default (the tilted dipole) when the run has none.
@inline _rod_field_source(::Tuple{}) = SimulationModel.MagneticTorqueRodModel()
@inline _rod_field_source(effectors::Tuple) = first(effectors) isa SimulationModel.MagneticTorqueRodModel ?
    first(effectors) : _rod_field_source(Base.tail(effectors))

# `:mounted` actuation: the inertial force, body torque, propellant mass rate and
# reaction-wheel torque of the actuators mounted on spacecraft `sat_idx` at the
# levels the effector holds. The mass rate is the propellant used, positive, as
# control_propellant_rate returns it.
@inline function _mounted_control_effect(effector, sc_view, p, sat_idx::Int, t::Float64)::Tuple{SVector{3, Float64}, SVector{3, Float64}, Float64, SVector{3, Float64}}
    zero3 = SVector{3, Float64}(0.0, 0.0, 0.0)
    levels = SimulationModel.actuator_levels(effector, sat_idx)
    levels === nothing && return (zero3, zero3, 0.0, zero3)
    # Terminal hardware an interlink drives applies only the link's force, so the
    # controller's levels for it apply nothing. Active faults change the levels,
    # then actuators an empty battery sheds act at level zero.
    levels = SimulationModel.InterlinkTerminals.without_link_driven(levels, p.args.interlink_model, sat_idx)
    levels = SimulationModel.shed_levels(p.args.dynamics_model.spacecraft[sat_idx],
        SimulationModel.faulted_levels(p.args.dynamics_model.spacecraft[sat_idx], levels))
    hasproperty(sc_view, :q) || throw(ArgumentError(
        "Mounted actuation needs the attitude state: set orientation_sim=true (spacecraft $(sat_idx))."))
    q = SVector{4, Float64}(sc_view.q[1], sc_view.q[2], sc_view.q[3], sc_view.q[4])
    ω = SVector{3, Float64}(sc_view.ω[1], sc_view.ω[2], sc_view.ω[3])
    spacecraft = p.args.dynamics_model.spacecraft[sat_idx]
    wheel_momentum = hasproperty(sc_view, :h_wheels) ? sc_view.h_wheels : nothing
    # What the mounted actuators ask for, sampled once for all of them.
    req = SimulationModel.mounted_requirements(spacecraft)
    field = req.magnetic_field ?
        SimulationModel.rod_field_body(_rod_field_source(p.args.dynamics_model.dynamic_effectors),
            SVector{3, Float64}(sc_view.pos[1], sc_view.pos[2], sc_view.pos[3]), q, p) :
        SVector{3, Float64}(NaN, NaN, NaN)
    environment = SimulationModel.Actuators.needs_environment(req) ?
        sample_environment(SimulationModel.Actuators.effector_requirements(req), nothing,
            build_state_sample(sc_view, spacecraft, true, sat_idx), p, sat_idx, t; write_buffers=false) :
        nothing
    # Each mounted wheel's momentum rate goes to the orientation right-hand side
    # wheel by wheel (through the assembly's `mounted_rates`), not through the
    # least-norm split of a summed torque, so redundant wheels integrate exactly.
    force_body, torque_body, mass_rate, wheel_torque =
        SimulationModel.mounted_wrench(spacecraft, levels, Float64(sc_view.mass), q, ω, wheel_momentum, field,
            spacecraft.root.rw_assembly.mounted_rates, environment)
    # Each mounted CMG's gimbal rate goes to the orientation right-hand side the
    # same way (the assembly's `cmg_rates`), which applies the CMG's torque there.
    _add_mounted_cmg_rates!(spacecraft, levels)
    force_ii = SimulationModel.rot(q)' * force_body          # rot(q) maps inertial to body
    return (force_ii, torque_body, mass_rate, wheel_torque)
end

@inline function _clear_mounted_rates!(assembly)
    isempty(assembly.mounted_rates) || fill!(assembly.mounted_rates, 0.0)
    isempty(assembly.cmg_rates) || fill!(assembly.cmg_rates, 0.0)
    return nothing
end

@inline function _add_mounted_cmg_rates!(spacecraft, levels)
    assembly = spacecraft.root.rw_assembly
    isempty(assembly.cmgs) && return nothing
    k = SimulationModel.ActuatorMounting._cmg_level_offset(spacecraft)
    @inbounds for (j, cmg) in enumerate(assembly.cmgs)
        assembly.cmg_rates[j] += SimulationModel.actuator_saturate(cmg, levels[k + j])
    end
    # Double-gimbal CMGs' inner gimbals follow the CMGs in the levels and the rates.
    n = length(assembly.cmgs)
    @inbounds for (ι, inner) in enumerate(assembly.cmg_inner)
        assembly.cmg_rates[n + ι] += SimulationModel.actuator_saturate(inner, levels[k + n + ι])
    end
    return nothing
end

# The mounted CMGs' momentum in the body frame at gimbal angles `angles`, and
# its rate relative to the body at the gimbal rates they apply (the commanded
# rates, zero at a stop they would pass): `Σ δ̇ (g × h)`, and for a
# double-gimbal CMG `α̇ (g_o × h) + β̇ (g_i(α) × h)`, its inner angle after
# every outer one.
@inline function _cmg_momentum_and_rate(assembly, angles)::Tuple{SVector{3, Float64}, SVector{3, Float64}}
    h = SVector{3, Float64}(0.0, 0.0, 0.0)
    hdot = SVector{3, Float64}(0.0, 0.0, 0.0)
    n = length(assembly.cmgs)
    @inbounds for (j, cmg) in enumerate(assembly.cmgs)
        ι = assembly.cmg_inner_of[j]
        if ι == 0
            hj = SimulationModel.cmg_momentum(cmg, angles[j])
            h += hj
            hdot += _cmg_applied_rate(assembly, j, angles[j]) * cross(cmg.gimbal_axis, hj)
        else
            inner = assembly.cmg_inner[ι]
            outer_axis, inner_axis = SimulationModel.cmg_torque_axes(inner, angles[j], angles[n + ι])
            h += SimulationModel.cmg_momentum(inner, angles[j], angles[n + ι])
            hdot += _cmg_applied_rate(assembly, j, angles[j]) * outer_axis +
                    _cmg_applied_inner_rate(assembly, ι, angles[n + ι]) * inner_axis
        end
    end
    return h, hdot
end

@inline _cmg_applied_rate(assembly, j::Int, angle)::Float64 =
    SimulationModel.cmg_angle_saturate(assembly.cmgs[j], assembly.cmg_rates[j], angle)

@inline _cmg_applied_inner_rate(assembly, ι::Int, angle)::Float64 =
    SimulationModel.cmg_angle_saturate(assembly.cmg_inner[ι], assembly.cmg_rates[length(assembly.cmgs) + ι], angle)

@inline function _ensure_rhs_flat_effector_scratch!(
    shared_buffers,
    num_sats::Int,
    n_effectors::Int,
)
    # One slot per (effector, satellite): every producer (batched pre-pass
    # kernel, harmonics pre-pass, queue item) writes its own contribution and
    # nothing is accumulated on the workers. The per-satellite total is summed
    # afterwards in effector order on one thread, with the statements of the
    # serial loop, so the flat route is bit-identical to the serial route.
    slots_ref = shared_buffers.rhs_flat_effector_partials
    slots = slots_ref[]
    if size(slots, 1) != 6 || size(slots, 2) != n_effectors || size(slots, 3) < num_sats
        slots_ref[] = zeros(Float64, 6, n_effectors, num_sats)
    elseif size(slots, 3) == num_sats
        fill!(slots, 0.0)
    else
        slots[:, :, 1:num_sats] .= 0.0
    end

    totals_ref = shared_buffers.rhs_flat_effector_totals
    totals = totals_ref[]
    if size(totals, 1) != 8 || size(totals, 2) < num_sats
        totals_ref[] = zeros(Float64, 8, num_sats)
    else
        totals[:, 1:num_sats] .= 0.0
    end

    samples_ref = shared_buffers.rhs_flat_state_samples
    samples = samples_ref[]
    if length(samples) < num_sats
        resize!(samples, num_sats)
    end
    @inbounds for i in 1:num_sats
        samples[i] = nothing
    end

    state_pos_ref = shared_buffers.rhs_flat_state_pos_ii
    state_vel_ref = shared_buffers.rhs_flat_state_vel_ii
    state_mass_ref = shared_buffers.rhs_flat_state_mass_kg
    state_q_ref = shared_buffers.rhs_flat_state_q_ib
    state_omega_ref = shared_buffers.rhs_flat_state_omega_body
    if length(state_pos_ref[]) < num_sats
        resize!(state_pos_ref[], num_sats)
        resize!(state_vel_ref[], num_sats)
        resize!(state_mass_ref[], num_sats)
        resize!(state_q_ref[], num_sats)
        resize!(state_omega_ref[], num_sats)
    end

    planet_pos_ref = shared_buffers.rhs_flat_planet_pos_pp
    planet_vel_ref = shared_buffers.rhs_flat_planet_vel_pp
    planet_alt_ref = shared_buffers.rhs_flat_planet_alt_m
    planet_lat_ref = shared_buffers.rhs_flat_planet_lat_rad
    planet_lon_ref = shared_buffers.rhs_flat_planet_lon_rad
    if length(planet_pos_ref[]) < num_sats
        resize!(planet_pos_ref[], num_sats)
        resize!(planet_vel_ref[], num_sats)
        resize!(planet_alt_ref[], num_sats)
        resize!(planet_lat_ref[], num_sats)
        resize!(planet_lon_ref[], num_sats)
    end

    items_ref = shared_buffers.rhs_flat_work_items
    items = items_ref[]
    if length(items) < num_sats
        resize!(items, num_sats)
    end

    packet_starts_ref = shared_buffers.rhs_flat_packet_starts
    packet_ends_ref = shared_buffers.rhs_flat_packet_ends
    packet_costs_ref = shared_buffers.rhs_flat_packet_costs
    packet_elapsed_ref = shared_buffers.rhs_flat_packet_elapsed_ns
    if length(packet_starts_ref[]) < num_sats
        resize!(packet_starts_ref[], num_sats)
        resize!(packet_ends_ref[], num_sats)
        resize!(packet_costs_ref[], num_sats)
        resize!(packet_elapsed_ref[], num_sats)
    end
    return nothing
end

function _prefill_rhs_flat_state_samples!(shared_buffers, sc_state, p)::Nothing
    orientation_sim = p.args.mission_configuration.orientation_sim
    pos = shared_buffers.rhs_flat_state_pos_ii[]
    vel = shared_buffers.rhs_flat_state_vel_ii[]
    mass = shared_buffers.rhs_flat_state_mass_kg[]
    q = shared_buffers.rhs_flat_state_q_ib[]
    omega = shared_buffers.rhs_flat_state_omega_body[]
    @inbounds for sat_idx in eachindex(sc_state)
        p.is_active[sat_idx] || continue
        @views sc_view = sc_state[sat_idx]
        pos_i, vel_i = _extract_sample_pos_vel(sc_view)
        pos[sat_idx] = pos_i
        vel[sat_idx] = vel_i
        mass[sat_idx] = _extract_sample_mass_kg(sc_view)
        if orientation_sim
            q[sat_idx] = SVector{4, Float64}(sc_view.q)
            omega[sat_idx] = SVector{3, Float64}(sc_view.ω)
        end
    end
    return nothing
end

@inline function _rhs_flat_state_sample_from_buffers(shared_buffers, spacecraft, sat_idx::Int, orientation_sim::Bool)
    return StateSample(
        shared_buffers.rhs_flat_state_pos_ii[][sat_idx],
        shared_buffers.rhs_flat_state_vel_ii[][sat_idx],
        shared_buffers.rhs_flat_state_mass_kg[][sat_idx];
        q_ib=orientation_sim ? shared_buffers.rhs_flat_state_q_ib[][sat_idx] : nothing,
        ω_body=orientation_sim ? shared_buffers.rhs_flat_state_omega_body[][sat_idx] : nothing,
        spacecraft=spacecraft[sat_idx],
        spacecraft_index=sat_idx,
    )
end

@inline function _flat_partition_selected(
    effector,
    partition::Union{Nothing, Symbol},
)::Bool
    partition === nothing && return true
    return _effector_in_partition(effector, partition)
end

@inline function _rhs_effector_cost_rank(effector)::Int
    if effector isa SimulationModel.GravitationalHarmonicsModel
        return 4
    elseif effector isa SimulationModel.NBodyGravityModel
        return 4
    elseif effector isa SimulationModel.SolarRadiationPressureModel
        return 3
    elseif effector isa SimulationModel.AerodynamicCoefficientfM || effector isa SimulationModel.AerodynamicCoefficientMeshSurrogate
        return 2
    elseif effector isa SimulationModel.InverseSquaredJ2GravityModel
        return 2
    elseif effector isa SimulationModel.InverseSquaredGravityModel
        return 1
    end
    return 1
end

# Takes the per-item cost default as a value rather than reading it from the
# environment. The env reader (`_effector_cost_ns_per_item_default`) goes through
# _parse_positive_float_env, which allocates unconditionally -- `string(default)`
# to build the fallback, then `strip` to produce a SubString, then a parse -- for
# a measured 432 bytes per call. This function is on the RHS hot path (the flat
# queue's cost model calls it per effector per RHS call, and
# _rhs_effectors_have_heavy_or_heterogeneous_cost calls it per effector inside
# the routing decision, which itself re-runs every RHS call unless the plan step
# cache is on), so at constellation scale that reached multiple GB of pure
# garbage per solve. The value is already snapshotted per run in
# RhsPlanEnvConfig.effector_cost_ns_per_item_default -- this just reads it from
# there. Same hoist as commit d4f5cce4 did for the other per-step env reads;
# these cost-model ones were missed.
@inline function _rhs_effector_static_cost_ns(effector, cost_ns_per_item_default::Float64)::Float64
    rank = _rhs_effector_cost_rank(effector)
    return cost_ns_per_item_default * Float64(rank * rank)
end

@inline function _rhs_effector_estimated_cost_ns(shared_buffers, dynamic_effectors::Tuple, eff_idx::Int)::Float64
    cost_default = _rhs_env_config_from_buffers(shared_buffers).effector_cost_ns_per_item_default
    fallback = _rhs_effector_static_cost_ns(dynamic_effectors[eff_idx], cost_default)
    return _rhs_effector_observed_cost_ns(shared_buffers, eff_idx, fallback)
end

"""
    ConstellationExecutionPlan

Execution-plan metadata for constellation-scale RHS work. The hot path still stores
node work as encoded integers in `SharedBuffers` to avoid per-step allocations; this
type names that layout and leaves a first-class slot for future satellite-satellite
interaction edges.
"""
Base.@kwdef struct ConstellationExecutionPlan
    num_sats::Int
    n_effectors::Int
    workers::Int
    node_count::Int
    edge_count::Int = 0
    partition::Union{Nothing, Symbol} = nothing
    use_packets::Bool = false
end

@inline function _constellation_node_work_item(sat_idx::Int, eff_idx::Int, n_effectors::Int)::Int
    return (sat_idx - 1) * n_effectors + eff_idx
end

@inline function _constellation_node_sat_idx(item::Int, n_effectors::Int)::Int
    return fld(item - 1, n_effectors) + 1
end

@inline function _constellation_node_eff_idx(item::Int, n_effectors::Int)::Int
    return mod(item - 1, n_effectors) + 1
end

# Per-effector "does this belong in the flat queue" mask, built by peeling the
# effector tuple one concretely typed element at a time so every predicate call
# is a static dispatch. Returns NTuple{N, Bool}, which callers can index at a
# runtime eff_idx without allocating (unlike the heterogeneous effector tuple
# itself). Mirrors the skip logic that used to live inline in
# _prepare_rhs_flat_work_items!'s inner loop.
@inline _flat_selection_mask(::Tuple{}, partition)::Tuple{} = ()

@inline function _flat_selection_mask(effs::Tuple, partition)
    effector = first(effs)
    keep = _flat_partition_selected(effector, partition) &&
        # Effectors resolved by pre-passes already wrote into totals.
        !(partition === nothing && (_batchable_effector(effector) || _harmonics_prepass_effector(effector) ||
                                    _aero_prepass_effector(effector)))
    return (keep, _flat_selection_mask(Base.tail(effs), partition)...)
end

function _prepare_rhs_flat_work_items!(
    work_items::Vector{Int},
    p,
    dynamic_effectors::Tuple,
    num_sats::Int,
    partition::Union{Nothing, Symbol},
)::Int
    n_effectors = length(dynamic_effectors)
    required = num_sats * n_effectors
    if length(work_items) < required
        resize!(work_items, required)
    end

    # Which effectors belong in the flat queue depends only on eff_idx and the
    # partition -- never on sat_idx -- so resolve it once, outside the per-
    # satellite loop, into a homogeneous NTuple{N, Bool}.
    #
    # The previous form indexed `dynamic_effectors[eff_idx]` inside the inner
    # loop, i.e. num_sats * n_effectors times per RHS call. That tuple is
    # heterogeneous, so a runtime index infers to the Union of its element types
    # and allocates a measured 144 bytes each time (0 bytes for a homogeneous
    # tuple), which made this function one of the largest allocation sites in the
    # 12-thread profile of the 1024-satellite atmosphere case. Indexing the Bool
    # mask instead is allocation-free because NTuple{N, Bool} is homogeneous, and
    # building the mask costs n_effectors type-stable predicate calls per RHS
    # call rather than num_sats * n_effectors boxed ones.
    selected = _flat_selection_mask(dynamic_effectors, partition)
    count_items = 0
    scopes = _effector_scopes(p)
    if scopes === nothing
        @inbounds for sat_idx in 1:num_sats
            p.is_active[sat_idx] || continue
            for eff_idx in 1:n_effectors
                selected[eff_idx] || continue
                count_items += 1
                work_items[count_items] = _constellation_node_work_item(sat_idx, eff_idx, n_effectors)
            end
        end
    else
        # A scoped effector has no item for a spacecraft outside its scope; its
        # slot there stays at the zero this call's scratch reset wrote.
        _check_scoped_tuple(scopes, dynamic_effectors)
        @inbounds for sat_idx in 1:num_sats
            p.is_active[sat_idx] || continue
            for eff_idx in 1:n_effectors
                selected[eff_idx] || continue
                _effector_applies(scopes, eff_idx, sat_idx) || continue
                count_items += 1
                work_items[count_items] = _constellation_node_work_item(sat_idx, eff_idx, n_effectors)
            end
        end
    end
    # Cost only varies by eff_idx, not sat_idx, and the pre-pass filter above already
    # strips out batchable/harmonics effectors -- so once at most one effector type
    # remains in the flat queue (the common case once a constellation's gravity model
    # is pre-passed away, leaving e.g. just aero), every item shares the same cost key
    # and sorting is a guaranteed no-op that still pays full O(n log n) comparison cost,
    # each comparison re-deriving the same handful of per-effector cost lookups. Skip
    # it entirely in that case; only heterogeneous multi-effector residual queues
    # benefit from (and need) the sort.
    if count_items > 1 && _count_flat_queue_only_effectors(dynamic_effectors) > 1
        # Item cost only depends on eff_idx, so there are just n_effectors distinct
        # values. Resolve each effector's estimated cost once up front; the sort
        # comparator then reads a small tuple instead of re-deriving the cost-model
        # lookup O(n log n) times inside sort!.
        eff_costs = ntuple(
            eff_idx -> _rhs_effector_estimated_cost_ns(p.shared_buffers, dynamic_effectors, eff_idx),
            length(dynamic_effectors),
        )
        sort!(
            @view(work_items[1:count_items]);
            by=item -> -eff_costs[_constellation_node_eff_idx(item, n_effectors)],
            alg=Base.Sort.DEFAULT_STABLE,
        )
    end
    return count_items
end

@inline function _rhs_flat_item_eff_idx(item::Int, n_effectors::Int)::Int
    return _constellation_node_eff_idx(item, n_effectors)
end

@inline function _rhs_flat_item_estimated_cost_ns(shared_buffers, dynamic_effectors::Tuple, item::Int)::Float64
    eff_idx = _rhs_flat_item_eff_idx(item, length(dynamic_effectors))
    return _rhs_effector_estimated_cost_ns(shared_buffers, dynamic_effectors, eff_idx)
end

function _build_constellation_execution_plan!(
    work_items::Vector{Int},
    p,
    dynamic_effectors::Tuple,
    num_sats::Int,
    workers::Int,
    partition::Union{Nothing, Symbol},
)::ConstellationExecutionPlan
    n_effectors = length(dynamic_effectors)
    node_count = _prepare_rhs_flat_work_items!(
        work_items,
        p,
        dynamic_effectors,
        num_sats,
        partition,
    )
    return ConstellationExecutionPlan(
        num_sats=num_sats,
        n_effectors=n_effectors,
        workers=workers,
        node_count=node_count,
        edge_count=0,
        partition=partition,
        use_packets=false,
    )
end

@inline function _with_packet_scheduler(exec_plan::ConstellationExecutionPlan, use_packets::Bool)::ConstellationExecutionPlan
    return ConstellationExecutionPlan(
        num_sats=exec_plan.num_sats,
        n_effectors=exec_plan.n_effectors,
        workers=exec_plan.workers,
        node_count=exec_plan.node_count,
        edge_count=exec_plan.edge_count,
        partition=exec_plan.partition,
        use_packets=use_packets,
    )
end

function _prepare_rhs_flat_work_packets!(
    packet_starts::Vector{Int},
    packet_ends::Vector{Int},
    packet_costs::Vector{Float64},
    packet_elapsed_ns::Vector{Int64},
    work_items::Vector{Int},
    count_items::Int,
    shared_buffers,
    dynamic_effectors::Tuple,
    workers::Int,
)::Int
    count_items <= 0 && return 0
    if length(packet_starts) < count_items
        resize!(packet_starts, count_items)
        resize!(packet_ends, count_items)
        resize!(packet_costs, count_items)
        resize!(packet_elapsed_ns, count_items)
    end

    total_cost_ns = 0.0
    @inbounds for idx in 1:count_items
        total_cost_ns += _rhs_flat_item_estimated_cost_ns(shared_buffers, dynamic_effectors, work_items[idx])
    end
    target_ns = max(_rhs_env_config_from_buffers(shared_buffers).flat_packet_target_min_ns, total_cost_ns / max(1, workers * 4))

    packet_count = 0
    idx = 1
    @inbounds while idx <= count_items
        packet_count += 1
        packet_starts[packet_count] = idx
        packet_elapsed_ns[packet_count] = Int64(0)
        running_cost = 0.0
        first_item = true
        while idx <= count_items
            item_cost = _rhs_flat_item_estimated_cost_ns(shared_buffers, dynamic_effectors, work_items[idx])
            if !first_item && running_cost + item_cost > target_ns
                break
            end
            running_cost += item_cost
            idx += 1
            first_item = false
            if running_cost >= target_ns
                break
            end
        end
        packet_ends[packet_count] = idx - 1
        packet_costs[packet_count] = max(running_cost, 1.0)
    end
    return packet_count
end

function _rhs_flat_packet_work_stats(
    shared_buffers,
    dynamic_effectors::Tuple,
    work_items::Vector{Int},
    count_items::Int,
)::Tuple{Float64, Float64}
    total_cost_ns = 0.0
    min_cost_ns = Inf
    max_cost_ns = 0.0
    @inbounds for idx in 1:count_items
        item_cost = _rhs_flat_item_estimated_cost_ns(shared_buffers, dynamic_effectors, work_items[idx])
        total_cost_ns += item_cost
        min_cost_ns = min(min_cost_ns, item_cost)
        max_cost_ns = max(max_cost_ns, item_cost)
    end
    heterogeneity = max_cost_ns / max(min_cost_ns, 1.0)
    return total_cost_ns, heterogeneity
end

function _rhs_flat_use_packet_scheduler(
    shared_buffers,
    dynamic_effectors::Tuple,
    work_items::Vector{Int},
    count_items::Int,
)::Bool
    env = _rhs_env_config_from_buffers(shared_buffers)
    mode = env.flat_packet_scheduler_mode
    mode == :off && return false
    if mode == :on
        return count_items > 1
    end
    if hasproperty(shared_buffers, :rhs_flat_packet_disabled) && shared_buffers.rhs_flat_packet_disabled[]
        return false
    end
    count_items >= env.flat_packet_min_items || return false
    total_cost_ns, heterogeneity = _rhs_flat_packet_work_stats(shared_buffers, dynamic_effectors, work_items, count_items)
    total_cost_ns >= env.flat_packet_work_ns_threshold || return false
    heterogeneity >= env.flat_packet_heterogeneity_threshold || return false
    return true
end

function _update_rhs_flat_packet_overhead_model!(
    shared_buffers,
    packet_overhead_ns::Int64,
    flat_elapsed_ns::Int64,
)::Nothing
    packet_overhead_ns > 0 || return nothing
    flat_elapsed_ns > 0 || return nothing
    if !(hasproperty(shared_buffers, :rhs_flat_packet_overhead_ema) &&
         hasproperty(shared_buffers, :rhs_flat_packet_overhead_samples) &&
         hasproperty(shared_buffers, :rhs_flat_packet_disabled))
        return nothing
    end
    env = _rhs_env_config_from_buffers(shared_buffers)
    ratio = min(1.0, Float64(packet_overhead_ns) / Float64(flat_elapsed_ns))
    α = env.effector_cost_ema_alpha
    previous = shared_buffers.rhs_flat_packet_overhead_ema[]
    shared_buffers.rhs_flat_packet_overhead_ema[] = if isfinite(previous) && previous >= 0.0
        (1.0 - α) * previous + α * ratio
    else
        ratio
    end
    shared_buffers.rhs_flat_packet_overhead_samples[] =
        min(typemax(Int64), shared_buffers.rhs_flat_packet_overhead_samples[] + Int64(1))
    if shared_buffers.rhs_flat_packet_overhead_samples[] >= env.flat_packet_overhead_min_samples &&
       shared_buffers.rhs_flat_packet_overhead_ema[] >= env.flat_packet_overhead_disable_ratio
        shared_buffers.rhs_flat_packet_disabled[] = true
    end
    return nothing
end

function _update_rhs_flat_packet_cost_model!(
    shared_buffers,
    dynamic_effectors::Tuple,
    work_items::Vector{Int},
    packet_starts::Vector{Int},
    packet_ends::Vector{Int},
    packet_costs::Vector{Float64},
    packet_elapsed_ns::Vector{Int64},
    packet_count::Int,
)::Nothing
    packet_count <= 0 && return nothing
    n_effectors = length(dynamic_effectors)
    @inbounds for packet_idx in 1:packet_count
        elapsed_ns = packet_elapsed_ns[packet_idx]
        elapsed_ns > 0 || continue
        estimated_packet_cost = max(packet_costs[packet_idx], 1.0)
        scale = Float64(elapsed_ns) / estimated_packet_cost
        for item_idx in packet_starts[packet_idx]:packet_ends[packet_idx]
            item = work_items[item_idx]
            eff_idx = _rhs_flat_item_eff_idx(item, n_effectors)
            item_estimate = _rhs_effector_estimated_cost_ns(shared_buffers, dynamic_effectors, eff_idx)
            _update_rhs_effector_cost_model!(shared_buffers, eff_idx, max(1.0, item_estimate * scale))
        end
    end
    return nothing
end

# ── Batchable-effector trait ────────────────────────────────────────────────────
# Effectors that can be evaluated over all satellites in a single pre-pass,
# reading shared-environment data (ephemeris, sun position) that was prefilled
# once by _prefill_shared_body_samples!.  The pre-pass writes directly into the
# totals matrix, and those effectors are skipped in the per-(sat,effector) flat
# queue.  This eliminates per-item channel/worker dispatch overhead for NBody,
# SRP, and inverse-square gravity, which is the dominant cost for high-thread-count
# constellations once the ephemeris cache is warm (NBody/SRP) or the whole point
# for a kernel too cheap to ever amortise per-item dispatch (inverse-square gravity).
#
# GRAM/aero are NOT batchable: density is altitude/location-dependent per
# satellite and mutable model state prevents safe cross-satellite sharing.
#
# Inverse-square gravity is only batchable when it produces no torque: the batch
# kernel writes force only, so a model configured with `gravity_gradient=true`
# (which needs the per-satellite quaternion) must keep going through the
# per-satellite wrench path instead.
# The reduction is serial by default: it does about 0.01-0.02 s of work over a
# whole solve, while waking and joining the region costs 63 us per call at 16
# threads and 217 us at 32. Forcing it serial made the 4096-spacecraft SRP trace
# 2% faster at 16 threads and 15% faster at 32 with identical final states, and
# the threaded reduction paid in no measured case. The default floor is far
# above any constellation size and low enough that `* 2` cannot overflow.
#
# SPACEAGORA_RHS_REDUCTION_MIN_SATS_PER_WORKER overrides it; a small value
# (e.g. 64) re-enables the threaded reduction, which is how it is A/B'd.
const _RHS_REDUCTION_SERIAL_FLOOR = 1_000_000_000
@inline function _rhs_reduction_min_sats_per_worker()::Int
    raw = strip(_engine_env_get("SPACEAGORA_RHS_REDUCTION_MIN_SATS_PER_WORKER", string(_RHS_REDUCTION_SERIAL_FLOOR)))
    v = try
        parse(Int, raw)
    catch
        throw(ArgumentError(
            "SPACEAGORA_RHS_REDUCTION_MIN_SATS_PER_WORKER must be an integer, got '$raw'"
        ))
    end
    return max(1, v)
end

# ── Per-region width ─────────────────────────────────────────────────────────
#
# One RHS evaluation opens several parallel regions, and each costs a wake and a
# join that grows with its width, against work that shrinks as 1/width. The
# plan's allotment is one width for all of them, and no single width suits
# every region: at 4096 spacecraft on 32 threads the harmonics pass wants all
# 32 while the force reduction does 1-2 us of work per call and pays 60-220 us
# to dispatch it (logs: thread ceiling 2026-10-06, thread scaling 2026-10-10).
#
# So under the adaptive policy each region searches its own width, measured in
# place, where the wake latency it pays is the real one rather than a hot-loop
# microbenchmark's. Starting at the allotment, the width halves while that
# keeps the region's median call time within STOP of the best seen, and the
# fastest is kept; a narrower width displaces the allotment only if it is
# faster by MARGIN. The search re-runs every REPROBE calls, since a region's
# work can change during a solve (drag passes, the active set).
#
# Only regions whose result does not depend on the width are routed here: each
# writes per-spacecraft (or per-item) slots in a fixed order, so the final
# state is bit-identical at any width, including a width that changes mid-solve.
#
# Unset = off (the search lost to the static routes in measurement).
# SPACEAGORA_RHS_REGION_WIDTH=auto turns it on under the adaptive policy only
# (the former default); =on forces it on anywhere; =off disables it.
const _REGION_SAMPLES = 3
const _REGION_STOP = 1.25
const _REGION_MARGIN = 0.05
const _REGION_REPROBE = 1024

function _rhs_region_width_enabled()::Bool
    raw = lowercase(strip(_engine_env_get("SPACEAGORA_RHS_REGION_WIDTH", "off")))
    raw in ("off", "0", "false", "no") && return false
    raw in ("on", "1", "true", "yes") && return true
    raw == "auto" || throw(ArgumentError(
        "SPACEAGORA_RHS_REGION_WIDTH must be auto, on, or off; got '$raw'"
    ))
    return SimulationModel.ParallelPolicy.adaptive_policy_enabled()
end

# Advance a tuner by one timed call at `t.width`.
function _region_tuner_observe!(t::SimulationModel.RhsRegionTuner, elapsed_ns::Int64)::Nothing
    if !t.searching
        t.calls += 1
        if t.calls >= _REGION_REPROBE
            t.width = t.allotment; t.best_width = t.allotment
            t.best_ns = Inf; t.full_ns = Inf; t.searching = true; t.calls = 0
        end
        return nothing
    end
    push!(t.samples, elapsed_ns)
    length(t.samples) < _REGION_SAMPLES && return nothing
    ns = Float64(sort!(t.samples)[(_REGION_SAMPLES + 1) ÷ 2])
    empty!(t.samples)
    t.width == t.allotment && (t.full_ns = ns)
    if ns < t.best_ns
        t.best_ns = ns
        t.best_width = t.width
    end
    if t.width > 1 && ns <= _REGION_STOP * t.best_ns
        t.width = max(1, t.width ÷ 2)
        return nothing
    end
    t.width = t.best_ns < (1.0 - _REGION_MARGIN) * t.full_ns ? t.best_width : t.allotment
    t.searching = false
    t.calls = 0
    return nothing
end

# Run `f(width)` for one call of the region `source`, at the searched width when
# the search is on and at `allotment` otherwise.
@inline function _rhs_region(f::F, p, source::Symbol, allotment::Int) where {F}
    sb = p.shared_buffers
    (allotment > 1 && sb.rhs_region_tuning[]) || return f(allotment)
    t = get!(() -> SimulationModel.RhsRegionTuner(allotment), sb.rhs_region_tuners, source)
    if t.allotment != allotment
        sb.rhs_region_tuners[source] = t = SimulationModel.RhsRegionTuner(allotment)
    end
    started = time_ns()
    t.last_width = t.width
    result = f(t.width)
    _region_tuner_observe!(t, Int64(time_ns() - started))
    return result
end

# Whether the latest call of region `source` ran at the allotment it was given.
# The cost model and the policy record observations under the plan's allotment,
# so a call the search ran narrower must not be recorded as one at full width.
@inline function _rhs_region_ran_full(p, source::Symbol)::Bool
    sb = p.shared_buffers
    # Nor as the solve's configuration while the spin-barrier probe runs the
    # other arm: that call measured a dispatch (and route) the solve is not using.
    if hasproperty(sb, :spin_barrier_tuner)
        sbt = sb.spin_barrier_tuner
        sbt.enabled && sbt.on != sbt.incumbent && return false
    end
    sb.rhs_region_tuning[] || return true
    t = get(sb.rhs_region_tuners, source, nothing)
    return t === nothing || t.last_width >= t.allotment
end

# ── Spin barrier, auto ──────────────────────────────────────────────────────
#
# The spin-barrier pool (SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER) cuts every RHS
# region's wake and join to tens of nanoseconds (see _rhs_foreach_worker), but its spinners hold
# every thread between calls, and with the barrier on the default plan also
# drops the flat route's satellites-per-worker floors. Whether that pays depends
# on the work per worker per call: on TRX50 at 32 threads, P1's static routes ran
# 64 spacecraft in 27.5 s with it and 3.0 s without, and 1024 spacecraft in
# 1.64 s with it and 1.83-1.99 s without.
#
# Under `auto` each solve measures it in place, as _rhs_region does widths. It
# starts on the barrier off. A probe times RHS call intervals (start to next
# start, so work between calls counts) on the incumbent arm, then on the other,
# after discarding the first SETTLE calls past a switch (pool start-up, route
# change); see _spin_barrier_observe! for the windows. A solve that starts with
# nothing carried over first takes a quick look, which settles it when the arms
# are far apart: a few calls off, then the barrier on. The challenger takes
# over only if faster by MARGIN. The next probe comes REPROBE calls later,
# doubling up to REPROBE_MAX while the choice holds, so a settled solve spends
# almost nothing on the losing arm. Turning the barrier off releases the pool,
# so its spinners stop competing with the regions that remain.
#
# Every arm computes the same derivative bit for bit: the barrier changes only
# which threads run which slices of each region (every region's body is
# independent per item, so it does not depend on dynamic scheduling), and the route the floors select is
# itself bit-identical to the others.
# Dispatch of every RHS region (aero pre-pass, harmonics pre-pass, reduction,
# effector queue, atmosphere, assembly). With the spin barrier active they all
# run on the one spin pool, shared under the harmonics key: mixing the pools
# leaves the channel pool's per-region wake-ups on the critical path, which cost
# a 4-wide region inside a 12-thread process 0.2-0.3 s over a 4-thread process.
# No region body opens another region, so the pool's run lock is never taken
# from inside a dispatch. The solve's callback regions stay on the channel pool
# (SimulationCallbacks._callback_foreach).
@inline function _rhs_foreach_worker(
    f::F, p, source::Symbol, num_items::Int, allotment::Int; scheduler::Symbol=:auto,
) where {F <: Function}
    PP = SimulationModel.ParallelPolicy
    if _spin_barrier_active(p, _rhs_env_config(p))
        return PP.threaded_foreach_worker_spin(
            f, :rhs_harmonics_batch, num_items, allotment; scheduler=scheduler)
    end
    return PP.threaded_foreach_worker_persistent(
        f, source, num_items, allotment; scheduler=scheduler)
end

const _SPIN_SAMPLES = 32
const _SPIN_SETTLE = 8
const _SPIN_WINDOWS = 8
const _SPIN_MARGIN = 0.05
const _SPIN_REPROBE = 1024
# The quick look at the start of a first solve: calls discarded and then timed on
# the barrier off, and how much slower the barrier's fastest call must be to lose
# without the full comparison. The barrier off costs 4096 spacecraft over a third
# of a solve, so every call spent on it counts.
const _SPIN_QUICK_SETTLE = 3
const _SPIN_QUICK_SAMPLES = 4
const _SPIN_QUICK_LOSS = 1.5
# Windows after which a barrier that has not once been faster loses. Without pinning a
# new pool may start slow, its spinners sharing cores: in one of about 100 first solves of
# 4096 spacecraft on 12 threads for 6 windows, so it gets the full span.
const _SPIN_QUICK_WINDOWS = 8
const _SPIN_QUICK_WINDOWS_PINNED = 2
const _SPIN_REPROBE_MAX = 65536

function _spin_barrier_tuner_reset!(t::SimulationModel.SpinBarrierTuner, enabled::Bool)::Nothing
    t.enabled = enabled
    t.on = false; t.incumbent = false
    t.probing = true; t.phase = 3; t.skip = _SPIN_QUICK_SETTLE
    empty!(t.samples); t.incumbent_ns = Inf
    t.calls = 0; t.period = _SPIN_REPROBE
    t.probes = 0; t.switches = 0; t.last_start = 0
    return nothing
end

# What the last auto solve in this process settled on, carried to the next solve
# of the same workload: its arm, and the reprobe schedule (period, calls) if it
# ended between probes, else nothing. A solve is only about a thousand RHS
# calls, so one that began on the off arm spent most of them there, and one that
# probed the losing arm every solve paid ~1 s per solve where that arm is 15x
# slower (4096 spacecraft). The challenger is instead probed every `period` RHS
# calls of the process. A solve that ended mid-probe carries no schedule and
# probes again from the start.
#
# The winner depends on the spacecraft count and the inner thread budget, and the
# backoff grows to _SPIN_REPROBE_MAX calls, so a different `key` starts over
# (off, probing), as the first solve does. The slot is written by every finishing
# solve, so it is read and written whole under a lock.
const _SPIN_BARRIER_CARRY = Ref{Union{Nothing, @NamedTuple{key::Tuple{Int, Int}, arm::Bool,
    schedule::Union{Nothing, Tuple{Int, Int}}}}}(nothing)
const _SPIN_BARRIER_CARRY_LOCK = ReentrantLock()

_spin_barrier_workload_key(p)::Tuple{Int, Int} =
    (length(p.args.dynamics_model.spacecraft),
     SimulationModel.ParallelPolicy.effective_inner_thread_budget())

function _spin_barrier_start_solve!(p, t::SimulationModel.SpinBarrierTuner, enabled::Bool,
                                    key::Tuple{Int, Int})::Nothing
    _spin_barrier_tuner_reset!(t, enabled)
    carry = @lock _SPIN_BARRIER_CARRY_LOCK _SPIN_BARRIER_CARRY[]
    if enabled && carry !== nothing && carry.key == key
        t.phase = 1; t.skip = _SPIN_SETTLE
        if carry.arm
            t.incumbent = true
            _spin_barrier_set_arm!(p, t, true)
        end
        if carry.schedule !== nothing
            t.probing = false
            t.period, t.calls = carry.schedule
        end
    end
    return nothing
end

function _spin_barrier_finish_solve!(t::SimulationModel.SpinBarrierTuner, key::Tuple{Int, Int})::Nothing
    t.enabled || return nothing
    carry = (; key, arm=t.incumbent, schedule=t.probing ? nothing : (t.period, t.calls))
    @lock _SPIN_BARRIER_CARRY_LOCK (_SPIN_BARRIER_CARRY[] = carry)
    return nothing
end

function _spin_barrier_set_arm!(p, t::SimulationModel.SpinBarrierTuner, on::Bool)::Nothing
    t.on == on && return nothing
    t.on = on
    t.skip = _SPIN_SETTLE
    # The default plan reads the arm, so a per-step cached plan is stale.
    p.shared_buffers.rhs_plan_step_cache[] = nothing
    if on
        # Polyester's workers poll for about 14 ms after their last batch, and the new
        # spinners cannot start on those threads until they stop.
        Polyester.ThreadingUtilities.sleep_all_tasks()
    else
        SimulationModel.ParallelPolicy.release_spin_barrier_pool!(:rhs_harmonics_batch)
    end
    return nothing
end

# Advance the tuner by one timed RHS call.
function _spin_barrier_observe!(p, t::SimulationModel.SpinBarrierTuner, elapsed_ns::Int64)::Nothing
    # A budget comparison is running: this tuner settled before it began, and
    # a probe's switch would be read as an effect of the budget.
    _solve_width_comparing(p) && return nothing
    # Solves overlap in this process: the barrier cannot run (see
    # spin_barrier_allowed), so never probe or keep that arm. Channel pool instead.
    if !SimulationModel.ParallelPolicy.spin_barrier_allowed()
        t.on && _spin_barrier_set_arm!(p, t, false)
        if t.probing || t.incumbent
            @debug "Spin barrier disabled: several solves are running in this process; using the channel pool."
            t.incumbent = false
            t.probing = false
            t.calls = 0
            empty!(t.samples)
        end
        return nothing
    end
    if !t.probing
        t.calls += 1
        if t.calls >= t.period
            t.probing = true; t.phase = 1; t.skip = 0
        end
        return nothing
    end
    if t.skip > 0
        t.skip -= 1
        return nothing
    end
    push!(t.samples, elapsed_ns)
    n = length(t.samples)
    t.phase >= 3 && return _spin_barrier_quick!(p, t, n)
    n % _SPIN_SAMPLES == 0 || return nothing
    # Means, not medians: what the barrier costs at small constellations
    # arrives partly as rare long stalls (at 64 spacecraft on 12 threads it won
    # on 5-call medians and lost the solve by 35%), so each arm is judged over
    # WINDOWS * SAMPLES calls. The challenger is cut short as soon as its
    # running mean is behind by the margin, so a clearly worse arm costs SAMPLES
    # calls; it takes over only after the full span, ahead by the margin.
    mean_ns = sum(t.samples) / n
    if t.phase == 1
        n < _SPIN_WINDOWS * _SPIN_SAMPLES && return nothing
        empty!(t.samples)
        t.incumbent_ns = mean_ns
        t.phase = 2
        _spin_barrier_set_arm!(p, t, !t.incumbent)
        return nothing
    end
    behind = mean_ns > (1.0 + _SPIN_MARGIN) * t.incumbent_ns
    !behind && n < _SPIN_WINDOWS * _SPIN_SAMPLES && return nothing
    return _spin_barrier_settle!(p, t, !behind && mean_ns < (1.0 - _SPIN_MARGIN) * t.incumbent_ns)
end

# The quick look: phase 3 times a few calls with the barrier off, phase 4 the
# barrier on. The fastest call off is the reference, as calls spanning a callback
# are longer. The barrier loses at once when even its fastest call is far slower,
# or some windows later when it is slower at all. It wins only after a full span whose
# mean, rare stalls and callbacks included, beats that reference by MARGIN. It gets a
# second span (phase 5), as a new pool can start slow (4096 spacecraft on 12 unpinned
# threads: 820 us a call at first, 470 us later; probably spinners sharing cores). Then
# the full comparison decides.
function _spin_barrier_quick!(p, t::SimulationModel.SpinBarrierTuner, n::Int)::Nothing
    if t.phase == 3
        n < _SPIN_QUICK_SAMPLES && return nothing
        t.incumbent_ns = minimum(t.samples)
        empty!(t.samples)
        t.phase = 4
        return _spin_barrier_set_arm!(p, t, true)
    end
    t.phase == 4 && n == _SPIN_SAMPLES && minimum(t.samples) > _SPIN_QUICK_LOSS * t.incumbent_ns &&
        return _spin_barrier_settle!(p, t, false)
    windows = SimulationModel.ParallelPolicy.ParallelProfiles.threads_pinned() ?
        _SPIN_QUICK_WINDOWS_PINNED : _SPIN_QUICK_WINDOWS
    t.phase == 4 && n == windows * _SPIN_SAMPLES && minimum(t.samples) > t.incumbent_ns &&
        return _spin_barrier_settle!(p, t, false)
    n < _SPIN_WINDOWS * _SPIN_SAMPLES && return nothing
    sum(t.samples) / n < (1.0 - _SPIN_MARGIN) * t.incumbent_ns && return _spin_barrier_settle!(p, t, true)
    empty!(t.samples)
    t.phase == 4 && (t.phase = 5; return nothing)
    t.phase = 1
    return _spin_barrier_set_arm!(p, t, false)
end

# Ends a probe: the challenger takes over if it `wins`.
function _spin_barrier_settle!(p, t::SimulationModel.SpinBarrierTuner, wins::Bool)::Nothing
    empty!(t.samples)
    t.probes += 1
    keep = wins ? !t.incumbent : t.incumbent
    if keep == t.incumbent
        t.period = min(2 * t.period, _SPIN_REPROBE_MAX)
    else
        t.period = _SPIN_REPROBE
        t.switches += 1
        t.incumbent = keep
    end
    _spin_barrier_set_arm!(p, t, keep)
    t.probing = false
    t.calls = 0
    return nothing
end

# Module aliases as constants. A module held in a local variable is a plain
# value once a closure captures it, so `local_module.f(...)` inside the closure
# becomes a runtime lookup and a dynamic call that boxes its arguments: the
# harmonics pre-pass closure allocated on every RHS call this way.
const _PERTURBATION_EFFECTORS = SimulationModel.DynamicEffectors.PerturbationEffectors
const _GRAVITY_EFFECTORS = SimulationModel.DynamicEffectors.GravityEffectors
const _AERODYNAMIC_EFFECTORS = SimulationModel.DynamicEffectors.AerodynamicEffectors
const _batchable_effector = SimulationModel.EffectorRouting.batchable_effector

# The queries below peel the effector tuple (`_any_effector`, `_count_effectors`):
# a `for` loop over it boxes each effector, which the flat route paid on every RHS call.

@inline _has_any_batchable_effector(effectors::Tuple)::Bool = _any_effector(_batchable_effector, effectors)

@inline _count_non_batchable_effectors(effectors::Tuple)::Int = _count_effectors(!_batchable_effector, effectors)

# Harmonics has its own SIMD pre-pass (different from the batchable trait because
# it uses mutable LPI matrix state and requires sc_state rather than pos_buffers).
const _harmonics_prepass_effector = SimulationModel.EffectorRouting.harmonics_prepass_effector

@inline _has_any_harmonics_effector(effectors::Tuple)::Bool = _any_effector(_harmonics_prepass_effector, effectors)

# Effectors that still need flat queue dispatch (not handled by any pre-pass).
@inline _count_flat_queue_only_effectors(effectors::Tuple)::Int =
    _count_effectors(e -> !(_batchable_effector(e) || _harmonics_prepass_effector(e) || _aero_prepass_effector(e)), effectors)

# Aerodynamics has its own pre-pass too. Unlike the batchable kernels it needs
# the per-satellite planet frame and atmosphere sample, which the flat route
# has already prefilled into typed buffers by the time the pre-passes run, so it
# reads those instead of position buffers. Per-link atmosphere sampling stays on
# the queue: it issues a density query per link and carries a `maxlog=1`
# warning whose firing order would become worker-dependent in a slice.
const _aero_prepass_effector = SimulationModel.EffectorRouting.aero_prepass_effector

@inline _count_aero_prepass_effectors(effectors::Tuple)::Int = _count_effectors(_aero_prepass_effector, effectors)

# The reduction and assembly can ride on the last pre-pass when every effector
# has one and that pass is unambiguous: harmonics, or exactly one aero effector.
@inline _rhs_finish_rides_prepass(effectors::Tuple)::Bool =
    _count_flat_queue_only_effectors(effectors) == 0 &&
    (_has_any_harmonics_effector(effectors) || _count_aero_prepass_effectors(effectors) == 1)

@inline _has_any_aero_prepass_effector(effectors::Tuple)::Bool = _any_effector(_aero_prepass_effector, effectors)

# The batchable kernels fill the slots of spacecraft `lo:hi` only, from a
# context computed once per RHS call on one thread (`_batchable_context`): the
# lookups that read shared, mutable ephemeris state (the SpiceRhsMemo, the
# counters) stay out of the workers, which then read nothing but their own
# spacecraft's inputs. A kernel writes only `slots[:, eff_idx, sat_idx]` for its
# own spacecraft, so which worker runs a range cannot change a result.

# NBody: third-body positions are read from the SpiceRhsMemo (or the pre-warmed
# NBodyEphemerisCache) exactly once, as a tuple whose length is in its type so
# the per-spacecraft force call is statically dispatched and allocation-free.
@inline function _batchable_context(effector::SimulationModel.NBodyGravityModel, p, t::Float64)
    isempty(effector.body_names) && return nothing
    et = p.shared_buffers.et_start[] + t
    return _PERTURBATION_EFFECTORS._nbody_positions_at_et(
        effector.body_names, effector.primary_body_name, p.shared_buffers, et)
end

function _accumulate_nbody_flat_batch!(
    slots::Array{Float64, 3},
    eff_idx::Int,
    effector::SimulationModel.NBodyGravityModel,
    body_positions,
    pos_buffers::Vector{SVector{3, Float64}},
    mass_buffers::Vector{Float64},
    active_flags,
    p,
    lo::Int,
    hi::Int,
)::Nothing
    body_positions === nothing && return nothing
    @inbounds for sat_idx in lo:hi
        active_flags[sat_idx] || continue
        force = _PERTURBATION_EFFECTORS._nbody_force_ii(effector, pos_buffers[sat_idx], mass_buffers[sat_idx], body_positions)
        slots[1, eff_idx, sat_idx] = force[1]
        slots[2, eff_idx, sat_idx] = force[2]
        slots[3, eff_idx, sat_idx] = force[3]
    end
    return nothing
end

# SRP: the sun position is read once (from the ephemeris cache or the memo).
@inline function _batchable_context(effector::SimulationModel.SolarRadiationPressureModel, p, t::Float64)
    effector.A == 0.0 && return nothing
    et = p.shared_buffers.et_start[] + t
    primary_body_name = SimulationModel.DynamicEffectors._spice_query_name(p.args.environment_model.planet.name)
    memo_enabled = p.shared_buffers.spice_rhs_memo_enabled[]
    memo         = p.shared_buffers.spice_rhs_memo
    counter      = p.shared_buffers.spice_runtime_counters.srp_spkpos_runtime_calls

    if effector.direct || effector.albedo
        srp_cache = p.shared_buffers.srp_sun_ephemeris_cache[]
        if srp_cache isa SimulationModel.SRPSunEphemerisCache
            pos = SimulationModel.DynamicEffectors._srp_sun_position_from_cache_j2000_m(srp_cache, et)
            return pos !== nothing ? pos : _PERTURBATION_EFFECTORS._srp_sun_position_from_spice_j2000_m(et, primary_body_name, memo_enabled, memo, counter)
        end
        return _PERTURBATION_EFFECTORS._srp_sun_position_from_spice_j2000_m(et, primary_body_name, memo_enabled, memo, counter)
    end
    return SVector{3, Float64}(0.0, 0.0, 0.0)
end

function _accumulate_srp_flat_batch!(
    slots::Array{Float64, 3},
    eff_idx::Int,
    effector::SimulationModel.SolarRadiationPressureModel,
    sun_pos,
    pos_buffers::Vector{SVector{3, Float64}},
    mass_buffers::Vector{Float64},
    active_flags,
    p,
    lo::Int,
    hi::Int,
)::Nothing
    sun_pos === nothing && return nothing
    planet = p.args.environment_model.planet
    @inbounds for sat_idx in lo:hi
        active_flags[sat_idx] || continue
        force = _PERTURBATION_EFFECTORS._srp_force_ii(effector, planet, pos_buffers[sat_idx], sun_pos, mass_buffers[sat_idx])
        slots[1, eff_idx, sat_idx] = force[1]
        slots[2, eff_idx, sat_idx] = force[2]
        slots[3, eff_idx, sat_idx] = force[3]
        # torques[4..6] stay zero
    end
    return nothing
end

# Inverse-square gravity: no shared ephemeris lookup to hoist (the primary is at
# the frame origin), so the win here is purely eliminating per-satellite
# Polyester/flat-queue dispatch for a kernel whose body is a few FLOPs -- too
# cheap to ever amortise task-spawn overhead. Delegates to the same
# `_inverse_squared_force_ii` helper the model's `wrench` uses, so results are
# bit-identical to the per-satellite path.
@inline _batchable_context(::SimulationModel.InverseSquaredGravityModel, p, t::Float64) = nothing

function _accumulate_invsq_flat_batch!(
    slots::Array{Float64, 3},
    eff_idx::Int,
    effector::SimulationModel.InverseSquaredGravityModel,
    ::Nothing,
    pos_buffers::Vector{SVector{3, Float64}},
    mass_buffers::Vector{Float64},
    active_flags,
    p,
    lo::Int,
    hi::Int,
)::Nothing
    planet = p.args.environment_model.planet
    @inbounds for sat_idx in lo:hi
        active_flags[sat_idx] || continue
        force = _GRAVITY_EFFECTORS._inverse_squared_force_ii(pos_buffers[sat_idx], mass_buffers[sat_idx], planet)
        slots[1, eff_idx, sat_idx] = force[1]
        slots[2, eff_idx, sat_idx] = force[2]
        slots[3, eff_idx, sat_idx] = force[3]
        # torques[4..6] stay zero (only reached when !effector.gravity_gradient)
    end
    return nothing
end

# Inverse-square + J2 gravity: J2 needs the position in the planet-fixed frame,
# so l_pi (inertial->planet rotation) is computed once per RHS call -- analogous
# to the harmonics pre-pass computing lpi once instead of per satellite -- and
# the per-satellite loop is then a tight, allocation-free scalar sweep.
@inline _batchable_context(::SimulationModel.InverseSquaredJ2GravityModel, p, t::Float64) = _planet_lpi_at_engine(p, t)

function _accumulate_invsq_j2_flat_batch!(
    slots::Array{Float64, 3},
    eff_idx::Int,
    effector::SimulationModel.InverseSquaredJ2GravityModel,
    l_pi,
    pos_buffers::Vector{SVector{3, Float64}},
    mass_buffers::Vector{Float64},
    active_flags,
    p,
    lo::Int,
    hi::Int,
)::Nothing
    planet = p.args.environment_model.planet
    @inbounds for sat_idx in lo:hi
        active_flags[sat_idx] || continue
        force = _GRAVITY_EFFECTORS._inverse_squared_j2_force_ii(pos_buffers[sat_idx], mass_buffers[sat_idx], l_pi, planet)
        slots[1, eff_idx, sat_idx] = force[1]
        slots[2, eff_idx, sat_idx] = force[2]
        slots[3, eff_idx, sat_idx] = force[3]
        # torques[4..6] stay zero (only reached when !effector.gravity_gradient)
    end
    return nothing
end

# Dispatch to the appropriate batch kernel for a single batchable effector.
@inline function _accumulate_batchable_effector_flat!(
    slots::Array{Float64, 3},
    eff_idx::Int,
    effector,
    context,
    pos_buffers::Vector{SVector{3, Float64}},
    mass_buffers::Vector{Float64},
    active_flags,
    p,
    lo::Int,
    hi::Int,
)::Nothing
    if effector isa SimulationModel.NBodyGravityModel
        return _accumulate_nbody_flat_batch!(slots, eff_idx, effector, context, pos_buffers, mass_buffers, active_flags, p, lo, hi)
    elseif effector isa SimulationModel.SolarRadiationPressureModel
        return _accumulate_srp_flat_batch!(slots, eff_idx, effector, context, pos_buffers, mass_buffers, active_flags, p, lo, hi)
    elseif effector isa SimulationModel.InverseSquaredGravityModel
        return _accumulate_invsq_flat_batch!(slots, eff_idx, effector, context, pos_buffers, mass_buffers, active_flags, p, lo, hi)
    elseif effector isa SimulationModel.InverseSquaredJ2GravityModel
        return _accumulate_invsq_j2_flat_batch!(slots, eff_idx, effector, context, pos_buffers, mass_buffers, active_flags, p, lo, hi)
    end
    return nothing
end

# The contexts of a whole effector tuple, computed once and serially, in effector
# order; `nothing` for an effector that is not batchable. Peeled so the result
# is a concretely typed tuple.
@inline _batchable_context(effector, p, t::Float64) = nothing
@inline _batchable_contexts(::Tuple{}, p, t::Float64) = ()
@inline _batchable_contexts(effs::Tuple, p, t::Float64) =
    (_batchable_context(first(effs), p, t), _batchable_contexts(Base.tail(effs), p, t)...)

# Every batchable effector's slots for spacecraft `lo:hi`. A scoped effector's
# kernel sees only the active spacecraft in its scope.
@inline _accumulate_batchable_range!(slots, ::Tuple{}, ::Tuple{}, eff_idx::Int, pos_buffers, mass_buffers, scopes, p, lo::Int, hi::Int)::Nothing = nothing
@inline function _accumulate_batchable_range!(
    slots, effs::Tuple, contexts::Tuple, eff_idx::Int, pos_buffers, mass_buffers, scopes, p, lo::Int, hi::Int,
)::Nothing
    effector = first(effs)
    if _batchable_effector(effector)
        active_flags = _scoped_active_flags(p.is_active, scopes, eff_idx)
        _accumulate_batchable_effector_flat!(
            slots, eff_idx, effector, first(contexts), pos_buffers, mass_buffers, active_flags, p, lo, hi)
    end
    return _accumulate_batchable_range!(
        slots, Base.tail(effs), Base.tail(contexts), eff_idx + 1, pos_buffers, mass_buffers, scopes, p, lo, hi)
end

# The spacecraft a pre-pass slice owns: the contiguous range from the one after
# the last spacecraft of the previous slice to this slice's last (the first slice
# starts at 1, the last slice runs to the end), so the slices tile 1:num_sats
# and take in the inactive and out-of-scope spacecraft between active ones.
@inline function _slice_spacecraft_range(work_items, item_start::Int, item_end::Int, n_items::Int, num_sats::Int)
    lo = item_start == 1 ? 1 : work_items[item_start - 1] + 1
    hi = item_end == n_items ? num_sats : work_items[item_end]
    return lo, hi
end

# Forward a plan's `scheduler` to the dispatch primitives only when the plan came
# from pre-solve calibration.
#
# Heuristic plans in setup.jl have carried a `scheduler` field since long before
# the dispatch primitives honoured one -- they always read
# SPACEAGORA_PARALLEL_POLICY_INNER_SCHEDULER instead -- so those values have
# never been measured against anything. Honouring them now would silently change
# R0-R3 too, which is a different change from making the adaptive profiles'
# scheduler a routed decision. A calibrated plan's scheduler is a swept, timed
# choice, so that one is forwarded; everything else resolves to `:auto`, i.e.
# the env var, exactly as before.
#
# The override Ref is also what the calibration sweep writes each candidate
# into, so the sweep measures each candidate under its own scheduler.
@inline function _dispatch_scheduler(p, plan)::Symbol
    if p !== nothing && hasproperty(p, :shared_buffers) &&
       p.shared_buffers.rhs_plan_override[] !== nothing
        return plan.scheduler
    end
    return :auto
end

function _accumulate_harmonics_flat_batch!(
    sc_state,
    p,
    t::Float64,
    model::SimulationModel.GravitationalHarmonicsModel,
    plan;
    eff_idx::Int=1,
    before_slice::B=nothing,
    after_slice::A=nothing,
)::Nothing where {A, B}
    num_sats = length(sc_state)
    active_sats = count(identity, p.is_active)
    active_sats <= 0 && return nothing
    rhs_env = _rhs_env_config(p)
    spin = _spin_barrier_active(p, rhs_env)
    min_sats = spin ? 1 : rhs_env.harmonics_batch_min_sats_per_worker
    # Each dispatch keeps its own width search, so one's timings never steer the other's.
    region = spin ? :rhs_harmonics_batch_spin : :rhs_harmonics_batch
    capped_allotment = max(1, min(plan.allotment, fld(active_sats, max(1, min_sats))))
    slots = p.shared_buffers.rhs_flat_effector_partials[]
    work_items = p.shared_buffers.rhs_flat_work_items[]
    if length(work_items) < active_sats
        resize!(work_items, active_sats)
    end

    count_items = 0
    scopes = _effector_scopes(p)
    @inbounds for sat_idx in 1:num_sats
        p.is_active[sat_idx] || continue
        _effector_applies(scopes, eff_idx, sat_idx) || continue
        count_items += 1
        work_items[count_items] = sat_idx
    end
    n_items = count_items   # assigned once, so the closure below does not box it
    if n_items == 0
        # A scoped model whose spacecraft are all inactive (impacted, touched
        # down) has nothing to batch, and the pool below needs at least one worker.
        # The slices still run once, as the empty slice (1, 0, 0), which
        # `_slice_spacecraft_range` maps to 1:num_sats, so the spacecraft that
        # are active keep their batchable terms and their finisher.
        before_slice === nothing || before_slice(1, 0, 0)
        after_slice === nothing || after_slice(1, 0, 0)
        return nothing
    end

    et = p.shared_buffers.et_start[] + t
    lpi = SimulationModel.DynamicEffectors.PerturbationEffectors._harmonics_lpi_at!(model, p, et)

    needs_timing = plan.policy_applied
    started_ns = needs_timing ? time_ns() : UInt64(0)

    _rhs_region(p, region, capped_allotment) do allotment
        workers = SimulationModel.ParallelPolicy.thread_worker_count(active_sats, allotment)
        n_workers = min(workers, n_items)
        batch_size = cld(n_items, max(1, n_workers))
        # Batched, and still bit-identical to the serial route. The batch kernel
        # loads each (degree, order) coefficient once and reuses it across the
        # slice, which is the whole reason this pre-pass is worth batching; it
        # carries no `@turbo`/`@fastmath`/`@simd`, and its loop nesting leaves every
        # satellite's accumulation in the scalar kernel's order, so it rounds
        # exactly as `_harmonics_scalar_force_ii` does. Workers take contiguous
        # slices of the active satellites and each writes only its own satellites'
        # per-effector slots, so the reduction afterwards is unaffected.
        pool = _PERTURBATION_EFFECTORS._get_harmonics_batch_pool_cached!(
            p.shared_buffers.rhs_harmonics_batch_pool, model, n_workers, batch_size,
        )
        run_slice! = (item_start, item_end, w) -> begin
            before_slice === nothing || before_slice(item_start, item_end, n_items)
            _PERTURBATION_EFFECTORS._harmonics_flat_batch_kernel!(
                slots, eff_idx, model, sc_state, work_items, item_start, item_end, lpi, pool[w],
            )
            # The fused RHS finishes the slice's
            # spacecraft here, on the same worker, instead of in two more regions.
            after_slice === nothing || after_slice(item_start, item_end, n_items)
            return nothing
        end
        if n_workers <= 1
            run_slice!(1, n_items, 1)
        else
            _rhs_foreach_worker(
                p,
                :rhs_harmonics_batch,
                n_workers,
                plan.allotment;
                scheduler=_dispatch_scheduler(p, plan),
            ) do _worker_id, w
                item_start = (w - 1) * batch_size + 1
                item_end   = min(w * batch_size, n_items)
                item_start > n_items && return
                run_slice!(item_start, item_end, w)
            end
        end
    end
    if needs_timing && _rhs_region_ran_full(p, region)
        elapsed_ns = Int64(time_ns() - started_ns)
        _update_effector_cost_model!(p.shared_buffers, max(1, active_sats), elapsed_ns, plan.allotment)
        SimulationModel.ParallelPolicy.record_policy_observation!(
            :dynamic_effectors;
            mode=:flat_constellation_effector_queue,
            num_items=max(1, active_sats),
            use_threads=true,
            elapsed_ns=elapsed_ns,
            env=_policy_env_config(p),
            ctx=SimulationModel.ParallelPolicy.policy_context_hint(p),
        )
    end
    return nothing
end

# The per-spacecraft routes (serial, satellite_batch, per_satellite_effector_reduce)
# evaluate the harmonics model one spacecraft at a time, through the scalar
# kernel. The batch kernel gives the same bits (harmonics_kernel_identity_tests)
# and is faster once it has enough spacecraft to fill a vector register, but
# slower on a few: on a Ryzen 9 9900X (AVX-512), L50, it ran at 0.44x the scalar
# kernel's speed at a batch of 1 and 1.87x at 8. Where that break-even sits
# depends on the CPU, the degree and how many threads the scalar loop would
# have spread the spacecraft over, so the run decides: the harmonics of the
# active spacecraft are computed up front by the batch kernel or left to the
# per-spacecraft loop, whichever made the RHS call faster in a `TimedChoice`
# over whole RHS calls (scalar is the default and batching must win by
# `TRIAL_MARGIN`). The loop reads its spacecraft's result where it would have
# called the scalar kernel (see `_prefilled_harmonics_force`).
#
# The options are the worker counts: 0 is the scalar loop, `w >= 1` the batch
# kernel on `w` workers with `cld(n, w)` spacecraft each. Only `w` equal to the
# loop's threads (at most one per covered spacecraft) is tried. Batching pays when
# a worker's batch is large (the batch kernel runs below the scalar kernel's speed
# at a batch of 1 and above it from a few spacecraft up), and the scalar loop
# already uses every thread, so a batched arm on fewer workers trades away
# parallelism for a larger batch and only gains where a thread holds more
# spacecraft than the kernel needs to saturate; the arms that tried it
# (w = 1, 2, 4 of 12 threads) ran 2-4 times slower than scalar and distorted the
# timings of the run's other tuners (the whole-solve thread search, the spin
# arm) during the first steps, where they decide.
#
# One trial per slice, `(effector index, covered spacecraft, loop threads)`: any
# change to those inputs (a spacecraft deactivating, the whole-solve thread
# search changing the width) is a new slice. A new slice starts on the verdict of
# the nearest slice that has decided (the same arm, or the largest one that
# exists, since the best arm is mostly set by the batch size), and re-checks it
# against the other arms after `RECHECK_FIRST_USES` uses, so a width search that
# visits many widths times each arm once per width at most, not once per visit.
# With no verdict to inherit, the slice runs its own trial.
#
# A trial costs time on the arms that lose, and a short solve may not repay it:
# each of those calls is charged (`_close_harmonics_trial!`), and the trial ends,
# on the samples it has, once the charge exceeds what the best arm seen could still
# save over the calls the run has left, projected from its progress. Until the
# run has progressed there is nothing to project, and the scalar loop runs
# untimed: the pre-solve plan sweep calls the RHS repeatedly at one time, and a
# trial there would put its slow arms into the sweep's timings of the routes.
# ponytail: a run whose active count changes every few steps still times each
# count it has no neighbor for; the charge bounds it.
const _HARMONICS_TRIAL_SAMPLES = 5

_harmonics_worker_options(max_workers::Int)::Vector{Int} = [0, max_workers]

# The decided slice of this effector nearest to `(n_items, loop_threads)` in
# log-ratio, or nothing.
function _nearest_decided_slice(trials, eff_idx::Int, n_items::Int, loop_threads::Int)
    best = nothing
    best_distance = Inf
    for (key, trial) in trials
        (key[1] == eff_idx && trial.decision !== nothing) || continue
        distance = abs(log(key[2] / n_items)) + abs(log(key[3] / loop_threads))
        distance < best_distance && ((best, best_distance) = (trial, distance))
    end
    return best
end

function _harmonics_batch_trial(p, eff_idx::Int, n_items::Int, loop_threads::Int)
    trials = p.shared_buffers.rhs_harmonics_trials
    return get!(trials, (eff_idx, n_items, loop_threads)) do
        PP = SimulationModel.ParallelPolicy
        options = _harmonics_worker_options(min(loop_threads, n_items))
        # One loop thread has its own timing (`_harmonics_pair_verdict`), per slice.
        donor = loop_threads == 1 ? nothing : _nearest_decided_slice(trials, eff_idx, n_items, loop_threads)
        if donor === nothing
            PP.TimedChoice(options; samples=_HARMONICS_TRIAL_SAMPLES, warmup=1)
        else
            PP.seeded(options, donor.decision == 0 ? 0 : options[end];
                      samples=_HARMONICS_TRIAL_SAMPLES, warmup=1)
        end
    end::SimulationModel.ParallelPolicy.TimedChoice{Int}
end

# With one loop thread the two arms are two kernels doing the same work on the same
# thread. Which is faster depends on the degree, the batch size and the CPU, none of
# which changes during a solve, so the slice is timed once, with passes of both
# kernels back to back on the same inputs, in alternating order so that neither
# gets the warmer cache, and the verdict stands for the rest of the solve: no
# re-check, so it cannot flip on noise. `timed_pass(option)` runs one pass of an
# option (0 scalar, 1 batched) and returns its seconds. Rounds are added until the
# mean gap exceeds `_HARMONICS_PAIR_CONFIDENCE` standard errors of the gaps, or
# until the rounds cost more than the gap could repay over the calls left; a gap
# that never separates from the noise keeps the scalar default. Batching must also
# win by `TRIAL_MARGIN`, as in every `TimedChoice`.
# ponytail: the multiplier is a statistical confidence level, not a machine constant.
const _HARMONICS_PAIR_CONFIDENCE = 3.0
const _HARMONICS_PAIR_MIN_ROUNDS = 3
# Bound for a run whose end is unknown, where no repayment test applies.
const _HARMONICS_PAIR_MAX_ROUNDS = 64

function _harmonics_pair_verdict(timed_pass::F, remaining_calls::Float64)::Int where {F}
    timed_pass(0); timed_pass(1)   # untimed: compile and warm
    gaps = Float64[]
    scalar_total = batched_total = 0.0
    while true
        if isodd(length(gaps) + 1)
            scalar = timed_pass(0); batched = timed_pass(1)
        else
            batched = timed_pass(1); scalar = timed_pass(0)
        end
        push!(gaps, scalar - batched)
        scalar_total += scalar
        batched_total += batched
        n = length(gaps)
        n >= _HARMONICS_PAIR_MIN_ROUNDS || continue
        gap = scalar_total / n - batched_total / n
        spread = sqrt(sum(g -> (g - gap)^2, gaps) / (n - 1) / n)
        (abs(gap) > _HARMONICS_PAIR_CONFIDENCE * spread ||
         scalar_total + batched_total >= abs(gap) * remaining_calls ||
         n >= _HARMONICS_PAIR_MAX_ROUNDS) && break
    end
    n = length(gaps)
    gap = (scalar_total - batched_total) / n
    separated = abs(gap) > _HARMONICS_PAIR_CONFIDENCE * sqrt(sum(g -> (g - gap)^2, gaps) / (n - 1) / n)
    wins = separated && batched_total * (1 + SimulationModel.ParallelPolicy.TRIAL_MARGIN) <= scalar_total
    return wins ? 1 : 0
end

# Whether `trial` has spent (`spent_s`, over its non-default arms) more than its
# best arm could still save over `remaining_calls` calls. Judged only once every
# live arm has half a quota of samples. The saving per call is the default's median
# less the best other arm's, zero if none is faster.
function _harmonics_trial_unaffordable(trial, spent_s::Float64, remaining_calls::Float64)::Bool
    PP = SimulationModel.ParallelPolicy
    live = [i for i in eachindex(trial.options) if !trial.dropped[i]]
    need = cld(trial.quota, 2)
    all(i -> length(trial.samples[i]) >= need, live) || return false
    default_s = PP.median_of(trial, trial.options[1])
    best_s = minimum(PP.median_of(trial, trial.options[i]) for i in live if i != 1; init=default_s)
    return spent_s >= max(0.0, default_s - best_s) * remaining_calls
end

# Close the sample opened by `_prefill_harmonics_model!`: the whole RHS call, from
# the choice to now, so the cost of the threads the choice occupies counts too.
function _close_harmonics_trial!(p, now_ns::UInt64=time_ns())
    sb = p.shared_buffers
    trial = sb.rhs_harmonics_pending[]
    trial === nothing && return nothing
    PP = SimulationModel.ParallelPolicy
    option = sb.rhs_harmonics_option[]
    seconds = (now_ns - sb.rhs_harmonics_started_ns[]) * 1e-9
    PP.record!(trial, option, seconds)
    sb.rhs_harmonics_pending[] = nothing
    default_s = PP.median_of(trial, trial.options[1])
    key = sb.rhs_harmonics_pending_key[]
    if option != trial.options[1]
        # Charged against the default's median once it has one; the first
        # calls of an arm carry its compile and pool build, which no sample does.
        spent = get(sb.rhs_harmonics_spent_s, key, 0.0) + (isnan(default_s) ? seconds : max(0.0, seconds - default_s))
        sb.rhs_harmonics_spent_s[key] = spent
        trial.decision === nothing && _harmonics_trial_unaffordable(trial, spent, sb.rhs_harmonics_remaining[]) &&
            PP.end_trial!(trial)
    end
    return nothing
end

# Compute the first harmonics model's force on every active spacecraft it applies
# to, with the batch kernel, and publish it in `rhs_harmonics_prefill` for the
# per-spacecraft routes to read. Returns whether it did; the caller must clear
# the publication (`_clear_harmonics_prefill!`) when the RHS call ends, since the
# forces belong to this call's state. A second harmonics model, and any
# spacecraft the model does not cover, go through the scalar kernel as before.
function _prefill_harmonics_forces!(p, t::Float64, sc_state, dynamic_effectors::Tuple, use_rhs_batch::Bool)::Bool
    # The spin pool holds the threads between calls; @batch would compete with it.
    _spin_barrier_active(p, _rhs_env_config(p)) && return false
    return _prefill_first_harmonics!(dynamic_effectors, 1, length(dynamic_effectors), p, t, sc_state, use_rhs_batch)
end

# Peels the effector tuple so the model reaches `_prefill_harmonics_model!` at its
# concrete type: a runtime index into the tuple would box it on every RHS call.
@inline _prefill_first_harmonics!(::Tuple{}, eff_idx::Int, n_effectors::Int, p, t, sc_state, use_rhs_batch) = false
@inline function _prefill_first_harmonics!(effectors::Tuple, eff_idx::Int, n_effectors::Int, p, t, sc_state, use_rhs_batch)
    model = first(effectors)
    model isa SimulationModel.GravitationalHarmonicsModel ||
        return _prefill_first_harmonics!(Base.tail(effectors), eff_idx + 1, n_effectors, p, t, sc_state, use_rhs_batch)
    return _prefill_harmonics_model!(model, eff_idx, n_effectors, p, t, sc_state, use_rhs_batch)
end

# One pass over the slice by `option` (0: the scalar kernel per spacecraft, 1: the
# batch kernel on one worker), timed, its forces discarded: the pass writes into
# scratch the real call overwrites.
function _harmonics_timed_pass(option::Int, model, sc_state, work_items, n_items::Int, p, t::Float64,
                               n_effectors::Int, eff_idx::Int)::Float64
    started = time_ns()
    if option == 0
        for k in 1:n_items
            i = work_items[k]
            _PERTURBATION_EFFECTORS._harmonics_force_torque(model, sc_state[i], p, i)
        end
    else
        num_sats = length(sc_state)
        forces_ref = p.shared_buffers.rhs_harmonics_prefill_forces
        size(forces_ref[]) != (3, n_effectors, num_sats) && (forces_ref[] = zeros(Float64, 3, n_effectors, num_sats))
        lpi = _PERTURBATION_EFFECTORS._harmonics_lpi_at!(model, p, p.shared_buffers.et_start[] + t)
        pool = _PERTURBATION_EFFECTORS._get_harmonics_batch_pool_cached!(p.shared_buffers.rhs_harmonics_batch_pool, model, 1, n_items)
        _PERTURBATION_EFFECTORS._harmonics_flat_batch_kernel!(forces_ref[], eff_idx, model, sc_state, work_items, 1, n_items, lpi, pool[1])
    end
    return (time_ns() - started) * 1e-9
end

function _prefill_harmonics_model!(model, eff_idx::Int, n_effectors::Int, p, t::Float64, sc_state, use_rhs_batch::Bool)::Bool
    num_sats = length(sc_state)
    work_items = p.shared_buffers.rhs_flat_work_items[]
    length(work_items) < num_sats && resize!(work_items, num_sats)
    scopes = _effector_scopes(p)
    n_items = 0
    @inbounds for sat_idx in 1:num_sats
        (p.is_active[sat_idx] && _effector_applies(scopes, eff_idx, sat_idx)) || continue
        n_items += 1
        work_items[n_items] = sat_idx
    end
    n_items == 0 && return false
    loop_threads = use_rhs_batch ? _rhs_batch_workers(p) : 1
    sb = p.shared_buffers
    sb.rhs_harmonics_calls[] += 1
    isnan(sb.rhs_harmonics_first_t[]) && (sb.rhs_harmonics_first_t[] = t)
    first_t = sb.rhs_harmonics_first_t[]
    trial = _harmonics_batch_trial(p, eff_idx, n_items, loop_threads)
    trial.decision === nothing && !(t > first_t) && return false   # no run to project yet: scalar, untimed
    end_t = sb.solve_segment_end_time[]
    sb.rhs_harmonics_remaining[] = isnan(end_t) || !(t > first_t) ? Inf :
        max(0.0, (end_t - t) / (t - first_t) * sb.rhs_harmonics_calls[])
    if loop_threads == 1 && trial.decision === nothing
        verdict = _harmonics_pair_verdict(sb.rhs_harmonics_remaining[]) do option
            _harmonics_timed_pass(option, model, sc_state, work_items, n_items, p, t, n_effectors, eff_idx)
        end
        SimulationModel.ParallelPolicy.decide!(trial, verdict)
    end
    started_ns = time_ns()
    option = SimulationModel.ParallelPolicy.next_option(trial)
    if trial.decision === nothing   # still timing: `_close_harmonics_trial!` records this call
        sb.rhs_harmonics_pending[] = trial
        sb.rhs_harmonics_option[] = option
        sb.rhs_harmonics_started_ns[] = started_ns
        sb.rhs_harmonics_pending_key[] = (eff_idx, n_items, loop_threads)
    end
    option == 0 && return false
    n_workers = option

    forces_ref = p.shared_buffers.rhs_harmonics_prefill_forces
    if size(forces_ref[]) != (3, n_effectors, num_sats)
        forces_ref[] = zeros(Float64, 3, n_effectors, num_sats)
    end
    forces = forces_ref[]
    lpi = _PERTURBATION_EFFECTORS._harmonics_lpi_at!(model, p, p.shared_buffers.et_start[] + t)
    batch_size = cld(n_items, n_workers)
    pool = _PERTURBATION_EFFECTORS._get_harmonics_batch_pool_cached!(p.shared_buffers.rhs_harmonics_batch_pool, model, n_workers, batch_size)
    if n_workers == 1
        _PERTURBATION_EFFECTORS._harmonics_flat_batch_kernel!(forces, eff_idx, model, sc_state, work_items, 1, n_items, lpi, pool[1])
    else
        # Behind one Ref: @batch hands arrays it captures to the kernel as
        # PtrArrays, which its `Array` signature rejects (and which would be a
        # second compiled copy of it).
        shared = Ref((; forces, eff_idx, model, sc_state, work_items, lpi, pool, batch_size, n_items))
        @batch minbatch=1 for w in 1:n_workers
            c = shared[]
            item_start = (w - 1) * c.batch_size + 1
            item_end = min(w * c.batch_size, c.n_items)
            _PERTURBATION_EFFECTORS._harmonics_flat_batch_kernel!(
                c.forces, c.eff_idx, c.model, c.sc_state, c.work_items, item_start, item_end, c.lpi, c.pool[w])
        end
    end
    p.shared_buffers.rhs_harmonics_prefill[] = (objectid(model), eff_idx)
    return true
end

_clear_harmonics_prefill!(p) = (p.shared_buffers.rhs_harmonics_prefill[] = (UInt(0), 0); nothing)

# One spacecraft of the aero pre-pass. Kept a separate, concretely typed
# function rather than a closure body so every argument arrives with its own
# type and nothing is re-boxed per spacecraft.
#
# It is `sample_environment_with_reusable_buffers(req, ...)` followed by
# `wrench_caching!(model, state_sample, env, t, p, sat_idx)`, spelled out:
# - the environment sample is built for this effector's requirements (planet
#   frame and atmosphere; no solar, no third bodies) with concrete field types,
#   where the generic builder branches on the runtime `req` and allocates its
#   Union-typed intermediates;
# - the wrench is `_aero_pure_wrench(:fm, ...)` with the per-link hook off,
#   which is what `wrench_caching!` passes when `_per_link_enabled(model)` is
#   false (the pre-pass trait guarantees it), called, not inlined (see the
#   note at the call);
# - drag, lift and cross are stored in that order through the same
#   `_store_vector_cache!` that `_store_aero_caches!` calls.
@noinline function _aero_prepass_satellite!(
    slots::Array{Float64, 3},
    eff_idx::Int,
    model::SimulationModel.AerodynamicCoefficientfM,
    req,
    planet,
    sc_state,
    p,
    shared_buffers,
    spacecraft,
    orientation_sim::Bool,
    drag_cache::Vector{SVector{3, Float64}},
    lift_cache::Vector{SVector{3, Float64}},
    cross_cache::Vector{SVector{3, Float64}},
    sat_idx::Int,
    t::Float64,
)::Nothing
    @views sc_view = sc_state[sat_idx]
    state_sample = _rhs_flat_state_sample_from_buffers(shared_buffers, spacecraft, sat_idx, orientation_sim)
    planet_frame = _sample_reusable_planet_frame(req, sc_view, p, sat_idx, t)::PlanetFrameSample
    atmosphere = _sample_reusable_atmosphere(req, sc_view, planet_frame, p, sat_idx, t)::AtmosphereSample
    env = EnvironmentSample(planet, planet_frame, atmosphere, nothing, nothing)
    # Deliberately NOT inlined. Inlined here, the drag cache came out a last
    # bit different from the per-satellite route's on a few spacecraft (the
    # derivative happened to agree): StaticArrays' matrix-vector product is
    # written with `muladd`, and whether LLVM fuses a `muladd` into an FMA
    # depends on the code around it. As a call it is the same compiled method
    # instance `wrench_caching!` reaches, so it rounds exactly as before.
    force, torque, drag_ii, lift_ii, cross_ii = _AERODYNAMIC_EFFECTORS._aero_pure_wrench(
        :fm, state_sample, env, nothing, model.fixed_attitude_incidence,
    )
    _AERODYNAMIC_EFFECTORS._store_vector_cache!(drag_cache, sat_idx, drag_ii)
    _AERODYNAMIC_EFFECTORS._store_vector_cache!(lift_cache, sat_idx, lift_ii)
    _AERODYNAMIC_EFFECTORS._store_vector_cache!(cross_cache, sat_idx, cross_ii)
    @inbounds begin
        slots[1, eff_idx, sat_idx] = force[1]
        slots[2, eff_idx, sat_idx] = force[2]
        slots[3, eff_idx, sat_idx] = force[3]
        slots[4, eff_idx, sat_idx] = torque[1]
        slots[5, eff_idx, sat_idx] = torque[2]
        slots[6, eff_idx, sat_idx] = torque[3]
    end
    return nothing
end

# Aerodynamic pre-pass: the fM wrench for every active satellite, in contiguous
# worker slices, instead of one flat-queue item per satellite.
#
# Each satellite runs exactly the calls a queue item makes for this effector
# (`_evaluate_dynamic_effector` -> `sample_environment_with_reusable_buffers`
# -> `wrench_caching!`), with the same arguments, and writes only its own
# `slots[:, eff_idx, sat_idx]` and its own drag/lift/cross save-cache entries.
# No arithmetic is rewritten -- `_aero_pure_wrench` is called unmodified -- and
# no value is shared between satellites, so neither the slicing nor the worker
# count can change a result; the slot reduction afterwards is unchanged.
#
# What the queue paid and this does not: per satellite, a runtime index into
# the heterogeneous effector tuple (an abstract-typed value), a `hasmethod`
# probe on it, the `@noinline` dynamic dispatch into
# `_evaluate_dynamic_effector`, and one trip through the worker pool. Here the
# effector is concretely typed in the signature, so the whole chain specializes,
# and the pool is entered once per slice.
function _accumulate_aero_flat_batch!(
    sc_state,
    p,
    t::Float64,
    model::SimulationModel.AerodynamicCoefficientfM,
    plan;
    eff_idx::Int,
    before_slice::B=nothing,
    after_slice::A=nothing,
)::Nothing where {A, B}
    num_sats = length(sc_state)
    slots = p.shared_buffers.rhs_flat_effector_partials[]
    work_items = p.shared_buffers.rhs_flat_work_items[]
    if length(work_items) < num_sats
        resize!(work_items, num_sats)
    end
    count_items = 0
    scopes = _effector_scopes(p)
    @inbounds for sat_idx in 1:num_sats
        p.is_active[sat_idx] || continue
        _effector_applies(scopes, eff_idx, sat_idx) || continue
        count_items += 1
        work_items[count_items] = sat_idx
    end
    if count_items <= 0
        before_slice === nothing || before_slice(1, 0, 0)
        after_slice === nothing || after_slice(1, 0, 0)
        return nothing
    end
    # Assigned once, so the closures below capture a plain Int; capturing the
    # loop-updated `count_items` would box it.
    n_items = count_items

    spacecraft = p.args.dynamics_model.spacecraft
    orientation_sim = p.args.mission_configuration.orientation_sim
    shared_buffers = p.shared_buffers
    req = SimulationModel.environment_requirements(model)
    req.planet_frame && req.atmosphere && !req.solar && isempty(req.third_body_names) ||
        throw(ArgumentError("aero pre-pass expects planet-frame and atmosphere requirements only"))
    planet = p.args.environment_model.planet
    drag_cache = p.save_cache.drag_cache
    lift_cache = p.save_cache.lift_cache
    cross_cache = p.save_cache.cross_cache

    needs_timing = plan.policy_applied
    started_ns = needs_timing ? time_ns() : UInt64(0)

    run_slice! = (item_start, item_end) -> begin
        before_slice === nothing || before_slice(item_start, item_end, n_items)
        @inbounds for item_idx in item_start:item_end
            _aero_prepass_satellite!(
                slots, eff_idx, model, req, planet, sc_state, p, shared_buffers,
                spacecraft, orientation_sim, drag_cache, lift_cache, cross_cache,
                work_items[item_idx], t,
            )
        end
        # Same hand-off as the harmonics pre-pass: the slice's spacecraft are
        # finished on this worker.
        after_slice === nothing || after_slice(item_start, item_end, n_items)
        return nothing
    end
    n_workers = _rhs_region(p, :rhs_aero_batch, plan.allotment) do allotment
        workers = SimulationModel.ParallelPolicy.thread_worker_count(n_items, allotment)
        nw = max(1, min(workers, n_items))
        batch_size = cld(n_items, nw)
        if nw <= 1
            run_slice!(1, n_items)
        else
            _rhs_foreach_worker(p,
                :rhs_aero_batch,
                nw,
                plan.allotment;
                scheduler=_dispatch_scheduler(p, plan),
            ) do _worker_id, w
                item_start = (w - 1) * batch_size + 1
                item_end = min(w * batch_size, n_items)
                item_start > n_items && return nothing
                run_slice!(item_start, item_end)
                return nothing
            end
        end
        nw
    end
    if needs_timing && _rhs_region_ran_full(p, :rhs_aero_batch)
        elapsed_ns = Int64(time_ns() - started_ns)
        _update_effector_cost_model!(p.shared_buffers, max(1, n_items), elapsed_ns, plan.allotment)
        SimulationModel.ParallelPolicy.record_policy_observation!(
            :dynamic_effectors;
            mode=:flat_constellation_effector_queue,
            num_items=max(1, n_items),
            use_threads=n_workers > 1,
            elapsed_ns=elapsed_ns,
            env=_policy_env_config(p),
            ctx=SimulationModel.ParallelPolicy.policy_context_hint(p),
        )
    end
    return nothing
end

# Peel the effector tuple so the pre-pass is always called with a concretely
# typed model and its true effector index.
# `before_slice` rides on the first aero effector only: its slices already tile
# every spacecraft, and a second run would repeat the work.
@inline _accumulate_aero_prepass_effectors!(sc_state, p, t::Float64, ::Tuple{}, plan, eff_idx::Int, before_slice, after_slice)::Nothing = nothing
@inline function _accumulate_aero_prepass_effectors!(sc_state, p, t::Float64, effs::Tuple, plan, eff_idx::Int, before_slice, after_slice)::Nothing
    effector = first(effs)
    if _aero_prepass_effector(effector)
        _accumulate_aero_flat_batch!(sc_state, p, t, effector, plan; eff_idx=eff_idx, before_slice=before_slice, after_slice=after_slice)
        before_slice = nothing
    end
    return _accumulate_aero_prepass_effectors!(sc_state, p, t, Base.tail(effs), plan, eff_idx + 1, before_slice, after_slice)
end

@inline function _flat_slot_selected(effector, partition::Union{Nothing, Symbol})::Bool
    partition === nothing && return true
    return _effector_in_partition(effector, partition)
end

# Which effectors' slots count toward the totals, resolved once per call by
# peeling the effector tuple. Indexing the heterogeneous tuple at a runtime
# `eff_idx` instead -- once per satellite per effector -- infers to the Union of
# its element types and allocated each time; NTuple{N, Bool} is homogeneous.
# The same predicate, evaluated per effector rather than per (satellite,
# effector), so the mask is exactly the per-item answer.
@inline _flat_slot_mask(::Tuple{}, partition)::Tuple{} = ()
@inline _flat_slot_mask(effs::Tuple, partition) =
    (_flat_slot_selected(first(effs), partition), _flat_slot_mask(Base.tail(effs), partition)...)

# Sum the per-effector slots of satellites lo:hi into totals, in effector
# order, starting from zero: the same statements as the serial loop
# (`forces .+= force`), so the flat route reproduces its bits.
function _reduce_flat_effector_slots_range!(
    totals::Matrix{Float64},
    slots::Array{Float64, 3},
    dynamic_effectors::Tuple,
    partition::Union{Nothing, Symbol},
    is_active,
    lo::Int,
    hi::Int,
)::Nothing
    n_effectors = length(dynamic_effectors)
    selected = _flat_slot_mask(dynamic_effectors, partition)
    @inbounds for sat_idx in lo:hi
        is_active[sat_idx] || continue
        f1 = 0.0; f2 = 0.0; f3 = 0.0
        q1 = 0.0; q2 = 0.0; q3 = 0.0
        for eff_idx in 1:n_effectors
            selected[eff_idx] || continue
            f1 += slots[1, eff_idx, sat_idx]
            f2 += slots[2, eff_idx, sat_idx]
            f3 += slots[3, eff_idx, sat_idx]
            q1 += slots[4, eff_idx, sat_idx]
            q2 += slots[5, eff_idx, sat_idx]
            q3 += slots[6, eff_idx, sat_idx]
        end
        totals[1, sat_idx] = f1
        totals[2, sat_idx] = f2
        totals[3, sat_idx] = f3
        totals[4, sat_idx] = q1
        totals[5, sat_idx] = q2
        totals[6, sat_idx] = q3
    end
    return nothing
end

function _reduce_flat_effector_slots!(
    p,
    totals::Matrix{Float64},
    slots::Array{Float64, 3},
    dynamic_effectors::Tuple,
    partition::Union{Nothing, Symbol},
    is_active,
    num_sats::Int,
    workers::Int,
)::Nothing
    reduce_workers = SimulationModel.ParallelPolicy.thread_worker_count(num_sats, workers)
    if reduce_workers <= 1 || num_sats < _rhs_reduction_min_sats_per_worker() * 2
        _reduce_flat_effector_slots_range!(totals, slots, dynamic_effectors, partition, is_active, 1, num_sats)
        return nothing
    end
    _rhs_region(p, :rhs_flat_reduce, reduce_workers) do w
        if w <= 1
            _reduce_flat_effector_slots_range!(totals, slots, dynamic_effectors, partition, is_active, 1, num_sats)
            return nothing
        end
        chunk = cld(num_sats, w)
        _rhs_foreach_worker(p,
            :rhs_flat_reduce, w, w; scheduler = :static
        ) do _worker_id, slice_idx
            lo = (slice_idx - 1) * chunk + 1
            hi = min(num_sats, slice_idx * chunk)
            lo > num_sats && return nothing
            _reduce_flat_effector_slots_range!(totals, slots, dynamic_effectors, partition, is_active, lo, hi)
            return nothing
        end
    end
    return nothing
end

function _accumulate_dynamic_effectors_flat_batch!(
    sc_state,
    p,
    t::Float64,
    dynamic_effectors::Tuple,
    plan;
    partition::Union{Nothing, Symbol}=nothing,
    after_slice::A=nothing,
) where {A}
    num_sats = length(sc_state)
    n_effectors = length(dynamic_effectors)
    num_items = num_sats * n_effectors
    num_items <= 0 && return nothing
    workers = SimulationModel.ParallelPolicy.thread_worker_count(num_items, plan.allotment)
    _ensure_rhs_flat_effector_scratch!(p.shared_buffers, num_sats, n_effectors)
    _accumulate_dynamic_effectors_flat_slots!(sc_state, p, t, dynamic_effectors, plan, workers, partition, after_slice)
    # With `after_slice`, the last pre-pass has already reduced and assembled
    # every spacecraft.
    after_slice === nothing || return nothing
    _reduce_flat_effector_slots!(
        p,
        p.shared_buffers.rhs_flat_effector_totals[],
        p.shared_buffers.rhs_flat_effector_partials[],
        dynamic_effectors,
        partition,
        p.is_active,
        num_sats,
        workers,
    )
    return nothing
end

function _accumulate_dynamic_effectors_flat_slots!(
    sc_state,
    p,
    t::Float64,
    dynamic_effectors::Tuple,
    plan,
    workers::Int,
    partition::Union{Nothing, Symbol},
    after_slice=nothing,
)
    num_sats = length(sc_state)
    n_effectors = length(dynamic_effectors)
    selected_count = partition === nothing ? n_effectors : _partition_selected_count(dynamic_effectors, partition)
    selected_count <= 0 && return nothing
    if partition === nothing &&
       n_effectors == 1 &&
       dynamic_effectors[1] isa SimulationModel.GravitationalHarmonicsModel
        return _accumulate_harmonics_flat_batch!(sc_state, p, t, dynamic_effectors[1], plan; eff_idx=1, after_slice=after_slice)
    end
    slots = p.shared_buffers.rhs_flat_effector_partials[]
    work_items = p.shared_buffers.rhs_flat_work_items[]
    packet_starts = p.shared_buffers.rhs_flat_packet_starts[]
    packet_ends = p.shared_buffers.rhs_flat_packet_ends[]
    packet_costs = p.shared_buffers.rhs_flat_packet_costs[]
    packet_elapsed_ns = p.shared_buffers.rhs_flat_packet_elapsed_ns[]
    _ensure_rhs_effector_cost_model!(p.shared_buffers, n_effectors)

    needs_state_sample = if partition === nothing
        any(_wrench_method_available, dynamic_effectors) ||
            _has_any_batchable_effector(dynamic_effectors)
    else
        _partition_needs_state_sample(dynamic_effectors, partition)
    end
    if needs_state_sample
        _prefill_rhs_flat_state_samples!(p.shared_buffers, sc_state, p)
    end
    spacecraft = p.args.dynamics_model.spacecraft
    orientation_sim = p.args.mission_configuration.orientation_sim

    # ── Batchable effector pre-pass (NBody, SRP, inverse-square) ─────────────
    # The shared lookups (sun and third-body positions, l_pi) were prefilled once
    # by _prefill_shared_body_samples! and are read here on one thread, so the
    # kernels need nothing shared and can run on any worker. They ride on the
    # first parallel pre-pass (aero, else harmonics), each worker filling the
    # slots of the spacecraft range its slice covers just before its own work,
    # because a separate serial sweep caps the speedup and a region of its own
    # would pay a wake and join the pre-pass already pays. With no pre-pass to
    # ride on, they run as one serial sweep, as the flat queue never reaches
    # them. Only the unpartitioned path applies; IMEX-partitioned calls let the
    # flat queue handle partition filtering.
    before_slice = nothing
    if partition === nothing && _has_any_batchable_effector(dynamic_effectors)
        pos_buffers  = p.shared_buffers.rhs_flat_state_pos_ii[]
        mass_buffers = p.shared_buffers.rhs_flat_state_mass_kg[]
        scopes = _effector_scopes(p)
        contexts = _batchable_contexts(dynamic_effectors, p, t)
        if _has_any_aero_prepass_effector(dynamic_effectors) || _has_any_harmonics_effector(dynamic_effectors)
            # Behind one Ref for the reason `fused` is (see the queue driver).
            batch = Ref((; p, slots, dynamic_effectors, contexts, pos_buffers, mass_buffers, scopes, num_sats))
            before_slice = (item_start, item_end, n_items) -> begin
                c = batch[]
                lo, hi = _slice_spacecraft_range(
                    c.p.shared_buffers.rhs_flat_work_items[], item_start, item_end, n_items, c.num_sats)
                _accumulate_batchable_range!(
                    c.slots, c.dynamic_effectors, c.contexts, 1, c.pos_buffers, c.mass_buffers, c.scopes, c.p, lo, hi)
            end
        else
            _accumulate_batchable_range!(slots, dynamic_effectors, contexts, 1, pos_buffers, mass_buffers, scopes, p, 1, num_sats)
            _count_non_batchable_effectors(dynamic_effectors) == 0 && return nothing
        end
    end

    # ── Aerodynamic pre-pass ──────────────────────────────────────────────────
    # Runs before the harmonics block because that block returns once nothing is
    # left for the queue, which, with aero pre-passed, is the common case.
    if partition === nothing && _has_any_aero_prepass_effector(dynamic_effectors)
        _accumulate_aero_prepass_effectors!(
            sc_state, p, t, dynamic_effectors, plan, 1, before_slice,
            _has_any_harmonics_effector(dynamic_effectors) ? nothing : after_slice,
        )
        if !_has_any_harmonics_effector(dynamic_effectors) &&
           _count_flat_queue_only_effectors(dynamic_effectors) == 0
            return nothing
        end
    end

    # ── Harmonics SIMD pre-pass ───────────────────────────────────────────────
    # Run the harmonics pre-pass (one compiled kernel per satellite) first,
    # writing directly into the already-zeroed totals matrix.  Skips scratch
    # re-initialization so batchable contributions above are preserved.  The
    # single-effector shortcut at the top of this function already handles the
    # harmonics-only case; this pre-pass covers the multi-effector path.
    #
    # Every harmonics model gets its own pass: the queue skips all of them as
    # pre-pass-handled, so a model left out here would contribute no force at
    # all. Each writes only its own `eff_idx` slots, and the reduction sums the
    # slots in effector order from zero, so the order of the passes does not
    # change any spacecraft's total. The work that rides on a pre-pass's slices must cover
    # every spacecraft exactly once, so the batchable kernels ride on the first
    # pass and the finisher (which reads every slot of its spacecraft) on the
    # last, after all the other slots are written.
    if partition === nothing && _has_any_harmonics_effector(dynamic_effectors)
        n_harmonics = count(_harmonics_prepass_effector, dynamic_effectors)
        harmonics_seen = 0
        @inbounds for (eff_idx, effector) in enumerate(dynamic_effectors)
            effector isa SimulationModel.GravitationalHarmonicsModel || continue
            harmonics_seen += 1
            # Aero, when present, has already run `before_slice`.
            _accumulate_harmonics_flat_batch!(
                sc_state, p, t, effector, plan; eff_idx=eff_idx,
                before_slice=(harmonics_seen == 1 && !_has_any_aero_prepass_effector(dynamic_effectors)) ? before_slice : nothing,
                after_slice=harmonics_seen == n_harmonics ? after_slice : nothing)
        end
        _count_flat_queue_only_effectors(dynamic_effectors) == 0 && return nothing
    end

    needs_timing = plan.policy_applied
    started_ns = needs_timing ? time_ns() : UInt64(0)
    exec_plan = _build_constellation_execution_plan!(
        work_items,
        p,
        dynamic_effectors,
        num_sats,
        workers,
        partition,
    )
    count_items = exec_plan.node_count
    count_items <= 0 && return nothing

    use_packets = _rhs_flat_use_packet_scheduler(p.shared_buffers, dynamic_effectors, work_items, count_items)
    exec_plan = _with_packet_scheduler(exec_plan, use_packets)
    packet_count = 0
    packet_overhead_ns = Int64(0)
    if exec_plan.use_packets
        packet_prepare_started_ns = needs_timing ? time_ns() : UInt64(0)
        packet_count = _prepare_rhs_flat_work_packets!(
            packet_starts,
            packet_ends,
            packet_costs,
            packet_elapsed_ns,
            work_items,
            count_items,
            p.shared_buffers,
            dynamic_effectors,
            exec_plan.workers,
        )
        packet_count <= 0 && return nothing
        if needs_timing
            packet_overhead_ns += Int64(time_ns() - packet_prepare_started_ns)
        end
        n_packets = packet_count   # assigned once, so the closure below does not box it

        _rhs_region(p, :rhs_flat_queue_packets, plan.allotment) do allotment
            _rhs_foreach_worker(p,
                :rhs_flat_queue_packets, n_packets, allotment; scheduler=_dispatch_scheduler(p, plan)
            ) do worker_id, packet_idx
                packet_started_ns = needs_timing ? time_ns() : UInt64(0)
                @inbounds for item_idx in packet_starts[packet_idx]:packet_ends[packet_idx]
                    item = work_items[item_idx]
                    sat_idx = _constellation_node_sat_idx(item, exec_plan.n_effectors)
                    eff_idx = _constellation_node_eff_idx(item, exec_plan.n_effectors)
                    effector = dynamic_effectors[eff_idx]
                    partition === nothing && (_batchable_effector(effector) || _harmonics_prepass_effector(effector) ||
                                                      _aero_prepass_effector(effector)) && continue
                    @views sc_view = sc_state[sat_idx]
                    state_sample = _wrench_method_available(effector) ?
                        _rhs_flat_state_sample_from_buffers(p.shared_buffers, spacecraft, sat_idx, orientation_sim) :
                        nothing
                    force, torque = _evaluate_dynamic_effector(effector, sc_view, state_sample, p, sat_idx, t)
                    slots[1, eff_idx, sat_idx] = force[1]
                    slots[2, eff_idx, sat_idx] = force[2]
                    slots[3, eff_idx, sat_idx] = force[3]
                    slots[4, eff_idx, sat_idx] = torque[1]
                    slots[5, eff_idx, sat_idx] = torque[2]
                    slots[6, eff_idx, sat_idx] = torque[3]
                end
                if needs_timing
                    @inbounds packet_elapsed_ns[packet_idx] = Int64(time_ns() - packet_started_ns)
                end
                return nothing
            end
        end
    else
        _rhs_region(p, :rhs_flat_queue, plan.allotment) do allotment
            _rhs_foreach_worker(p,
                :rhs_flat_queue, count_items, allotment; scheduler=_dispatch_scheduler(p, plan)
            ) do worker_id, item_idx
                item = work_items[item_idx]
                sat_idx = _constellation_node_sat_idx(item, exec_plan.n_effectors)
                eff_idx = _constellation_node_eff_idx(item, exec_plan.n_effectors)
                effector = dynamic_effectors[eff_idx]
                partition === nothing && (_batchable_effector(effector) || _harmonics_prepass_effector(effector) ||
                                          _aero_prepass_effector(effector)) && return nothing
                @views sc_view = sc_state[sat_idx]
                state_sample = _wrench_method_available(effector) ?
                    _rhs_flat_state_sample_from_buffers(p.shared_buffers, spacecraft, sat_idx, orientation_sim) :
                    nothing
                force, torque = _evaluate_dynamic_effector(effector, sc_view, state_sample, p, sat_idx, t)
                slots[1, eff_idx, sat_idx] = force[1]
                slots[2, eff_idx, sat_idx] = force[2]
                slots[3, eff_idx, sat_idx] = force[3]
                slots[4, eff_idx, sat_idx] = torque[1]
                slots[5, eff_idx, sat_idx] = torque[2]
                slots[6, eff_idx, sat_idx] = torque[3]
                return nothing
            end
        end
    end

    # Cross-worker reduction of the 6 x N x W partials into totals.
    #
    # This is O(N*W) work and it used to run serially on the calling thread,
    # which made it a cost that GROWS with the worker count -- every extra
    # worker added a full N-satellite pass to a loop nothing else overlapped.
    # At 1024 satellites and 12 workers that is ~74k element-adds per RHS call
    # charged entirely against wall time, so widening the split partly paid for
    # itself in reduction.
    #
    # Splitting it over the same worker pool leaves the total work unchanged but
    # divides the wall time, taking the term from O(N*W) to O(N) and making it
    # very nearly allotment-independent -- which is also why the cost model does
    # not need a discriminating term for it.
    #
    # Each worker owns a disjoint satellite range and accumulates every worker's
    # partial for those satellites, so there is no write conflict and no atomic.
    # Satellite-major within a worker is the right traversal here: partials is
    # column-major 6 x N x W, so for fixed worker_id the satellite dimension is
    # contiguous at stride 6, and the outer loop over worker_id keeps that inner
    # access sequential.
    if needs_timing
        elapsed_ns = Int64(time_ns() - started_ns)
        if _rhs_region_ran_full(p, exec_plan.use_packets ? :rhs_flat_queue_packets : :rhs_flat_queue)
            _update_effector_cost_model!(
                p.shared_buffers,
                max(1, count_items),
                elapsed_ns,
                plan.allotment,
            )
            SimulationModel.ParallelPolicy.record_policy_observation!(
                :dynamic_effectors;
                mode=:flat_constellation_effector_queue,
                num_items=max(1, count_items),
                use_threads=true,
                elapsed_ns=elapsed_ns,
                env=_policy_env_config(p),
                ctx=SimulationModel.ParallelPolicy.policy_context_hint(p),
            )
        end
        if exec_plan.use_packets
            feedback_started_ns = time_ns()
            _update_rhs_flat_packet_cost_model!(
                p.shared_buffers,
                dynamic_effectors,
                work_items,
                packet_starts,
                packet_ends,
                packet_costs,
                packet_elapsed_ns,
                packet_count,
            )
            packet_overhead_ns += Int64(time_ns() - feedback_started_ns)
            _update_rhs_flat_packet_overhead_model!(p.shared_buffers, packet_overhead_ns, elapsed_ns)
        end
    end
    return nothing
end

# Spacecraft `sat_idx`'s force and torque accumulators, zeroed. See
# `rhs_force_scratch`; past its end (a buffer sized before spacecraft were
# added) a fresh pair is returned.
@inline function _rhs_force_torque_scratch(p, sat_idx::Int)
    scratch = p.shared_buffers.rhs_force_scratch
    2 * sat_idx <= length(scratch) ||
        return zero(MVector{3, Float64}), zero(MVector{3, Float64})
    @inbounds forces, torques = scratch[2 * sat_idx - 1], scratch[2 * sat_idx]
    fill!(forces, 0.0)
    fill!(torques, 0.0)
    return forces, torques
end

@inline function _flat_totals_force_torque(totals, sat_idx::Int, p)
    forces, torques = _rhs_force_torque_scratch(p, sat_idx)
    @inbounds begin
        forces[1] = totals[1, sat_idx]
        forces[2] = totals[2, sat_idx]
        forces[3] = totals[3, sat_idx]
        torques[1] = totals[4, sat_idx]
        torques[2] = totals[5, sat_idx]
        torques[3] = totals[6, sat_idx]
    end
    return forces, torques
end

@inline function _rhs_heat_rates_active(p)::Bool
    return !(p.args.environment_model.density_model isa SimulationModel.EnvironmentModels.NoAtmosphereModel)
end

@inline function _rhs_final_assembly_direct_supported_kind(rhs_kind::Symbol)::Bool
    return rhs_kind == :explicit || rhs_kind == :full || rhs_kind == :slow
end

@inline function _component_data_aliases(parent_data, child, expected_start::Int)::Bool
    expected_start >= firstindex(parent_data) || return false
    child_data = ComponentArrays.getdata(child)
    length(child_data) > 0 || return true
    return try
        pointer(child_data) == pointer(parent_data, expected_start)
    catch
        false
    end
end

function _probe_rhs_final_assembly_direct_stride(sc_state, sc_du, u, du)::Int
    num_sats = length(sc_state)
    num_sats == length(sc_du) || return 0
    num_sats > 0 || return 0
    Tuple(propertynames(u)) == (:sc,) || return 0
    Tuple(propertynames(du)) == (:sc,) || return 0

    u_data = ComponentArrays.getdata(u)
    du_data = ComponentArrays.getdata(du)
    # Restrict the raw writer to the ordinary contiguous Float64 storage used
    # by build_initial_conditions. Custom array storage keeps the generic RHS.
    u_data isa Vector{Float64} || return 0
    du_data isa Vector{Float64} || return 0
    sc_state[1] isa ComponentVector || return 0
    stride = length(ComponentArrays.getdata(sc_state[1]))
    stride >= 7 || return 0
    length(u_data) == stride * num_sats || return 0
    length(du_data) == stride * num_sats || return 0
    for sat_idx in 1:num_sats
        state = sc_state[sat_idx]
        derivative = sc_du[sat_idx]
        _rhs_direct_spacecraft_layout_matches(state, stride) || return 0
        _rhs_direct_spacecraft_layout_matches(derivative, stride) || return 0
        start = (sat_idx - 1) * stride + 1
        _component_data_aliases(u_data, state, start) || return 0
        _component_data_aliases(du_data, derivative, start) || return 0
    end
    return stride
end

function _rhs_direct_spacecraft_layout_matches(sc, stride::Int)::Bool
    sc isa ComponentVector || return false
    Tuple(propertynames(sc)) == (:pos, :vel, :mass, :heat_loads) || return false
    sc.pos isa AbstractVector && length(sc.pos) == 3 || return false
    sc.vel isa AbstractVector && length(sc.vel) == 3 || return false
    sc.mass isa Real || return false
    sc.heat_loads isa AbstractVector && length(sc.heat_loads) == stride - 7 || return false
    data = ComponentArrays.getdata(sc)
    length(data) == stride || return false
    data isa StridedVector{Float64} || return false
    Base.stride(data, 1) == 1 || return false
    # Names and lengths alone do not establish offsets: ComponentArrays permits
    # axes that name pos before vel while mapping pos to the later data slots.
    axis = only(ComponentArrays.getaxes(sc))
    axis[:pos].idx == 1:3 || return false
    axis[:vel].idx == 4:6 || return false
    axis[:mass].idx == 7 || return false
    axis[:heat_loads].idx == 8:stride || return false
    return true
end

@inline function _rhs_final_assembly_direct_stride!(shared_buffers, sc_state, sc_du, u, du)::Int
    # ComponentArray types encode their complete axes. With Vector backing,
    # the types and lengths identify the layout independently of buffer address.
    signature = (typeof(u), typeof(du), length(u), length(du))
    if shared_buffers.rhs_final_assembly_direct_layout_signature[] === signature
        status = shared_buffers.rhs_final_assembly_direct_layout_status[]
        status == Int8(1) && return shared_buffers.rhs_final_assembly_direct_layout_stride[]
        status == Int8(-1) && return 0
    end
    stride = _probe_rhs_final_assembly_direct_stride(sc_state, sc_du, u, du)
    shared_buffers.rhs_final_assembly_direct_layout_stride[] = stride
    shared_buffers.rhs_final_assembly_direct_layout_status[] = stride > 0 ? Int8(1) : Int8(-1)
    shared_buffers.rhs_final_assembly_direct_layout_signature[] = signature
    return stride
end

@inline function _zero_rhs_direct_segment!(du_data, base::Int, stride::Int)::Nothing
    @inbounds for offset in 1:stride
        du_data[base + offset] = 0.0
    end
    return nothing
end

@inline function _assign_rhs_direct_acceleration!(du_data, base::Int, totals, mass, sat_idx::Int)::Nothing
    mass_f64 = Float64(mass)
    if !isfinite(mass_f64) || abs(mass_f64) <= eps(Float64)
        @inbounds begin
            du_data[base + 4] = 0.0
            du_data[base + 5] = 0.0
            du_data[base + 6] = 0.0
        end
        return nothing
    end

    inv_mass = inv(mass_f64)
    @inbounds begin
        du_data[base + 4] = Float64(totals[1, sat_idx]) * inv_mass
        du_data[base + 5] = Float64(totals[2, sat_idx]) * inv_mass
        du_data[base + 6] = Float64(totals[3, sat_idx]) * inv_mass
    end
    return nothing
end

# Stride of the raw state layout the direct assembly writes, or 0 when this
# RHS call must take the generic assembly.
function _flat_translational_direct_layout_stride(
    du::AbstractVector,
    u::AbstractVector,
    p,
    env::SimulationModel.RhsPlanEnvConfig,
    rhs_kind::Symbol,
)::Int
    env.final_assembly_direct_layout || return 0
    _rhs_final_assembly_direct_supported_kind(rhs_kind) || return 0
    p.args.mission_configuration.orientation_sim && return 0
    !isempty(p.args.control_model.control_effectors) && return 0
    _robot_arm_present(p) && return 0
    _rhs_heat_rates_active(p) && return 0
    length(u) == length(du) || return 0
    return _rhs_final_assembly_direct_stride!(p.shared_buffers, u.sc, du.sc, u, du)
end

# One spacecraft of the direct assembly: d(pos) = vel, d(vel) = F/m, the rest 0.
@inline function _assign_rhs_direct_satellite!(
    du_data, u_data, totals, active_flags, stride::Int, sat_idx::Int,
)::Nothing
    base = (sat_idx - 1) * stride
    @inbounds if !active_flags[sat_idx]
        _zero_rhs_direct_segment!(du_data, base, stride)
        return nothing
    end

    @inbounds begin
        du_data[base + 1] = Float64(u_data[base + 4])
        du_data[base + 2] = Float64(u_data[base + 5])
        du_data[base + 3] = Float64(u_data[base + 6])
    end
    _assign_rhs_direct_acceleration!(du_data, base, totals, u_data[base + 7], sat_idx)
    @inbounds du_data[base + 7] = 0.0
    @inbounds for offset in 8:stride
        du_data[base + offset] = 0.0
    end
    return nothing
end

function _try_assign_flat_translational_rhs_direct_layout!(
    du::AbstractVector,
    u::AbstractVector,
    p,
    totals::Matrix{Float64},
    env::SimulationModel.RhsPlanEnvConfig,
    rhs_kind::Symbol,
    assembly_allotment::Int,
)::Bool
    stride = _flat_translational_direct_layout_stride(du, u, p, env, rhs_kind)
    stride > 0 || return false

    u_data = ComponentArrays.getdata(u)
    du_data = ComponentArrays.getdata(du)
    active_flags = p.is_active
    _rhs_region(p, :rhs_assembly_direct, assembly_allotment) do w
        _rhs_foreach_worker(p,
            :rhs_assembly_direct, length(u.sc), w
        ) do _, sat_idx
            _assign_rhs_direct_satellite!(du_data, u_data, totals, active_flags, stride, sat_idx)
            return nothing
        end
    end
    return true
end

# Warm SpiceRhsMemo with solar and N-body positions for time t before the parallel region
# starts. Workers then find immediate cache hits and only hold the memo lock for a fast
# dict lookup rather than an expensive SPICE kernel call.
function _prefill_shared_body_samples!(p, t::Float64, sc_state, dynamic_effectors::Tuple)::Nothing
    first_active = findfirst(p.is_active)
    first_active === nothing && return nothing
    @views sc_view = sc_state[first_active]
    p.shared_buffers.rhs_solar_prefilled[] = false

    _any_effector(dynamic_effectors) do effector
        needs_solar = effector isa SimulationModel.SolarRadiationPressureModel ||
            (_wrench_method_available(effector) && SimulationModel.environment_requirements(effector).solar)
        needs_solar || return false
        solar = sample_solar_ephemeris(sc_view, p, first_active, t)
        p.shared_buffers.rhs_flat_solar_pos_ii[] = solar.sun_pos_ii
        p.shared_buffers.rhs_flat_solar_t[] = t
        p.shared_buffers.rhs_solar_prefilled[] = true
        return true
    end

    _any_effector(dynamic_effectors) do effector
        effector isa SimulationModel.NBodyGravityModel || return false
        sample_third_body_ephemerides(effector, sc_view, p, first_active, t)
        return true
    end

    _any_effector(dynamic_effectors) do effector
        effector isa SimulationModel.GravitationalHarmonicsModel || return false
        et = p.shared_buffers.et_start[] + t
        SimulationModel.DynamicEffectors.PerturbationEffectors._harmonics_lpi_at!(effector, p, et)
        return true
    end
    return nothing
end

# Parallel environment pre-sample: fills planet-frame component arrays for all active
# satellites and, when requested, shared_buffers.densities/temperatures/winds before the
# flat effector queue. l_pi is pre-computed once so the batch avoids acquiring
# harmonics_lpi_lock per satellite.
function _prefill_environment_samples!(p, t::Float64, sc_state; atmosphere::Bool)::Nothing
    num_sats = length(sc_state)
    num_sats == 0 && return nothing
    planet = p.args.environment_model.planet
    l_pi = _planet_lpi_at_engine(p, t)
    p.shared_buffers.rhs_flat_planet_lpi[] = l_pi
    planet_pos = p.shared_buffers.rhs_flat_planet_pos_pp[]
    planet_vel = p.shared_buffers.rhs_flat_planet_vel_pp[]
    planet_alt = p.shared_buffers.rhs_flat_planet_alt_m[]
    planet_lat = p.shared_buffers.rhs_flat_planet_lat_rad[]
    planet_lon = p.shared_buffers.rhs_flat_planet_lon_rad[]
    if length(planet_pos) < num_sats
        resize!(planet_pos, num_sats)
        resize!(planet_vel, num_sats)
        resize!(planet_alt, num_sats)
        resize!(planet_lat, num_sats)
        resize!(planet_lon, num_sats)
    end

    decision = SimulationModel.SimulationCallbacks._density_callback_thread_decision(p, p.args, num_sats)
    worker_allotment = decision.use_threads ? decision.allotment : 1

    # Whether the atmosphere half of this pass goes to the distributed density
    # service. Decided once, before the loop, so every satellite in one
    # derivative evaluation takes the same path -- a per-satellite decision would
    # split one batch across two mechanisms and defeat the batching.
    #
    # This is the batch point the service needs, and the reason it can be exact:
    # the loop below already computes every satellite's planet frame before any
    # force is accumulated, so all N density queries for this evaluation are
    # available together, at the true stage state. Nothing is frozen or reused.
    gram_route = atmosphere ?
        SimulationModel.SimulationCallbacks._rhs_gram_prefill_route(p, num_sats) : :serial
    batch_atmosphere = gram_route !== :serial
    # Analytic atmospheres shared by the whole constellation take one batched
    # density query after the planet frames are in (see
    # _uniform_light_density_model); everything else keeps the per-spacecraft
    # sample inside the loop.
    uniform_model = (atmosphere && !batch_atmosphere) ? _uniform_light_density_model(p, num_sats) : nothing
    per_sat_atmosphere = atmosphere && !batch_atmosphere && uniform_model === nothing
    # With scoped effectors, a spacecraft no atmosphere-consuming effector acts on
    # is not sampled here, as the per-satellite route does not sample it.
    scopes = _effector_scopes(p)

    _rhs_region(p, :rhs_atmosphere, worker_allotment) do w
        _rhs_foreach_worker(p, :rhs_atmosphere, num_sats, w) do _, sat_idx
            if p.is_active[sat_idx]
                @views sc_view = sc_state[sat_idx]
                planet_frame = sample_planet_frame_with_lpi(sc_view, planet, l_pi)
                @inbounds begin
                    planet_pos[sat_idx] = planet_frame.pos_pp
                    planet_vel[sat_idx] = planet_frame.vel_pp
                    planet_alt[sat_idx] = planet_frame.alt_m
                    planet_lat[sat_idx] = planet_frame.lat_rad
                    planet_lon[sat_idx] = planet_frame.lon_rad
                end
                if per_sat_atmosphere && _atmosphere_wanted(scopes, sat_idx)
                    _sample_atmosphere_from_planet_frame(sc_view, planet_frame, p, sat_idx, t; write_buffers=true)
                end
            end
        end
    end

    if uniform_model !== nothing
        _fill_uniform_light_atmosphere!(p, t, num_sats, uniform_model, planet_alt, planet_lat, planet_lon)
    end

    if batch_atmosphere
        served = SimulationModel.SimulationCallbacks._rhs_density_service_fill!(
            p, t, num_sats, planet_alt, planet_lat, planet_lon; route=gram_route
        )
        if !served
            # Service declined or a worker failed. The planet frames above are
            # already in the buffers, so the fallback re-reads them rather than
            # recomputing, and the result is identical to never having tried.
            _rhs_foreach_worker(p, :rhs_atmosphere, num_sats, worker_allotment) do _, sat_idx
                if p.is_active[sat_idx] && _atmosphere_wanted(scopes, sat_idx)
                    @views sc_view = sc_state[sat_idx]
                    _sample_atmosphere_from_planet_frame(
                        sc_view, sample_buffered_planet_frame(p, sat_idx), p, sat_idx, t;
                        write_buffers=true,
                    )
                end
            end
        end
    end
    return nothing
end

function _spacecraft_dynamics_flat_constellation_effector_queue!(
    du::AbstractVector,
    u::AbstractVector,
    p,
    t::Float64,
    plan;
    rhs_kind::Symbol,
    partition::Union{Nothing, Symbol}=nothing,
    interlink=nothing,
)
    sc_state = u.sc
    sc_du = du.sc
    spacecraft = p.args.dynamics_model.spacecraft
    dynamic_effectors = p.args.dynamics_model.dynamic_effectors
    debug_control = p.shared_buffers.debug_control[]
    p.shared_buffers.current_time[] = t

    # Phase 1 (serial): warm SpiceRhsMemo for solar/N-body bodies before workers start.
    _prefill_shared_body_samples!(p, t, sc_state, dynamic_effectors)

    # Phase 2 (parallel): pre-sample reusable per-satellite environment components so
    # wrench effectors in the hot loop read typed buffers instead of rebuilding samples.
    needs_planet_frame_prefill = partition === nothing && _any_effector(dynamic_effectors) do eff
        _wrench_method_available(eff) && begin
            req = SimulationModel.environment_requirements(eff)
            req.planet_frame || req.atmosphere
        end
    end
    needs_atm_prefill = partition === nothing && _any_effector(dynamic_effectors) do eff
        _wrench_method_available(eff) && SimulationModel.environment_requirements(eff).atmosphere
    end
    if needs_planet_frame_prefill
        _prefill_environment_samples!(p, t, sc_state; atmosphere=needs_atm_prefill)
        p.shared_buffers.rhs_planet_frame_prefilled[] = true
        p.shared_buffers.rhs_atmosphere_prefilled[] = needs_atm_prefill
    end

    rhs_env = _rhs_env_config(p)
    # 0 selects the generic assembly; otherwise the direct layout's stride.
    direct_stride = _flat_translational_direct_layout_stride(du, u, p, rhs_env, rhs_kind)
    u_data = ComponentArrays.getdata(u)
    du_data = ComponentArrays.getdata(du)

    # One parallel region for the whole per-spacecraft tail of the call, instead
    # of the pre-pass, a reduction and an assembly region, each a fork-join over
    # every worker whose wake-and-join cost grows with the thread count
    # (thread-ceiling record, 2026-10-06). Nothing forces the barriers between
    # them: spacecraft i's total depends only on its own slots, and its
    # derivative only on its own total and state. So each worker of the LAST
    # pre-pass (harmonics, else the single aero effector), right after its
    # slice, reduces and assembles the contiguous spacecraft range that slice
    # covers (inactive spacecraft between active ones included; the last
    # non-empty slice runs to the end). Earlier pre-passes (aero
    # before harmonics) and the atmosphere prefill stay barriers: the next stage
    # reads every spacecraft's output of the last. The batchable kernels ride on
    # the first of those pre-passes, over the same ranges.
    #
    # Bit-identical by construction: the same kernel, the same
    # `_reduce_flat_effector_slots_range!` (per spacecraft, effector order, from
    # zero), the same per-spacecraft assembly. Only which worker runs a
    # spacecraft, and when, changes; no value is shared between spacecraft.
    # The pre-pass's cost-model observation now times the fused region, which
    # is what one RHS call costs on this route.
    #
    # The pre-pass's own dispatch is unchanged: the channel-woken persistent
    # pool by default, the spin-barrier pool under
    # SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER=1.
    #
    # The prefilled samples stay marked valid through the assembly, whose heat
    # rates read the same atmosphere the effectors did.
    #
    # `interlink`, when given (`_interlink_fold_pass`), adds spacecraft i's
    # interlink term right after its assembly, in the same worker.
    try
        if partition === nothing && any(p.is_active) && _rhs_finish_rides_prepass(dynamic_effectors)
            num_sats = length(sc_state)
            # Everything the finisher needs, behind ONE Ref. The channel pool
            # boxes one request per worker per call, closure included, and the
            # model (and, before ODEParams became mutable, ODEParams) holds the
            # planet inline, so capturing them directly copied them into every
            # request (about 17 kB per worker per call, measured with
            # Profile.Allocs). Suspected, not proven: that per-worker allocation
            # during the wake is what made the fused region's wake grow at 16
            # threads. A Ref keeps the closure pointer-sized and the captured
            # state concretely typed. The scratch buffers are read per slice
            # because the pre-pass sizes them.
            fused = Ref((; p, t, dynamic_effectors, sc_du, sc_state, du_data, u_data, spacecraft,
                debug_control, direct_stride, rhs_kind, num_sats, interlink))
            finish_slice! = (item_start, item_end, n_items) -> begin
                c = fused[]
                # `slice_totals`, not `totals`: the unfused branch below assigns
                # `totals` in this scope, so the same name here would make the
                # closure share one boxed, untyped variable across all workers.
                work_items = c.p.shared_buffers.rhs_flat_work_items[]
                slice_totals = c.p.shared_buffers.rhs_flat_effector_totals[]
                lo, hi = _slice_spacecraft_range(work_items, item_start, item_end, n_items, c.num_sats)
                _reduce_flat_effector_slots_range!(
                    slice_totals, c.p.shared_buffers.rhs_flat_effector_partials[], c.dynamic_effectors,
                    nothing, c.p.is_active, lo, hi,
                )
                for i in lo:hi
                    _assemble_flat_satellite!(
                        c.sc_du, c.sc_state, c.du_data, c.u_data, c.p, c.t, slice_totals, c.spacecraft,
                        c.debug_control, c.direct_stride, c.rhs_kind, i,
                    )
                    _apply_interlink_to_spacecraft!(c.interlink, c.p, i)
                end
                return nothing
            end
            _accumulate_dynamic_effectors_flat_batch!(
                sc_state, p, t, dynamic_effectors, plan; partition=partition, after_slice=finish_slice!,
            )
        elseif partition === nothing && _rhs_batchable_only(dynamic_effectors)
            _spacecraft_dynamics_flat_batchable_only!(
                sc_du, sc_state, du_data, u_data, p, t, plan, dynamic_effectors, spacecraft,
                debug_control, direct_stride, rhs_kind, interlink,
            )
        else
            _accumulate_dynamic_effectors_flat_batch!(sc_state, p, t, dynamic_effectors, plan; partition=partition)
            totals = p.shared_buffers.rhs_flat_effector_totals[]
            _rhs_region(p, :rhs_assembly, plan.allotment) do w
                _rhs_foreach_worker(p,
                    :rhs_assembly, length(sc_state), w
                ) do _, i
                    _assemble_flat_satellite!(
                        sc_du, sc_state, du_data, u_data, p, t, totals, spacecraft,
                        debug_control, direct_stride, rhs_kind, i,
                    )
                    _apply_interlink_to_spacecraft!(interlink, p, i)
                end
            end
        end
    finally
        if needs_planet_frame_prefill
            p.shared_buffers.rhs_planet_frame_prefilled[] = false
            p.shared_buffers.rhs_atmosphere_prefilled[] = false
        end
    end
    return nothing
end

@inline _rhs_batchable_only(effectors::Tuple)::Bool =
    _has_any_batchable_effector(effectors) && _count_non_batchable_effectors(effectors) == 0

# The flat route for a stack of batchable effectors only. There is no pre-pass
# region to ride on, so each spacecraft's batchable slots, reduction and
# assembly run together in the assembly region the route opens anyway, in place
# of a serial sweep and a reduction that is a region of its own at width.
# Spacecraft i's total depends only on its own slots, and its derivative only on
# its own total and state, so this is the sweep, reduction and assembly with the
# same statements, in the same effector order, run per spacecraft.
function _spacecraft_dynamics_flat_batchable_only!(
    sc_du, sc_state, du_data, u_data, p, t::Float64, plan, dynamic_effectors::Tuple, spacecraft,
    debug_control, direct_stride::Int, rhs_kind::Symbol, interlink=nothing,
)::Nothing
    num_sats = length(sc_state)
    shared_buffers = p.shared_buffers
    _ensure_rhs_flat_effector_scratch!(shared_buffers, num_sats, length(dynamic_effectors))
    _prefill_rhs_flat_state_samples!(shared_buffers, sc_state, p)
    slots = shared_buffers.rhs_flat_effector_partials[]
    totals = shared_buffers.rhs_flat_effector_totals[]
    pos_buffers = shared_buffers.rhs_flat_state_pos_ii[]
    mass_buffers = shared_buffers.rhs_flat_state_mass_kg[]
    scopes = _effector_scopes(p)
    contexts = _batchable_contexts(dynamic_effectors, p, t)
    _rhs_region(p, :rhs_assembly, plan.allotment) do w
        _rhs_foreach_worker(p, :rhs_assembly, num_sats, w) do _, i
            _accumulate_batchable_range!(
                slots, dynamic_effectors, contexts, 1, pos_buffers, mass_buffers, scopes, p, i, i)
            _reduce_flat_effector_slots_range!(totals, slots, dynamic_effectors, nothing, p.is_active, i, i)
            _assemble_flat_satellite!(
                sc_du, sc_state, du_data, u_data, p, t, totals, spacecraft,
                debug_control, direct_stride, rhs_kind, i,
            )
            _apply_interlink_to_spacecraft!(interlink, p, i)
        end
    end
    return nothing
end

# Final assembly of spacecraft i from its reduced totals: the direct layout's
# raw writes when `direct_stride > 0`, otherwise the generic per-spacecraft
# assembly. Shared by the unfused route's persistent-pool pass and the fused
# harmonics route, so both run the same statements.
@inline function _assemble_flat_satellite!(
    sc_du, sc_state, du_data, u_data, p, t::Float64, totals, spacecraft,
    debug_control, direct_stride::Int, rhs_kind::Symbol, i::Int,
)::Nothing
    if direct_stride > 0
        _assign_rhs_direct_satellite!(du_data, u_data, totals, p.is_active, direct_stride, i)
        return nothing
    end
    @inbounds if !p.is_active[i] ||
                 (rhs_kind == :implicit && _spacecraft_outside_atmosphere_for_current_state(sc_state[i], p, i, t))
        sc_du[i] .= 0.0
        return nothing
    end
    @inbounds @views begin
        sc_view = sc_state[i]
        du_view = sc_du[i]
        forces, torques = _flat_totals_force_torque(totals, i, p)
        if rhs_kind == :implicit
            SimulationModel.DynamicsTranslational.assign_force_only_translational_rhs!(
                du_view,
                sc_view,
                forces,
            )
            if p.args.mission_configuration.orientation_sim
                inertia_tensor = spacecraft[i].inertia_tensor
                _assign_orientation_rhs!(
                    du_view,
                    sc_view,
                    inertia_tensor,
                    torques;
                    propagate_quaternion=false,
                    include_gyroscopic=false,
                    rw_assembly=spacecraft[i].root.rw_assembly,
                    actuator_rates=false,
                )
            end
            du_view.heat_loads .= 0.0
        elseif rhs_kind == :slow
            heat_rates = SimulationModel.SimulationCallbacks._compute_stage_heat_rates!(
                p,
                sc_view,
                i,
                t;
                use_buffered_density=p.shared_buffers.rhs_atmosphere_prefilled[],
            )
            SimulationModel.DynamicsTranslational.assign_slow_translational_rhs!(
                du_view,
                sc_view,
                forces,
            )
            if p.args.mission_configuration.orientation_sim
                inertia_tensor = spacecraft[i].inertia_tensor
                _assign_orientation_rhs!(
                    du_view,
                    sc_view,
                    inertia_tensor,
                    torques;
                    propagate_quaternion=true,
                    include_gyroscopic=true,
                    rw_assembly=spacecraft[i].root.rw_assembly,
                    actuator_rates=false,
                )
            end
            _assign_heat_rate_derivative!(du_view.heat_loads, heat_rates)
        else
            mass_rate, rw_torque_body = if rhs_kind == :explicit || rhs_kind == :full
                _control_effectors_with_wheels!(forces, torques, sc_view, p, i, t, debug_control)
            else
                (0.0, SVector{3, Float64}(0.0, 0.0, 0.0))
            end
            heat_rates = SimulationModel.SimulationCallbacks._compute_stage_heat_rates!(
                p,
                sc_view,
                i,
                t;
                use_buffered_density=p.shared_buffers.rhs_atmosphere_prefilled[],
            )
            SimulationModel.DynamicsTranslational.assign_full_translational_rhs!(
                du_view,
                sc_view,
                forces,
                mass_rate,
            )
            if p.args.mission_configuration.orientation_sim
                inertia_tensor = spacecraft[i].inertia_tensor
                _assign_orientation_rhs!(
                    du_view,
                    sc_view,
                    inertia_tensor,
                    torques;
                    propagate_quaternion=true,
                    include_gyroscopic=true,
                    rw_assembly=spacecraft[i].root.rw_assembly,
                    rw_torque_body=SVector{3, Float64}(rw_torque_body),
                )
            end
            _assign_heat_rate_derivative!(du_view.heat_loads, heat_rates)
        end
    end
    return nothing
end

@inline function _assign_heat_rate_derivative!(du_heat::AbstractVector, heat_rates::AbstractVector)
    if length(heat_rates) == length(du_heat)
        du_heat .= heat_rates
        return nothing
    end
    du_heat .= 0.0
    n_copy = min(length(heat_rates), length(du_heat))
    @inbounds for j in 1:n_copy
        du_heat[j] = heat_rates[j]
    end
    return nothing
end

@inline function _gravity_backbone_xyz_chunk(state, sat_idx::Int)::SVector{3, Float64}
    if hasproperty(state, :sc)
        sc_state = state.sc[sat_idx]
        if hasproperty(sc_state, :pos)
            return SVector{3, Float64}(sc_state[1], sc_state[2], sc_state[3])
        elseif hasproperty(sc_state, :vel)
            return SVector{3, Float64}(sc_state[1], sc_state[2], sc_state[3])
        end
        return SVector{3, Float64}(sc_state)
    end

    if sat_idx <= length(state)
        sat_state = state[sat_idx]
        if hasproperty(sat_state, :pos)
            return SVector{3, Float64}(sat_state[1], sat_state[2], sat_state[3])
        elseif hasproperty(sat_state, :vel)
            return SVector{3, Float64}(sat_state[1], sat_state[2], sat_state[3])
        end
    end

    base = 3 * (sat_idx - 1)
    return SVector{3, Float64}(state[base + 1], state[base + 2], state[base + 3])
end

@inline function _gravity_backbone_state_sample(q_state, dq_state, p, sat_idx::Int)::StateSample
    spacecraft = p.args.dynamics_model.spacecraft[sat_idx]
    pos_ii = _gravity_backbone_xyz_chunk(q_state, sat_idx)
    vel_ii = _gravity_backbone_xyz_chunk(dq_state, sat_idx)
    mass_kg = spacecraft.dry_mass + spacecraft.prop_mass
    return StateSample(pos_ii, vel_ii, mass_kg; spacecraft=spacecraft, spacecraft_index=sat_idx)
end

@inline function _gravity_backbone_state_sample(u_state, p, sat_idx::Int)::StateSample
    return _gravity_backbone_state_sample(
        _gravity_backbone_position_state(u_state),
        _gravity_backbone_velocity_state(u_state),
        p,
        sat_idx,
    )
end

@inline function _gravity_backbone_core_acceleration(
    dynamic_effectors::Tuple,
    state_sample::StateSample,
    p,
    sat_idx::Int,
    t::Float64,
)::SVector{3, Float64}
    accel_ii = MVector{3, Float64}(0.0, 0.0, 0.0)
    scopes = _effector_scopes(p)
    if scopes !== nothing
        _check_scoped_tuple(scopes, dynamic_effectors)
        @inbounds for (eff_idx, effector) in enumerate(dynamic_effectors)
            _gravity_backbone_structure_validated(effector) === :position_only_static_gravity || continue
            _effector_applies(scopes, eff_idx, sat_idx) || continue
            req = SimulationModel.environment_requirements(effector)
            env = sample_environment(req, effector, state_sample, p, sat_idx, t; write_buffers=false)
            accel_ii .+= SimulationModel.gravity_backbone_acceleration_ii(effector, state_sample, env, t)
        end
        return SVector{3, Float64}(accel_ii)
    end
    @inbounds for effector in dynamic_effectors
        _gravity_backbone_structure_validated(effector) === :position_only_static_gravity || continue
        req = SimulationModel.environment_requirements(effector)
        env = sample_environment(req, effector, state_sample, p, sat_idx, t; write_buffers=false)
        accel_ii .+= SimulationModel.gravity_backbone_acceleration_ii(effector, state_sample, env, t)
    end
    return SVector{3, Float64}(accel_ii)
end

@inline function _gravity_backbone_kick_acceleration(
    dynamic_effectors::Tuple,
    state_sample::StateSample,
    p,
    sat_idx::Int,
    t::Float64,
)::SVector{3, Float64}
    accel_ii = MVector{3, Float64}(0.0, 0.0, 0.0)
    scopes = _effector_scopes(p)
    if scopes !== nothing
        _check_scoped_tuple(scopes, dynamic_effectors)
        @inbounds for (eff_idx, effector) in enumerate(dynamic_effectors)
            _gravity_backbone_kick_structure_validated(effector) === :velocity_kick_explicit || continue
            _effector_applies(scopes, eff_idx, sat_idx) || continue
            req = SimulationModel.environment_requirements(effector)
            env = sample_environment(req, effector, state_sample, p, sat_idx, t; write_buffers=false)
            accel_ii .+= SimulationModel.gravity_backbone_kick_acceleration_ii(effector, state_sample, env, t)
        end
        return SVector{3, Float64}(accel_ii)
    end
    @inbounds for effector in dynamic_effectors
        _gravity_backbone_kick_structure_validated(effector) === :velocity_kick_explicit || continue
        req = SimulationModel.environment_requirements(effector)
        env = sample_environment(req, effector, state_sample, p, sat_idx, t; write_buffers=false)
        accel_ii .+= SimulationModel.gravity_backbone_kick_acceleration_ii(effector, state_sample, env, t)
    end
    return SVector{3, Float64}(accel_ii)
end

function _gravity_backbone_half_kick!(u_state, p, t::Float64, half_dt::Float64)
    half_dt > 0.0 || return nothing
    dynamic_effectors = p.args.dynamics_model.dynamic_effectors
    vel_state = _gravity_backbone_velocity_state(u_state)
    p.shared_buffers.current_time[] = t
    use_rhs_batch = _rhs_batch_parallel_enabled(p, length(vel_state.sc))

    if use_rhs_batch
        minbatch = _rhs_batch_minbatch(p, length(vel_state.sc))
        @batch minbatch=minbatch for i in eachindex(vel_state.sc)
            if !p.is_active[i]
                continue
            end
            state_sample = _gravity_backbone_state_sample(u_state, p, i)
            accel_ii = _gravity_backbone_kick_acceleration(dynamic_effectors, state_sample, p, i, t)
            vel_state.sc[i].vel .+= half_dt .* accel_ii
        end
    else
        @inbounds for i in eachindex(vel_state.sc)
            if !p.is_active[i]
                continue
            end
            state_sample = _gravity_backbone_state_sample(u_state, p, i)
            accel_ii = _gravity_backbone_kick_acceleration(dynamic_effectors, state_sample, p, i, t)
            vel_state.sc[i].vel .+= half_dt .* accel_ii
        end
    end
    return nothing
end

function spacecraft_dynamics_gravity_backbone!(ddu, dq, q, p, t::Float64)
    q_state = q.sc
    dq_state = dq.sc
    ddu_state = ddu.sc
    dynamic_effectors = p.args.dynamics_model.dynamic_effectors
    p.shared_buffers.current_time[] = t
    use_rhs_batch = _rhs_batch_parallel_enabled(p, length(q_state))
    if use_rhs_batch
        minbatch = _rhs_batch_minbatch(p, length(q_state))
        @batch minbatch=minbatch for i in eachindex(q_state)
            if !p.is_active[i]
                ddu_state[i].vel .= 0.0
                continue
            end
            state_sample = _gravity_backbone_state_sample(q, dq, p, i)
            ddu_state[i].vel .= _gravity_backbone_core_acceleration(dynamic_effectors, state_sample, p, i, t)
        end
    else
        @inbounds for i in eachindex(q_state)
            if !p.is_active[i]
                ddu_state[i].vel .= 0.0
                continue
            end
            state_sample = _gravity_backbone_state_sample(q, dq, p, i)
            ddu_state[i].vel .= _gravity_backbone_core_acceleration(dynamic_effectors, state_sample, p, i, t)
        end
    end
    return nothing
end

@inline function _assign_orientation_rhs!(
    du_view,
    sc_view,
    inertia_tensor::AbstractMatrix{<:Real},
    torques::AbstractVector{<:Real};
    propagate_quaternion::Bool,
    include_gyroscopic::Bool,
    rw_assembly=nothing,
    rw_torque_body::SVector{3, Float64}=SVector{3, Float64}(0.0, 0.0, 0.0),
    actuator_rates::Bool=true,
)
    # `actuator_rates`: whether this right-hand side carries the mounted wheels'
    # and the CMGs' commanded rates. A split mode passes false in the component
    # without control (implicit or slow), so that each rate is integrated once.
    omega_body = SimulationModel.DynamicsRotational.body_angular_velocity(sc_view.ω)
    tau_body = SimulationModel.DynamicsRotational.body_torque(torques)

    if propagate_quaternion
        du_view.q .= SimulationModel.DynamicsRotational.quaternion_derivative(omega_body, sc_view.q)
    else
        du_view.q .= 0.0
    end

    h_wheel_body = SVector{3, Float64}(0.0, 0.0, 0.0)
    if rw_assembly !== nothing && rw_assembly.n_wheels > 0
        # Made here, not before the branch: passed to `mul!` it is heap-allocated,
        # and a spacecraft without wheels has no use for it.
        rw_h_body_scratch = MVector{3, Float64}(0.0, 0.0, 0.0)
        # J_rw maps wheel momenta into the 3-axis body frame, so the product is
        # always length 3 regardless of wheel count. Build the SVector from that
        # result rather than from the wheel vector: the old
        # `SVector{rw_assembly.n_wheels, Float64}(...)` used a runtime field as a
        # type parameter, which forced a dynamic dispatch on every call.
        mul!(rw_h_body_scratch, rw_assembly.J_rw, sc_view.h_wheels)
        h_wheel_body = SVector{3, Float64}(rw_h_body_scratch)
        mul!(du_view.h_wheels, rw_assembly.J_rw_pinv, -rw_torque_body)
        # Mounted wheels: each one's own commanded rate (written by the control
        # accumulation of this evaluation); they are not part of `rw_torque_body`.
        if actuator_rates && !isempty(rw_assembly.mounted_rates)
            first_mounted = rw_assembly.n_wheels - length(rw_assembly.mounted_rates)
            @inbounds for j in eachindex(rw_assembly.mounted_rates)
                du_view.h_wheels[first_mounted + j] += rw_assembly.mounted_rates[j]
            end
        end
    end

    # Control moment gyros: their rotors' momentum joins the gyroscopic term and
    # the vehicle feels minus its rate; the gimbal angles follow the commanded rates.
    if rw_assembly !== nothing && !isempty(rw_assembly.cmgs)
        h_cmg, hdot_cmg = _cmg_momentum_and_rate(rw_assembly, sc_view.cmg_angles)
        h_wheel_body = h_wheel_body + h_cmg
        if actuator_rates
            tau_body = tau_body - hdot_cmg
            @inbounds for j in eachindex(rw_assembly.cmgs)
                du_view.cmg_angles[j] = _cmg_applied_rate(rw_assembly, j, sc_view.cmg_angles[j])
            end
            n_outer = length(rw_assembly.cmgs)
            @inbounds for ι in eachindex(rw_assembly.cmg_inner)
                du_view.cmg_angles[n_outer + ι] = _cmg_applied_inner_rate(rw_assembly, ι, sc_view.cmg_angles[n_outer + ι])
            end
        else
            du_view.cmg_angles .= 0.0
        end
    end

    du_view.ω .= SimulationModel.DynamicsRotational.angular_acceleration(
        omega_body,
        inertia_tensor,
        tau_body;
        include_gyroscopic=include_gyroscopic,
        h_wheel_body=h_wheel_body,
    )
    return nothing
end

# The run position an effector is bound to: its `spacecraft_index`, or `nothing`
# when it has none.
@inline _effector_spacecraft_index(effector) =
    hasproperty(effector, :spacecraft_index) ? getproperty(effector, :spacecraft_index) : nothing

# The plan an effector's arm tracks and the time (s into the run) its axis starts
# from: the plan buffer's for an effector that reads one (`plan_buffer`, the
# joint-reference link), otherwise its own `plan` and `updated_at_s`. With
# `run_start=true`, a buffer gives the plan and time the run will start from
# (`_buffer_run_start`, the configured plan of a reused buffer rather than the
# previous run's last install): the initial state is built before the run sets
# the buffer to its start.
@inline function _robot_arm_reference(effector; run_start::Bool=false)
    if hasproperty(effector, :plan_buffer)
        buffer = getproperty(effector, :plan_buffer)
        if buffer !== nothing
            if run_start
                start = SimulationModel.RobotArmPlanning._buffer_run_start(buffer)
                return start.plan, Float64(start.updated_at_s)
            end
            return buffer.plan, Float64(buffer.updated_at_s)
        end
    end
    return getproperty(effector, :plan), _effector_float(effector, :updated_at_s, 0.0)
end

"""Return whether an effector owns a robot-arm plan for the requested spacecraft."""
@inline function _robot_arm_effector_matches(effector, sat_idx::Int; run_start::Bool=false)::Bool
    return hasproperty(effector, :plan) &&
        _effector_spacecraft_index(effector) == sat_idx &&
        first(_robot_arm_reference(effector; run_start)) isa SimulationModel.RobotArmPlan
end

"""Read a numeric effector field as `Float64`, falling back to a default value."""
@inline _effector_float(effector, name::Symbol, default::Float64)::Float64 =
    hasproperty(effector, name) ? Float64(getproperty(effector, name)) : default

"""Read an optional effector field, falling back to a default value."""
@inline _effector_value(effector, name::Symbol, default) =
    hasproperty(effector, name) ? getproperty(effector, name) : default

"""Build the compliant robot-arm RHS configuration from an active effector."""
@inline function _robot_arm_coupling_from_effector(effector, t::Float64; run_start::Bool=false)
    plan, origin_s = _robot_arm_reference(effector; run_start)
    return (
        plan=plan,
        t_s=max(0.0, t - origin_s),
        k_translation_n_m=_effector_value(effector, :k_translation_n_m, 5.0e3),
        c_translation_n_s_m=_effector_value(effector, :c_translation_n_s_m, 30.0),
        k_rotation_n_m_rad=_effector_value(effector, :k_rotation_n_m_rad, 15.0),
        c_rotation_n_m_s_rad=_effector_value(effector, :c_rotation_n_m_s_rad, 0.5),
        joint_actuators=hasproperty(effector, :joint_actuators) ?
            getproperty(effector, :joint_actuators) :
            SimulationModel.CompliantJointActuator[],
    )
end

"""Return whether any configured effector carries a robot-arm plan at all."""
function _any_robot_arm_effector(args)::Bool
    if hasproperty(args, :control_model) && hasproperty(args.control_model, :control_effectors)
        @inbounds for effector in args.control_model.control_effectors
            hasproperty(effector, :plan) &&
                first(_robot_arm_reference(effector)) isa SimulationModel.RobotArmPlan && return true
        end
    end
    if hasproperty(args, :dynamics_model) && hasproperty(args.dynamics_model, :dynamic_effectors)
        @inbounds for effector in args.dynamics_model.dynamic_effectors
            hasproperty(effector, :plan) &&
                getproperty(effector, :plan) isa SimulationModel.RobotArmPlan && return true
        end
    end
    return false
end

"""Cached robot-arm presence check for the RHS hot path (lazy, run-constant)."""
@inline function _robot_arm_present(p)::Bool
    (p !== nothing && hasproperty(p, :shared_buffers) &&
        hasproperty(p.shared_buffers, :robot_arm_present)) || return true
    cached = p.shared_buffers.robot_arm_present[]
    cached === nothing || return cached
    present = _any_robot_arm_effector(p.args)
    p.shared_buffers.robot_arm_present[] = present
    return present
end

"""
Find the active robot-arm coupling configuration for one spacecraft. With
`run_start=true` (building the initial state), a plan buffer gives the plan it
starts each run from. `members` (`_control_members`) limits the control effectors
looked at to those acting on the spacecraft; `nothing` looks at every one.
"""
function _robot_arm_coupling(args, sat_idx::Int, t::Float64; run_start::Bool=false, members=nothing)
    if hasproperty(args, :control_model) && hasproperty(args.control_model, :control_effectors)
        effectors = args.control_model.control_effectors
        @inbounds for j in (members === nothing ? eachindex(effectors) : members)
            effector = effectors[j]
            _robot_arm_effector_matches(effector, sat_idx; run_start) &&
                return _robot_arm_coupling_from_effector(effector, t; run_start)
        end
    end
    if hasproperty(args, :dynamics_model) && hasproperty(args.dynamics_model, :dynamic_effectors)
        @inbounds for effector in args.dynamics_model.dynamic_effectors
            _robot_arm_effector_matches(effector, sat_idx; run_start) &&
                return _robot_arm_coupling_from_effector(effector, t; run_start)
        end
    end
    return nothing
end

"""Link-gravity callable handed to the coupled arm RHS: `r_ii -> acceleration`."""
struct _ArmLinkGravity{P}
    p::P
    t::Float64
    sat_idx::Int
end
@inline (g::_ArmLinkGravity)(r_ii) =
    _gravity_only_acceleration_ii(g.p, SVector{3, Float64}(r_ii), g.t; sat_idx=g.sat_idx)

"""Apply coupled compliant robot-arm state derivatives to one spacecraft RHS view."""
@inline function _apply_coupled_robot_arm_rhs!(du_view, sc_view, p, sat_idx::Int, t::Float64, forces, torques)
    # Fast path: skip the per-satellite effector-tuple scan when the run has no
    # robot-arm effector anywhere (cached in shared_buffers on first use).
    _robot_arm_present(p) || return nothing
    coupling = _robot_arm_coupling(p.args, sat_idx, t; members=_control_members(p, sat_idx))
    coupling === nothing && return nothing
    settings=(;
        k_translation_n_m=coupling.k_translation_n_m,
        c_translation_n_s_m=coupling.c_translation_n_s_m,
        k_rotation_n_m_rad=coupling.k_rotation_n_m_rad,
        c_rotation_n_m_s_rad=coupling.c_rotation_n_m_s_rad,
        joint_actuators=coupling.joint_actuators,
        link_gravity_ii=_ArmLinkGravity(p, t, sat_idx),
    )
    if p.shared_buffers.contact_runtime[] !== nothing
        loads=SimulationModel.ClothRobotArmDynamics._coupled_robot_arm_loads!(
            sc_view,coupling.plan,coupling.t_s,forces,torques;settings...)
        return (;plan=coupling.plan,loads)
    end
    SimulationModel.assign_coupled_cloth_robot_arm_rhs!(
        du_view,sc_view,coupling.plan,coupling.t_s,forces,torques;settings...)
    return nothing
end

# ---------------------------------------------------------------------------
# Compliant attachments on a rigid spacecraft
# ---------------------------------------------------------------------------
#
# Attachment bodies carry their own state (`att_r`, `att_q`, `att_v`, `att_ω`). Their derivatives are
# written here; the reaction on the mount (force at the mount point plus torque) is added to the bus
# `forces` (inertial) and `torques` (body frame, about the bus position) before the bus equations of
# motion. Gravity acts on each attachment body at its own position; no other effector does.
# One Bool load per call when the run has no attachments.

@inline function _apply_attachments_rigid!(du_view, sc_view, p, sat_idx::Int, t::Float64, forces, torques, dynamic_effectors::Tuple)
    p.shared_buffers.attachments_present[] || return nothing
    rt = p.shared_buffers.attachment_runtimes[sat_idx]
    rt === nothing && return nothing
    gravity = _ArticulatedGravity(
        p, t, _planet_lpi_at_engine(p, t),
        p.args.dynamics_model.spacecraft[sat_idx],
        dynamic_effectors,
        sat_idx,
    )
    SimulationModel.apply_attachments_rigid!(du_view, sc_view, rt, t, forces, torques, gravity;
        defer_derivatives=p.shared_buffers.contact_runtime[] !== nothing)
    return nothing
end

# Stage 2: the bus acceleration (reactions included) is in `du_view.vel`; attachment derivatives come last.
@inline function _finish_attachments_rigid!(du_view, p, sat_idx::Int)
    p.shared_buffers.attachments_present[] || return nothing
    rt = p.shared_buffers.attachment_runtimes[sat_idx]
    rt === nothing && return nothing
    SimulationModel.finish_attachments!(du_view, rt, du_view.vel)
    return nothing
end

# ---------------------------------------------------------------------------
# Articulated spacecraft RHS (any non-fixed `Joint`)
# ---------------------------------------------------------------------------
#
# State per articulated spacecraft: the rigid components plus `joint_q` and `joint_qd`. `pos`/`vel`
# are the root composite COM (root link, fixed-merged links); `mass` stays the total spacecraft
# mass, so the root body mass is `mass - moving mass` at runtime. Every non-gravity load is
# applied to the root body from the configured rigid geometry; gravity is evaluated per body at
# its own COM from the position-only gravity effectors.

@inline _is_position_gravity_effector(effector)::Bool =
    SimulationModel.gravity_backbone_structure(effector) === :position_only_static_gravity

# Effector tuple without the position-only gravity effectors, peeled at compile time so the
# result is a concretely typed tuple (the articulated path takes gravity per body instead).
@inline _nongravity_effectors(::Tuple{}) = ()
@inline function _nongravity_effectors(effectors::Tuple)
    rest = _nongravity_effectors(Base.tail(effectors))
    return _is_position_gravity_effector(first(effectors)) ? rest : (first(effectors), rest...)
end

@inline _gravity_needs_planet_frame(::Tuple{})::Bool = false
@inline function _gravity_needs_planet_frame(effectors::Tuple)::Bool
    first_effector = first(effectors)
    needs = _is_position_gravity_effector(first_effector) &&
        SimulationModel.environment_requirements(first_effector).planet_frame
    return needs || _gravity_needs_planet_frame(Base.tail(effectors))
end

@inline _sum_position_gravity(::Tuple{}, x, env, t::Float64) = SVector{3, Float64}(0.0, 0.0, 0.0)
@inline function _sum_position_gravity(effectors::Tuple, x, env, t::Float64)
    effector = first(effectors)
    rest = _sum_position_gravity(Base.tail(effectors), x, env, t)
    _is_position_gravity_effector(effector) || return rest
    return SimulationModel.gravity_backbone_acceleration_ii(effector, x, env, t) + rest
end

"""
    _gravity_only_acceleration_ii(p, r_ii, t; sat_idx=1) -> SVector{3}

Inertial gravitational acceleration at `r_ii`: the sum of `gravity_backbone_acceleration_ii` over
the run's position-only static gravity effectors (point mass, J2, harmonics). Allocation-free for
point-mass and J2; the generic harmonics hook allocates a scratch workspace per call.
"""
@inline function _gravity_only_acceleration_ii(p, r_ii::SVector{3, Float64}, t::Float64; sat_idx::Int=1)::SVector{3, Float64}
    return _ArticulatedGravity(
        p, t, _planet_lpi_at_engine(p, t),
        p.args.dynamics_model.spacecraft[sat_idx],
        p.args.dynamics_model.dynamic_effectors,
        sat_idx,
    )(r_ii)
end

"""Gravitational acceleration at a body COM, the callable handed to `articulated_dynamics!`."""
struct _ArticulatedGravity{P, S, E}
    p::P
    t::Float64
    l_pi::SMatrix{3, 3, Float64, 9}
    spacecraft::S
    effectors::E
    spacecraft_index::Int
end

@inline function (g::_ArticulatedGravity)(r::SVector{3, Float64})::SVector{3, Float64}
    planet = g.p.args.environment_model.planet
    v0 = SVector{3, Float64}(0.0, 0.0, 0.0)
    x = StateSample(r, v0, 1.0; spacecraft=g.spacecraft, spacecraft_index=g.spacecraft_index)
    frame = _gravity_needs_planet_frame(g.effectors) ?
        sample_planet_frame_with_lpi((pos_ii=r, vel_ii=v0), planet, g.l_pi) : nothing
    return _sum_position_gravity(g.effectors, x, EnvironmentSample(planet; planet_frame=frame), g.t)
end

# Relative gravity g(r + ρ) - g(r) for the attachment and articulated paths: each position-only gravity
# effector differences its point-mass part analytically (Encke); unknown effectors fall back to two evaluations.
@inline _sum_relative_gravity(::Tuple{}, xb, xf, eb, ef, ρ, t::Float64) = SVector{3, Float64}(0.0, 0.0, 0.0)
@inline function _sum_relative_gravity(effectors::Tuple, xb, xf, eb, ef, ρ, t::Float64)
    effector = first(effectors)
    rest = _sum_relative_gravity(Base.tail(effectors), xb, xf, eb, ef, ρ, t)
    _is_position_gravity_effector(effector) || return rest
    return SimulationModel.gravity_backbone_relative_acceleration_ii(effector, xb, ρ, xf, eb, ef, t) + rest
end

@inline function SimulationModel.CompliantAttachmentDynamics.relative_gravity(
    g::_ArticulatedGravity, r_base::SVector{3, Float64}, ρ::SVector{3, Float64}, g_base::SVector{3, Float64},
)::SVector{3, Float64}
    planet = g.p.args.environment_model.planet
    v0 = SVector{3, Float64}(0.0, 0.0, 0.0)
    r_far = r_base + ρ
    xb = StateSample(r_base, v0, 1.0; spacecraft=g.spacecraft, spacecraft_index=g.spacecraft_index)
    xf = StateSample(r_far, v0, 1.0; spacecraft=g.spacecraft, spacecraft_index=g.spacecraft_index)
    needs_frame = _gravity_needs_planet_frame(g.effectors)
    fb = needs_frame ? sample_planet_frame_with_lpi((pos_ii=r_base, vel_ii=v0), planet, g.l_pi) : nothing
    ff = needs_frame ? sample_planet_frame_with_lpi((pos_ii=r_far, vel_ii=v0), planet, g.l_pi) : nothing
    return _sum_relative_gravity(
        g.effectors, xb, xf, EnvironmentSample(planet; planet_frame=fb), EnvironmentSample(planet; planet_frame=ff), ρ, g.t)
end

"""Callable `ρ -> g(r_root + ρ) - g(r_root)` handed to `articulated_dynamics!` (a struct, so nothing is boxed)."""
struct _RootRelativeGravity{G}
    gravity::G
    r_root::SVector{3, Float64}
    g_root::SVector{3, Float64}
end

@inline (h::_RootRelativeGravity)(ρ::SVector{3, Float64}) =
    SimulationModel.CompliantAttachmentDynamics.relative_gravity(h.gravity, h.r_root, ρ, h.g_root)

# ---------------------------------------------------------------------------
# Live-pose loads (SimulationSettings.articulated_live_pose_loads)
# ---------------------------------------------------------------------------
#
# Effectors with `link_wrench_capable` (aero, facet SRP) are evaluated once per link at the link's live
# pose from one root-relative `articulated_kinematics!` call; the wrench goes to the link's dynamic body
# (force at the link COM, torque about the body COM) through `ws.ext_force`/`ws.ext_torque`. Gravity
# gradient becomes per-body from `tree.inertia`; the configured-inertia versions are dropped. Everything
# else keeps the base application.

@inline _live_base_effectors(::Tuple{}) = ()
@inline function _live_base_effectors(effectors::Tuple)
    rest = _live_base_effectors(Base.tail(effectors))
    e = first(effectors)
    (_is_position_gravity_effector(e) || SimulationModel.link_wrench_capable(e) ||
        SimulationModel.DynamicEffectors.GravityEffectors.is_gravity_gradient_torque_effector(e)) && return rest
    return (e, rest...)
end

@inline _live_link_effectors(::Tuple{}) = ()
@inline function _live_link_effectors(effectors::Tuple)
    rest = _live_link_effectors(Base.tail(effectors))
    return SimulationModel.link_wrench_capable(first(effectors)) ? (first(effectors), rest...) : rest
end

@inline _any_gravity_gradient_requested(::Tuple{}) = false
@inline _any_gravity_gradient_requested(effectors::Tuple) =
    SimulationModel.DynamicEffectors.GravityEffectors.gravity_gradient_requested(first(effectors)) ||
    _any_gravity_gradient_requested(Base.tail(effectors))

@inline function _live_link_sample(ws, tree, link, l::Int, lt::Int, base_pos, base_vel)
    AB = SimulationModel.ArticulatedBody
    b = tree.body_of_link[lt]
    qb = ws.kquat[b]
    d = AB._rotmat(qb) * tree.link_com_in_body[lt]
    # Link attitude in the carrying body's frame: frozen at build, except on the root body, where
    # panel-angle control rewrites `link.q` (moving bodies refuse panel control at setup).
    qlb = if b == 1 && !link.root
        q = SVector{4, Float64}(link.q[1], link.q[2], link.q[3], link.q[4])
        q / norm(q)
    else
        tree.link_q_in_body[lt]
    end
    q_l = AB._qnormalize(AB._qmul(qb, qlb))
    ww = ws.kww[b]
    xl = SimulationModel.LinkStateSample(
        l, b, base_pos + ws.kpos[b] + d, base_vel + ws.kvel[b] + cross(ww, d), q_l, AB._rotmat(q_l)' * ww,
    )
    return xl, d
end

@inline _add_live_link_loads!(ws, tree, sc, sc_view, p, sat_idx::Int, t::Float64, l_pi, base_pos, base_vel, ::Tuple{}) = nothing
@inline function _add_live_link_loads!(ws, tree, sc, sc_view, p, sat_idx::Int, t::Float64, l_pi, base_pos, base_vel, effectors::Tuple)
    effector = first(effectors)
    planet = p.args.environment_model.planet
    req = SimulationModel.environment_requirements(effector)
    env_root = sample_environment_with_reusable_buffers(req, effector, sc_view, p, sat_idx, t)
    offset = length(tree.body_of_link) - length(sc.links)
    d_sum = SVector{3, Float64}(0.0, 0.0, 0.0)
    l_sum = d_sum
    c_sum = d_sum
    for l in eachindex(sc.links)
        link = sc.links[l]
        xl, d = _live_link_sample(ws, tree, link, l, l + offset, base_pos, base_vel)
        frame = req.planet_frame ? sample_planet_frame_with_lpi((pos_ii=xl.pos_ii, vel_ii=xl.vel_ii), planet, l_pi) : nothing
        # Third-body positions are measured from the planet, not from the
        # spacecraft, so the root sample holds for every link.
        env_l = EnvironmentSample(planet; planet_frame=frame, atmosphere=env_root.atmosphere, solar=env_root.solar,
            third_bodies=env_root.third_bodies)
        F, τ, drag, lift, cross_f = SimulationModel.link_wrench(effector, link, xl, env_l, t, p, sat_idx)
        b = xl.body
        ws.ext_force[b] += F
        ws.ext_torque[b] += τ + cross(d, F)
        d_sum += drag
        l_sum += lift
        c_sum += cross_f
    end
    SimulationModel.link_wrench_store!(effector, p, sat_idx, d_sum, l_sum, c_sum)
    return _add_live_link_loads!(ws, tree, sc, sc_view, p, sat_idx, t, l_pi, base_pos, base_vel, Base.tail(effectors))
end

# Adds the live-pose loads to `ws.ext_force`/`ws.ext_torque` (already zeroed or holding attachment reactions);
# the body kinematics in `ws` must be relative to the root COM.
@inline function _add_live_pose_loads!(
    ws, art::SimulationModel.ArticulatedRuntime, sc_view, p, sat_idx::Int, t::Float64, base, dynamic_effectors::Tuple,
)
    tree = art.tree
    sc = p.args.dynamics_model.spacecraft[sat_idx]
    l_pi = _planet_lpi_at_engine(p, t)
    _add_live_link_loads!(ws, tree, sc, sc_view, p, sat_idx, t, l_pi, base.pos, base.vel, _live_link_effectors(dynamic_effectors))
    if _any_gravity_gradient_requested(dynamic_effectors)
        μ = Float64(p.args.environment_model.planet.μ)
        AB = SimulationModel.ArticulatedBody
        for b in 1:tree.nb
            ws.ext_torque[b] += SimulationModel.DynamicEffectors.GravityEffectors.body_gravity_gradient_torque_ii(
                AB._rotmat(ws.kquat[b]), tree.inertia[b], base.pos + ws.kpos[b], μ,
            )
        end
    end
    return nothing
end

"""
Assign the full RHS of one articulated spacecraft: loads on the root, then the articulated
forward dynamics for the root accelerations and the joint accelerations.
"""
@inline function _assign_articulated_spacecraft_rhs!(
    du_view, sc_view, art::SimulationModel.ArticulatedRuntime, p, sat_idx::Int, t::Float64,
    dynamic_effectors::Tuple, effector_decision, debug_control::Bool,
)
    forces = MVector{3, Float64}(0.0, 0.0, 0.0)
    torques = MVector{3, Float64}(0.0, 0.0, 0.0)
    if p.shared_buffers.articulated_live_loads[]
        base_effectors = _live_base_effectors(dynamic_effectors)
        isempty(base_effectors) ||
            _accumulate_dynamic_effectors!(forces, torques, sc_view, p, sat_idx, t, base_effectors, effector_decision)
    else
        nongravity = _nongravity_effectors(dynamic_effectors)
        isempty(nongravity) ||
            _accumulate_dynamic_effectors!(forces, torques, sc_view, p, sat_idx, t, nongravity, effector_decision)
    end
    rw_torque_body = MVector{3, Float64}(0.0, 0.0, 0.0)
    mass_rate = _accumulate_control_effectors!(forces, torques, rw_torque_body, sc_view, p, sat_idx, t, debug_control)
    heat_rates = SimulationModel.SimulationCallbacks._compute_stage_heat_rates!(
        p, sc_view, sat_idx, t; use_buffered_density=p.shared_buffers.rhs_atmosphere_prefilled[],
    )
    _assign_articulated_rhs!(du_view, sc_view, art, p, sat_idx, t, forces, torques, mass_rate, dynamic_effectors)
    _assign_heat_rate_derivative!(du_view.heat_loads, heat_rates)
    return nothing
end

@inline function _assign_articulated_rhs!(
    du_view, sc_view, art::SimulationModel.ArticulatedRuntime, p, sat_idx::Int, t::Float64,
    forces, torques, mass_rate::Float64, dynamic_effectors::Tuple,
)
    tree = art.tree
    omega_body = SimulationModel.DynamicsRotational.body_angular_velocity(sc_view.ω)
    base = SimulationModel.ArticulatedBaseState{Float64}(
        SVector{3, Float64}(sc_view.pos[1], sc_view.pos[2], sc_view.pos[3]),
        SVector{3, Float64}(sc_view.vel[1], sc_view.vel[2], sc_view.vel[3]),
        SVector{4, Float64}(sc_view.q[1], sc_view.q[2], sc_view.q[3], sc_view.q[4]),
        omega_body,
    )
    gravity = _ArticulatedGravity(
        p, t, _planet_lpi_at_engine(p, t),
        p.args.dynamics_model.spacecraft[sat_idx],
        dynamic_effectors,
        sat_idx,
    )
    # Effector torques are about the bus origin (root link COM); the base is the root composite
    # COM at `tree.root_com_bus`, so move the torque there: tau_com = tau_origin - c x F_body.
    force_body = SimulationModel.ArticulatedBody._rotmat(base.q)' * SVector{3, Float64}(forces[1], forces[2], forces[3])
    torque_com = SVector{3, Float64}(torques[1], torques[2], torques[3]) - cross(tree.root_com_bus, force_body)
    rt = p.shared_buffers.attachments_present[] ? p.shared_buffers.attachment_runtimes[sat_idx] : nothing
    live = p.shared_buffers.articulated_live_loads[]
    # Encke form: the backbone sees only each body's gravity relative to the root, the root's own gravity
    # is added to the root acceleration afterwards (exact for a uniform field, see `articulated_dynamics!`).
    base_pos = base.pos
    if rt === nothing && !live
        g_root = gravity(base_pos)
        a, alpha, qdd = SimulationModel.articulated_dynamics!(
            art.ws, tree, base, sc_view.joint_q, sc_view.joint_qd,
            forces, SimulationModel.DynamicsRotational.body_torque(torque_com), gravity;
            root_mass=sc_view.mass - art.moving_mass,
            relative_gravity=_RootRelativeGravity(gravity, base_pos, g_root),
            root_gravity=g_root,
        )
    else
        # Body kinematics first (attachment mount frames, live link poses), then the per-body loads: attachment
        # reactions and live-pose link loads enter the backbone as per-body wrenches (generalized forces J'[F; tau]).
        ws = art.ws
        # Kinematics RELATIVE to the root COM (the attachment state is base-relative).
        rel_base = SimulationModel.ArticulatedBaseState{Float64}(
            SVector{3, Float64}(0.0, 0.0, 0.0), SVector{3, Float64}(0.0, 0.0, 0.0), base.q, base.ω)
        SimulationModel.articulated_kinematics!(
            (pos=ws.kpos, quat=ws.kquat, vel=ws.kvel, ω=ws.kwb, ω_world=ws.kww),
            tree, rel_base, sc_view.joint_q, sc_view.joint_qd,
        )
        if rt === nothing
            z3 = SVector{3, Float64}(0.0, 0.0, 0.0)
            @inbounds for b in eachindex(ws.ext_force)
                ws.ext_force[b] = z3
                ws.ext_torque[b] = z3
            end
            g_root = gravity(base_pos)
        else
            SimulationModel.apply_attachments_articulated!(du_view, sc_view, rt, ws, t, gravity)
            g_root = rt.base_gravity[1]
        end
        live && _add_live_pose_loads!(ws, art, sc_view, p, sat_idx, t, base, dynamic_effectors)
        a, alpha, qdd = SimulationModel.articulated_dynamics!(
            ws, tree, base, sc_view.joint_q, sc_view.joint_qd,
            forces, SimulationModel.DynamicsRotational.body_torque(torque_com), gravity;
            root_mass=sc_view.mass - art.moving_mass,
            body_force_world=ws.ext_force, body_torque_world=ws.ext_torque,
            relative_gravity=_RootRelativeGravity(gravity, base_pos, g_root),
            root_gravity=g_root,
        )
        rt === nothing || SimulationModel.finish_attachments!(du_view, rt, a)
    end
    du_view.pos .= SimulationModel.DynamicsTranslational.position_derivative(sc_view.vel)
    du_view.vel .= a
    du_view.mass = SimulationModel.DynamicsTranslational.mass_derivative(mass_rate)
    du_view.q .= SimulationModel.DynamicsRotational.quaternion_derivative(omega_body, sc_view.q)
    du_view.ω .= alpha
    SimulationModel.articulated_joint_qdot!(du_view.joint_q, tree, sc_view.joint_q, sc_view.joint_qd)
    du_view.joint_qd .= qdd
    return nothing
end

# What the selected interlinks do, each from its link's `interlink_wrench`: their
# forces, and, for links that turn their endpoints, their body torques, added to
# the attitude equation's angular acceleration as `I⁻¹ τ`. That is exact for the
# rigid spacecraft interlinks allow, whose `ω̇` is linear in the torque. A
# spacecraft whose links apply no torque keeps its `ω̇` as it is.
_apply_interlink_rhs!(derivative, state, parameters) = _apply_interlink_rhs!(derivative, state, parameters, NaN)
function _apply_interlink_rhs!(derivative, state, parameters, t)
    pass = _interlink_pass(derivative, state, parameters, t)
    pass === nothing && return nothing
    for satellite in eachindex(state.sc)
        _apply_interlink_to_spacecraft!(pass, parameters, satellite)
    end
    return nothing
end

# What every spacecraft's interlink term shares in one RHS call. It is built
# serially, before any worker starts: the station frame it holds comes from
# SPICE-backed caches that workers must not fill concurrently.
struct _InterlinkPass{D, U, M, S, C, F}
    derivative::D
    state::U
    model::M
    mu::Float64
    spacecraft::S
    context::C
    planet_frame::F
end

function _interlink_pass(derivative, state, parameters, t)
    model = parameters.args.interlink_model
    model === nothing && return nothing
    planet = parameters.args.environment_model.planet
    return _InterlinkPass(derivative, state, model, Float64(planet.μ), parameters.args.dynamics_model.spacecraft,
        SimulationModel.LinkContext(time_s=Float64(t), planet=planet),
        SimulationModel.SimulationCallbacks._station_planet_frame(parameters, t))
end

# The pass for a route that adds each spacecraft's interlink term inside the
# per-spacecraft work it already runs, or `nothing` when the pass stays a serial
# loop after it. Folding is sound when every link kind declares `PerSpacecraft`
# (checked once per solve, `_interlink_per_spacecraft`): an edge then reads only
# the state `u` and the pass writes only its own spacecraft's derivative, which
# the route has completed by then. It adds nothing to a region's cost beyond
# the edges, where a region of its own costs a fork-join wake.
@inline _interlink_fold_pass(derivative, state, parameters, t) =
    parameters.shared_buffers.interlink_per_spacecraft[] ? _interlink_pass(derivative, state, parameters, t) : nothing

# A user-defined link kind is `Serial` until it declares otherwise, so one such
# link keeps the whole pass serial.
function _interlink_per_spacecraft(model)::Bool
    model === nothing && return false
    return all(link -> SimulationModel.SimulationCallbacks.concurrency(link) isa SimulationModel.SimulationCallbacks.PerSpacecraft,
        model.graph.edge_properties)
end

# Spacecraft `satellite`'s edges, summed in their fixed order, added to its own
# derivative; reads `state` only.
function _apply_interlink_to_spacecraft!(pass::_InterlinkPass, parameters, satellite::Int)
    parameters.is_active[satellite] || return nothing
    current = pass.state.sc[satellite]
    current_derivative = pass.derivative.sc[satellite]
    force, torque, turned = SimulationModel.InterLinkModels.interlink_wrench_on_spacecraft(pass.model, pass.state, satellite;
        is_active=parameters.is_active, spacecraft=pass.spacecraft, context=pass.context, planet_frame=pass.planet_frame)
    acceleration = force / current.mass
    current_derivative.vel .+= acceleration
    current_derivative.interlink_dv .= acceleration
    semimajor_axis = inv(2 / norm(current.pos) - dot(current.vel, current.vel) / pass.mu)
    current_derivative.interlink_delta_sma = 2 * semimajor_axis^2 / pass.mu * dot(current.vel, force) / current.mass
    turned && _apply_interlink_torque!(current_derivative, parameters.args, pass.spacecraft[satellite], satellite, torque)
    return nothing
end

@inline _apply_interlink_to_spacecraft!(::Nothing, parameters, satellite::Int) = nothing

function _apply_interlink_torque!(current_derivative, args, spacecraft, satellite::Int, torque)
    args.mission_configuration.orientation_sim || throw(ArgumentError(
        "An interlink applied a torque to spacecraft $satellite in a run without attitude (orientation_sim=false). " *
        "A link kind whose interlink_wrench returns torques declares link_applies_torque, and its runs need orientation_sim."))
    current_derivative.ω .+= SVector{3, Float64}(spacecraft.inertia_tensor \ torque)
    return nothing
end

# In-run width identification, when it is switched on.
#
# One `=== nothing` test per RHS call when it is off, which it is by default and
# always is once identification has committed -- the trial clears itself from
# shared_buffers on commit, so the steady state has no trial branch to take and
# no per-call plan switching.
#
# The wrapper exists because the timing has to enclose the whole evaluation and
# the body below has two exits (the flat-queue route returns early). Wrapping
# here is the only place both are covered.
function spacecraft_dynamics!(du::AbstractVector, u::AbstractVector, p, t::Float64)
    du, u = state_view(du, p), state_view(u, p)
    run = p.shared_buffers.contact_runtime[]
    run === nothing && return _spacecraft_dynamics_unlocked!(du, u, p, t)
    Threads.atomic_cas!(run.busy, false, true) &&
        throw(ArgumentError("Concurrent queries on one contact runtime are not supported."))
    try
        return _spacecraft_dynamics_unlocked!(du, u, p, t)
    finally
        run.busy[] = false
    end
end

function _spacecraft_dynamics_unlocked!(du::AbstractVector, u::AbstractVector, p, t::Float64)
    trial = p.shared_buffers.rhs_width_trial[]
    if trial === nothing
        sbt = p.shared_buffers.spin_barrier_tuner
        if sbt.enabled
            # Timed start to start: the spinners' cost falls partly outside the
            # RHS (integrator and callback work on the threads they hold), so a
            # call's own duration understates it.
            now = time_ns()
            sbt.last_start == 0 || _spin_barrier_observe!(p, sbt, Int64(now - sbt.last_start))
            sbt.last_start = now
            _spacecraft_dynamics_dispatch!(du, u, p, t)
        else
            _spacecraft_dynamics_dispatch!(du, u, p, t)
        end
    else
        rhs_width_trial_step!(du, u, p, t, trial, _spacecraft_dynamics_dispatch!)
    end
    _apply_power_rhs!(du, u, p, t)
    _apply_data_rhs!(du, u, p, t)
    SimulationModel.SimulationCallbacks._publish_initial_force_outputs!(u, t, p)
    return nothing
end

# The battery's stored energy, after every route: its rate is the battery's
# response to the net power (generation minus the loads, the mounted actuators
# with their shedding applied). Spacecraft without a battery have no state.
function _apply_power_rhs!(du, u, p, t::Float64)
    spacecraft = p.args.dynamics_model.spacecraft
    @inbounds for i in eachindex(spacecraft)
        sc = spacecraft[i]
        SimulationModel.has_battery(sc) || continue
        if !p.is_active[i]
            du.sc[i].battery_wh = 0.0
            continue
        end
        snap = SimulationModel.SimulationCallbacks._power_snapshot(u.sc[i], sc, p, i, t; state=u)
        du.sc[i].battery_wh = SimulationModel.battery_rate_wh_s(SimulationModel.battery(sc), snap.net_w)
    end
    return nothing
end

# The data counters of a run with data links, after every route: the bits each
# spacecraft has sent and received grow at the rates its active links carry,
# each link's `link_data_rate_bps` at the current state, with ground stations
# where the planet's frame puts them at `t`. A run with data stores integrates
# the stores too, with the rates limited at the stores.
function _apply_data_rhs!(du, u, p, t::Float64)
    spacecraft = p.args.dynamics_model.spacecraft
    any(SimulationModel.has_data_store, spacecraft) && return _apply_data_storage_rhs!(du, u, p, t)
    isempty(u.sc) || hasproperty(u.sc[1], :data_sent_bits) || return nothing
    planet = p.args.environment_model.planet
    rates = SimulationModel.InterlinkTerminals._data_link_rates(p.args.interlink_model, spacecraft, u;
        is_active=p.is_active, context=SimulationModel.LinkContext(time_s=t, planet=planet),
        planet_frame=SimulationModel.SimulationCallbacks._station_planet_frame(p, t))
    @inbounds for i in eachindex(spacecraft)
        du.sc[i].data_sent_bits = p.is_active[i] ? rates.sent[i] : 0.0
        du.sc[i].data_received_bits = p.is_active[i] ? rates.received[i] : 0.0
    end
    _apply_station_data_rhs!(du, u, rates)
    return nothing
end

# The ground stations' counters, in a run with them: the bits each station has
# received and sent grow at the rates its active links carry.
function _apply_station_data_rhs!(du, u, rates)
    hasproperty(u, :gs) || return nothing
    @inbounds for s in eachindex(rates.station_received)
        du.gs[s].received_bits = rates.station_received[s]
        du.gs[s].sent_bits = rates.station_sent[s]
    end
    return nothing
end

# A run with data stores: the counters grow at the rates the links carry, and
# each store's held, produced and lost data at its rates, as `_data_flows` gives
# them (zero for a spacecraft without a store). An inactive spacecraft's data
# does not change.
function _apply_data_storage_rhs!(du, u, p, t::Float64)
    spacecraft = p.args.dynamics_model.spacecraft
    planet = p.args.environment_model.planet
    flows = SimulationModel.InterlinkTerminals._data_flows(p.args.interlink_model, spacecraft, u;
        is_active=p.is_active, context=SimulationModel.LinkContext(time_s=t, planet=planet),
        planet_frame=SimulationModel.SimulationCallbacks._station_planet_frame(p, t))
    counters = hasproperty(u.sc[1], :data_sent_bits)
    @inbounds for i in eachindex(spacecraft)
        active = p.is_active[i]
        if counters
            du.sc[i].data_sent_bits = active ? flows.sent[i] : 0.0
            du.sc[i].data_received_bits = active ? flows.received[i] : 0.0
        end
        du.sc[i].data_stored_bits = active ? flows.stored[i] : 0.0
        du.sc[i].data_produced_bits = active ? flows.produced[i] : 0.0
        du.sc[i].data_lost_bits = active ? flows.lost[i] : 0.0
    end
    _apply_station_data_rhs!(du, u, flows)
    return nothing
end

# Each physics partition owns one per-spacecraft operation. Serial and batch
# dispatch share it; early returns leave only this spacecraft, not the loop.
# Kept out of line: inlined into _spacecraft_dynamics_dispatch!, beside its
# @batch branch, it made one-spacecraft RHS calls slower, by about a quarter
# through the count-free StateView (paired RHS benchmark of the change that
# made it @noinline).
@noinline function _spacecraft_full_rhs!(sc_du, sc_state, p, i, t, spacecraft, dynamic_effectors, effector_decision, debug_control)
    if !p.is_active[i]
        sc_du[i] .= 0.0
        return nothing
    end
    @views begin
        sc_view = sc_state[i]
        du_view = sc_du[i]
        if p.shared_buffers.external_present[] && p.shared_buffers.external_owner[i] != 0
            _assign_external_shadow_rhs!(du_view, sc_view, p, i, t)
            return nothing
        end
        if p.shared_buffers.articulated_present[]
            art = p.shared_buffers.articulated_runtimes[i]
            if art !== nothing
                _assign_articulated_spacecraft_rhs!(du_view, sc_view, art, p, i, t, dynamic_effectors, effector_decision, debug_control)
                return nothing
            end
        end
        forces, torques = _rhs_force_torque_scratch(p, i)
        _accumulate_dynamic_effectors!(forces, torques, sc_view, p, i, t, dynamic_effectors, effector_decision)
        mass_rate, rw_torque_body = _control_effectors_with_wheels!(forces, torques, sc_view, p, i, t, debug_control)
        arm_loads=_apply_coupled_robot_arm_rhs!(du_view, sc_view, p, i, t, forces, torques)
        _apply_attachments_rigid!(du_view, sc_view, p, i, t, forces, torques, dynamic_effectors)
        _apply_contact_loads!(du_view, sc_view, p, t, forces, torques, arm_loads)
        heat_rates = SimulationModel.SimulationCallbacks._compute_stage_heat_rates!(
            p,
            sc_view,
            i,
            t;
            use_buffered_density=p.shared_buffers.rhs_atmosphere_prefilled[],
        )

        SimulationModel.DynamicsTranslational.assign_full_translational_rhs!(
            du_view,
            sc_view,
            forces,
            mass_rate,
        )
        _finish_attachments_rigid!(du_view, p, i)

        if p.args.mission_configuration.orientation_sim
            inertia_tensor = spacecraft[i].inertia_tensor
            _assign_orientation_rhs!(
                du_view,
                sc_view,
                inertia_tensor,
                torques;
                propagate_quaternion=true,
                include_gyroscopic=true,
                rw_assembly=spacecraft[i].root.rw_assembly,
                rw_torque_body=SVector{3, Float64}(rw_torque_body),
            )
        end

        _assign_heat_rate_derivative!(du_view.heat_loads, heat_rates)
    end
    return nothing
end

function _spacecraft_dynamics_dispatch!(du::AbstractVector, u::AbstractVector, p, t::Float64)
    sc_state = u.sc
    sc_du = du.sc
    dynamics_model = p.args.dynamics_model
    dynamic_effectors = dynamics_model.dynamic_effectors
    spacecraft = dynamics_model.spacecraft
    debug_control = p.shared_buffers.debug_control[]
    p.shared_buffers.current_time[] = t
    plan = _rhs_execution_plan(p.args, p, dynamic_effectors, length(spacecraft))
    if plan.mode == :flat_constellation_effector_queue
        interlink = _interlink_fold_pass(du, u, p, t)
        _spacecraft_dynamics_flat_constellation_effector_queue!(du, u, p, t, plan; rhs_kind=:full, interlink)
        interlink === nothing && _apply_interlink_rhs!(du, u, p, t)
        return nothing
    end
    effector_decision = plan.effector_decision
    use_rhs_batch = plan.mode != :serial && _rhs_batch_parallel_enabled(p, length(spacecraft))
    if use_rhs_batch
        _prefill_shared_body_samples!(p, t, sc_state, dynamic_effectors)
    end
    atmosphere_prefilled = _density_service_prefill!(p, t, sc_state, dynamic_effectors)
    harmonics_prefilled = _prefill_harmonics_forces!(p, t, sc_state, dynamic_effectors, use_rhs_batch)
    # Only the threaded loop folds the interlink term in; the serial loop gains
    # nothing from it.
    interlink = use_rhs_batch ? _interlink_fold_pass(du, u, p, t) : nothing
    try
        if use_rhs_batch
            minbatch = _rhs_batch_minbatch(p, length(spacecraft))
            @batch minbatch=minbatch for i in eachindex(sc_state)
                _spacecraft_full_rhs!(sc_du, sc_state, p, i, t, spacecraft, dynamic_effectors, effector_decision, debug_control)
                _apply_interlink_to_spacecraft!(interlink, p, i)
            end
        else
            @inbounds for i in eachindex(sc_state)
                _spacecraft_full_rhs!(sc_du, sc_state, p, i, t, spacecraft, dynamic_effectors, effector_decision, debug_control)
            end
        end
    finally
        harmonics_prefilled && _clear_harmonics_prefill!(p)
        _close_harmonics_trial!(p)
        if atmosphere_prefilled
            p.shared_buffers.rhs_planet_frame_prefilled[] = false
            p.shared_buffers.rhs_atmosphere_prefilled[] = false
        end
    end
    interlink === nothing && _apply_interlink_rhs!(du, u, p, t)
    return nothing
end # function spacecraft_dynamics!

# The per-satellite routes query the atmosphere inside each satellite's RHS, one
# native GRAM call at a time, so neither the density service nor the in-process
# clone pool sees a batch there. When one of them is this step's route
# (`_rhs_gram_prefill_route`), hand it every satellite's query up front, as the
# flat route does, and let the effectors read the buffered samples. Without this, the RHS router's switch from the flat route to
# :satellite_batch sent every GRAM call back to the coordinator's one instance.
function _density_service_prefill!(p, t::Float64, sc_state, dynamic_effectors)::Bool
    needs_atmosphere = _any_effector(dynamic_effectors) do eff
        _wrench_method_available(eff) && SimulationModel.environment_requirements(eff).atmosphere
    end
    needs_atmosphere || return false
    SimulationModel.SimulationCallbacks._rhs_gram_prefill_route(p, length(sc_state)) === :serial && return false
    _prefill_environment_samples!(p, t, sc_state; atmosphere=true)
    p.shared_buffers.rhs_planet_frame_prefilled[] = true
    p.shared_buffers.rhs_atmosphere_prefilled[] = true
    return true
end

Base.@propagate_inbounds function _spacecraft_slow_rhs!(sc_du, sc_state, p, i, t, spacecraft, dynamic_effectors, effector_decision)
    if !p.is_active[i]
        sc_du[i] .= 0.0
        return nothing
    end
    @views begin
        sc_view = sc_state[i]
        du_view = sc_du[i]
        forces, torques = _rhs_force_torque_scratch(p, i)
        _accumulate_dynamic_effectors!(forces, torques, sc_view, p, i, t, dynamic_effectors, effector_decision)
        _apply_coupled_robot_arm_rhs!(du_view, sc_view, p, i, t, forces, torques)
        heat_rates = SimulationModel.SimulationCallbacks._compute_stage_heat_rates!(
            p,
            sc_view,
            i,
            t;
            use_buffered_density=p.shared_buffers.rhs_atmosphere_prefilled[],
        )

        SimulationModel.DynamicsTranslational.assign_slow_translational_rhs!(
            du_view,
            sc_view,
            forces,
        )

        if p.args.mission_configuration.orientation_sim
            inertia_tensor = spacecraft[i].inertia_tensor
            _assign_orientation_rhs!(
                du_view,
                sc_view,
                inertia_tensor,
                torques;
                propagate_quaternion=true,
                include_gyroscopic=true,
                rw_assembly=spacecraft[i].root.rw_assembly,
                actuator_rates=false,
            )
        end

        _assign_heat_rate_derivative!(du_view.heat_loads, heat_rates)
    end
    return nothing
end

function spacecraft_dynamics_slow!(du::AbstractVector, u::AbstractVector, p, t::Float64)
    du, u = state_view(du, p), state_view(u, p)
    sc_state = u.sc
    sc_du = du.sc
    dynamics_model = p.args.dynamics_model
    dynamic_effectors = dynamics_model.dynamic_effectors
    spacecraft = dynamics_model.spacecraft
    p.shared_buffers.current_time[] = t
    plan = _rhs_execution_plan(p.args, p, dynamic_effectors, length(spacecraft))
    if plan.mode == :flat_constellation_effector_queue
        return _spacecraft_dynamics_flat_constellation_effector_queue!(du, u, p, t, plan; rhs_kind=:slow)
    end
    effector_decision = plan.effector_decision
    use_rhs_batch = plan.mode != :serial && _rhs_batch_parallel_enabled(p, length(spacecraft))
    if use_rhs_batch
        _prefill_shared_body_samples!(p, t, sc_state, dynamic_effectors)
    end
    if use_rhs_batch
        minbatch = _rhs_batch_minbatch(p, length(spacecraft))
        @batch minbatch=minbatch for i in eachindex(sc_state)
            _spacecraft_slow_rhs!(sc_du, sc_state, p, i, t, spacecraft, dynamic_effectors, effector_decision)
        end
    else
        @inbounds for i in eachindex(sc_state)
            _spacecraft_slow_rhs!(sc_du, sc_state, p, i, t, spacecraft, dynamic_effectors, effector_decision)
        end
    end
end # function spacecraft_dynamics_slow!

@inline function _drag_state_buffer_current(p, sat_idx::Int, t::Float64)::Bool
    times = p.shared_buffers.in_atmosphere_sample_t
    return sat_idx <= length(times) && times[sat_idx] == t
end

@inline function _spacecraft_outside_atmosphere_for_current_state(sc, p, sat_idx::Int, t::Float64)::Bool
    # The above-EI shortcut is only sound when the density model is guaranteed
    # to be vacuum there. For every other model EI is a step-size/tolerance
    # boundary, not a force gate: an orbit that never crosses EI downward must
    # still see continuous aero (negligible densities zero out inside the
    # wrench itself via its rho <= eps short-circuit).
    density_model = SimulationModel.SimulationCallbacks._density_model_for_sat(p, sat_idx)
    SimulationModel.EnvironmentModels.density_vanishes_above_entry_interface(density_model) || return false

    if _drag_state_buffer_current(p, sat_idx, t)
        return !p.shared_buffers.in_atmosphere[sat_idx]
    end

    planet_frame = p.shared_buffers.rhs_planet_frame_prefilled[] ?
        sample_buffered_planet_frame(p, sat_idx) :
        sample_planet_frame(sc, p, sat_idx, t)
    isfinite(planet_frame.alt_m) || return false
    return planet_frame.alt_m > p.args.environment_model.EI * 1e3
end

@inline function _all_active_spacecraft_outside_atmosphere(sc_state, p, t::Float64)::Bool
    @inbounds for i in eachindex(sc_state)
        p.is_active[i] || continue
        _spacecraft_outside_atmosphere_for_current_state(sc_state[i], p, i, t) || return false
    end
    return true
end

Base.@propagate_inbounds function _spacecraft_implicit_rhs!(sc_du, sc_state, p, i, t, spacecraft, dynamic_effectors, effector_decision)
    if !p.is_active[i] || _spacecraft_outside_atmosphere_for_current_state(sc_state[i], p, i, t)
        sc_du[i] .= 0.0
        return nothing
    end
    @views begin
        sc_view = sc_state[i]
        du_view = sc_du[i]
        forces, torques = _rhs_force_torque_scratch(p, i)
        _accumulate_dynamic_effectors_partitioned!(forces, torques, sc_view, p, i, t, dynamic_effectors, effector_decision, :implicit)

        SimulationModel.DynamicsTranslational.assign_force_only_translational_rhs!(
            du_view,
            sc_view,
            forces,
        )

        if p.args.mission_configuration.orientation_sim
            inertia_tensor = spacecraft[i].inertia_tensor
            _assign_orientation_rhs!(
                du_view,
                sc_view,
                inertia_tensor,
                torques;
                propagate_quaternion=false,
                include_gyroscopic=false,
                rw_assembly=spacecraft[i].root.rw_assembly,
                actuator_rates=false,
            )
        end

        du_view.heat_loads .= 0.0
    end
    return nothing
end

function spacecraft_dynamics_implicit_atmosphere!(du::AbstractVector, u::AbstractVector, p, t::Float64)
    du, u = state_view(du, p), state_view(u, p)
    sc_state = u.sc
    sc_du = du.sc
    dynamics_model = p.args.dynamics_model
    dynamic_effectors = dynamics_model.dynamic_effectors
    spacecraft = dynamics_model.spacecraft
    p.shared_buffers.current_time[] = t
    # Fast path: if the current state proves that no active spacecraft is inside
    # the atmosphere, all implicit drag terms are zero.  We only trust the staged
    # drag-state flag when it was stamped for this RHS time; otherwise we derive
    # the decision from the current altitude to avoid skipping first-step or
    # direct RHS evaluations that start inside the entry interface.
    if _all_active_spacecraft_outside_atmosphere(sc_state, p, t)
        du .= 0.0
        SimulationModel.SimulationCallbacks._publish_initial_force_outputs!(u, t, p)
        return nothing
    end
    plan = _rhs_execution_plan(p.args, p, dynamic_effectors, length(spacecraft))
    if plan.mode == :flat_constellation_effector_queue
        _spacecraft_dynamics_flat_constellation_effector_queue!(
            du,
            u,
            p,
            t,
            plan;
            rhs_kind=:implicit,
            partition=:implicit,
        )
        SimulationModel.SimulationCallbacks._publish_initial_force_outputs!(u, t, p)
        return nothing
    end
    effector_decision = plan.effector_decision
    use_rhs_batch = plan.mode != :serial && _rhs_batch_parallel_enabled(p, length(spacecraft))
    if use_rhs_batch
        _prefill_shared_body_samples!(p, t, sc_state, dynamic_effectors)
    end
    if use_rhs_batch
        minbatch = _rhs_batch_minbatch(p, length(spacecraft))
        @batch minbatch=minbatch for i in eachindex(sc_state)
            _spacecraft_implicit_rhs!(sc_du, sc_state, p, i, t, spacecraft, dynamic_effectors, effector_decision)
        end
    else
        @inbounds for i in eachindex(sc_state)
            _spacecraft_implicit_rhs!(sc_du, sc_state, p, i, t, spacecraft, dynamic_effectors, effector_decision)
        end
    end
    SimulationModel.SimulationCallbacks._publish_initial_force_outputs!(u, t, p)
    return nothing
end # function spacecraft_dynamics_implicit_atmosphere!

Base.@propagate_inbounds function _spacecraft_explicit_rhs!(sc_du, sc_state, p, i, t, spacecraft, dynamic_effectors, effector_decision, debug_control)
    if !p.is_active[i]
        sc_du[i] .= 0.0
        return nothing
    end
    @views begin
        sc_view = sc_state[i]
        du_view = sc_du[i]
        forces, torques = _rhs_force_torque_scratch(p, i)
        _accumulate_dynamic_effectors_partitioned!(forces, torques, sc_view, p, i, t, dynamic_effectors, effector_decision, :explicit)
        mass_rate, rw_torque_body = _control_effectors_with_wheels!(forces, torques, sc_view, p, i, t, debug_control)
        _apply_coupled_robot_arm_rhs!(du_view, sc_view, p, i, t, forces, torques)
        heat_rates = SimulationModel.SimulationCallbacks._compute_stage_heat_rates!(
            p,
            sc_view,
            i,
            t;
            use_buffered_density=p.shared_buffers.rhs_atmosphere_prefilled[],
        )

        SimulationModel.DynamicsTranslational.assign_full_translational_rhs!(
            du_view,
            sc_view,
            forces,
            mass_rate,
        )

        if p.args.mission_configuration.orientation_sim
            inertia_tensor = spacecraft[i].inertia_tensor
            _assign_orientation_rhs!(
                du_view,
                sc_view,
                inertia_tensor,
                torques;
                propagate_quaternion=true,
                include_gyroscopic=true,
                rw_assembly=spacecraft[i].root.rw_assembly,
                rw_torque_body=SVector{3, Float64}(rw_torque_body),
            )
        end

        _assign_heat_rate_derivative!(du_view.heat_loads, heat_rates)
    end
    return nothing
end

function spacecraft_dynamics_explicit_remainder!(du::AbstractVector, u::AbstractVector, p, t::Float64)
    du, u = state_view(du, p), state_view(u, p)
    sc_state = u.sc
    sc_du = du.sc
    dynamics_model = p.args.dynamics_model
    dynamic_effectors = dynamics_model.dynamic_effectors
    spacecraft = dynamics_model.spacecraft
    debug_control = p.shared_buffers.debug_control[]
    p.shared_buffers.current_time[] = t
    plan = _rhs_execution_plan(p.args, p, dynamic_effectors, length(spacecraft))
    if plan.mode == :flat_constellation_effector_queue
        return _spacecraft_dynamics_flat_constellation_effector_queue!(
            du,
            u,
            p,
            t,
            plan;
            rhs_kind=:explicit,
            partition=:explicit,
        )
    end
    effector_decision = plan.effector_decision
    use_rhs_batch = plan.mode != :serial && _rhs_batch_parallel_enabled(p, length(spacecraft))
    if use_rhs_batch
        _prefill_shared_body_samples!(p, t, sc_state, dynamic_effectors)
    end
    if use_rhs_batch
        minbatch = _rhs_batch_minbatch(p, length(spacecraft))
        @batch minbatch=minbatch for i in eachindex(sc_state)
            _spacecraft_explicit_rhs!(sc_du, sc_state, p, i, t, spacecraft, dynamic_effectors, effector_decision, debug_control)
        end
    else
        @inbounds for i in eachindex(sc_state)
            _spacecraft_explicit_rhs!(sc_du, sc_state, p, i, t, spacecraft, dynamic_effectors, effector_decision, debug_control)
        end
    end
end # function spacecraft_dynamics_explicit_remainder!

Base.@propagate_inbounds function _spacecraft_fast_control_rhs!(sc_du, sc_state, p, i, t, spacecraft, debug_control)
    if !p.is_active[i]
        sc_du[i] .= 0.0
        return nothing
    end
    @views begin
        sc_view = sc_state[i]
        du_view = sc_du[i]
        forces, torques = _rhs_force_torque_scratch(p, i)
        mass_rate, rw_torque_body = _control_effectors_with_wheels!(forces, torques, sc_view, p, i, t, debug_control)
        _apply_coupled_robot_arm_rhs!(du_view, sc_view, p, i, t, forces, torques)

        SimulationModel.DynamicsTranslational.assign_control_only_translational_rhs!(
            du_view,
            sc_view,
            forces,
            mass_rate,
        )

        if p.args.mission_configuration.orientation_sim
            inertia_tensor = spacecraft[i].inertia_tensor
            _assign_orientation_rhs!(
                du_view,
                sc_view,
                inertia_tensor,
                torques;
                propagate_quaternion=false,
                include_gyroscopic=false,
                rw_assembly=spacecraft[i].root.rw_assembly,
                rw_torque_body=SVector{3, Float64}(rw_torque_body),
            )
        end

        du_view.heat_loads .= 0.0
    end
    return nothing
end

function spacecraft_dynamics_fast_control!(du::AbstractVector, u::AbstractVector, p, t::Float64)
    du, u = state_view(du, p), state_view(u, p)
    sc_state = u.sc
    sc_du = du.sc
    spacecraft = p.args.dynamics_model.spacecraft
    debug_control = p.shared_buffers.debug_control[]
    p.shared_buffers.current_time[] = t
    use_rhs_batch = _rhs_batch_parallel_enabled(p, length(spacecraft))
    if use_rhs_batch
        minbatch = _rhs_batch_minbatch(p, length(spacecraft))
        @batch minbatch=minbatch for i in eachindex(sc_state)
            _spacecraft_fast_control_rhs!(sc_du, sc_state, p, i, t, spacecraft, debug_control)
        end
    else
        @inbounds for i in eachindex(sc_state)
            _spacecraft_fast_control_rhs!(sc_du, sc_state, p, i, t, spacecraft, debug_control)
        end
    end
end # function spacecraft_dynamics_fast_control!

function build_initial_conditions(args)::ComponentVector
    # Each spacecraft can have a different body count, so the state layout has
    # to be sized per spacecraft before we pack the global ComponentVector.
    sc_shapes = map(eachindex(args.dynamics_model.spacecraft)) do i
        sc = args.dynamics_model.spacecraft[i]
        n_bodies = length(sc.links)
        mass = sc.dry_mass + sc.prop_mass
        base_shape = if args.mission_configuration.orientation_sim
            (
                pos = zeros(3), 
                vel = zeros(3), 
                mass = mass, 
                heat_loads = zeros(n_bodies),
                q = Float64[0.0, 0.0, 0.0, 1.0], 
                ω = zeros(3)
            )
        else
            (
                pos = zeros(3), 
                vel = zeros(3), 
                mass = mass, 
                heat_loads = zeros(n_bodies)
            )
        end
        n_rw = args.mission_configuration.orientation_sim ? sc.root.rw_assembly.n_wheels : 0
        base_shape = n_rw > 0 ? merge(base_shape, (h_wheels = zeros(n_rw),)) : base_shape
        # Control moment gyros' gimbal angles, only when CMGs are mounted.
        n_cmg = length(sc.root.rw_assembly.cmgs) + length(sc.root.rw_assembly.cmg_inner)
        (n_cmg > 0 && !args.mission_configuration.orientation_sim) && throw(ArgumentError(
            "Control moment gyros need the attitude state: set orientation_sim=true (spacecraft $(i))."))
        base_shape = n_cmg > 0 ? merge(base_shape, (cmg_angles = zeros(n_cmg),)) : base_shape
        # The battery's stored energy, Wh, only when a battery is mounted.
        base_shape = SimulationModel.has_battery(sc) ? merge(base_shape, (battery_wh = 0.0,)) : base_shape
        # The links' integrated Δv and semimajor-axis change, in a run with interlinks.
        # A checkpoint keeps them under their names before 0.6.0, laser_dv and
        # laser_delta_sma (see _INTERLINK_STATE_NAMES in resume_checkpoint.jl).
        if args.interlink_model !== nothing
            base_shape = merge(base_shape, (interlink_dv = zeros(3), interlink_delta_sma = 0.0))
        end
        # The bits sent and received, only in a run with data links.
        if SimulationModel.has_data_links(args.interlink_model)
            base_shape = merge(base_shape, (data_sent_bits = 0.0, data_received_bits = 0.0))
        end
        # The data a data store holds, and the data produced and lost, in a run with
        # a data store: every spacecraft carries them, as the state needs one shape,
        # and they stay zero for a spacecraft without a store.
        if any(SimulationModel.has_data_store, args.dynamics_model.spacecraft)
            base_shape = merge(base_shape, (data_stored_bits = 0.0, data_produced_bits = 0.0, data_lost_bits = 0.0))
        end
        if SimulationModel.articulated_has_moving_joints(sc)
            tree = SimulationModel.build_articulated_tree(sc; prop_mass=sc.prop_mass)
            base_shape = merge(base_shape, (joint_q = zeros(tree.nq), joint_qd = zeros(tree.nv)))
        end
        if !isempty(sc.attachments)
            base_shape = merge(base_shape, SimulationModel.attachment_state_shape(sc))
        end
        coupling = _robot_arm_coupling(args, i, 0.0; run_start=true)
        coupling === nothing && return base_shape
        return merge(base_shape, SimulationModel.coupled_cloth_robot_arm_state_shape(coupling.plan; relative_positions=!isempty(args.contact_models)))
    end

    # Each ground station's bits received and sent, in a run that counts them.
    state = if SimulationModel.InterLinkModels.has_station_counters(args.interlink_model)
        ComponentVector(sc = sc_shapes,
            gs = [(received_bits = 0.0, sent_bits = 0.0) for _ in args.interlink_model.ground_stations])
    else
        ComponentVector(sc = sc_shapes)
    end

    for i in eachindex(args.dynamics_model.spacecraft)
        spacecraft = args.dynamics_model.spacecraft[i]
        sc_view = state.sc[i]
        ic = spacecraft.initial_condition
        r0, v0 = if ic isa CartesianInitialCondition
            collect(ic.pos), collect(ic.vel)   # assumed J2000 frame
        else
            # Orbit-element initial conditions are propagated directly in J2000.
            r_j2000, v_j2000 = orbitalelemtorv(ic, args.environment_model.planet)
            collect(r_j2000), collect(v_j2000)
        end
        sc_view.pos .= r0
        sc_view.vel .= v0
        sc_view.heat_loads .= 0.0  
        
        if args.mission_configuration.orientation_sim
            sc_view.q .= SimulationModel.project_unit_quaternion(spacecraft.initial_condition.q)
            sc_view.ω .= spacecraft.initial_condition.ang_vel
            if spacecraft.root.rw_assembly.n_wheels > 0
                sc_view.h_wheels .= spacecraft.root.rw_assembly.h_wheels
            end
            cmgs = spacecraft.root.rw_assembly.cmgs
            isempty(cmgs) || (sc_view.cmg_angles .= [[c.gimbal_angle_rad for c in cmgs];
                                                    [g.gimbal_angle_rad for g in spacecraft.root.rw_assembly.cmg_inner]])
        end
        if SimulationModel.has_battery(spacecraft)
            sc_view.battery_wh = SimulationModel.initial_battery_wh(spacecraft)
        end
        if SimulationModel.has_data_store(spacecraft)
            sc_view.data_stored_bits = SimulationModel.data_store(spacecraft).initial_bits
        end
        init_tree = nothing
        if SimulationModel.articulated_has_moving_joints(spacecraft)
            init_tree = SimulationModel.build_articulated_tree(spacecraft; prop_mass=spacecraft.prop_mass)
            sc_view.joint_q .= init_tree.q0
            sc_view.joint_qd .= init_tree.qd0
        end
        if !isempty(spacecraft.attachments)
            SimulationModel.initialize_attachment_state!(sc_view, spacecraft, init_tree)
        end
        coupling = _robot_arm_coupling(args, i, 0.0; run_start=true)
        if coupling !== nothing
            SimulationModel.initialize_coupled_cloth_robot_arm_state!(sc_view, coupling.plan; t_s=coupling.t_s)
        end
    end

    return state
end

# Complete rigid-spacecraft partition for the event-preserving MRI driver.
# Every component owns its whole derivative buffer; fields absent from that
# partition stay zero, including station and interlink accounting states.
function spacecraft_dynamics_mri_slow!(du::AbstractVector, u::AbstractVector, p, t::Float64)
    du, u = state_view(du, p), state_view(u, p)
    fill!(du, 0.0)
    spacecraft_dynamics_slow!(du, u, p, t)
    SimulationModel.SimulationCallbacks._publish_initial_force_outputs!(u, t, p)
    return nothing
end

function spacecraft_dynamics_mri_fast!(du::AbstractVector, u::AbstractVector, p, t::Float64)
    du, u = state_view(du, p), state_view(u, p)
    fill!(du, 0.0)
    spacecraft_dynamics_fast_control!(du, u, p, t)
    _apply_interlink_rhs!(du, u, p, t)
    _apply_power_rhs!(du, u, p, t)
    _apply_data_rhs!(du, u, p, t)
    return nothing
end

"""
    _trial_cartesian_rhs!(du, u, p, t)

Core-owned stage evaluation for coordinate-changing optional solvers. Unlike an
accepted-step atmosphere sample, a nonlinear/finite-difference trial can revisit
one physical time with a different state. Invalidate state-dependent atmosphere
sample stamps before calling the configured full RHS. Time-only planet frames
remain reusable. The optional solver must preflight deterministic model support,
keep discrete controls fixed during a trial, and refresh the RHS at its accepted
state before normal callbacks/output. This service does not authorize stochastic
or history-mutating models and does not override frozen-atmosphere semantics.
"""
function _trial_cartesian_rhs!(du::AbstractVector, u::AbstractVector, p, t::Float64)
    du, u = state_view(du, p), state_view(u, p)
    cb_env = SimulationModel.SimulationCallbacks._callback_env_config(p)
    if cb_env.density_freeze_per_step &&
            !(p.args.environment_model.density_model isa SimulationModel.NoAtmosphereModel)
        throw(ArgumentError("KS trial evaluation requires density_freeze_per_step=false for a state-dependent atmosphere; frozen samples have different semantics."))
    end
    fill!(p.shared_buffers.density_sample_t, NaN)
    fill!(p.shared_buffers.in_atmosphere_sample_t, NaN)
    return spacecraft_dynamics!(du, u, p, t)
end
