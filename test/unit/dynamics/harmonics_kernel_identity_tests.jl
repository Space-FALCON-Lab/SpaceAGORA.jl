# Regression guard for `@simd ivdep` on the flat harmonics batch kernel
# (`_harmonics_flat_batch_kernel!`, src/models/dynamics/effectors/perturbations.jl).
#
# `@simd ivdep` licenses LLVM to vectorise the three per-degree batch loops
# unconditionally instead of only above the batch size LLVM's own alias
# analysis clears on its own -- see the kernel's docstring and
# `git log -1 cd212833aa`. It does not license reassociation: each loop
# iteration writes only its own satellite's slot, so there is no reduction for
# the annotation to reassociate and the kernel's floating-point operations stay
# in the scalar kernel's order regardless of vectorisation. This file pins that
# with two complementary checks `test/unit/simulation/harmonics_batch_parity_tests.jl`
# does not already cover: batch sizes straddling common SIMD lane widths
# (2/4/8 doubles), and a full end-to-end trajectory compared across every RHS
# route (flat, serial, satellite_batch, per_satellite_effector_reduce) rather
# than just the raw kernel call. The per-spacecraft routes read their harmonics
# from the batch kernel or the scalar kernel as the run's timings choose, so
# every route must give the same bits whichever it picks.
module HarmonicsKernelIdentityTests

using Test
using StaticArrays
using LinearAlgebra
using Random
using SpaceAGORA
include(joinpath(@__DIR__, "..", "..", "helpers", "withenv_plan.jl"))
using SpaceAGORA.SimulationModel

const SM_HKI = SpaceAGORA.SimulationModel
const SE_HKI = SpaceAGORA.SimulationEngine
const PERT_HKI = SM_HKI.DynamicEffectors.PerturbationEffectors

const HKI_GRAVITY_FILE = joinpath(
    normpath(joinpath(@__DIR__, "..", "..", "..")),
    "data", "planets", "gravity", "EarthGGM05C.csv",
)

const HKI_LPI = SMatrix{3, 3, Float64, 9}(
    0.9362934, -0.3513767, 0.0,
    0.3513767,  0.9362934, 0.0,
    0.0,        0.0,       1.0,
)

function hki_states(n::Int, seed::Int)
    rng = Random.MersenneTwister(seed)
    states = Vector{Vector{Float64}}(undef, n)
    for i in 1:n
        r = 6.771e6 + 2.0e6 * rand(rng)
        u = 2 * rand(rng) - 1
        lon = 2pi * rand(rng)
        s = sqrt(1 - u^2)
        v = zeros(Float64, 8)
        v[1] = r * s * cos(lon)
        v[2] = r * s * sin(lon)
        v[3] = r * u
        v[5] = 7.5e3
        v[7] = 500.0 + 100 * rand(rng)   # mass
        states[i] = v
    end
    return states
end

function hki_batch_forces(model, states::Vector{Vector{Float64}})
    B = length(states)
    work_items = collect(1:B)
    slots = zeros(Float64, 6, 1, B)
    pool = PERT_HKI._get_harmonics_batch_pool(model, 1, B)
    PERT_HKI._harmonics_flat_batch_kernel!(
        slots, 1, model, states, work_items, 1, B, HKI_LPI, pool[1],
    )
    return slots
end

function hki_scalar_force(model, state::Vector{Float64})
    workspace = PERT_HKI._make_harmonics_scratch_workspace(model)
    pos = SVector{3, Float64}(state[1], state[2], state[3])
    force, _ = PERT_HKI._harmonics_scalar_force_ii(model, workspace, pos, state[7], HKI_LPI)
    return force
end

@testset "the SIMD batch kernel is exact at batch sizes straddling common vector widths" begin
    @test isfile(HKI_GRAVITY_FILE)
    planet = SM_HKI.Earth()
    model = SM_HKI.GravitationalHarmonicsModel(30, 15, HKI_GRAVITY_FILE, planet)
    # 2, 4 and 8 doubles is every lane width AVX2/AVX-512 double-precision
    # vectorisation could pick; one below, at, and one above each is where a
    # SIMD remainder-loop bug would show up first.
    boundary_sizes = sort!(unique(vcat(collect(1:20), [31, 32, 33, 63, 64, 65, 127, 128, 129])))
    for B in boundary_sizes
        states = hki_states(B, 1000 + B)
        slots = hki_batch_forces(model, states)
        for i in eachindex(states)
            expected = hki_scalar_force(model, states[i])
            for k in 1:3
                @test slots[k, 1, i] === expected[k]
            end
        end
    end
end

# A second, independently-shaped field (order-truncated rather than square)
# at the same boundary sizes, since the recursion's column bound depends on
# both L and M.
@testset "the SIMD batch kernel is exact at boundary sizes on an order-truncated field" begin
    planet = SM_HKI.Earth()
    model = SM_HKI.GravitationalHarmonicsModel(50, 6, HKI_GRAVITY_FILE, planet)
    for B in (2, 3, 4, 5, 7, 8, 9, 15, 16, 17, 63, 64, 65)
        states = hki_states(B, 2000 + B)
        slots = hki_batch_forces(model, states)
        for i in eachindex(states)
            expected = hki_scalar_force(model, states[i])
            for k in 1:3
                @test slots[k, 1, i] === expected[k]
            end
        end
    end
end

# The scalar kernel's workspace is a rolling 3-row window: a slot keeps the
# previous call's rows, so stale columns would show up only when one workspace
# serves many positions in turn. Zonal-only (M = 0) moves the zeroed column.
@testset "the scalar kernel is exact on a workspace reused across positions" begin
    planet = SM_HKI.Earth()
    for (L, M) in ((50, 50), (50, 6), (20, 0))
        model = SM_HKI.GravitationalHarmonicsModel(L, M, HKI_GRAVITY_FILE, planet)
        states = hki_states(40, 3000 + L + M)
        slots = hki_batch_forces(model, states)
        workspace = PERT_HKI._make_harmonics_scratch_workspace(model)
        for i in eachindex(states)
            s = states[i]
            force, _ = PERT_HKI._harmonics_scalar_force_ii(
                model, workspace, SVector{3, Float64}(s[1], s[2], s[3]), s[7], HKI_LPI)
            @test all(k -> slots[k, 1, i] === force[k], 1:3)
        end
    end
end

# ── Simulation-level identity: flat (SIMD batch) route vs. per-satellite
# (scalar) route, full trajectory ──────────────────────────────────────────

function hki_spacecraft(planet, id::Int)
    root = Link(root=true, m=500.0, ref_area=12.0)
    ic = InitialCondition(
        ra=planet.Rp_e + 550e3 + 733.0 * id,
        rp=planet.Rp_e + 500e3 + 611.0 * id,
        i=51.6, ω=17.0, Ω=(360.0 * id) / 37, ν=(360.0 * id) / 41,
    )
    return SpacecraftModel(Joint[], [root], root, true, 500.0, 0.0, root.inertia, 0, 0, ic, id)
end

function hki_configuration(planet, n_sats::Int, L::Int, M::Int)
    harmonics = GravitationalHarmonicsModel(L, M, HKI_GRAVITY_FILE, planet)
    return SimulationConfiguration(
        simulation_settings=SimulationSettings(
            results=false, verbose=false, generate_plots=false, normalize=false, save_csv=false
        ),
        mission_configuration=MissionConfiguration(
            mission_type=MissionTime, keplerian=true, number_of_orbits=1,
            mission_time=90.0, orientation_sim=false, num_steps_to_save=12, data_rate=8.0
        ),
        environment_model=EnvironmentModel(
            planet=planet, EI=120.0, density_model=NoAtmosphereModel(),
            thermal_model=MaxwellianHeat(thermal_accomodation_factor=1.0, planet=planet),
            topography=false, wind=false,
            ephemerides_model=SimpleEphemeridesModel(),
        ),
        dynamics_model=DynamicsModel([hki_spacecraft(planet, i) for i in 1:n_sats], (harmonics,)),
        guidance_model=GuidanceModel(guidance_effectors=(), guidance_rates=Float64[]),
        navigation_model=NavigationModel(navigation_effectors=(), navigation_rates=Float64[]),
        control_model=ControlModel(control_effectors=(), control_rates=Float64[]),
        initial_time=InitialTime(year=2020, month=1, day=1, hour=0, minute=0, second=0.0),
        integration_tolerances=IntegrationTolerances(
            reltol_orbit=1e-9, abstol_orbit=1e-9, dt_max_orbit=20.0,
        ),
        solver_config=SolverConfig(solver_mode=:tsit5),
    )
end

hki_bits(v) = reinterpret.(UInt64, Float64.(collect(v)))

function hki_run(args, mode::String)
    fields = [
        SaveField(:pos, (u, t, int) -> [SVector{3, Float64}(sc.pos) for sc in u.sc]; per_satellite=true),
        SaveField(:vel, (u, t, int) -> [SVector{3, Float64}(sc.vel) for sc in u.sc]; per_satellite=true),
    ]
    recorder = TrajectoryRecorder(args; save_fields=fields)
    result = SpaceAGORA.ParallelProfiles.with_forced_plan(; rhs_mode=plan_rhs_mode(mode)) do
        run_simulation(
            args; return_solver_metadata=true, return_solution=true, visualization=false,
            extra_callbacks=(get_trajectory_recorder_callback(recorder),),
        )
    end
    @test result.retcode == "Success"
    return (times=collect(trajectory_times(recorder)), rows=trajectory_save_data(recorder))
end

# Every route against the flat one. 33 spacecraft clears the flat route's
# admission floor and splits over several batches.
function hki_routes_agree(args, n_sats::Int)
    flat = hki_run(args, "flat")
    @test any(row -> norm(row[:pos][1]) > 0.0, flat.rows)   # the constellation moved
    for mode in ("serial", "satellite", "per_satellite")
        other = hki_run(args, mode)
        @test hki_bits(flat.times) == hki_bits(other.times)
        @test length(flat.rows) == length(other.rows)
        @test all(zip(other.rows, flat.rows)) do (a, b)
            all(key -> all(i -> hki_bits(a[key][i]) == hki_bits(b[key][i]), 1:n_sats), keys(a))
        end
    end
end

@testset "a harmonics-only constellation agrees bit for bit on every route" begin
    planet = SM_HKI.Earth()
    for (n_sats, L, M) in ((7, 20, 10), (8, 50, 6), (11, 20, 10), (33, 30, 15))
        hki_routes_agree(hki_configuration(planet, n_sats, L, M), n_sats)
    end
end

# Spacecraft the harmonics model does not cover (a scope) are skipped by the
# batch; they must still get their other gravity, and the covered ones the same
# bits as on the flat route.
@testset "a scoped harmonics model agrees bit for bit on every route" begin
    planet = SM_HKI.Earth()
    args = hki_configuration(planet, 12, 30, 15)
    harmonics = args.dynamics_model.dynamic_effectors[1]
    effectors = (InverseSquaredGravityModel(), scoped(harmonics, BoundSpacecraft((1, 2, 3, 4, 5, 6, 7, 8, 9, 10))))
    scoped_args = SM_HKI.SimConfig._with_configuration(args; dynamics_model=DynamicsModel(args.dynamics_model.spacecraft, effectors))
    hki_routes_agree(scoped_args, 12)
end

# The window in which the per-spacecraft routes read precomputed forces: it
# serves the first harmonics model to the spacecraft in its scope, bit for bit
# what the scalar kernel gives, and no other model or call.
@testset "the harmonics prefill serves only its model, inside its window" begin
    planet = SM_HKI.Earth()
    args = hki_configuration(planet, 12, 30, 15)
    first_model = args.dynamics_model.dynamic_effectors[1]
    second_model = GravitationalHarmonicsModel(12, 6, HKI_GRAVITY_FILE, planet)
    effectors = (scoped(first_model, BoundSpacecraft((1, 2, 3, 4, 5, 6, 7, 8, 9, 10))),
                 scoped(second_model, BoundSpacecraft((11, 12))))
    two = SM_HKI.SimConfig._with_configuration(args; dynamics_model=DynamicsModel(args.dynamics_model.spacecraft, effectors))
    sol = SpaceAGORA.ParallelProfiles.with_forced_plan(; rhs_mode=:serial) do
        run_simulation(two; return_solution=true, visualization=false)
    end
    p, t = sol.prob.p, sol.t[end]
    u = SE_HKI.state_view(copy(sol.u[end]), p)
    p.shared_buffers.current_time[] = t   # the scalar kernel reads the run's current time
    resolved = p.args.dynamics_model.dynamic_effectors
    first_resolved = resolved[findfirst(e -> e isa GravitationalHarmonicsModel && e.L == 30, resolved)]
    second_resolved = resolved[findfirst(e -> e isa GravitationalHarmonicsModel && e.L == 12, resolved)]
    scalar = [SE_HKI._force_torque_without_wrench(first_resolved, u.sc[i], p, i)[1] for i in 1:10]
    @test SE_HKI._prefilled_harmonics_force(first_resolved, p, 1) === nothing   # no window yet
    @test SE_HKI._prefill_harmonics_forces!(p, t, u.sc, resolved, false)
    try
        for i in 1:10
            served = SE_HKI._force_torque_without_wrench(first_resolved, u.sc[i], p, i)[1]
            @test hki_bits(served) == hki_bits(scalar[i])
        end
        @test SE_HKI._prefilled_harmonics_force(second_resolved, p, 11) === nothing
    finally
        SE_HKI._clear_harmonics_prefill!(p)
    end
    @test SE_HKI._prefilled_harmonics_force(first_resolved, p, 1) === nothing
end

# The choice between the batch and the scalar kernel follows the timings of the
# run. Each RHS call is one sample; the clock is injected through the closing
# call's `now_ns`.
function hki_timed_prefill(p, t, u, resolved, use_batch::Bool, cost_ns::Dict{Int, Int})
    sb = p.shared_buffers
    served = SE_HKI._prefill_harmonics_forces!(p, t, u.sc, resolved, use_batch)
    served && SE_HKI._clear_harmonics_prefill!(p)
    if sb.rhs_harmonics_pending[] !== nothing   # a call still being timed
        option = sb.rhs_harmonics_option[]
        @test served == (option > 0)
        SE_HKI._close_harmonics_trial!(p, sb.rhs_harmonics_started_ns[] + UInt64(cost_ns[min(option, 1)]))
    end
    return served
end

function hki_slice_state()
    args = hki_configuration(SM_HKI.Earth(), 10, 20, 10)
    sol = SpaceAGORA.ParallelProfiles.with_forced_plan(; rhs_mode=:serial) do
        run_simulation(args; return_solution=true, visualization=false)
    end
    p, t = sol.prob.p, sol.t[end]
    empty!(p.shared_buffers.rhs_harmonics_trials)
    # The prefill stands aside while the solve's spin-barrier arm is on, and where the solve ended depends on its probing.
    p.shared_buffers.spin_barrier_tuner.on = false
    # A run in progress with a long way to go, so a trial is affordable.
    p.shared_buffers.rhs_harmonics_first_t[] = t - 1.0
    p.shared_buffers.solve_segment_end_time[] = t + 1.0e9
    return p, t, SE_HKI.state_view(copy(sol.u[end]), p), p.args.dynamics_model.dynamic_effectors
end

@testset "the harmonics prefill follows the timings it takes" begin
    p, t, u, resolved = hki_slice_state()
    @test SE_HKI._rhs_batch_workers(p) > 1   # the multi-worker arm, which keeps re-checking
    # Batching must win by the trial's margin; the first call of each option is a warm-up.
    for (cost, expected) in ((Dict(0 => 2_000_000, 1 => 1_000_000), true),
                             (Dict(0 => 1_000_000, 1 => 2_000_000), false),
                             (Dict(0 => 1_000_000, 1 => 1_000_000), false))
        empty!(p.shared_buffers.rhs_harmonics_trials)
        for _ in 1:40
            hki_timed_prefill(p, t, u, resolved, true, cost)
        end
        got = hki_timed_prefill(p, t, u, resolved, true, cost)
        @test got == expected
    end
end

# A slice the run has not seen starts on the verdict of the nearest slice that has
# decided, so a width search that visits many widths does not time every arm at
# each; the verdict is re-checked against the other arms after RECHECK_FIRST_USES.
@testset "a new slice starts on the nearest verdict and re-checks it" begin
    p, t, u, resolved = hki_slice_state()
    @test SE_HKI._rhs_batch_workers(p) > 1   # the multi-worker arm, which keeps re-checking
    fast_batch = Dict(0 => 2_000_000, 1 => 1_000_000)
    slow_batch = Dict(0 => 1_000_000, 1 => 2_000_000)
    for _ in 1:40
        hki_timed_prefill(p, t, u, resolved, true, fast_batch)
    end
    @test hki_timed_prefill(p, t, u, resolved, true, fast_batch)
    # One spacecraft deactivating changes the slice. The batched verdict carries
    # over, with no timing of its own...
    p.is_active[10] = false
    try
        @test hki_timed_prefill(p, t, u, resolved, true, slow_batch)
        @test length(p.shared_buffers.rhs_harmonics_trials) == 2
        @test p.shared_buffers.rhs_harmonics_pending[] === nothing
        # ...until the re-check times both arms and finds batching slower here.
        for _ in 1:100
            hki_timed_prefill(p, t, u, resolved, true, slow_batch)
        end
        @test !hki_timed_prefill(p, t, u, resolved, true, slow_batch)
    finally
        p.is_active[10] = true
    end
    @test hki_timed_prefill(p, t, u, resolved, true, fast_batch)   # the first slice kept its verdict
end

# One loop thread: the arms are two kernels on the same thread, timed once per slice
# with paired passes, and the verdict is never re-checked.
@testset "one loop thread: a paired timing decides once and is never re-checked" begin
    p, t, u, resolved = hki_slice_state()
    for _ in 1:300
        SE_HKI._prefill_harmonics_forces!(p, t, u.sc, resolved, false) && SE_HKI._clear_harmonics_prefill!(p)
    end
    trial = only(values(p.shared_buffers.rhs_harmonics_trials))
    @test trial.decision in (0, 1)
    @test trial.recheck_at == typemax(Int)
    @test p.shared_buffers.rhs_harmonics_pending[] === nothing
end

@testset "the paired timing follows the gap, alternates order and ends" begin
    verdict = SE_HKI._harmonics_pair_verdict
    function passes(scalar_s, batched_s; noise=0.02, seed=1)
        rng = Random.MersenneTwister(seed)
        order = Int[]
        return (option -> (push!(order, option); (option == 0 ? scalar_s : batched_s) * (1 + noise * randn(rng)))), order
    end
    pass, order = passes(2.0e-5, 1.0e-5)
    @test verdict(pass, 1.0e6) == 1
    @test order[3:4] == [0, 1] && order[5:6] == [1, 0]        # after the untimed pair, alternating
    @test verdict(passes(1.0e-5, 2.0e-5)[1], 1.0e6) == 0
    @test verdict(passes(1.0e-5, 1.0e-5)[1], Inf) == 0        # no gap: scalar, and it terminates
    @test verdict(passes(1.0e-5, 0.95e-5; noise=0.001)[1], 1.0e6) == 0   # a clear gap below the margin
    pass, order = passes(1.0e-5, 1.0e-5)
    verdict(pass, 100.0)
    @test length(order) < 20                                  # rounds that cannot repay stop early
end

# Before the run has progressed (the pre-solve plan sweep calls the RHS at one
# time) the scalar loop runs and nothing is timed, so the sweep's timings of the
# routes do not carry the trial's slow arms.
@testset "the harmonics prefill does not time before the run has progressed" begin
    p, t, u, resolved = hki_slice_state()
    p.shared_buffers.rhs_harmonics_first_t[] = t
    for _ in 1:5
        @test !SE_HKI._prefill_harmonics_forces!(p, t, u.sc, resolved, false)
        @test p.shared_buffers.rhs_harmonics_pending[] === nothing
    end
    @test SE_HKI._prefill_harmonics_forces!(p, t + 1.0, u.sc, resolved, false) ||
          p.shared_buffers.rhs_harmonics_pending[] !== nothing
    SE_HKI._clear_harmonics_prefill!(p)
end

# A pool is built when its arm is first handed out, not when the trial is made.
@testset "the harmonics pool is built only for an arm that runs" begin
    p, t, u, resolved = hki_slice_state()
    pools = p.shared_buffers.rhs_harmonics_batch_pool
    pools[] = nothing
    trial = SE_HKI._harmonics_batch_trial(p, 1, 10, 1)
    SpaceAGORA.SimulationModel.ParallelPolicy.decide!(trial, 0)
    @test !SE_HKI._prefill_harmonics_forces!(p, t, u.sc, resolved, false)
    @test pools[] === nothing
    SpaceAGORA.SimulationModel.ParallelPolicy.decide!(trial, 1)
    @test SE_HKI._prefill_harmonics_forces!(p, t, u.sc, resolved, false)
    SE_HKI._clear_harmonics_prefill!(p)
    @test length(pools[]) == 1
end

# A trial ends once what its losing arms cost exceeds what its best arm could
# still save over the calls left, judged only when every arm has samples.
@testset "the harmonics trial ends when it cannot repay what it spends" begin
    PP = SpaceAGORA.SimulationModel.ParallelPolicy
    unaffordable = SE_HKI._harmonics_trial_unaffordable
    function sampled(costs...)   # one sample set per option, 4 samples each
        trial = PP.TimedChoice([0, 1, 2]; samples=5, warmup=0)   # any three options
        for (option, c) in zip(trial.options, costs), _ in 1:4
            PP.record!(trial, option, c)
        end
        return trial
    end
    faster = sampled(2.0e-3, 1.0e-3, 3.0e-3)      # best arm saves 1 ms per call
    @test !unaffordable(faster, 0.5, 1000.0)      # 1 s still to gain, 0.5 s spent
    @test unaffordable(faster, 2.0, 1000.0)       # 1 s to gain, 2 s spent
    @test unaffordable(faster, 0.001, 0.0)        # no calls left
    @test unaffordable(sampled(1.0e-3, 2.0e-3, 3.0e-3), 0.001, 1.0e9)   # nothing beats the default
    unfinished = PP.TimedChoice([0, 1, 2]; samples=5, warmup=0)
    PP.record!(unfinished, 0, 1.0e-3)
    @test !unaffordable(unfinished, 1.0e9, 0.0)   # an arm with no samples: not yet judged
    # End to end: a trial whose arm only loses ends early on the samples it has.
    p, t, u, resolved = hki_slice_state()
    p.shared_buffers.solve_segment_end_time[] = t + 1.0   # one second of mission left
    p.shared_buffers.rhs_harmonics_first_t[] = t - 1.0     # at one call so far, one more to go
    slow_batch = Dict(0 => 1_000_000, 1 => 5_000_000)
    for _ in 1:12
        hki_timed_prefill(p, t, u, resolved, true, slow_batch)
    end
    trial = only(values(p.shared_buffers.rhs_harmonics_trials))
    @test trial.decision == 0 || trial.quota < 5
end

# The arms are the scalar loop and the batch kernel on one worker per loop
# thread (at most one per covered spacecraft).
@testset "the harmonics trial times the scalar loop against one batch per thread" begin
    options = SE_HKI._harmonics_worker_options
    @test options(1) == [0, 1]
    @test options(12) == [0, 12]
    p, t, u, resolved = hki_slice_state()
    @test SE_HKI._harmonics_batch_trial(p, 1, 10, 64).options == [0, 10]   # at most one worker per spacecraft
    @test SE_HKI._harmonics_batch_trial(p, 1, 10, 4).options == [0, 4]
end

# The choice moves no result: the batch and the scalar kernel give the same bits,
# so the forces served under either forced choice equal the scalar kernel's.
@testset "forced batched and forced scalar serve the same bits" begin
    p, t, u, resolved = hki_slice_state()
    p.shared_buffers.current_time[] = t
    model = resolved[findfirst(e -> e isa GravitationalHarmonicsModel, resolved)]
    scalar = [SE_HKI._force_torque_without_wrench(model, u.sc[i], p, i)[1] for i in 1:10]
    for option in (0, 1), use_batch in (false, true)
        empty!(p.shared_buffers.rhs_harmonics_trials)
        trial = SE_HKI._harmonics_batch_trial(p, 1, 10, use_batch ? SE_HKI._rhs_batch_workers(p) : 1)
        SpaceAGORA.SimulationModel.ParallelPolicy.decide!(trial, option)
        @test SE_HKI._prefill_harmonics_forces!(p, t, u.sc, resolved, use_batch) == (option > 0)
        try
            for i in 1:10
                served = SE_HKI._force_torque_without_wrench(model, u.sc[i], p, i)[1]
                @test hki_bits(served) == hki_bits(scalar[i])
            end
        finally
            SE_HKI._clear_harmonics_prefill!(p)
        end
    end
end

# Per-spacecraft heap allocation in the RHS shows up as GC time that grows with
# the constellation: force/torque accumulators escaping to the heap, or a
# closure making dynamic calls, cost bytes per spacecraft per call. A fixed
# per-call cost is allowed here; bytes that grow with N are not.
const _HKI_ALLOC_CHECKS = Base.JLOptions().code_coverage == 0

function hki_rhs_bytes(n_sats::Int, mode::String)
    args = hki_configuration(SM_HKI.Earth(), n_sats, 50, 50)
    return SpaceAGORA.ParallelProfiles.with_forced_plan(; rhs_mode=plan_rhs_mode(mode)) do
        sol = run_simulation(args; return_solution=true, visualization=false)
        p, u, t = sol.prob.p, copy(sol.u[end]), sol.t[end]
        du = zero(u)
        SE_HKI.spacecraft_dynamics!(du, u, p, t)
        SE_HKI.spacecraft_dynamics!(du, u, p, t)
        minimum(@allocated(SE_HKI.spacecraft_dynamics!(du, u, p, t)) for _ in 1:5)
    end
end

@testset "RHS allocation does not grow with the number of spacecraft" begin
    for mode in ("flat", "satellite", "serial", "per_satellite")
        small = hki_rhs_bytes(33, mode)
        large = hki_rhs_bytes(66, mode)
        @info "RHS bytes per call" mode small large
        # The satellite route sometimes makes one fixed 576-byte allocation
        # per call and sometimes none, at 33 and at 66 spacecraft alike, so a
        # strict `large <= small` flakes. The slack is below 33 extra
        # spacecraft times the 64 bytes of an escaped force/torque pair.
        @test large <= small + 1024 skip=!_HKI_ALLOC_CHECKS
    end
end

# The flat route asks these of the effector tuple on every RHS call; a loop over
# a heterogeneous tuple boxes each effector, so they must stay free of allocation.
@testset "the flat route's effector queries do not allocate" begin
    effectors = (GravitationalHarmonicsModel(8, 8, HKI_GRAVITY_FILE, SM_HKI.Earth()), AerodynamicCoefficientfM())
    for query in (SE_HKI._has_any_batchable_effector, SE_HKI._count_non_batchable_effectors,
                  SE_HKI._has_any_harmonics_effector, SE_HKI._count_flat_queue_only_effectors,
                  SE_HKI._count_aero_prepass_effectors, SE_HKI._has_any_aero_prepass_effector)
        query(effectors)
        @test (@allocated query(effectors)) == 0 skip=!_HKI_ALLOC_CHECKS
    end
end

# This file calls the RHS outside a solve, which leaves thread pools in the
# global scope (helpers/global_pools.jl).
include(joinpath(@__DIR__, "..", "..", "helpers", "global_pools.jl"))
release_global_pools!()

end # module HarmonicsKernelIdentityTests
