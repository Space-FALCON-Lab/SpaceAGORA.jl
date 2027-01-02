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
# from the batch kernel once each worker's batch fills a vector, and from the
# scalar kernel below that, so the sizes below straddle that floor too.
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

# Every route against the flat one. 7 spacecraft is below the batch floor of the
# per-spacecraft routes on an 8-lane target (they stay scalar), 8 and 11 are one batch, and 33 clears
# the flat route's admission floor and splits over several batches.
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
    # The scalar path publishes nothing, and the per-spacecraft lookup stops at
    # that check rather than computing `objectid` for every spacecraft.
    published() = SE_HKI._harmonics_prefill_published(p.shared_buffers.rhs_harmonics_prefill[][1])
    @test !published()
    @test SE_HKI._prefilled_harmonics_force(first_resolved, p, 1) === nothing   # no window yet
    @test SE_HKI._prefill_harmonics_forces!(p, t, u.sc, resolved, false)
    @test published()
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
    @test !published()
    # A prefill that would be split over several workers is not taken: the loop
    # keeps the scalar kernel and nothing is published.
    if SE_HKI._rhs_batch_workers(p) > 1
        @test !SE_HKI._prefill_harmonics_forces!(p, t, u.sc, resolved, true)
        @test !published()
    end
end

# A throw after the prefill is published must not leave it published: the next
# call would read this call's forces. The throw is injected in the loop (a
# spacecraft marked as externally propagated whose runtime does not exist), after
# the prefill has run. The window between the prefills and the `try` (the
# interlink pass) cannot be reached without an interlink model; the dispatch now
# has no statement there.
@testset "a throw inside the RHS leaves no harmonics prefill published" begin
    planet = SM_HKI.Earth()
    args = hki_configuration(planet, 12, 30, 15)
    sol = SpaceAGORA.ParallelProfiles.with_forced_plan(; rhs_mode=:serial) do
        run_simulation(args; return_solution=true, visualization=false)
    end
    p, t = sol.prob.p, sol.t[end]
    u = SE_HKI.state_view(copy(sol.u[end]), p)
    du = SE_HKI.state_view(zero(copy(sol.u[end])), p)
    published() = SE_HKI._harmonics_prefill_published(p.shared_buffers.rhs_harmonics_prefill[][1])
    buffers = p.shared_buffers
    @test !published()
    buffers.external_present[] = true
    buffers.external_owner[12] = 1          # the last spacecraft, so the others have been served first
    try
        SpaceAGORA.ParallelProfiles.with_forced_plan(; rhs_mode=:serial) do
            @test_throws BoundsError SE_HKI._spacecraft_dynamics_dispatch!(du, u, p, t)
        end
    finally
        buffers.external_present[] = false
        buffers.external_owner[12] = 0
    end
    @test !published()
end

# The loop finds a prefilled force by model identity, so one model object listed
# twice (with different scopes) is left to the scalar loop.
@testset "a harmonics model listed twice is not prefilled" begin
    planet = SM_HKI.Earth()
    args = hki_configuration(planet, 12, 30, 15)
    model = args.dynamics_model.dynamic_effectors[1]
    effectors = (scoped(model, BoundSpacecraft((1, 2, 3, 4, 5, 6, 7, 8, 9))),
                 scoped(model, BoundSpacecraft((10, 11, 12))))
    twice = SM_HKI.SimConfig._with_configuration(args; dynamics_model=DynamicsModel(args.dynamics_model.spacecraft, effectors))
    sol = SpaceAGORA.ParallelProfiles.with_forced_plan(; rhs_mode=:serial) do
        run_simulation(twice; return_solution=true, visualization=false)
    end
    p, t = sol.prob.p, sol.t[end]
    u = SE_HKI.state_view(copy(sol.u[end]), p)
    resolved = p.args.dynamics_model.dynamic_effectors
    @test count(e -> e isa GravitationalHarmonicsModel, resolved) == 2
    @test resolved[1] === resolved[2]               # the premise: one object, two scopes
    @test !SE_HKI._prefill_harmonics_forces!(p, t, u.sc, resolved, false)
    @test !SE_HKI._harmonics_prefill_published(p.shared_buffers.rhs_harmonics_prefill[][1])
end

# One batch is taken only when a single worker does the whole prefill and the
# spacecraft fill a vector of the host's width; a prefill split over several
# workers is not taken. No timing and no CPU-specific constant.
@testset "the harmonics prefill is taken for one worker with a full vector" begin
    workers = SE_HKI._harmonics_prefill_workers
    @test workers(7, 1, 8) == 0                  # under one 8-lane vector
    @test workers(8, 1, 8) == 1
    @test workers(64, 1, 8) == 1                 # a serial loop batches however many spacecraft
    @test workers(8, 12, 8) == 0                 # 12 threads, one spacecraft each
    @test workers(95, 12, 8) == 0                # several workers: scalar, even at slice 8
    @test workers(449, 64, 8) == 0
    @test workers(36, 12, 4) == 0
    @test workers(3, 4, 4) == 0
    @test workers(4, 1, 4) == 1 && workers(3, 1, 4) == 0   # 4-lane target
    @test workers(0, 4, 8) == 0 && workers(0, 1, 8) == 0
    width = SE_HKI._float64_simd_width()
    @test width in (4, 8)
    @test SE_HKI._float64_simd_width() == width   # cached
    SE_HKI._FLOAT64_SIMD_WIDTH[] = 0              # what the precompile reset leaves
    @test SE_HKI._float64_simd_width() == width
    @test workers(width, 1) == 1
end

# Width from CPU features: avx512f 8, avx2 4, anything else 8 (too wide only
# delays batching), including a lookup that fails.
@testset "the vector width comes from CPU features and falls back to 8" begin
    from = SE_HKI._simd_width_from
    @test from(name -> name in (:JL_X86_avx512f, :JL_X86_avx2)) == 8
    @test from(name -> name == :JL_X86_avx2) == 4
    @test from(name -> false) == 8
    @test from(name -> error("lookup failed")) == 8
    @test from(name -> name == :JL_X86_avx512f ? error("lookup failed") : true) == 8
end

# The private Base lookup the width relies on; if a Julia version moves it, this
# fails here instead of the width silently falling back to 8.
@testset "the private CPUID lookup exists on x86" begin
    if Sys.ARCH in (:x86_64, :i686)
        C = Base.BinaryPlatforms.CPUID
        @test isdefined(C, :test_cpu_feature)
        @test isdefined(C, :JL_X86_avx512f) && isdefined(C, :JL_X86_avx2)
        @test SE_HKI._cpuid_has_feature(:JL_X86_avx2) isa Bool
        @test SE_HKI._float64_simd_width() == (SE_HKI._cpuid_has_feature(:JL_X86_avx512f) ? 8 :
                                               SE_HKI._cpuid_has_feature(:JL_X86_avx2) ? 4 : 8)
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

# The workspace maps and the prefill window tell models apart by a cheap key.
@testset "Harmonics models get their own workspaces under a cheap key" begin
    planet = SM_HKI.Earth()
    model_a = GravitationalHarmonicsModel(8, 8, HKI_GRAVITY_FILE, planet)
    model_b = GravitationalHarmonicsModel(10, 6, HKI_GRAVITY_FILE, planet)
    model_c = GravitationalHarmonicsModel(8, 8, HKI_GRAVITY_FILE, planet; gm_m3s2=model_a.gm_m3s2 * 1.001)
    @test GravitationalHarmonicsModel(8, 8, HKI_GRAVITY_FILE, planet) === model_a
    keys = [PERT_HKI._harmonics_model_key(m) for m in (model_a, model_b, model_c)]
    @test length(unique(keys)) == 3
    @test PERT_HKI._harmonics_model_key(model_a) == keys[1]
    @test (@allocated PERT_HKI._harmonics_model_key(model_a)) == 0 skip=!_HKI_ALLOC_CHECKS

    p = SM_HKI.ODEParams(n_sats=1, args=hki_configuration(planet, 1, 8, 8))
    workspace(m) = PERT_HKI._harmonics_workspace_for_sat!(m, p, 1)
    @test workspace(model_a) === workspace(model_a)
    @test workspace(model_a) !== workspace(model_b)
    @test workspace(model_a) !== workspace(model_c)
    @test length(workspace(model_b).diag) == model_b.L + 4
end

# This file calls the RHS outside a solve, which leaves thread pools in the
# global scope (helpers/global_pools.jl).
include(joinpath(@__DIR__, "..", "..", "helpers", "global_pools.jl"))
release_global_pools!()

end # module HarmonicsKernelIdentityTests
