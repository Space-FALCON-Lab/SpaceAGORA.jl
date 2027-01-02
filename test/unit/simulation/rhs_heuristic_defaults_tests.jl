module RhsHeuristicDefaultsTests

# The DEFAULT RHS execution plan for a single-harmonics constellation.
#
# What this pins is the routing width floor measured in
# `docs/architecture/rhs_heuristic_defaults.md`: the heuristic used to size the
# flat route's worker count from `fld(active_sats, 4)` and took it whenever that
# was two or more, where the 4 is the
# harmonics pre-pass's SIMD slice floor and has nothing to do with what a worker
# costs to wake. On the archived TRX50 P1 ladder that default ran 10.6x, 7.7x
# and 2.5x slower than the plan the calibration sweep measured at 64, 256 and
# 1024 spacecraft, and every user who does not enable an adaptive profile paid
# it.
#
# The fix gates the route with a satellites-per-worker floor at the full
# budget; below it the default returns the satellite batch.
#
# The tests below are about the ROUTING DECISION, not about timing: they ask
# which plan `_rhs_execution_plan` returns for a given (active satellites,
# thread budget), which is deterministic and cheap to check.

using Test
using SpaceAGORA
include(joinpath(@__DIR__, "..", "..", "helpers", "withenv_plan.jl"))
using SpaceAGORA.SimulationModel

const SE_RHD = SpaceAGORA.SimulationEngine

const RHD_HARMONICS_FILE = joinpath(
    dirname(dirname(dirname(@__DIR__))), "data", "planets", "gravity", "EarthGGM05C.csv"
)

function rhd_spacecraft(planet, id::Int)
    root = Link(root=true, m=500.0, ref_area=12.0)
    ic = InitialCondition(
        ra = planet.Rp_e + 540e3 + 2e3 * (id - 1),
        rp = planet.Rp_e + 500e3 + 1e3 * (id - 1),
        i = 35.0, ω = 40.0, Ω = 10.0, ν = 120.0 + 12.0 * (id - 1),
    )
    return SpacecraftModel(Joint[], Link[root], root, true, 500.0, 0.0, root.inertia, 0, 0, ic, id)
end

# A single gravitational-harmonics effector is what makes this the
# `single_harmonics_flat` shape. Degree 8 rather than 50: the route decision
# does not read the degree, and the file parse is the expensive part.
function rhd_config(n_sats::Int; aero::Bool=false, effectors=nothing)
    planet = Earth()
    gravity = isfile(RHD_HARMONICS_FILE) ?
        GravitationalHarmonicsModel(8, 8, RHD_HARMONICS_FILE, planet) :
        InverseSquaredJ2GravityModel()
    stack = effectors === nothing ?
        (aero ? (gravity, AerodynamicCoefficientfM()) : (gravity,)) : effectors(gravity, planet)
    return SimulationConfiguration(
        simulation_settings=SimulationSettings(
            results=false, verbose=false, generate_plots=false, normalize=false, save_csv=false
        ),
        mission_configuration=MissionConfiguration(
            mission_type=MissionTime, keplerian=true, number_of_orbits=1,
            mission_time=600.0, orientation_sim=false, num_steps_to_save=10, data_rate=10.0
        ),
        environment_model=EnvironmentModel(
            planet=planet, EI=120.0,
            density_model=aero ? ExponentialAtmosphereModel(planet) : NoAtmosphereModel(),
            ephemerides_model=SimpleEphemeridesModel(),
            thermal_model=MaxwellianHeat(thermal_accomodation_factor=1.0, planet=planet),
            topography=false, wind=false
        ),
        dynamics_model=DynamicsModel([rhd_spacecraft(planet, i) for i in 1:n_sats], stack),
        guidance_model=GuidanceModel(guidance_effectors=(), guidance_rates=Float64[]),
        navigation_model=NavigationModel(navigation_effectors=(), navigation_rates=Float64[]),
        control_model=ControlModel(control_effectors=(), control_rates=Float64[]),
        initial_time=InitialTime(year=2020, month=1, day=1, hour=0, minute=0, second=0.0),
        integration_tolerances=IntegrationTolerances(
            reltol_orbit=1e-9, abstol_orbit=1e-9, dt_max_orbit=20.0
        ),
    )
end

# The route decision as a solve would take it, with everything the harness or a
# leftover profile could otherwise inject cleared.
rhd_env(budget::Int, extra...) = vcat(Pair{String, Union{Nothing, String}}[
    "SPACEAGORA_INNER_THREAD_BUDGET" => string(budget),
    "SPACEAGORA_OUTER_PARALLEL_ACTIVE" => nothing,
    "SPACEAGORA_RHS_EXECUTION_MODE" => nothing,
    "SPACEAGORA_PARALLEL_PROFILE" => nothing,
    "SPACEAGORA_RHS_PLAN_STEP_CACHE" => nothing,
    "SPACEAGORA_HARMONICS_BATCH_ENABLED" => nothing,
    "SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER" => nothing,
    "SPACEAGORA_HARMONICS_BATCH_MIN_SATS_PER_WORKER" => nothing,
    "SPACEAGORA_HARMONICS_FLAT_MIN_SATS_PER_WORKER" => nothing,
    "SPACEAGORA_EFFECTOR_FLAT_MIN_SATS" => nothing,
    "SPACEAGORA_RHS_BATCH_PARALLEL" => nothing,
], collect(Pair{String, Union{Nothing, String}}, extra))

function rhd_plan(n_sats::Int, budget::Int, extra...; aero::Bool=false, effectors=nothing, measured_cost_ns=nothing)
    args = rhd_config(n_sats; aero=aero, effectors=effectors)
    p = SE_RHD.ODEParams(n_sats=n_sats, args=args)
    SE_RHD._initialize_heat_rate_buffers!(p)
    SE_RHD._initialize_harmonics_workspace_buffers!(p)
    SE_RHD._initialize_save_cache_buffers!(p)
    if measured_cost_ns !== nothing
        p.shared_buffers.effector_cost_ns_per_item[] = measured_cost_ns
        p.shared_buffers.effector_cost_samples[] = 1_000_000
    end
    return withenv_plan(rhd_env(budget, extra...)...) do
        SE_RHD._rhs_execution_plan(args, p, args.dynamics_model.dynamic_effectors, n_sats)
    end
end

@testset "single-harmonics default routing width floor" begin
    floor_per_worker = withenv_plan("SPACEAGORA_HARMONICS_FLAT_MIN_SATS_PER_WORKER" => nothing) do
        SE_RHD._rhs_harmonics_flat_min_sats_per_worker()
    end
    # The measured default, not merely "some positive number": a regression that
    # put it back at the pre-pass slice floor of 4 is exactly what this file
    # exists to catch.
    @test floor_per_worker == 64

    # SPACEAGORA_INNER_THREAD_BUDGET is capped at the pool, so the budgets
    # below need that many threads to mean what they say.
    if Threads.nthreads() < 2
        @test_skip "needs julia --threads>=2 to reach a multi-worker route"
        return
    end
    wide = min(8, Threads.nthreads())

    # Below two workers' worth of satellites the default must not open a flat
    # worker team; the satellite batch is the route that costs nothing to
    # dispatch.
    plan_small = rhd_plan(64, wide)
    @test plan_small.mode == :satellite_batch
    @test plan_small.allotment == 1
    @test plan_small.effector_decision.use_threads == false

    # At the floor the flat route is admitted again, at the full width it always
    # had: the floor gates the route, not the width.
    # A budget of 2 keeps the constellation small: the route opens at
    # floor * budget satellites, one below that it does not.
    plan_at = rhd_plan(2 * floor_per_worker, 2)
    @test plan_at.mode == :flat_constellation_effector_queue
    @test plan_at.allotment == 2
    plan_below = rhd_plan(2 * floor_per_worker - 1, 2)
    @test plan_below.mode == :satellite_batch

    # The floor is an override, and a floor of 1 restores the pre-change
    # decision exactly (the width is still the pre-pass slice floor's).
    plan_legacy = rhd_plan(64, wide, "SPACEAGORA_HARMONICS_FLAT_MIN_SATS_PER_WORKER" => "1")
    @test plan_legacy.mode == :flat_constellation_effector_queue
    @test plan_legacy.allotment == min(wide, fld(64, 4))
end

@testset "the width floor leaves the one-thread flat admission alone" begin
    # At a budget of one the flat route spawns no tasks at all -- the pre-pass
    # runs its slice inline -- so it is admitted for the batched coefficient
    # sweep, not for threading, and the width floor has no business gating it.
    # This is the admission `third_body_route_parity_tests.jl` pins for
    # multi-effector pre-pass stacks; the single-harmonics branch has its own.
    plan = rhd_plan(64, 1)
    @test plan.mode == :flat_constellation_effector_queue
    @test plan.allotment == 1
end

@testset "at one thread, harmonics stacks take the flat route from 8 spacecraft" begin
    # The batched coefficient sweep beats the per-satellite scalar kernel from
    # 8 spacecraft at one thread, alone or with the fM aerodynamics pre-pass
    # (see `_rhs_flat_min_sats_at_budget`).
    for aero in (false, true)
        at = rhd_plan(8, 1; aero=aero)
        @test at.mode == :flat_constellation_effector_queue
        @test at.allotment == 1
        @test rhd_plan(7, 1; aero=aero).mode == :satellite_batch
    end
    # A lower floor set by the user still wins.
    @test rhd_plan(4, 1, "SPACEAGORA_EFFECTOR_FLAT_MIN_SATS" => "4").mode == :flat_constellation_effector_queue
end

@testset "an enclosing outer split still collapses the width to one" begin
    plan = rhd_plan(64, max(2, min(8, Threads.nthreads())), "SPACEAGORA_OUTER_PARALLEL_ACTIVE" => "1")
    @test plan.mode == :flat_constellation_effector_queue
    @test plan.allotment == 1
end

@testset "a campaign sample keeps the one-worker flat route when its forces measure cheap" begin
    # The plan is taken again during the solve with the measured cost, and must
    # stay the one calibration timed at the start, when no cost was known.
    if Threads.nthreads() < 2
        @test_skip "needs julia --threads>=2 to reach a budget of two"
    else
        outer = "SPACEAGORA_OUTER_PARALLEL_ACTIVE" => "1"
        for cost in (nothing, 1.0)
            plan = rhd_plan(64, 2, outer; aero=true, measured_cost_ns=cost)
            @test plan.mode == :flat_constellation_effector_queue
            @test plan.allotment == 1
        end
        # Outside a campaign the route may use several workers, so the work gate still applies.
        @test rhd_plan(256, 2; aero=true).mode == :flat_constellation_effector_queue
        @test rhd_plan(256, 2; aero=true, measured_cost_ns=1.0).mode == :satellite_batch
    end
end

@testset "harmonics plus aerodynamics takes the same floor" begin
    # The generic flat branch, reached by a two-effector stack with no batched
    # pre-pass kernel. Measured 2.89x behind the satellite batch at 64
    # spacecraft on 8 threads before the floor.
    if Threads.nthreads() < 2
        # A pre-pass-only stack reaches the generic branch from a budget of
        # two; below that it takes the budget-one admission instead.
        @test_skip "needs julia --threads>=2"
    else
        wide = min(8, Threads.nthreads())
        plan = rhd_plan(64, wide; aero=true)
        @test plan.mode == :satellite_batch
        plan_legacy = rhd_plan(64, wide, "SPACEAGORA_HARMONICS_FLAT_MIN_SATS_PER_WORKER" => "1"; aero=true)
        @test plan_legacy.mode == :flat_constellation_effector_queue
    end
end

@testset "multi-effector stacks take the flat route at budgets 2 and 3" begin
    # A fixed thread-budget floor of 4 used to send every multi-effector stack
    # to the satellite batch at budgets 2 and 3, while budget 1 took the flat
    # route through the pre-pass admission and budget 4 through the generic
    # branch. For a stack whose effectors are all pre-passed that made two
    # threads slower than one on the 4096-spacecraft P6 traces
    # (docs/architecture/rhs_heuristic_defaults.md). Only the work and
    # satellites-per-worker admission checks decide now.
    # The stacks are the P6 traces' own: harmonics + SRP + Sun/Moon n-body, and
    # harmonics + fM aerodynamics in an exponential atmosphere.
    if Threads.nthreads() < 2
        @test_skip "needs julia --threads>=2 to reach a budget of two"
        return
    end
    srp_nbody = (gravity, planet) -> (
        gravity,
        SolarRadiationPressureModel(1.2, 12.0),
        NBodyGravityModel(body_names=("Sun", "Moon"), primary_body_name="Earth", planet=planet),
    )
    # 256 satellites: above the default satellites-per-worker floor (64) at
    # budgets 2 and 3, which the harmonics + aerodynamics stack still has to
    # pass on the generic branch.
    n_sats = 256
    budgets = Threads.nthreads() >= 3 ? (2, 3) : (2,)
    for budget in budgets
        forces = rhd_plan(n_sats, budget; effectors=srp_nbody)
        @test forces.mode === :flat_constellation_effector_queue
        @test forces.allotment == budget
        @test forces.effector_decision.use_threads == false

        aero = rhd_plan(n_sats, budget; aero=true)
        @test aero.mode === :flat_constellation_effector_queue
        @test aero.allotment == budget
        @test aero.effector_decision.use_threads == false
    end

    # The harmonics + aerodynamics stack still passes the satellites-per-worker
    # floor on the generic branch, as it does at budget 4: one satellite below
    # two workers' worth is the satellite batch. Only with the harmonics file:
    # the inverse-square fallback is a batched kernel, which the floor exempts.
    if isfile(RHD_HARMONICS_FILE)
        below = rhd_plan(2 * 64 - 1, 2; aero=true)
        @test below.mode === :satellite_batch
    end
end

# The store key must separate shapes whose verdicts differ. Measured: the 1024
# and 4096 spacecraft trx50 shapes shared the open-ended "257p" bucket and hold
# opposite verdicts, and a verdict measured with density sampled per stage is
# not the verdict for a run that reads one frozen sample per step.
@testset "calibration signature separates sampling mode and large constellations" begin
    function sig(n_active::Int, freeze::String)
        args = rhd_config(4)
        p = SE_RHD.ODEParams(n_sats=4, args=args, is_active=fill(true, n_active))
        withenv_plan("SPACEAGORA_DENSITY_FREEZE_PER_STEP" => freeze) do
            SE_RHD._initialize_runtime_env_config!(p)
        end
        # The run's cached config decides, not the ENV at signature time.
        return withenv_plan("SPACEAGORA_DENSITY_FREEZE_PER_STEP" => nothing) do
            SE_RHD._rhs_calib_signature(p, args.dynamics_model.dynamic_effectors,
                                        args.environment_model.density_model)
        end
    end
    @test sig(1024, "off") != sig(4096, "off")
    @test sig(1024, "off") != sig(1024, "on")
    @test occursin("samp=frozen", sig(64, "on"))
    @test occursin("samp=stage", sig(64, "off"))
    # Shapes at or below 256 keep sharing buckets, so existing stores stay useful.
    @test sig(130, "off") == sig(256, "off")
    @test sig(33, "off") == sig(64, "off")
    @test sig(257, "off") != sig(256, "off")
end

# F4: a swept or cached plan must not replace what the user forced.
@testset "a forced execution mode or the serial profile beats a calibrated plan override" begin
    override = SE_RHD._make_calib_flat_plan(2, :static)
    function plan_with_override(env...)
        args = rhd_config(8)
        p = SE_RHD.ODEParams(n_sats=8, args=args)
        p.shared_buffers.rhs_plan_override[] = override
        return withenv_plan(rhd_env(4, env...)...) do
            SE_RHD._rhs_execution_plan(args, p, args.dynamics_model.dynamic_effectors, 8)
        end
    end
    @test plan_with_override() === override
    @test plan_with_override("SPACEAGORA_RHS_EXECUTION_MODE" => "serial").mode === :serial
    @test plan_with_override("SPACEAGORA_RHS_EXECUTION_MODE" => "satellite_batch").mode === :satellite_batch
    r0 = plan_with_override("SPACEAGORA_PARALLEL_PROFILE" => "R0")
    @test r0 !== override
    @test r0.allotment == 1

    # A sweep under a forced mode would time one plan under every candidate's
    # name, so it must not run at all.
    mktempdir() do dir
        args = rhd_config(8)
        p = SE_RHD.ODEParams(n_sats=8, args=args)
        u = SE_RHD.build_initial_conditions(args)
        withenv_plan(rhd_env(4, "SPACEAGORA_RHS_EXECUTION_MODE" => "satellite_batch",
                        "SPACEAGORA_RHS_CALIBRATE" => "force",
                        "SPACEAGORA_RHS_CALIBRATION_PATH" => joinpath(dir, "store.toml"))...) do
            SE_RHD._calibrate_rhs_plan_if_needed!(p, u, args)
        end
        @test p.shared_buffers.rhs_plan_override[] === nothing
        @test !isfile(joinpath(dir, "store.toml"))
    end
end

end # module
