# Two or more gravitational-harmonics models on one run. The flat route batches
# harmonics in a pre-pass and the queue skips them, so every harmonics model has
# to get its own pass there; a model left out contributes no force at all (an
# 8-spacecraft H8 + H20 pair drifted 2.6 km from the serial route in 600 s).
# Each setup below must give bit-identical states on every right-hand-side route,
# at every width, and must also match the model's own force evaluated directly,
# so a mistake shared by all routes would show.
module MultiHarmonicsRouteTests

using Test
using LinearAlgebra
using StaticArrays
using SpaceAGORA

include(joinpath(@__DIR__, "..", "..", "helpers", "withenv_plan.jl"))
const SM_MH = SpaceAGORA.SimulationModel
const SE_MH = SpaceAGORA.SimulationEngine
const PERT_MH = SM_MH.DynamicEffectors.PerturbationEffectors
const PP_MH = SM_MH.ParallelPolicy

const MH_GRAVITY_FILE = joinpath(
    normpath(joinpath(@__DIR__, "..", "..", "..")), "data", "planets", "gravity", "EarthGGM05C.csv")
const MH_SATS = 8
const MH_PLANET = SM_MH.Earth()
const MH_TIME = InitialTime(year=2020, month=1, day=1, hour=0, minute=0, second=0.0)

# A queue-only effector (no batch pre-pass), so a harmonics pair can straddle it.
# It declares per-spacecraft concurrency, without which the flat route is refused.
struct MHPush <: SpaceAGORA.AbstractForceTorqueModel
    newtons::Float64
end
SM_MH.SimulationCallbacks.concurrency(::MHPush) = SM_MH.SimulationCallbacks.PerSpacecraft()
SpaceAGORA.wrench(m::MHPush, x::StateSample, env::EnvironmentSample, t::Float64) =
    (m.newtons * normalize(x.vel_ii), SVector(0.0, 0.0, 0.0))

mh_harmonics(L::Int; include_central::Bool=false) =
    GravitationalHarmonicsModel(L, L, MH_GRAVITY_FILE, MH_PLANET; include_central=include_central)

function mh_spacecraft(id::Int)
    root = Link(root=true, m=500.0, ref_area=12.0)
    ic = InitialCondition(
        ra=MH_PLANET.Rp_e + 550e3 + 733.0 * id, rp=MH_PLANET.Rp_e + 500e3 + 611.0 * id,
        i=51.6, ω=17.0, Ω=(360.0 * id) / 37, ν=(360.0 * id) / 41,
    )
    return SpacecraftModel(Joint[], [root], root, true, 500.0, 0.0, root.inertia, 0, 0, ic, id)
end

function mh_configuration(effectors; mission_time::Float64=120.0)
    return SimulationConfiguration(
        simulation_settings=SimulationSettings(
            results=false, verbose=false, generate_plots=false, normalize=false, save_csv=false),
        mission_configuration=MissionConfiguration(
            mission_type=MissionTime, keplerian=true, number_of_orbits=1,
            mission_time=mission_time, orientation_sim=false, num_steps_to_save=12, data_rate=8.0),
        environment_model=EnvironmentModel(
            planet=MH_PLANET, EI=120.0, density_model=NoAtmosphereModel(),
            thermal_model=MaxwellianHeat(thermal_accomodation_factor=1.0, planet=MH_PLANET),
            topography=false, wind=false, ephemerides_model=SimpleEphemeridesModel()),
        dynamics_model=DynamicsModel([mh_spacecraft(i) for i in 1:MH_SATS], effectors),
        guidance_model=GuidanceModel(guidance_effectors=(), guidance_rates=Float64[]),
        navigation_model=NavigationModel(navigation_effectors=(), navigation_rates=Float64[]),
        control_model=ControlModel(control_effectors=(), control_rates=Float64[]),
        initial_time=MH_TIME,
        integration_tolerances=IntegrationTolerances(reltol_orbit=1e-9, abstol_orbit=1e-9, dt_max_orbit=20.0),
        solver_config=SolverConfig(solver_mode=:tsit5),
    )
end

# Each setup is a function so every run builds fresh models (they hold scratch state).
const MH_SETUPS = Dict(
    "same spacecraft pair" => () -> (mh_harmonics(8; include_central=true), mh_harmonics(20)),
    "scoped split" => () -> (
        scoped(mh_harmonics(20; include_central=true), BoundSpacecraft((1, 2, 3, 4))),
        scoped(mh_harmonics(8; include_central=true), BoundSpacecraft((5, 6, 7, 8)))),
    "queue effector between" => () -> (mh_harmonics(8; include_central=true), MHPush(1.0e-3), mh_harmonics(20)),
    "three harmonics, one scoped" => () -> (
        mh_harmonics(8; include_central=true), mh_harmonics(12),
        scoped(mh_harmonics(20), BoundSpacecraft((2, 3, 6)))),
)

# The forced plan the right-hand side actually resolves to; a forced route that
# silently fell back (flat at width 1 does) would make the comparison vacuous.
function mh_params(args)
    p = SM_MH.ODEParams(n_sats=MH_SATS, args=args)
    p.is_active .= true
    p.shared_buffers.rhs_env_config[] = SE_MH._snapshot_rhs_plan_env_config()
    return p
end

# The plan the right-hand side actually resolves to under a forced plan; a forced
# route that silently fell back (flat at width 1 does) would make the comparison
# vacuous.
function mh_plan(args, mode, width)
    resolved = SE_MH._resolve_effector_scopes(args)
    return SpaceAGORA.ParallelProfiles.with_forced_plan(rhs_mode=mode, rhs_width=width, trial=false) do
        SE_MH._rhs_execution_plan(
            resolved, mh_params(resolved), resolved.dynamics_model.dynamic_effectors, MH_SATS)
    end
end

function mh_final_state(args, mode, width)
    sol = SpaceAGORA.ParallelProfiles.with_forced_plan(rhs_mode=mode, rhs_width=width, trial=false) do
        run_simulation(args; return_solution=true, visualization=false)
    end
    return collect(sol.u[end])
end

const MH_ROUTES = (
    (:serial, 1), (:satellite_batch, 2), (:per_satellite_effector_reduce, 2),
    (:flat_constellation_effector_queue, 2), (:flat_constellation_effector_queue, 4),
)

@testset "two harmonics models: every route matches the serial route bit for bit" begin
    Threads.nthreads() >= 4 || @info "fewer than 4 threads: the threaded routes run at reduced width"
    for (name, make) in MH_SETUPS
        @testset "$name" begin
            args = mh_configuration(make())
            serial = mh_final_state(args, :serial, 1)
            # Not at rest: a pair that produced no motion would agree on every route.
            @test norm(serial) > 0.0
            for (mode, width) in MH_ROUTES
                plan = mh_plan(args, mode, width)
                @test plan.mode == mode
                @test mh_final_state(args, mode, width) == serial
            end
        end
    end
end

@testset "a second harmonics model changes the trajectory" begin
    # Guards the comparison above against passing because both models were ignored.
    one = mh_final_state(mh_configuration((mh_harmonics(8; include_central=true),)), :serial, 1)
    two = mh_final_state(mh_configuration(MH_SETUPS["same spacecraft pair"]()), :serial, 1)
    @test maximum(abs, one .- two) > 1.0e-6
end

@testset "the right-hand side equals each model's own force, summed" begin
    for (name, make) in MH_SETUPS, (mode, width) in ((:serial, 1), (:flat_constellation_effector_queue, 4))
        args = SE_MH._resolve_effector_scopes(mh_configuration(make()))
        effectors = args.dynamics_model.dynamic_effectors
        u = SE_MH.build_initial_conditions(args)
        du = zero(u)
        p = mh_params(args)
        SpaceAGORA.ParallelProfiles.with_forced_plan(rhs_mode=mode, rhs_width=width, trial=false) do
            SE_MH.spacecraft_dynamics!(du, u, p, 0.0)
        end
        scopes = SE_MH._effector_scopes(p)
        chunk = length(u) ÷ MH_SATS
        for sat in 1:MH_SATS
            base = (sat - 1) * chunk
            pos = SVector{3, Float64}(u[base + 1], u[base + 2], u[base + 3])
            vel = SVector{3, Float64}(u[base + 4], u[base + 5], u[base + 6])
            force = SVector(0.0, 0.0, 0.0)
            for (idx, effector) in enumerate(effectors)
                SE_MH._effector_applies(scopes, idx, sat) || continue
                if effector isa MHPush
                    force += effector.newtons * normalize(vel)
                else
                    et = p.shared_buffers.et_start[]
                    lpi = PERT_MH._harmonics_lpi_at!(effector, p, et)
                    workspace = PERT_MH._make_harmonics_scratch_workspace(effector)
                    force += PERT_MH._harmonics_scalar_force_ii(effector, workspace, pos, 500.0, lpi)[1]
                end
            end
            acceleration = SVector{3, Float64}(du[base + 4], du[base + 5], du[base + 6])
            @test isapprox(acceleration, force / 500.0; rtol=1e-9, atol=1e-12)
        end
    end
end

@testset "a solve that changes route and width mid-run ends where the serial route does" begin
    Threads.nthreads() >= 4 || return @test_skip "needs julia --threads>=4"
    full = PP_MH.effective_inner_thread_budget()
    args = mh_configuration(MH_SETUPS["queue effector between"](); mission_time=1500.0)
    serial = mh_final_state(args, :serial, 1)
    log = tempname()
    # With the spin barrier off the cycle starts at the first step and reaches every arm.
    sol = withenv("SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER" => "off",
                  "SPACEAGORA_SOLVE_WIDTH_FORCE" => "$full,2/2,3/3,1/1",
                  "SPACEAGORA_SOLVE_WIDTH_LOG" => log) do
        run_simulation(args; return_solution=true, visualization=false)
    end
    @test collect(sol.u[end]) == serial
    # Vacuous unless the cycle visited the flat route.
    routes = sol.prob.p.shared_buffers.solve_width[].routes
    @test any(r -> occursin("flat", string(r)), routes)
    visited = Set(split(row, ",")[end] for row in readlines(log)[2:end])
    @test length(visited) >= 2
end

# Spacecraft that impact or touch down are deactivated one by one, so a scoped
# model can find all of its spacecraft inactive while the others keep flying. Its
# pass must then be skipped without dropping the batchable terms and the finisher
# that ride on it for the spacecraft that are still active.
function mh_rhs(args, mode, width, inactive)
    resolved = SE_MH._resolve_effector_scopes(args)
    u = SE_MH.build_initial_conditions(resolved)
    du = zero(u)
    plan_mode = SpaceAGORA.ParallelProfiles.with_forced_plan(rhs_mode=mode, rhs_width=width, trial=false) do
        p = mh_params(resolved)
        p.is_active[inactive] .= false
        plan = SE_MH._rhs_execution_plan(resolved, p, resolved.dynamics_model.dynamic_effectors, MH_SATS)
        SE_MH.spacecraft_dynamics!(du, u, p, 0.0)
        plan.mode
    end
    return collect(du), plan_mode
end

const MH_EMPTY_SCOPE_SETUPS = Dict(
    "empty model last" => () -> (
        scoped(mh_harmonics(20; include_central=true), BoundSpacecraft((1, 2, 3, 4))),
        scoped(mh_harmonics(8; include_central=true), BoundSpacecraft((5, 6, 7, 8)))),
    "empty model first" => () -> (
        scoped(mh_harmonics(8; include_central=true), BoundSpacecraft((5, 6, 7, 8))),
        scoped(mh_harmonics(20; include_central=true), BoundSpacecraft((1, 2, 3, 4)))),
    "one scoped model with a batchable effector" => () -> (
        InverseSquaredGravityModel(), scoped(mh_harmonics(12), BoundSpacecraft((5, 6, 7, 8)))),
)

@testset "a scoped harmonics model with no active spacecraft: $name" for (name, make) in MH_EMPTY_SCOPE_SETUPS
    args = mh_configuration(make())
    serial, _ = mh_rhs(args, :serial, 1, 5:8)
    @test any(!iszero, serial)
    for width in (2, 4)
        flat, plan_mode = mh_rhs(args, :flat_constellation_effector_queue, width, 5:8)
        @test plan_mode == :flat_constellation_effector_queue
        @test flat == serial
    end
end

@testset "the central GM warning names models that disagree" begin
    gm = mh_harmonics(8; include_central=true).gm_m3s2
    other = GravitationalHarmonicsModel(8, 8, MH_GRAVITY_FILE, MH_PLANET; include_central=true, gm_m3s2=0.99 * gm)
    args = mh_configuration((mh_harmonics(8; include_central=true), other))
    @test_logs (:warn, r"different gm_m3s2") SE_MH._with_central_gravity_gm(args)
    # Agreeing models are silent.
    same = mh_configuration((mh_harmonics(8; include_central=true), mh_harmonics(12; include_central=true)))
    @test_logs SE_MH._with_central_gravity_gm(same)
end

# This file calls the RHS outside a solve, which leaves thread pools in the
# global scope (helpers/global_pools.jl).
include(joinpath(@__DIR__, "..", "..", "helpers", "global_pools.jl"))
release_global_pools!()

end # module MultiHarmonicsRouteTests
