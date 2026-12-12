# Native probe: requires GRAM (Earth, Mars). Standalone, from the repository root
# (workers resolve the relative SPICE path from the coordinator's cwd):
#   julia --project=. -t 2 test/probes/gram_process_route_probes.jl
#
# The GRAM process route puts native GRAM in worker processes so the coordinator
# does not call it. These probes run short constellation solves on that route and
# check the two things that matter: the coordinator made no GRAM call of its own
# (its `gram_density` lock was never taken), and the final state equals the
# serial route's bit for bit. Each case is one of the ways the coordinator used
# to keep the queries: the :satellite_batch RHS route, the heat-rate re-query on
# the flat route, the per-step density callback (run by both), and a Mars worker that could
# not build GRAM because only Earth's kernels were furnished.
module GRAMProcessRouteProbes
using Test, SpaceAGORA
if Base.find_package("GRAMSuite") === nothing
    pushfirst!(LOAD_PATH, joinpath(dirname(dirname(pathof(SpaceAGORA))), "data", "GRAMSuite.jl"))
end
import GRAMSuite
using StaticArrays

const SM = SpaceAGORA.SimulationModel
const EM = SM.EnvironmentModels
const CB = SM.SimulationCallbacks
const PP = SpaceAGORA.ParallelProcess
const RS = SpaceAGORA.RuntimeServices

const WD_SPICE_PATH = joinpath(get(ENV, "GRAM_ROOT", joinpath(dirname(dirname(pathof(SpaceAGORA))),
    "data", "GRAMSuite.jl", "GRAM Suite 2.0")), "SPICE")
include(joinpath(@__DIR__, "..", "helpers", "gram_wind_determinism_case.jl"))

const START = SM.InitialTime(year=2020, month=1, day=1, hour=0, minute=0, second=0.0)
const MARS_START = SM.InitialTime(year=2001, month=11, day=6, hour=19, minute=0, second=32.0)

# Nominal-density GRAM with no perturbation, so the serial and process routes
# are comparable: a perturbation walk would differ with the query order.
gram_model(planet; start=START) = EM.GRAMAtmosphereModel(planet_name=planet,
    initial_time=start, gram_perturbation_scales=(0.0, 0.0, 0.0, 0.0))

const ROUTE_ENV = ("SPACEAGORA_GRAM_PROCESS_POOL_WORKERS" => "2",
                   "SPACEAGORA_GRAM_ISOLATED_POOL" => "off",
                   "SPACEAGORA_GRAM_STATIC_GRID" => "0",
                   "SPACEAGORA_GRAM_OFFLINE_SURROGATE" => "off",
                   # Native GRAM freezes per step by default, which leaves the RHS
                   # prefill nothing to route; the freeze case sets it back on.
                   "SPACEAGORA_DENSITY_FREEZE_PER_STEP" => "off",
                   "SPACEAGORA_OUTER_PARALLEL_ACTIVE" => nothing)

# Final state and the number of times the coordinator took the native GRAM lock.
function solve(args; pool::Bool, rhs_mode::String, extra=())
    env = ("SPACEAGORA_GRAM_PROCESS_POOL" => pool ? "on" : "off",
           "SPACEAGORA_RHS_EXECUTION_MODE" => rhs_mode, ROUTE_ENV..., extra...)
    withenv(env...) do
        RS.reset_native_lock_stats!()
        sol = SpaceAGORA.run_simulation(args; isolate_state=false, return_solution=true)
        calls = RS.native_lock_stats_snapshot().sites.gram_density.acquisitions
        return (t=copy(sol.t), u=collect(sol.u[end]), calls=calls)
    end
end

function compare_routes(make_args; rhs_mode, extra=())
    serial = solve(make_args(); pool=false, rhs_mode, extra)
    process = solve(make_args(); pool=true, rhs_mode, extra)
    return serial, process
end

function check_offloaded(serial, process)
    @test serial.calls > 0                  # the serial route does call GRAM here
    @test process.calls == 0                # the process route leaves none to the coordinator
    @test process.t == serial.t
    @test process.u == serial.u
    @test all(isfinite, process.u)
end

earth_args() = wind_case_args(gram_model("earth"); n=3, mission_time=60.0, wind=false)

@testset "GRAM process route" begin
    @test isempty(PP.density_process_pool().workers)
    # Furnishing the Mars system kernels shifts the coordinator's Earth
    # ephemeris by about 1e-10 relative, which the Earth-only workers never see;
    # the bit-for-bit comparison below would then fail on a numerical difference
    # that has nothing to do with the route.
    @test !any(path -> basename(path) in ("mar097_GRAM.bsp", "mar097.bsp"),
               SM.Planets._FURNISHED_KERNELS)
    SpaceAGORA.TelemetryVerification._planet_from_name("earth")
    try
        # Under the default `auto` a short run never earns the pool's startup, so
        # no worker starts, whatever the in-process trial decides.
        @testset "auto starts no pool for a short run" begin
            auto = ("SPACEAGORA_GRAM_PROCESS_POOL" => "auto", "SPACEAGORA_GRAM_ISOLATED_POOL" => "auto")
            solve(earth_args(); pool=false, rhs_mode="flat", extra=auto)
            @test isempty(PP.density_process_pool().workers)
            @test isempty(CB._GRAM_PROCESS_STARTS)
        end

        # The RHS router moves constellations to :satellite_batch, which used to
        # query GRAM inside each satellite's RHS on the coordinator.
        @testset ":satellite_batch route" begin
            check_offloaded(compare_routes(earth_args; rhs_mode="satellite")...)
        end

        # The flat route prefilled the atmosphere but cleared the prefill before
        # the assembly, whose heat rates then queried GRAM again per satellite.
        # Both routes also run the density callback every step (a spacecraft with
        # links always gets one), so a callback not wired to the pool leaves
        # coordinator calls here too.
        @testset "flat route, heat-rate re-query" begin
            check_offloaded(compare_routes(earth_args; rhs_mode="flat")...)
        end

        # Under the per-step freeze the RHS reads the callback's accepted-step
        # sample. The RHS prefill used to refresh the buffers through the pool at
        # every stage, replacing it, and the step sequence diverged from serial.
        @testset "per-step freeze keeps the callback's sample" begin
            freeze = ("SPACEAGORA_DENSITY_FREEZE_PER_STEP" => "on",)
            for mode in ("satellite", "flat")
                check_offloaded(compare_routes(earth_args; rhs_mode=mode, extra=freeze)...)
            end
        end

        # A worker furnishes Earth's kernels only, and GRAM's ephemeris injection
        # needs the run's planet: Mars workers failed to build with
        # "Insufficient ephemeris data ... 499 (MARS)".
        @testset "Mars worker builds GRAM" begin
            SM.Mars("", WD_SPICE_PATH)
            model = gram_model("mars"; start=MARS_START)
            n = 4
            hs = [150e3 + 5e3i for i in 1:n]
            lats, lons, times = fill(0.1, n), [0.2i for i in 1:n], fill(10.0, n)
            rhos, Ts = fill(-1.0, n), fill(-2.0, n)
            winds = fill(SVector{3,Float64}(-3.0, -3.0, -3.0), n)
            p = (args=(environment_model=(planet=SM.Mars(),),),)
            withenv(ROUTE_ENV..., "SPACEAGORA_GRAM_PROCESS_POOL" => "on",
                    "SPACEAGORA_GRAM_PROCESS_POOL_WORKERS" => "1") do
                @test CB._gram_process_pool_batch_eval!(rhos, Ts, winds, model,
                    hs, lats, lons, times, false, p)
            end
            @test all(>(0.0), rhos)
            reference = [PP._DENSITY_SERVICE_EVAL_FN[](model, hs[i], lats[i], lons[i],
                times[i], false, p.args.environment_model.planet.T_ref) for i in 1:n]
            @test rhos == first.(reference)
        end
    finally
        PP.shutdown_density_workers!()
    end
end
end
