function _spaceagora_precompile_args(; planet=SimulationModel.Mars(),
        dynamic_effectors=(SimulationModel.InverseSquaredGravityModel(),),
        density_model=SimulationModel.ExponentialAtmosphereModel(planet),
        results=false, results_directory=joinpath(tempdir(), "spaceagora_precompile"))
    SM = SimulationModel
    spacecraft = TelemetryVerification.make_three_body_spacecraft(
        bus_dims=(1.2, 1.1, 0.9),
        panel_dims=(0.01, 0.8, 0.4),
        bus_mass=150.0,
        panel_mass_each=2.0,
        panel_offset_y=0.7,
        ic=SM.InitialCondition(
            ra=planet.Rp_e + 220e3,
            rp=planet.Rp_e + 150e3,
            i=28.0,
            ω=10.0,
            Ω=15.0,
            ν=165.0
        ),
        prop_mass=15.0,
        id=1
    )

    return TelemetryVerification.make_example_config(
        planet=planet,
        spacecraft=spacecraft,
        mission_time=5.0,
        initial_time=SM.InitialTime(year=2024, month=1, day=1, hour=0, minute=0, second=0.0),
        dynamic_effectors=dynamic_effectors,
        density_model=density_model,
        ephemerides_model=SM.SimpleEphemeridesModel(),
        orientation_sim=false,
        keplerian=true,
        EI_km=140.0,
        verbose=false,
        results=results,
        results_directory=results_directory
    )
end

const _SPACEAGORA_PRECOMPILE_ENV = Dict("SPACEAGORA_SAVE_BUNDLE" => "0", "SPACEAGORA_WARN_DEPRECATED_CONFIG" => "0")

function _run_spaceagora_precompile_workload(; workspace::AbstractString=tempdir())
    engine_config = simulation_engine_config_from_env(_SPACEAGORA_PRECOMPILE_ENV)
    # `ODEParams` specialises on planet, density and effector types, and the
    # callback set on `results`, so each combination is its own compilation. After
    # the Mars default: Earth with J2 and no atmosphere (the combination of
    # examples/AGORA_Basic_Quickstart.jl) without and with CSV output. `Earth()`
    # is the plain keyword constructor: it furnishes no SPICE kernel and fills no
    # planet cache (the SPICE-backed one is `Earth("")`), so it leaves nothing for
    # `_reset_furnished_kernels!` to undo. The CSV goes to the workload's tempdir.
    earth = SimulationModel.Earth()
    j2 = (SimulationModel.InverseSquaredJ2GravityModel(),)
    # The workload propagates without aerodynamics on purpose. Silence the
    # density-without-drag diagnostic for it, or every installation prints that
    # warning while precompiling; ordinary runs still warn. The GRAM perturbation
    # mode is cleared too: it needs a native GRAM model and the workload flies an
    # exponential atmosphere, so a mode inherited from the caller's environment
    # (a process-pool worker spawned by a perturbed campaign, which precompiles
    # when it finds no cache for its flags) would fail the whole precompilation.
    withenv("SPACEAGORA_WARN_DENSITY_WITHOUT_AERO" => "0",
            "SPACEAGORA_GRAM_DENSITY_PERTURBATION" => nothing) do
        mktempdir(workspace) do tmp
            cd(tmp) do
                sol = nothing
                for args in (
                    _spaceagora_precompile_args(),
                    _spaceagora_precompile_args(planet=earth, dynamic_effectors=j2,
                        density_model=SimulationModel.NoAtmosphereModel()),
                    _spaceagora_precompile_args(planet=earth, dynamic_effectors=j2,
                        density_model=SimulationModel.NoAtmosphereModel(),
                        results=true, results_directory=tmp),
                )
                    sol = run_simulation(engine_config, args; return_solution=true)
                end
                sol
            end
        end
    end
end

const _PRECOMPILE_SPICE_PATH = joinpath(dirname(@__DIR__), "data", "GRAMSuite.jl", "GRAM Suite 2.0", "SPICE")

# A one-link spacecraft, as most propagation studies fly: the state vector's type
# carries each spacecraft's link count, so the three-link spacecraft above
# compiles nothing a one-link run can reuse.
function _one_link_spacecraft(planet, ra_alt_m, rp_alt_m)
    SM = SimulationModel
    root = SM.Link(root=true, m=500.0, ref_area=12.0)
    ic = SM.InitialCondition(ra=planet.Rp_e + ra_alt_m, rp=planet.Rp_e + rp_alt_m,
                             i=35.0, ω=40.0, Ω=10.0, ν=10.0)
    return SM.SpacecraftModel(SM.Joint[], [root], root, true, root.m, 0.0, root.inertia, 0, 0, ic, 1)
end

function _one_link_config(planet, spacecraft, effectors, density_model; ei_km, dt_max_orbit)
    SM = SimulationModel
    return SM.SimulationConfiguration(
        simulation_settings=SM.SimulationSettings(results=false, verbose=false, generate_plots=false,
                                                  normalize=false, save_csv=false),
        mission_configuration=SM.MissionConfiguration(mission_type=SM.MissionTime, keplerian=true,
                                                      mission_time=10.0, orientation_sim=false),
        environment_model=SM.EnvironmentModel(planet=planet, EI=ei_km, density_model=density_model,
            thermal_model=SM.MaxwellianHeat(thermal_accomodation_factor=1.0, planet=planet),
            topography=false, wind=false),
        dynamics_model=SM.DynamicsModel([spacecraft], effectors),
        guidance_model=SM.GuidanceModel(guidance_effectors=(), guidance_rates=Float64[]),
        navigation_model=SM.NavigationModel(navigation_effectors=(), navigation_rates=Float64[]),
        control_model=SM.ControlModel(control_effectors=(), control_rates=Float64[]),
        initial_time=SM.InitialTime(year=2020, month=1, day=1, hour=0, minute=0, second=0.0),
        integration_tolerances=SM.IntegrationTolerances(reltol_orbit=1e-9, abstol_orbit=1e-9,
                                                        dt_max_orbit=dt_max_orbit),
    )
end

# The SPICE-ephemerides configurations most first solves start from, one
# spacecraft each, solved for 10 s with the automatic stiff-switching solver:
# Earth degree-50 gravity in vacuum, with SRP and Sun/Moon third body, and with
# drag in an exponential atmosphere (inside and outside the entry interface),
# and Mars drag passes. Every distinct effector tuple, density model, planet and
# solver is its own specialization of the whole solve, compiled for 10-22 s on
# first use. These need the SPICE kernels from the GRAMSuite.jl checkout, so the
# workload skips them where that checkout is absent; the image then simply lacks
# them, as before.
function _run_spice_precompile_workload()
    isdir(_PRECOMPILE_SPICE_PATH) || return nothing
    SM = SimulationModel
    earth = SM.Earth("", _PRECOMPILE_SPICE_PATH)
    mars = SM.Mars("", _PRECOMPILE_SPICE_PATH)
    harmonics = SM.GravitationalHarmonicsModel(
        50, 50, joinpath(dirname(@__DIR__), "data", "planets", "gravity", "EarthGGM05C.csv"), earth)
    nbody = SM.NBodyGravityModel(body_names=("Sun", "Moon"), primary_body_name="Earth", planet=earth)
    leo = _one_link_spacecraft(earth, 550e3, 500e3)
    configs = (
        _one_link_config(earth, leo, (harmonics,), SM.NoAtmosphereModel(); ei_km=120.0, dt_max_orbit=20.0),
        _one_link_config(earth, leo, (harmonics, SM.SolarRadiationPressureModel(1.2, 12.0), nbody),
                         SM.NoAtmosphereModel(); ei_km=120.0, dt_max_orbit=20.0),
        _one_link_config(earth, leo, (harmonics, SM.AerodynamicCoefficientfM()),
                         SM.ExponentialAtmosphereModel(earth); ei_km=120.0, dt_max_orbit=20.0),
        _one_link_config(earth, leo, (harmonics, SM.AerodynamicCoefficientfM()),
                         SM.ExponentialAtmosphereModel(earth); ei_km=600.0, dt_max_orbit=5.0),
        _one_link_config(mars, _one_link_spacecraft(mars, 4500e3, 135e3),
                         (SM.InverseSquaredGravityModel(), SM.AerodynamicCoefficientfM()),
                         SM.ExponentialAtmosphereModel(mars); ei_km=160.0, dt_max_orbit=1.0),
    )
    engine_config = simulation_engine_config_from_env(
        merge(_SPACEAGORA_PRECOMPILE_ENV, Dict("SPACEAGORA_SOLVER_MODE" => "auto_stiff")))
    mktempdir() do tmp
        cd(tmp) do
            for args in configs
                run_simulation(engine_config, args)
            end
        end
    end
    return nothing
end

# `_warm_campaign_dispatchers` (SimulationCampaigns, monte_carlo.jl) calls the
# low-level Monte Carlo dispatchers directly, never through `run_monte_carlo`,
# so the campaign-level allocation above them (the earned dispatcher) would
# otherwise compile on a user's first campaign. This goes through the public
# entry with two trivial samples, which no pool is ever started for: the
# dispatcher only considers a pool after its first wave of samples, and a
# single wave covers both.
function _warm_campaign_entry()::Nothing
    sample = seed -> seed * 2
    seeds = collect(1:2)
    # The single-thread note is for users; keep it out of the precompile log.
    SimulationEngine._SINGLE_THREAD_NOTED[] = true
    run_monte_carlo(
        sample, seeds;
        route_tuning=ParallelProfiles.OuterRouteTuning(process_max_workers=1),
    )
    return nothing
end

"""
    _reset_process_local_state!()

Clear every module-level cache that records a fact about the process or host
it was filled in: the machine topology (cores, affinity, cgroup quota and
memory limit, and the `SPACEAGORA_CORE_BUDGET` / `SPACEAGORA_PHYSICAL_CORES`
overrides read when it was filled), the RHS calibration machine label and its
loaded store, the native-lock counters with the time their window started,
the gravity-harmonics model cache (keyed by planet `objectid`), and whether the
pass-density log variable was set.

A `const` cache filled during precompilation is serialized into the pkgimage
and served, unchanged, to every process that loads it: a container image built
on one host then plans for that host's cores and memory, the overrides stop
taking effect at run time, and an "exit hook registered" flag is set in a
process that never registered one. So this runs at the end of the precompile
workload, where nothing it cleared can reach the image, and again from
`__init__`, so a cache filled by any future workload that forgets to clear it
is still refilled from the process that loads the image. Everything here is
recomputed or reloaded on first use.
"""
function _reset_process_local_state!()::Nothing
    lock(ParallelProfiles._TOPOLOGY_LOCK) do
        ParallelProfiles._TOPOLOGY_CACHE[] = nothing
    end

    SE = SimulationEngine
    @lock SE._rhs_calib_lock (SE._CALIB_MACHINE_LABEL[] = "")
    SE._SINGLE_THREAD_NOTED[] = false
    # The vector width the precompiling process measured is not this process's.
    SE._FLOAT64_SIMD_WIDTH[] = 0
    SE._clear_ephemeris_reuse_cache!()
    # Keyed by the planet's `objectid`, which means nothing in another process.
    PE = SimulationModel.DynamicEffectors.PerturbationEffectors
    lock(PE._HARMONICS_MODEL_CACHE_LOCK) do
        empty!(PE._HARMONICS_MODEL_CACHE)
    end
    # Records whether SPACEAGORA_PASS_DENSITY_LOG was set when first checked.
    SimulationModel.SimulationCallbacks._PASS_LOG_STATE[] = 0

    SimulationModel.ParallelPolicy._MULTIBODY_MODE_CACHE[] = nothing
    _forget_learned_policy_state!()

    RuntimeServices.reset_native_lock_stats!()
    return nothing
end

# The learned in-memory values `_reset_process_local_state!` and
# `reset_policy_memory!` both drop; neither touches a store on disk here.
function _forget_learned_policy_state!()::Nothing
    SE = SimulationEngine
    lock(SE._rhs_calib_lock) do
        empty!(SE._rhs_calib_cache)
        SE._rhs_calib_loaded[] = false
        SE._rhs_calib_loaded_path[] = ""
        empty!(SE._rhs_calib_solve_start)
        empty!(SE._rhs_calib_solve_honoured)
    end
    # The spin-barrier arm and reprobe schedule the last solve settled on.
    @lock SE._SPIN_BARRIER_CARRY_LOCK (SE._SPIN_BARRIER_CARRY[] = nothing)
    PPol = SimulationModel.ParallelPolicy
    PPol._global_policy_context[] = PPol.PolicyContext()
    # Start-and-join costs of this process's threads.
    @lock PPol._width_cost_lock empty!(PPol._width_cost_cache)
    SimulationCampaigns._GC_DEBT[] = false
    return nothing
end

"""
    reset_policy_memory!()

Make the next solve in this process behave as the first one ever: forget every
value the parallel policy learned in memory, so a benchmark can compile each
route in a warm-up solve and then time a first solve with nothing stored.

The RHS calibration store on disk is deleted only when
`SPACEAGORA_RHS_CALIBRATION_PATH` names it. Without that setting the store is the
default one, which holds the verdicts of your earlier runs: it stays, the next
solve that calibrates loads it again, and a warning says so if the file exists.
Give a benchmark its own path.

Forgotten: the RHS calibration and identification verdicts (cache, confirmation
and honoured-time bookkeeping), the spin-barrier carry, the width-cost table, the global policy context, the GC
debt, the measured campaign pool start-up and rent, and the measured GRAM
service start-up times.

Kept: compiled code, thread pools, worker processes (including which GRAM
services are started), the machine topology and its label, and the ephemeris
and physics caches.

Not safe while a solve is running.
"""
function reset_policy_memory!()::Nothing
    SE = SimulationEngine
    lock(SE._rhs_calib_lock) do
        # Before the cache is cleared: the path is read from the same settings
        # that the store was loaded from.
        path = SE._rhs_calib_path()
        if !isempty(strip(SE._engine_env_get("SPACEAGORA_RHS_CALIBRATION_PATH", "")))
            rm(path; force=true)
        elseif isfile(path)
            @warn "reset_policy_memory! left the default calibration store in place, so its verdicts remain; " *
                  "set SPACEAGORA_RHS_CALIBRATION_PATH to a file of the benchmark's own to start without any." path
        end
        empty!(SE._rhs_confirm_state)
    end
    SimulationCampaigns._POOL_STARTUP_S[] = NaN
    SimulationCampaigns._POOL_RENT_S[] = 0.0
    SC = SimulationModel.SimulationCallbacks
    @lock SC._GRAM_PROCESS_LOCK empty!(SC._GRAM_PROCESS_MEASURED_S)
    _forget_learned_policy_state!()
    return nothing
end

@setup_workload begin
    @compile_workload begin
        _run_spaceagora_precompile_workload()
        _run_spice_precompile_workload()
        _warm_campaign_entry()
        # The Monte Carlo dispatchers compile on their first campaign in a
        # process: the job channel, the feeders and local consumers of the mixed
        # dispatcher, the sample wrapper, the steady-cost estimator. Measured on
        # the paper harness (L12, independent_1sat_1hr, 64 samples), the first
        # pool campaign cost 3.1-3.2 s against 1.8-2.2 s for the static pool
        # path's own cold start on both machines, and 0.2-0.6 s warm. Run on a
        # trivial sample; the user's sample closure still specializes on first call.
        SimulationCampaigns._warm_campaign_dispatchers()
    end
    # MANDATORY whenever a workload above touches a SPICE-backed planet, and
    # cheap insurance when none does. `_FURNISHED_KERNELS` and the planet
    # instance caches are module-level `const`s, so anything furnished HERE is
    # serialised into the pkgimage; at run time `_furnsh_once` would then skip
    # the furnish for a kernel CSPICE never actually loaded, and every lookup
    # needing it fails against an empty pool (`utc2et` losing the leapseconds
    # kernel is the first symptom). Same hazard `_reset_furnished_kernels!`
    # documents for `kclear()`, reached by a different route. Verified by
    # observation, not theory: a workload constructing `Earth(...)` here left
    # every subsequent process unable to resolve a UTC epoch until the pkgimage
    # was rebuilt.
    SimulationModel.Planets._reset_furnished_kernels!()
    # Same hazard, for every cache the workloads above fill with a fact about
    # this precompiling process or host -- the campaign warmups reach
    # `machine_topology()` through the route planners, for one. See
    # `_reset_process_local_state!`.
    _reset_process_local_state!()
end
