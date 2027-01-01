module AeroBatchParityTests

# Guards for the aerodynamic and density batching measured in
# benchmarks/studies/aero_batch/FINDINGS.md.
#
# The claim under test is not "close enough". It is that a constellation's
# aerodynamic force and its atmosphere sample are the same Float64 values
# whether they are produced one spacecraft at a time on the per-satellite RHS
# route or in a batch pre-pass on the flat constellation route, and that the
# number of workers the pre-pass is split across cannot move a bit. So every
# comparison below is `===` on the raw Float64 (or on its bit pattern), never
# `≈` and never a tolerance.
#
# THREADS. At an inner thread budget of one the flat constellation queue is
# admitted only when every effector is served by a pre-pass; the aerodynamic
# pre-pass counts, so the (gravity, aero) stack below takes the flat route in
# any process and the route comparison always runs. The worker-count sweep
# needs more than one thread and is skipped, visibly, on a single-threaded
# process. Run this file with
# `julia --project=. --threads=4 test/unit/dynamics/aero_batch_parity_tests.jl`
# to exercise every testset.

using Test
using StaticArrays
using ComponentArrays
using SpaceAGORA
include(joinpath(@__DIR__, "..", "..", "helpers", "withenv_plan.jl"))
using SpaceAGORA.SimulationModel

const SM_ABP = SpaceAGORA.SimulationModel
const SE_ABP = SpaceAGORA.SimulationEngine
const EM_ABP = SM_ABP.EnvironmentModels

# ── Fixtures ─────────────────────────────────────────────────────────────────

# Perigee altitudes are spread low enough that the exponential model returns a
# nonzero density for most spacecraft and high enough for the last few that it
# underflows -- both the "there is drag" and the "there is no drag" branch of
# `_aero_pure_wrench` are exercised in one constellation.
function abp_spacecraft(planet, id::Int, n::Int; with_panel::Bool=false)
    root = Link(root=true, m=500.0, ref_area=12.0)
    links = Link[root]
    if with_panel
        for panel_idx in 1:2
            theta = pi * (panel_idx - 1)
            push!(links, Link(
                root=false, m=8.0, ref_area=3.0,
                r=MVector{3, Float64}(1.8 * cos(theta), 1.8 * sin(theta), 0.4),
            ))
        end
    end
    rp_alt = 180e3 + (700e3 - 180e3) * (id - 1) / max(1, n - 1)
    ic = InitialCondition(
        ra=planet.Rp_e + rp_alt + 40e3,
        rp=planet.Rp_e + rp_alt,
        i=53.0, ω=24.0, Ω=10.0, ν=(360.0 * (id - 1)) / n,
    )
    dry_mass = sum(link.m for link in links)
    return SpacecraftModel(Joint[], links, root, true, dry_mass, 0.0, root.inertia, 0, 0, ic, id)
end

function abp_configuration(
    planet,
    n_sats::Int;
    incidence::Symbol=:max_drag,
    with_panel::Bool=false,
    density_model=EM_ABP.ExponentialAtmosphereModel(planet),
    per_link_atmosphere::Bool=false,
    wind::Bool=false,
)
    effectors = (
        InverseSquaredJ2GravityModel(),
        AerodynamicCoefficientfM(
            fixed_attitude_incidence=incidence, per_link_atmosphere=per_link_atmosphere,
        ),
    )
    return SimulationConfiguration(
        simulation_settings=SimulationSettings(
            results=false, verbose=false, generate_plots=false, normalize=false, save_csv=false
        ),
        mission_configuration=MissionConfiguration(
            mission_type=MissionTime, keplerian=true, number_of_orbits=1,
            mission_time=10.0, orientation_sim=false, num_steps_to_save=10, data_rate=1.0
        ),
        environment_model=EnvironmentModel(
            planet=planet, EI=120.0, density_model=density_model,
            thermal_model=MaxwellianHeat(thermal_accomodation_factor=1.0, planet=planet),
            topography=false, wind=wind,
            # No SPICE: a fresh checkout has no kernels, and neither the aero
            # wrench nor the exponential atmosphere needs an ephemeris.
            ephemerides_model=SimpleEphemeridesModel(),
        ),
        dynamics_model=DynamicsModel(
            [abp_spacecraft(planet, i, n_sats; with_panel=with_panel) for i in 1:n_sats],
            effectors,
        ),
        guidance_model=GuidanceModel(guidance_effectors=(), guidance_rates=Float64[]),
        navigation_model=NavigationModel(navigation_effectors=(), navigation_rates=Float64[]),
        control_model=ControlModel(control_effectors=(), control_rates=Float64[]),
        initial_time=InitialTime(year=2020, month=1, day=1, hour=0, minute=0, second=0.0),
        integration_tolerances=IntegrationTolerances(
            reltol_orbit=1e-9, abstol_orbit=1e-9, dt_max_orbit=5.0
        ),
    )
end

# The env a solve would present, with everything that could make two calls
# differ for a reason other than the route pinned off.
function abp_env(mode::String, budget::Int)
    return [
        "SPACEAGORA_RHS_EXECUTION_MODE" => mode,
        "SPACEAGORA_INNER_THREAD_BUDGET" => string(budget),
        "SPACEAGORA_OUTER_PARALLEL_ACTIVE" => nothing,
        "SPACEAGORA_PARALLEL_PROFILE" => nothing,
        "SPACEAGORA_RHS_PLAN_STEP_CACHE" => nothing,
        "SPACEAGORA_EFFECTOR_FLAT_MIN_SATS" => "8",
        "SPACEAGORA_EFFECTOR_FLAT_MIN_EFFECTORS" => "1",
        "SPACEAGORA_DENSITY_FREEZE_PER_STEP" => nothing,
        "SPACEAGORA_VACUUM_GRAM_CACHE" => nothing,
    ]
end

# One derivative evaluation of `args` at time `t`, on the route `mode` names.
# Returns the raw derivative data and the route actually taken, so a testset
# can assert it got the route it asked for instead of silently comparing a
# route with itself.
function abp_derivative(args, mode::String, budget::Int, t::Float64)
    n_sats = length(args.dynamics_model.spacecraft)
    u = SE_ABP.build_initial_conditions(args)
    du = zero(u)
    p = ODEParams(n_sats=n_sats, args=args)
    SE_ABP._initialize_save_cache_buffers!(p)
    SE_ABP._initialize_heat_rate_buffers!(p)
    taken = withenv_plan(abp_env(mode, budget)...) do
        plan = SE_ABP._rhs_execution_plan(args, p, args.dynamics_model.dynamic_effectors, n_sats)
        SE_ABP.spacecraft_dynamics!(du, u, p, t)
        plan.mode
    end
    return (
        data = copy(ComponentArrays.getdata(du)),
        mode = taken,
        drag = copy(p.save_cache.drag_cache),
        lift = copy(p.save_cache.lift_cache),
        cross = copy(p.save_cache.cross_cache),
    )
end

# Bit-for-bit, including the sign of a zero and the payload of a NaN: `===` on
# Float64 already distinguishes -0.0 from 0.0, and reinterpreting makes a NaN
# comparable too, which `===` on NaN would not be.
abp_bits(x::Float64)::UInt64 = reinterpret(UInt64, x)

function abp_count_mismatches(a::AbstractVector{Float64}, b::AbstractVector{Float64})::Int
    length(a) == length(b) || return typemax(Int)
    n = 0
    @inbounds for i in eachindex(a)
        abp_bits(a[i]) === abp_bits(b[i]) || (n += 1)
    end
    return n
end

function abp_count_vec_mismatches(
    a::AbstractVector{SVector{3, Float64}},
    b::AbstractVector{SVector{3, Float64}},
)::Int
    length(a) == length(b) || return typemax(Int)
    n = 0
    @inbounds for i in eachindex(a), k in 1:3
        abp_bits(a[i][k]) === abp_bits(b[i][k]) || (n += 1)
    end
    return n
end

const ABP_MULTITHREADED = Threads.nthreads() > 1

# ── Testsets ─────────────────────────────────────────────────────────────────

# A model with no batch method of its own, so `getDensityBatch!` answers it with
# the generic loop over this scalar method. `Safe` is the declaration the engine
# reads before it runs queries for different spacecraft at the same time. The
# model records which threads queried it and how many queries overlapped.
struct ProbeDensity{Safe} <: SM_ABP.AbstractDensityModel
    lock::ReentrantLock
    threads::Set{Int}
    active::Threads.Atomic{Int}
    peak::Threads.Atomic{Int}
end
ProbeDensity{S}() where {S} = ProbeDensity{S}(ReentrantLock(), Set{Int}(), Threads.Atomic{Int}(0), Threads.Atomic{Int}(0))
EM_ABP.density_batch_is_scalar_loop(::ProbeDensity) = true
SM_ABP.SimulationCallbacks.concurrency(::ProbeDensity{true}) = SM_ABP.SimulationCallbacks.PerSpacecraft()

function EM_ABP.getDensity(m::ProbeDensity, h::Float64, lat::Float64, lon::Float64, el_time::Float64, wind::Bool, p)
    now = Threads.atomic_add!(m.active, 1) + 1
    Threads.atomic_max!(m.peak, now)
    lock(() -> push!(m.threads, Threads.threadid()), m.lock)
    for _ in 1:2000
        Threads.atomic_max!(m.peak, m.active[])
    end
    # Zero beyond 500 km, where a real model's table ends.
    rho = h > 500e3 ? 0.0 : 1e-9 * exp(-h / 5e4) * (1.0 + 0.1 * sin(lat) + 0.01 * el_time)
    T = 200.0 + 1e-4 * h + lon
    out = (rho, T, SVector{3, Float64}(0.1 * lat, lon, 1e-6 * h))
    Threads.atomic_sub!(m.active, 1)
    return out
end

# Thread-safe, with a batch method of its own and no opt-in: the batch must
# answer it at every thread count.
struct BatchOwnerDensity <: SM_ABP.AbstractDensityModel
    batch_calls::Threads.Atomic{Int}
end
BatchOwnerDensity() = BatchOwnerDensity(Threads.Atomic{Int}(0))
SM_ABP.SimulationCallbacks.concurrency(::BatchOwnerDensity) = SM_ABP.SimulationCallbacks.PerSpacecraft()
EM_ABP.getDensity(::BatchOwnerDensity, h::Float64, lat::Float64, lon::Float64, t::Float64, wind::Bool, p) =
    (1.0, 2.0, SVector{3, Float64}(3.0, 4.0, 5.0))
function EM_ABP.getDensityBatch!(
    rhos::AbstractVector{Float64}, Ts::AbstractVector{Float64}, winds::AbstractVector{SVector{3, Float64}},
    m::BatchOwnerDensity, hs::AbstractVector{<:Real}, lats::AbstractVector{<:Real}, lons::AbstractVector{<:Real},
    el_time::Union{Float64, AbstractVector{<:Real}}, wind::Bool, p::params) where params
    Threads.atomic_add!(m.batch_calls, 1)
    for i in eachindex(hs)
        rhos[i] = 10.0 + hs[i]
        Ts[i] = 20.0
        winds[i] = SVector{3, Float64}(30.0, 40.0, 50.0)
    end
    return nothing
end

# What `_prefill_environment_samples!` leaves in the shared buffers for `model`
# at an inner thread budget of `budget`. At a budget of one the constellation is
# answered by one getDensityBatch! call.
function abp_prefill_atmosphere(model, n_sats::Int, budget::Int; wind::Bool)
    args = abp_configuration(Earth(), n_sats; density_model=model, wind=wind)
    p = ODEParams(n_sats=n_sats, args=args)
    SE_ABP._initialize_save_cache_buffers!(p)
    SE_ABP._initialize_heat_rate_buffers!(p)
    u = SE_ABP.build_initial_conditions(args)
    env = vcat(abp_env("flat", budget), [
        "SPACEAGORA_DENSITY_CALLBACK_PARALLEL" => "auto",
        "SPACEAGORA_DENSITY_CALLBACK_THREAD_THRESHOLD" => "1",
    ])
    withenv_plan(env...) do
        SE_ABP._prefill_environment_samples!(p, 3.0, u.sc; atmosphere=true)
    end
    sb = p.shared_buffers
    return (
        rho=copy(sb.densities[1:n_sats]), T=copy(sb.temperatures[1:n_sats]),
        wind=copy(sb.winds[1:n_sats]), t=copy(sb.density_sample_t[1:n_sats]),
    )
end

abp_same_buffers(a, b) =
    abp_count_mismatches(a.rho, b.rho) + abp_count_mismatches(a.T, b.T) +
    abp_count_mismatches(a.t, b.t) +
    abp_count_mismatches(reinterpret(Float64, a.wind), reinterpret(Float64, b.wind))

@testset "aerodynamic and density batching" begin

@testset "the flat route reproduces the per-satellite route bit for bit" begin
    planet = Earth()
    # Budget 1 is the serial admission of the flat route, which only the auto
    # route makes (an explicit flat request at budget 1 still falls back to the
    # per-satellite batch); the wider budget is the threaded one, forced. Both
    # must reproduce the per-satellite route.
    budgets = unique((1, min(4, Threads.nthreads())))
    for incidence in (:max_drag, :attitude, :tumbling_average),
        with_panel in (false, true),
        n_sats in (9, 32),
        budget in budgets

        args = abp_configuration(planet, n_sats; incidence=incidence, with_panel=with_panel)
        serial = abp_derivative(args, "satellite", 1, 0.0)
        flat = abp_derivative(args, budget == 1 ? "auto" : "flat", budget, 0.0)
        @test serial.mode === :satellite_batch
        @test flat.mode === :flat_constellation_effector_queue
        @test abp_count_mismatches(serial.data, flat.data) == 0
        @test abp_count_vec_mismatches(serial.drag, flat.drag) == 0
        @test abp_count_vec_mismatches(serial.lift, flat.lift) == 0
        @test abp_count_vec_mismatches(serial.cross, flat.cross) == 0
    end

    # The auto route at budget 1 admits the flat queue for this stack, and a
    # per-link-atmosphere model, which stays on the queue, keeps it out.
    auto = abp_derivative(abp_configuration(planet, 32), "auto", 1, 0.0)
    @test auto.mode === :flat_constellation_effector_queue
    per_link = abp_derivative(abp_configuration(planet, 32; per_link_atmosphere=true), "auto", 1, 0.0)
    @test per_link.mode === :satellite_batch
end

@testset "the flat route's answer does not depend on the worker count" begin
    planet = Earth()
    if !ABP_MULTITHREADED
        @test Threads.nthreads() == 1
        @info "aero_batch_parity: single-threaded process, worker-count sweep not run"
    else
        # Satellite counts that do not divide evenly into worker slices, so a
        # short last slice is exercised as well as a full one.
        for n_sats in (9, 17, 32, 33)
            args = abp_configuration(planet, n_sats)
            reference = abp_derivative(args, "flat", min(2, Threads.nthreads()), 0.0)
            @test reference.mode === :flat_constellation_effector_queue
            for budget in (2, 3, 4, 8)
                budget <= Threads.nthreads() || continue
                other = abp_derivative(args, "flat", budget, 0.0)
                @test other.mode === :flat_constellation_effector_queue
                @test abp_count_mismatches(reference.data, other.data) == 0
                @test abp_count_vec_mismatches(reference.drag, other.drag) == 0
            end
        end
    end
end

@testset "a spacecraft the atmosphere does not reach contributes exactly zero" begin
    planet = Earth()
    # NoAtmosphereModel returns rho = 0, so `_aero_pure_wrench`'s vacuum guard
    # fires for every spacecraft and the aero effector must contribute nothing
    # at all -- not a denormal, not a signed zero of the wrong sign.
    args = abp_configuration(planet, 32; density_model=NoAtmosphereModel())
    r = abp_derivative(args, "satellite", 1, 0.0)
    zero3 = SVector{3, Float64}(0.0, 0.0, 0.0)
    @test all(v === zero3 for v in r.drag[1:32])
    @test all(v === zero3 for v in r.lift[1:32])
    @test all(v === zero3 for v in r.cross[1:32])

    if ABP_MULTITHREADED
        flat = abp_derivative(args, "flat", min(4, Threads.nthreads()), 0.0)
        @test flat.mode === :flat_constellation_effector_queue
        @test abp_count_mismatches(r.data, flat.data) == 0
        @test all(v === zero3 for v in flat.drag[1:32])
    end
end

@testset "getDensityBatch! reproduces getDensity bit for bit" begin
    planet = Earth()
    args = abp_configuration(planet, 4)
    p = ODEParams(n_sats=4, args=args)

    # The uniform-light route of the RHS atmosphere pre-sample answers N
    # queries with one getDensityBatch! call instead of N getDensity calls.
    # That substitution is only legitimate if the two are the same arithmetic,
    # which is asserted here rather than read off the source.
    exponential = EM_ABP.ExponentialAtmosphereModel(planet)
    piecewise = EM_ABP.PiecewiseExponentialAtmosphereModel(
        [0.0, 100e3, 300e3, 1000e3],
        [1.2, 5.6e-7, 2.4e-11],
        [8.5e3, 22e3, 60e3],
    )
    # Altitudes that straddle the piecewise model's breakpoints exactly, plus a
    # sweep across and beyond its advisory band.
    alts = Float64[
        -5e3, 0.0, 1.0, 99_999.0, 100e3, 100_001.0, 180e3, 299_999.0, 300e3,
        300_001.0, 550e3, 999_999.0, 1000e3, 1_000_001.0, 2000e3, 1e7,
    ]
    lats = [0.3 * sin(0.7 * i) for i in eachindex(alts)]
    lons = [0.9 * cos(0.4 * i) for i in eachindex(alts)]

    for model in (exponential, piecewise, NoAtmosphereModel())
        n = length(alts)
        rhos = zeros(Float64, n)
        Ts = zeros(Float64, n)
        winds = fill(SVector{3, Float64}(0.0, 0.0, 0.0), n)
        getDensityBatch!(rhos, Ts, winds, model, alts, lats, lons, 0.0, true, p)
        mismatches = 0
        for i in 1:n
            rho_i, T_i, wind_i = getDensity(model, alts[i], lats[i], lons[i], 0.0, true, p)
            abp_bits(rhos[i]) === abp_bits(rho_i) || (mismatches += 1)
            abp_bits(Ts[i]) === abp_bits(T_i) || (mismatches += 1)
            for k in 1:3
                abp_bits(winds[i][k]) === abp_bits(wind_i[k]) || (mismatches += 1)
            end
        end
        @test mismatches == 0
    end
end

@testset "the flat route's atmosphere buffers match the per-satellite samples" begin
    planet = Earth()
    n_sats = 32
    args = abp_configuration(planet, n_sats)
    p = ODEParams(n_sats=n_sats, args=args)
    SE_ABP._initialize_save_cache_buffers!(p)
    SE_ABP._initialize_heat_rate_buffers!(p)
    u = SE_ABP.build_initial_conditions(args)

    # What the RHS pre-sample writes into shared_buffers, against the
    # per-satellite sampler called directly on the same state. These are the
    # values the aero effector then reads, so a difference here would be a
    # difference in the force even if the wrench code were untouched.
    withenv_plan(abp_env("flat", max(1, min(4, Threads.nthreads())))...) do
        SE_ABP._prefill_environment_samples!(p, 0.0, u.sc; atmosphere=true)
    end
    batched_rho = copy(p.shared_buffers.densities[1:n_sats])
    batched_T = copy(p.shared_buffers.temperatures[1:n_sats])
    batched_wind = copy(p.shared_buffers.winds[1:n_sats])

    mismatches = 0
    for i in 1:n_sats
        sample = withenv_plan(abp_env("satellite", 1)...) do
            SE_ABP.sample_atmosphere(u.sc[i], p, i, 0.0; write_buffers=false)
        end
        abp_bits(batched_rho[i]) === abp_bits(sample.rho_kg_m3) || (mismatches += 1)
        abp_bits(batched_T[i]) === abp_bits(sample.temperature_k) || (mismatches += 1)
        for k in 1:3
            abp_bits(batched_wind[i][k]) === abp_bits(sample.wind_pp[k]) || (mismatches += 1)
        end
    end
    @test mismatches == 0
end


@testset "density_batch_is_scalar_loop is opt-in" begin
    planet = Earth()
    for model in (
        NoAtmosphereModel(), EM_ABP.ExponentialAtmosphereModel(planet),
        EM_ABP.PiecewiseExponentialAtmosphereModel([0.0, 100e3], [1.2], [8.5e3]),
        EM_ABP.PolynomialFitAtmosphereModel(planet), EM_ABP.ConstantDensityModel(density_kg_m3=1e-12, temperature_k=200.0),
        BatchOwnerDensity(),
    )
        @test !EM_ABP.density_batch_is_scalar_loop(model)
    end
    @test EM_ABP.density_batch_is_scalar_loop(EM_ABP.NRLMSISE00AtmosphereModel())
end

@testset "NRLMSISE-00 is declared thread-safe only with a settled index source" begin
    CB_ABP = SM_ABP.SimulationCallbacks
    @test CB_ABP.density_model_threadsafe(EM_ABP.NRLMSISE00AtmosphereModel())
    @test CB_ABP.density_model_threadsafe(EM_ABP.NRLMSISE00AtmosphereModel(use_space_indices=true))
    @test !CB_ABP.density_model_threadsafe(
        EM_ABP.NRLMSISE00AtmosphereModel(use_space_indices=true, space_indices_force_download=true))
    @test !CB_ABP.density_model_threadsafe(
        EM_ABP.NRLMSISE00AtmosphereModel(index_provider=(instant) -> (150.0, 150.0, 4.0)))
end

@testset "a generic-fallback model is queried per spacecraft only where it may be threaded" begin
    CB_ABP = SM_ABP.SimulationCallbacks
    args = abp_configuration(Earth(), 4)
    env = CB_ABP._callback_env_config(ODEParams(n_sats=4, args=args))
    nrl = EM_ABP.NRLMSISE00AtmosphereModel()
    @test CB_ABP._density_queries_thread_per_spacecraft(nrl, env)
    @test CB_ABP._density_queries_thread_per_spacecraft(ProbeDensity{true}(), env)
    @test !CB_ABP._density_queries_thread_per_spacecraft(ProbeDensity{false}(), env)
    # A user's index provider is arbitrary code, so it is not declared.
    @test !CB_ABP._density_queries_thread_per_spacecraft(
        EM_ABP.NRLMSISE00AtmosphereModel(index_provider=(instant) -> (150.0, 150.0, 4.0)), env)
    @test !CB_ABP._density_queries_thread_per_spacecraft(EM_ABP.ExponentialAtmosphereModel(Earth()), env)
    @test !CB_ABP._density_queries_thread_per_spacecraft(NoAtmosphereModel(), env)
    # Declared thread-safe, but it has a batch method of its own and did not opt in.
    @test !CB_ABP._density_queries_thread_per_spacecraft(BatchOwnerDensity(), env)
end

@testset "per-spacecraft queries of a generic-fallback model match the batch bit for bit" begin
    n_sats = 32
    budget = max(1, min(4, Threads.nthreads()))
    for wind in (false, true), make in (() -> ProbeDensity{true}(), () -> EM_ABP.NRLMSISE00AtmosphereModel())
        batch = abp_prefill_atmosphere(make(), n_sats, 1; wind=wind)
        model = make()
        threaded = abp_prefill_atmosphere(model, n_sats, budget; wind=wind)
        @test abp_same_buffers(batch, threaded) == 0
        @test all(==(3.0), threaded.t)
        wind || @test all(iszero, threaded.wind)
        if model isa ProbeDensity && budget > 1
            @test length(model.threads) > 1
        end
    end
    # The fixture must reach both branches of the model.
    probe = abp_prefill_atmosphere(ProbeDensity{true}(), n_sats, 1; wind=true)
    @test any(iszero, probe.rho) && any(!iszero, probe.rho)
end

@testset "a thread-safe model with its own batch is answered by it at several threads" begin
    model = BatchOwnerDensity()
    out = abp_prefill_atmosphere(model, 32, max(1, min(4, Threads.nthreads())); wind=true)
    @test model.batch_calls[] == 1
    @test all(>(10.0), out.rho)
end

@testset "a model not declared thread-safe never runs on two threads" begin
    model = ProbeDensity{false}()
    serial = abp_prefill_atmosphere(ProbeDensity{false}(), 32, 1; wind=true)
    threaded = abp_prefill_atmosphere(model, 32, max(1, min(4, Threads.nthreads())); wind=true)
    @test abp_same_buffers(serial, threaded) == 0
    @test length(model.threads) == 1
    @test model.peak[] == 1
end

end # testset "aerodynamic and density batching"

# This file calls the RHS outside a solve, which leaves thread pools in the
# global scope (helpers/global_pools.jl).
include(joinpath(@__DIR__, "..", "..", "helpers", "global_pools.jl"))
release_global_pools!()

end # module
