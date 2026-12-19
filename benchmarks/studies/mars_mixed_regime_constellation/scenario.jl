# Mixed-regime Mars constellation: `n_aerobrakers` aerobrakers and `n_vacuum` vacuum
# spacecraft (4 and 4 by default) in one 6-DOF solve, with every perturbation on,
# MarsGRAM, energy-depletion guidance on the aerobrakers' panels and a reaction-wheel
# attitude hold on every spacecraft. Spacecraft are numbered aerobrakers first.
#
# Up to 4 of a kind, the orbits are the hand-placed ones of the original 4 + 4
# scenario, so its pilot and campaign results stay valid. Beyond 4, they are
# generated from the spacecraft's index alone (see `aerobraker_orbit`,
# `vacuum_orbit`), so a constellation of any size is reproducible.
#
# `build_scenario` returns the configuration, its save fields and an `info` record
# the pilot's checks read. Values marked ASSUMED are design choices of this study,
# not measurements or data-file values.
#
# Load order (see run_pilot.jl): SpaceAGORA, GRAMSuite and SpaceAGORAEDG must be
# imported at top level before `build_scenario` is called, so the extension
# methods it uses are in the caller's world.
module MarsMixedConstellation

using LinearAlgebra
using Random
using StaticArrays
using SpaceAGORA

const SM = SpaceAGORA.SimulationModel
using .SM

const REPO_ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
const SPICE_PATH = joinpath(REPO_ROOT, "data", "GRAMSuite.jl", "GRAM Suite 2.0", "SPICE")
const MARS_HARMONICS_FILE = joinpath(REPO_ROOT, "data", "planets", "gravity", "Mars50c.csv")

# Third bodies: the Sun, Phobos and Deimos. GMs in m^3/s^2 are NAIF gm_de440.tpc
# BODY10_GM, BODY401_GM and BODY402_GM (lines 125-126 for the moons; the file gives
# km^3/s^2) times 1e9, which also match the GM table of the satellite kernel's
# comments file, mar099s.cmt.
const GM_SUN_M3S2 = 1.3271244004127942e20
const GM_PHOBOS_M3S2 = 7.087546066894452e5
const GM_DEIMOS_M3S2 = 9.615569648120313e4

# NAIF's mar099s.bsp (bodies 3, 4, 10, 399, 401, 402, 499; 1995 to 2050) places the
# moons; the GRAM kernel the repository ships has no 401/402. The kernel is not part
# of the repository: the path comes from this environment variable.
const MARS_SATELLITE_SPK_ENV = "SPACEAGORA_MARS_SATELLITE_SPK"

# CSPICE answers overlapping segments from the kernel loaded last. mar099s repeats
# the planet segments (3, 4, 10, 399, 499) that the planet kernels `Mars()` loads
# already hold, so it is furnished BEFORE them: they keep the planets and only the
# moons come from it. Must run before the first `Mars(...)` of the process.
function furnish_mars_satellite_kernel!()
    path = get(ENV, MARS_SATELLITE_SPK_ENV, "")
    isfile(path) || error("Set $MARS_SATELLITE_SPK_ENV to NAIF's mar099s.bsp (Phobos and Deimos ephemeris); got \"$path\".")
    # `_furnsh_once` is the planet constructors' own loader (it tracks the kernel pool);
    # it has no public equivalent.
    SM.Planets._furnsh_once(path)
    return path
end

const INITIAL_TIME = InitialTime(year=2001, month=11, day=6, hour=19, minute=0, second=0.0)
const EI_KM = 160.0
const CONTROL_PERIOD_S = 1 / 3          # the EDG example's 3 Hz tick; the attitude loop shares it (ASSUMED)
# Guidance and control tick only while a spacecraft is below the entry interface
# (study design choice, 2026-12-15). MARS_MMC_GNC_GATE=always restores 3 Hz ticks for the whole run.
const GNC_GATE = Symbol(get(ENV, "MARS_MMC_GNC_GATE", "in_atmosphere"))
# Outside the atmosphere the attitude hold ticks at this period with its coast
# gains, so the bus stays near LVLH between passes (study design choice, 2026-12-15). EDG ticks
# only in the pass. 30 fast periods; ASSUMED.
const COAST_PERIOD_S = 30 * CONTROL_PERIOD_S
const COAST_WN_RAD_S = 0.02   # wn*dt = 0.2 at the coast tick, near the 3 Hz loop's 0.17; ASSUMED
# Coast thruster unloading gain: k*dt = 0.3 at the coast tick. The pass gain 0.3 1/s gives
# k*dt = 3, an overshooting loop that held ~20 N m s at the thruster clamp. ASSUMED.
const COAST_UNLOAD_GAIN_NMS_PER_NMS = 0.03

# ABTS Odyssey control-test limits (examples/AGORA_Odyssey_Energy_Depletion_Control_Test.jl).
const HEAT_RATE_LIMIT_W_CM2 = 0.15
const HEAT_LOAD_LIMIT_J_CM2 = 30.0
const STRUCTURAL_LOAD_LIMIT_PA = 0.5

# Apoapsis radius is shorter than the example's 9800 km so one orbit takes about 3 h
# and 20 orbits about 60 h (ASSUMED). In the original 4 + 4 scenario the aerobrakers'
# mean anomalies are staggered by 30 degrees (about 900 s) so the four periapsis
# passes, each about 330 s above the 160 km interface, interleave instead of
# overlapping.
const APOAPSIS_RADIUS_M = 6_500e3
const AEROBRAKER_PERIAPSIS_ALT_M = 100e3      # the example's periapsis altitude
const VACUUM_PERIAPSIS_ALT_M = 500e3          # far above the 160 km interface
const PHASE_SPACING_DEG = 30.0
const HAND_PLACED_COUNT = 4                   # most of one kind that keeps the original orbits

"""
    Layout(n_aero, n_vac)

Composition of a constellation: spacecraft `1:n_aero` are aerobrakers and the next
`n_vac` vacuum spacecraft, then `n_comp` companions: companion j trails
aerobraker j on its orbit and has its physical model (`initial_condition`).
Appending them leaves the numbering of the other spacecraft unchanged.
"""
struct Layout
    n_aero::Int
    n_vac::Int
    n_comp::Int
    function Layout(n_aero::Integer, n_vac::Integer, n_comp::Integer=0)
        n_aero >= 1 || throw(ArgumentError("n_aerobrakers must be at least 1 (the arc length is set by the aerobrakers); got $n_aero"))
        n_vac >= 0 || throw(ArgumentError("n_vacuum must be non-negative; got $n_vac"))
        0 <= n_comp <= n_aero || throw(ArgumentError("companions must be between 0 and n_aerobrakers ($n_aero); got $n_comp"))
        return new(n_aero, n_vac, n_comp)
    end
end

const DEFAULT_LAYOUT = Layout(4, 4)
n_spacecraft(layout::Layout) = layout.n_aero + layout.n_vac + layout.n_comp

is_companion(k::Integer, layout::Layout) = k > layout.n_aero + layout.n_vac

# The spacecraft whose orbit, dispersion draws and center of pressure spacecraft k
# uses: itself, or for companion j the aerobraker j.
host(k::Integer, layout::Layout) = is_companion(k, layout) ? k - layout.n_aero - layout.n_vac : k

is_aerobraker(k::Integer, layout::Layout) = host(k, layout) <= layout.n_aero

# Mean anomaly [deg] of aerobraker k at the start. With up to 4 aerobrakers: the
# original 30 degree stagger from apoapsis. With more, evenly spaced over the whole
# orbit so the periapsis passes are spread evenly in time instead of crowding into a
# quarter of a period; the ones that land within about 6 degrees of periapsis start
# inside their pass.
function aerobraker_mean_anomaly_deg(k::Integer, n_aero::Integer)
    n_aero <= HAND_PLACED_COUNT && return 180.0 - PHASE_SPACING_DEG * (k - 1)
    return mod(180.0 - 360.0 / n_aero * (k - 1), 360.0)
end

# Aerobrakers beyond the hand-placed 4 sit in 4 orbital planes 90 degrees apart in
# RAAN, so the constellation is not one ring (ASSUMED spacing).
aerobraker_raan_deg(k::Integer, n_aero::Integer) = n_aero <= HAND_PLACED_COUNT ? 0.0 : 90.0 * ((k - 1) % 4)

# Mean anomaly the arc must reach beyond apoapsis: the aerobraker that starts
# earliest in its orbit (smallest mean anomaly) is the last to fly its pass and
# reach the next apoapsis.
max_phase_deg(n_aero::Integer) = 180.0 - minimum(aerobraker_mean_anomaly_deg(k, n_aero) for k in 1:n_aero)

# Weyl sequence: the fractional parts of multiples of an irrational number are
# deterministic and spread evenly, so vacuum orbit j needs no random draw and
# shares no stream with the dispersion draws. Each parameter has its own
# irrational (the roots of distinct primes).
weyl(j::Integer, prime::Integer) = mod((j - 0.5) * sqrt(prime), 1.0)

# Vacuum orbit j (1-based among the vacuum spacecraft). With up to 4: the original
# orbit, staggered by 30 degrees. With more, the regimes vary (ASSUMED ranges):
# periapsis altitude 300 to 5000 km, eccentricity 0.02 (near-circular) to 0.25 (the
# original orbit's), inclination 0 to 93 degrees, RAAN and mean anomaly over the
# full circle. The lowest periapsis is above the 160 km interface and the
# apoapsis follows from the eccentricity.
function vacuum_orbit(planet, j::Integer, n_vac::Integer)
    n_vac <= HAND_PLACED_COUNT &&
        return (rp_alt=VACUUM_PERIAPSIS_ALT_M, ra=APOAPSIS_RADIUS_M, i=75.0, ω=90.0, Ω=60.0, M=180.0 - PHASE_SPACING_DEG * (j - 1))
    rp_alt = 300e3 + weyl(j, 2) * (5000e3 - 300e3)
    e = 0.02 + weyl(j, 3) * (0.25 - 0.02)
    rp = planet.Rp_e + rp_alt
    return (rp_alt=rp_alt, ra=rp * (1 + e) / (1 - e), i=93.0 * weyl(j, 5), ω=90.0,
            Ω=360.0 * weyl(j, 7), M=360.0 * weyl(j, 11))
end

# Orbit of spacecraft k before dispersion: periapsis altitude [m], apoapsis radius
# [m], inclination, argument of periapsis, RAAN [deg] and mean anomaly [deg].
function nominal_orbit(planet, k::Integer, layout::Layout)
    is_aerobraker(k, layout) || return vacuum_orbit(planet, k - layout.n_aero, layout.n_vac)
    return (rp_alt=AEROBRAKER_PERIAPSIS_ALT_M, ra=APOAPSIS_RADIUS_M, i=93.6, ω=0.0,
            Ω=aerobraker_raan_deg(k, layout.n_aero), M=aerobraker_mean_anomaly_deg(k, layout.n_aero))
end

# Companions trail their aerobraker by this along-track distance (ASSUMED), well
# inside the 200 km range of the interlink.
const COMPANION_TRAIL_M = 50e3
# Laser link of an aerobraker-companion pair: 10 kW and magnification 100, both ASSUMED,
# as in examples/targeted_40sat_sma_interlinks.jl (the arm's spec, 2026-12-17). The force
# is magnification * power / c, 3.3 mN, about 7e-6 m/s^2 on the 461 kg spacecraft.
const LINK_POWER_W = 10_000.0
const LINK_MAGNIFICATION = 100.0
const LINK_RANGE_M = 200e3

# Mean anomaly [deg] `COMPANION_TRAIL_M` of along-track distance behind the point of the
# orbit (ra, rp, M) [m, m, deg]. At the starting radius r0 that distance spans the
# angle `COMPANION_TRAIL_M / r0` at the planet's center, a drop in true anomaly of that
# size; the mean anomaly follows from Kepler's equation (the mean anomaly is not an
# angle at the planet's center, so subtracting the angle from it directly would be
# wrong off apoapsis).
function trailing_mean_anomaly_deg(ra::Real, rp::Real, M_deg::Real)
    a, e = (ra + rp) / 2, (ra - rp) / (ra + rp)
    M = deg2rad(M_deg)
    E = M
    for _ in 1:50
        E -= (E - e * sin(E) - M) / (1 - e * cos(E))
    end
    r0 = a * (1 - e * cos(E))
    ν = 2 * atan(sqrt(1 + e) * sin(E / 2), sqrt(1 - e) * cos(E / 2)) - COMPANION_TRAIL_M / r0
    E_c = 2 * atan(sqrt(1 - e) * sin(ν / 2), sqrt(1 + e) * cos(ν / 2))
    return mod(rad2deg(E_c - e * sin(E_c)), 360.0)
end

# One-sigma scatter of a sample's initial conditions (ASSUMED): periapsis altitude
# [m], apoapsis radius [m] and mean anomaly [deg]. The vacuum spacecraft's
# periapsis scatter is larger because it cannot reach the atmosphere anyway.
dispersion_sigma(k::Integer, layout::Layout) = (rp_alt=is_aerobraker(k, layout) ? 3e3 : 5e3, ra=50e3, M=2.0)

# GRAM's seed for a sample; sample 0 is the undispersed nominal initial condition
# with seed 1000, the base the parallelization study's Monte Carlo cases use too.
gram_seed(sample_index::Integer) = 1000 + Int(sample_index)

"""
    set_gram_environment!()

Environment the run reads when its callbacks are built: GRAM's nominal winds and the
per-pass density perturbation reseeded at every entry, logged to the run's results
directory. The vacuum-predicted density
cache is off: the density callback takes its batch route for two or more spacecraft
(callbacks/density_callbacks/runtime.jl, `_density_batch_enabled`, threshold 2) and
that route never consults the cache, so with two or more spacecraft the cache would be
silently unused, while a one-spacecraft subset would use it and differ by about
0.4% in a pass's energy change. Off gives the exact density on every route and makes
the subset and the full constellation comparable.
"""
function set_gram_environment!()
    ENV["SPACEAGORA_GRAM_WIND_MODE"] = "nominal"
    # MARS_STUDY_DENSITY_PERTURBATION=off lets a shared solve be compared with separate
    # solves: the perturbation's seed depends on a spacecraft's position in the run,
    # so a spacecraft solved alone would otherwise draw spacecraft 1's dispersion.
    ENV["SPACEAGORA_GRAM_DENSITY_PERTURBATION"] = get(ENV, "MARS_STUDY_DENSITY_PERTURBATION", "pass")
    ENV["SPACEAGORA_GRAM_DENSITY_PERTURBATION_PASS_RESEED"] = "1"
    ENV["SPACEAGORA_GRAM_DENSITY_PERTURBATION_PASS_DT_S"] = "1.0"
    ENV["SPACEAGORA_GRAM_DENSITY_PERTURBATION_LOG"] = "results_directory"
    ENV["SPACEAGORA_VACUUM_GRAM_CACHE"] = "0"
    return nothing
end

# One GRAM model per seed and process: a second construction for the same planet
# hits the vendored GRAMSuite's world-age problem (see
# benchmarks/studies/parallelization_performance/cases.jl, ppc_gram_atmosphere_model).
# Built at the run's epoch so run_simulation does not rebuild it.
const _GRAM_MODELS = Dict{Int, Any}()
const _GRAM_MODELS_LOCK = ReentrantLock()   # campaign samples build models from several threads
function gram_atmosphere_model(seed::Int)
    return lock(_GRAM_MODELS_LOCK) do
        get!(_GRAM_MODELS, seed) do
            SM.GRAMAtmosphereModel(planet_name="mars", initial_time=INITIAL_TIME, seed=seed,
                                   gram_perturbation_scales=(1.0, 0.0, 0.0, 0.0))
        end
    end
end

# Drops sample `sample_index`'s cached GRAM model, so a campaign worker holds at
# most the models of the samples it is flying.
release_gram_model!(sample_index::Integer) = lock(() -> delete!(_GRAM_MODELS, gram_seed(sample_index)), _GRAM_MODELS_LOCK)

# The Odyssey example's spacecraft and EDG configuration.
function edg_config()
    return AerobrakingEnergyDepletionConfig(
        guidance_modes=(:max_energy_depletion,),
        max_energy_submodes=(:heat_rate, :structural_load, :heat_load),
        heat_load_switch_solver=:closed_form,
        controlled_panel_links=(2, 3),
        target_apoapsis_radius_m=APOAPSIS_RADIUS_M - 45e3,   # unused by :max_energy_depletion alone
        max_alpha_rad=pi / 2,
        min_alpha_rad=0.0,
        heat_rate_limit_w_cm2=HEAT_RATE_LIMIT_W_CM2,
        heat_load_limit_j_cm2=HEAT_LOAD_LIMIT_J_CM2,
        structural_load_limit_pa=STRUCTURAL_LOAD_LIMIT_PA,
    )
end

const _BUS_DIMS = (2.2, 2.6, 1.7)
const _PANEL_DIMS = (0.01, 3.76 / 2.0, 1.93)

# SRP optical properties of every facet: diffuse and specular coefficients (ASSUMED;
# SRP is a coast-arc perturbation here, orders below drag in a pass).
const SRP_DIFFUSE = 0.1
const SRP_SPECULAR = 0.1

# Both faces of the panels and all six faces of the bus, so the plate facing the Sun
# is always one of them.
function add_srp_facets!(sc)
    for link in sc.links
        d = link.dims
        faces = link.root ?
            ((SVector(1.0, 0.0, 0.0), d[2] * d[3], d[1] / 2), (SVector(0.0, 1.0, 0.0), d[1] * d[3], d[2] / 2),
             (SVector(0.0, 0.0, 1.0), d[1] * d[2], d[3] / 2)) :
            ((SVector(1.0, 0.0, 0.0), d[2] * d[3], d[1] / 2),)
        for (n, area, offset) in faces, s in (1.0, -1.0)
            SM.add_facet!(link, SM.Facet(area=area, normal_vector=MVector{3, Float64}(s * n),
                cp=MVector{3, Float64}(s * offset * n), ρ=SRP_DIFFUSE, δ=SRP_SPECULAR))
        end
    end
    return sc
end

# make_three_body_spacecraft stores the bus inertia alone as the spacecraft's.
# Panels at +-2.24 m add about a third to Ixx and Izz, so the spacecraft's inertia is
# the bus plus the panels about the (symmetric, hence bus-centered) center of mass.
# Panel rotation about their offset axis changes it by less than 3 kg m^2 (under 1%),
# which is neglected.
function composite_inertia(sc)
    J = zero(SMatrix{3, 3, Float64, 9})
    for link in sc.links
        R = link.root ? SMatrix{3, 3, Float64, 9}(I) : SM.rot(SVector{4, Float64}(link.q...))'
        d = SVector{3, Float64}(link.r)
        J += R * link.inertia * R' + link.m * (dot(d, d) * I - d * d')
    end
    return J
end

# Body axes equal the LVLH axes (x forward, y opposite the angular momentum, z
# nadir): the inertial-to-body quaternion and body rate that hold the target of the
# attitude controller exactly.
function lvlh_attitude(r::SVector{3, Float64}, v::SVector{3, Float64})
    z = -r / norm(r)
    y = normalize(cross(z, v))
    x = cross(y, z)
    R_li = SMatrix{3, 3, Float64, 9}(x[1], y[1], z[1], x[2], y[2], z[2], x[3], y[3], z[3])
    return SM.dcm_to_quaternion(R_li), R_li * (cross(r, v) / dot(r, r))
end

const TARGET_Q_LB = SVector{4, Float64}(0.0, 0.0, 0.0, 1.0)   # body = LVLH

# Random draws of a sample: three orbit scatter draws per spacecraft, then one
# center-of-pressure direction angle per spacecraft, all made in a fixed order
# so a subset run of the same sample starts every member from the same state. The
# stream depends on the spacecraft count only through its length, so the first
# draws of a larger constellation equal those of a smaller one.
function sample_draws(sample_index::Integer, layout::Layout)
    rng = MersenneTwister(20261215 + 1009 * Int(sample_index))
    n = layout.n_aero + layout.n_vac   # not the companions, so they leave the others' draws unchanged
    orbit = [(randn(rng), randn(rng), randn(rng)) for _ in 1:n]
    cop_angle = [2pi * rand(rng) for _ in 1:n]
    return (orbit=orbit, cop_angle=cop_angle)
end

# Initial condition of spacecraft k for a sample, attitude aligned with the target.
function initial_condition(planet, k::Integer, sample_index::Integer, layout::Layout)
    h = host(k, layout)
    orbit = nominal_orbit(planet, h, layout)
    σ = dispersion_sigma(h, layout)
    z = sample_index == 0 ? (0.0, 0.0, 0.0) : sample_draws(sample_index, layout).orbit[h]
    rp = planet.Rp_e + orbit.rp_alt + z[1] * σ.rp_alt
    ra = orbit.ra + z[2] * σ.ra
    M = orbit.M + z[3] * σ.M
    is_companion(k, layout) && (M = trailing_mean_anomaly_deg(ra, rp, M))
    elements = (ra=ra, rp=rp, i=orbit.i, ω=orbit.ω, Ω=orbit.Ω, M=M)
    unoriented = InitialCondition(; elements...)
    r, v = SpaceAGORA.orbital_elements_to_cartesian(unoriented, planet)
    q, ω_body = lvlh_attitude(SVector{3, Float64}(r), SVector{3, Float64}(v))
    return InitialCondition(; elements..., q=q, ang_vel=ω_body)
end

# The bus's center of pressure sits COP_OFFSET_M from the center of mass, in the
# plane perpendicular to the flow (the body x axis in the LVLH hold), so drag has a
# lever arm about both y and z. The magnitude is ASSUMED (0.10 m, about 5% of the bus
# length); the direction is 45 degrees from y in the y-z plane for sample 0 and a
# uniform angle per sample and spacecraft otherwise. It is modeled as the root
# link's `cop_offset_b`, the aerodynamic model's own center-of-pressure input: a
# center-of-mass shift would also move the inertia, gravity-gradient and SRP levers
# and the builder has no support for it.
const COP_OFFSET_M = 0.10
function cop_offset(k::Integer, sample_index::Integer, layout::Layout)
    φ = sample_index == 0 ? pi / 4 : sample_draws(sample_index, layout).cop_angle[host(k, layout)]
    return SVector{3, Float64}(0.0, COP_OFFSET_M * cos(φ), COP_OFFSET_M * sin(φ))
end

# Ids are 100 + k for aerobrakers and the next hundred above them for vacuum
# spacecraft (200 + j in the original 4 + 4 scenario), so they never collide.
function build_spacecraft(planet, k::Integer, sample_index::Integer, layout::Layout)
    sc = make_three_body_spacecraft(
        bus_dims=_BUS_DIMS,
        panel_dims=_PANEL_DIMS,
        bus_mass=391.0,
        panel_mass_each=10.0,
        panel_offset_y=2.6 / 2.0 + 3.76 / 4.0,
        ic=initial_condition(planet, k, sample_index, layout),
        reflection_coefficient=0.9,
        prop_mass=50.0,
        id=is_companion(k, layout) ? 1000 + host(k, layout) : is_aerobraker(k, layout) ? 100 + k : 100 * (layout.n_aero ÷ 100 + 2) + (k - layout.n_aero),
    )
    add_srp_facets!(sc)
    sc.inertia_tensor = composite_inertia(sc)
    sc.links[1].cop_offset_b .= cop_offset(k, sample_index, layout)
    return sc
end

# Momentum unloading by thrusters (ASSUMED): a proportional law of gain 0.3 1/s
# (3 s time constant) and a per-axis torque limit of 2.0 N m, above the 1.0-1.3 N m
# peak aerodynamic torque the 0.10 m center-of-pressure offset produces. The
# first choice, 0.01 1/s and 0.5 N m, let the wheel momentum reach 70 N m s;
# 0.3 and 2.0 hold it to 3.3 N m s (aerobraker 1, sample 0, run_pilot.jl).
const UNLOAD_GAIN_NMS_PER_NMS = 0.3
const THRUSTER_TORQUE_MAX_NM = 2.0

"""
    attitude_controller(sc, index)

The reaction-wheel LVLH attitude hold of spacecraft `index`. The one place that
builds it, so momentum unloading is a change here. Gains are ASSUMED: a closed
loop J*theta'' + c*theta' + k*theta with natural frequency 0.5 rad/s (the
aerodynamic torque of the center-of-pressure offset needs a stiffness of about
J*wn^2 = 65 N m/rad to hold the attitude within 1 degree; wn = 0.1 left 14.5
degrees of error, 0.3 left 1.3, 0.5 leaves 0.48) and damping 0.9. The
controller's `kq*qv*qs` is about `kq*theta/2`, so `kq = -2 J wn^2`,
`kw = -2 zeta wn J`; `ki = 0.01 kq`. At the 3 Hz tick `wn*dt` is 0.17. The unloading
changes where the commanded torque comes from (wheels or thrusters), not the
attitude: the error was identical for every unloading setting tried.
"""
function attitude_controller(sc, index::Integer)
    J = sc.inertia_tensor
    ωn, ζ = 0.5, 0.9
    jdiag = SVector{3, Float64}(J[1, 1], J[2, 2], J[3, 3])
    kq = -2 * ωn^2 * jdiag
    kq_coast = -2 * COAST_WN_RAD_S^2 * jdiag
    coast = GNC_GATE === :in_atmosphere ?
        (coast_gains=(kw=-2 * ζ * COAST_WN_RAD_S * jdiag, kq=kq_coast, ki=0.01 * kq_coast, k_mm=COAST_UNLOAD_GAIN_NMS_PER_NMS), coast_period_s=COAST_PERIOD_S) : (;)
    return SM.ControlHooks.QuaternionPIDAttitudeControlModel(
        spacecraft_index=index, inertia=J,
        kw=-2 * ζ * ωn * jdiag, kq=kq, ki=0.01 * kq,
        target_times_s=[0.0], target_q_lb=[TARGET_Q_LB],
        k_mm=UNLOAD_GAIN_NMS_PER_NMS, unloading_actuator=:thrusters,
        thruster_torque_max_nm=THRUSTER_TORQUE_MAX_NM; coast...)
end

# ---- save fields ---------------------------------------------------------

_edg_control(integrator) = integrator.p.args.control_model.control_effectors[1]
_attitude_control(integrator, i::Int) = integrator.p.args.control_model.control_effectors[1 + i]
_spacecraft(integrator) = integrator.p.args.dynamics_model.spacecraft

function _per_satellite(name::Symbol, f)
    return SaveField(name, (u, t, integrator) -> [f(u, t, integrator, i) for i in eachindex(_spacecraft(integrator))];
        per_satellite=true, column_prefix=String(name))
end

_edg_mode_code(mode::Symbol)::Float64 =
    mode == :targeting ? 2.0 : mode == :max_energy_depletion ? 1.0 : mode == :safe_low_drag ? -1.0 : 0.0

function _attitude_error_rad(u, i::Int)
    s = u.sc[i]
    q = SVector{4, Float64}(s.q)
    err = SM.QuaternionMath.lvlh_error_quaternion(SVector{3, Float64}(s.pos), SVector{3, Float64}(s.vel), q / norm(q), TARGET_Q_LB)
    err === nothing && return NaN
    return 2 * atan(norm(err[1][SOneTo(3)]), err[1][4])
end

# The incidence the aerodynamic model evaluates (aerodynamic_wrench_models.jl,
# `_aero_link_angles`): atan(vx, vz) of the planet-relative velocity in each link's
# frame. GRAM's wind is not included, so this is the incidence the panel would see
# in still, co-rotating air. Order: root alpha, link 2 alpha, link 3 alpha, root
# sideslip, in rad.
function _flow_incidence_rad(u, t, integrator, i::Int, et0::Float64)
    p = integrator.p
    env = p.args.environment_model
    s = u.sc[i]
    q = SVector{4, Float64}(s.q)
    q = q / norm(q)
    et = et0 + t
    l_pi = ephemerides_frame_lpi(env.ephemerides_model, env.planet, et)
    _, vel_pp = SM.FrameTransforms.r_intor_p!(SVector{3, Float64}(s.pos), SVector{3, Float64}(s.vel), env.planet, et, env.ephemerides_model)
    v_rel_inertial = l_pi' * vel_pp
    R_root = SM.rot(q)'                                      # body to inertial
    links = _spacecraft(integrator)[i].links
    in_link(k) = (R = k == 1 ? R_root : R_root * SM.rot(SVector{4, Float64}(links[k].q...))'; R' * v_rel_inertial)
    vr, v2, v3 = in_link(1), in_link(2), in_link(3)
    return SVector{4, Float64}(atan(vr[1], vr[3]), atan(v2[1], v2[3]), atan(v3[1], v3[3]), atan(vr[2], hypot(vr[1], vr[3])))
end

# The thermal model's heat rate and heat load of every link (bus, panel 1, panel 2):
# the engine's own per-link buffer and state, which its sc<i>_heat_rate and
# sc<i>_heat_load fields reduce to a maximum over links.
function link_heat_save_fields()
    return [
        _per_satellite(:heat_rate_link_w_cm2, (u, t, integrator, i) -> SVector{3, Float64}(integrator.p.shared_buffers.heat_rates[i])),
        _per_satellite(:heat_load_link_j_cm2, (u, t, integrator, i) -> SVector{3, Float64}(u.sc[i].heat_loads)),
    ]
end

# Energy-depletion fields, as in the Odyssey example.
function edg_save_fields()
    edg_field(name, f) = _per_satellite(name, (u, t, integrator, i) -> f(_edg_control(integrator).state, i))
    return [
        _per_satellite(:panel_alpha_rad, (u, t, integrator, i) -> SVector{2, Float64}(
            _spacecraft(integrator)[i].links[2].α, _spacecraft(integrator)[i].links[3].α)),
        edg_field(:edg_mode_code, (s, i) -> _edg_mode_code(s.selected_mode[i])),
        edg_field(:edg_controlled_heat_rate_w_cm2, (s, i) -> s.last_heat_rate_w_cm2[i]),
        edg_field(:edg_controlled_heat_load_j_cm2, (s, i) -> s.last_heat_load_j_cm2[i]),
        edg_field(:edg_structural_load_pa, (s, i) -> s.last_structural_load_pa[i]),
    ]
end

# The aerodynamic torque about the center of mass in the body frame, evaluated at the
# saved state with the engine's own wrench path (so a missing torque path would show
# up as zero here). Reaches the engine's `_evaluate_dynamic_effector`, which has no
# public equivalent; a diagnostic of this study, not part of the scenario.
function _aero_torque_body(u, t, integrator, i::Int)
    p = integrator.p
    engine = SpaceAGORA.SimulationEngine
    aero = only(e for e in p.args.dynamics_model.dynamic_effectors if e isa AerodynamicCoefficientfM)
    sample = engine.build_state_sample(u.sc[i], p.args.dynamics_model.spacecraft[i], true, i)
    return engine._evaluate_dynamic_effector(aero, u.sc[i], sample, p, i, Float64(t))[2]
end

# Attitude and wheel fields: the error angle to the LVLH target, the wheel momentum
# and torque of each spacecraft's attitude controller, and the incidence check.
function attitude_save_fields(et0::Float64)
    return [
        _per_satellite(:aero_torque_nm, (u, t, integrator, i) -> _aero_torque_body(u, t, integrator, i)),
        _per_satellite(:attitude_error_rad, (u, t, integrator, i) -> _attitude_error_rad(u, i)),
        _per_satellite(:wheel_h_nms, (u, t, integrator, i) -> _attitude_control(integrator, i).h_wheels),
        _per_satellite(:unload_impulse_nms, (u, t, integrator, i) -> _attitude_control(integrator, i).unload_impulse_nms),
        _per_satellite(:wheel_torque_nm, (u, t, integrator, i) -> _attitude_control(integrator, i).held_wheel_torque_body),
        _per_satellite(:flow_incidence_rad, (u, t, integrator, i) -> _flow_incidence_rad(u, t, integrator, i, et0)),
    ]
end

# ---- configuration -------------------------------------------------------

function _configuration(; planet, spacecraft, effectors, density_model, orientation_sim::Bool,
        control_effectors, mission_time_s::Float64, results_directory::String, results::Bool=true,
        interlink_options=(;))
    environment = EnvironmentModel(
        planet=planet, EI=EI_KM, density_model=density_model, ephemerides_model=SpiceEphemeridesModel(),
        thermal_model=MaxwellianHeat(thermal_accomodation_factor=1.0, planet=planet),
        topography=false, topo_degree=0, topo_order=0, wind=true)
    return SimulationConfiguration(
        simulation_settings=SM.SimulationSettings(results=results, verbose=false, generate_plots=false,
            results_directory=results_directory, normalize=false),
        mission_configuration=MissionConfiguration(
            mission_type=MissionTime, keplerian=false, number_of_orbits=1, mission_time=mission_time_s,
            orientation_sim=orientation_sim, num_steps_to_save=1000, data_rate=1.0),
        environment_model=environment,
        dynamics_model=DynamicsModel(spacecraft, effectors),
        guidance_model=GuidanceModel(guidance_effectors=(control_effectors.guidance,), guidance_rates=[CONTROL_PERIOD_S], guidance_gates=[GNC_GATE]),
        navigation_model=NavigationModel(navigation_effectors=(), navigation_rates=Float64[]),
        control_model=ControlModel(control_effectors=control_effectors.control,
            control_rates=fill(CONTROL_PERIOD_S, length(control_effectors.control)),
            control_gates=fill(GNC_GATE, length(control_effectors.control)),
            control_coast_periods=[GNC_GATE === :in_atmosphere && c isa SM.ControlHooks.QuaternionPIDAttitudeControlModel ?
                COAST_PERIOD_S : Inf for c in control_effectors.control]),
        initial_time=INITIAL_TIME,
        integration_tolerances=IntegrationTolerances(reltol_orbit=1e-8, abstol_orbit=1e-8, dt_max_orbit=20.0,
            reltol_atmosphere=1e-8, abstol_atmosphere=1e-8, dt_max_atmosphere=0.2),
        solver_config=SolverConfig(maxiters=50_000_000);
        interlink_options...)
end

# Laser links between each companion and its aerobraker, between the positions the
# two have in `members` (a pair with a missing end is skipped), as the
# `SimulationConfiguration` keywords `interlink_model` and `scheduling_policy_model`
# (none when there is no pair). The scheduler may activate a link only where it
# raises the semimajor axis of the aerobraker, which the companion behind it
# pushes forward.
function companion_links(craft, members, layout::Layout)
    model = InterlinkModel()
    link = LaserMomentumLink(power_w=LINK_POWER_W, magnification=LINK_MAGNIFICATION, range_m=LINK_RANGE_M)
    targets = Int[]
    for k in members
        is_companion(k, layout) || continue
        a, c = findfirst(==(host(k, layout)), members), findfirst(==(k), members)
        a === nothing && continue
        register_link!(model, craft, (a, 1), (c, 1), link)
        push!(targets, a)
    end
    isempty(targets) && return (;)
    return (interlink_model=model, scheduling_policy_model=SemimajorAxisRatePolicy(targets=targets))
end

# Guidance and control shared by every spacecraft of the run.
function _edg_models(n::Int)
    state = AerobrakingEnergyDepletionState(num_sats=n)
    config = edg_config()
    return AerobrakingEnergyDepletionGuidanceModel(config, state), AerobrakingEnergyDepletionControlModel(config, state)
end

# The 6-DOF dynamics: every perturbation on.
function dynamic_effectors(planet)
    return (
        GravitationalHarmonicsModel(50, 50, MARS_HARMONICS_FILE, planet),
        NBodyGravityModel(body_names=("Sun", "Phobos", "Deimos"), primary_body_name="Mars", planet=planet,
            body_mus=(GM_SUN_M3S2, GM_PHOBOS_M3S2, GM_DEIMOS_M3S2)),
        SM.FacetSolarRadiationPressureModel(),
        AerodynamicCoefficientfM(),
        SM.GravityGradientTorqueModel(),
    )
end

"""
    keplerian_period_s()

Two-body period of aerobraker 1's nominal orbit, the unit of the arc length.
"""
function keplerian_period_s(planet)
    a = (APOAPSIS_RADIUS_M + planet.Rp_e + AEROBRAKER_PERIAPSIS_ALT_M) / 2
    return 2pi * sqrt(a^3 / planet.μ)
end

"""
    build_scenario(; n_aerobrakers=4, n_vacuum=4, sample_index=0, n_orbits=1, spacecraft=nothing,
                     companions=0, links=false, mission_time_s=nothing, results=true, diagnostics=true, results_directory) -> (args, save_fields, info)

The mixed-regime constellation of `n_aerobrakers` aerobrakers and `n_vacuum` vacuum
spacecraft, for sample `sample_index` (0 is undispersed; any other index seeds GRAM
and disperses the initial conditions), flown for `n_orbits` periods of aerobraker 1's
orbit plus the phase the last aerobraker starts ahead (90 degrees in the original
4 + 4 scenario) and 300 s of margin, so every aerobraker flies apoapsis, pass and
next apoapsis. `companions=N` appends a companion to each of the first N aerobrakers (numbers after
the vacuum spacecraft): it trails its aerobraker by `COMPANION_TRAIL_M` on the same
orbit with the same physical model. `links=true` joins each such pair by a laser momentum
link (`companion_links`). `spacecraft` selects members by number (default all); a subset starts
from the same states and physics. `mission_time_s` overrides the arc, for short checks.

`results=false` is for timing runs: no results table or CSV is recorded, so
`save_fields` is `nothing`, and only the final state of the returned solution is read.
`diagnostics=false` keeps only the default fields (position, velocity, altitude, ...),
for runs that read nothing else: the heat, EDG and attitude fields cost a re-evaluation
of the aerodynamics at every save.
"""
function build_scenario(; n_aerobrakers::Integer=4, n_vacuum::Integer=4, sample_index::Integer=0,
        n_orbits::Real=1, companions::Integer=0, links::Bool=false, spacecraft=nothing, mission_time_s::Union{Nothing, Real}=nothing,
        results::Bool=true, diagnostics::Bool=true, results_directory::AbstractString)
    layout = Layout(n_aerobrakers, n_vacuum, companions)
    members = collect(Int, something(spacecraft, 1:n_spacecraft(layout)))
    furnish_mars_satellite_kernel!()
    planet = Mars("", SPICE_PATH)
    craft = [build_spacecraft(planet, k, sample_index, layout) for k in members]
    duration = mission_time_s === nothing ?
        (n_orbits + max_phase_deg(layout.n_aero) / 360) * keplerian_period_s(planet) + 300.0 : Float64(mission_time_s)
    guidance, edg_control = _edg_models(length(members))
    attitude = [attitude_controller(sc, i) for (i, sc) in enumerate(craft)]
    args = _configuration(
        planet=planet, spacecraft=craft, effectors=dynamic_effectors(planet),
        density_model=gram_atmosphere_model(gram_seed(sample_index)), orientation_sim=true,
        control_effectors=(guidance=guidance, control=(edg_control, attitude...)),
        mission_time_s=duration, results_directory=String(results_directory), results=results,
        interlink_options=links ? companion_links(craft, members, layout) : (;))
    fields = nothing
    if results
        et0 = ephemerides_epoch_seconds(args.environment_model.ephemerides_model, INITIAL_TIME)
        fields = diagnostics ?
            vcat(default_save_fields(args), link_heat_save_fields(), edg_save_fields(), attitude_save_fields(et0)) :
            default_save_fields(args)
    end
    info = (members=members, aerobraker=[is_aerobraker(k, layout) for k in members], planet=planet,
            period_s=keplerian_period_s(planet), mission_time_s=duration, ei_m=1e3 * EI_KM,
            limits=(heat_rate=HEAT_RATE_LIMIT_W_CM2, heat_load=HEAT_LOAD_LIMIT_J_CM2, structural=STRUCTURAL_LOAD_LIMIT_PA))
    return args, fields, info
end

"""
    build_example_reference(; sample_index=0, mission_time_s, results_directory) -> (args, save_fields)

Aerobraker 1 alone in the physics of the Odyssey energy-depletion example: 3-DOF,
J2 gravity, aerodynamics, same EDG configuration, interface and heat model, on the
same initial orbit and atmosphere as the constellation's aerobraker 1.
"""
function build_example_reference(; sample_index::Integer=0, mission_time_s::Real, results_directory::AbstractString)
    furnish_mars_satellite_kernel!()
    planet = Mars("", SPICE_PATH)
    sc = make_three_body_spacecraft(
        bus_dims=_BUS_DIMS, panel_dims=_PANEL_DIMS, bus_mass=391.0, panel_mass_each=10.0,
        panel_offset_y=2.6 / 2.0 + 3.76 / 4.0, ic=initial_condition(planet, 1, sample_index, DEFAULT_LAYOUT),
        reflection_coefficient=0.9, prop_mass=50.0, id=101)
    guidance, edg_control = _edg_models(1)
    args = _configuration(
        planet=planet, spacecraft=[sc], effectors=(InverseSquaredJ2GravityModel(), AerodynamicCoefficientfM()),
        density_model=gram_atmosphere_model(gram_seed(sample_index)), orientation_sim=false,
        control_effectors=(guidance=guidance, control=(edg_control,)),
        mission_time_s=Float64(mission_time_s), results_directory=String(results_directory))
    return args, vcat(default_save_fields(args), link_heat_save_fields(), edg_save_fields())
end

end # module MarsMixedConstellation
