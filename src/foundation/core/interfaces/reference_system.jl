using LinearAlgebra
using AstroTime
using StaticArrays
using SPICE

# The enclosing aggregator supplies Geodesy, OrbitalGeometry and the Ref
# MOON_BODY_FIXED_FRAME (owned by Planets). This leaf owns frame operations,
# not dependency loading; standalone test sandboxes use
# test/helpers/reference_system_sandbox.jl to supply the same source owners.

const _EARTH_HIGH_PREC_BODY_FIXED_FRAME = "ITRF93"
const _EARTH_FALLBACK_BODY_FIXED_FRAME = "IAU_EARTH"

function _spice_lock()
    mod = @__MODULE__
    while true
        if isdefined(mod, :RuntimeServices)
            return getproperty(mod, :RuntimeServices).SPICE_LOCK
        end
        parent = parentmodule(mod)
        parent === mod && break
        mod = parent
    end
    error("RuntimeServices.SPICE_LOCK not found in module ancestry for reference_system.jl")
end

# Attributed view of the same lock. Frame transforms are the SPICE half of the
# shared native critical section and run per state conversion, so they are the
# site most likely to carry occupancy on a workload with no GRAM in it at all --
# which is exactly the case a density-model-family signature reports as
# lock-free.
function _spice_frame_lock()
    mod = @__MODULE__
    while true
        if isdefined(mod, :RuntimeServices)
            return getproperty(mod, :RuntimeServices).tracked_lock(:spice_frame)
        end
        parent = parentmodule(mod)
        parent === mod && break
        mod = parent
    end
    error("RuntimeServices.tracked_lock not found in module ancestry for reference_system.jl")
end

# eop_iau2000a = fetch_iers_eop(Val(:IAU2000A))

# A planet's `L_PI` is written by the solve that owns it; a planet that never ran
# still holds zeros, and a rotation never has a zero row, so one row is enough to
# tell. Raising here keeps a read outside a solve from returning a zero position.
@inline function _set_frame(planet)
    l_pi = planet.L_PI
    (iszero(l_pi[1, 1]) && iszero(l_pi[1, 2]) && iszero(l_pi[1, 3])) &&
        error("planet.L_PI was never set: it is written by a solve on this planet. " *
              "Outside a solve use the epoch-aware r_intor_p!(r, v, planet, et, ephemerides_model).")
    return l_pi
end

"""
    r_intor_p!(r_i, v_i, planet)

Rotate an inertial state into the planet-fixed frame using `planet.L_PI`, the
frame the last solve on this planet wrote. Throws an `ErrorException` when
`L_PI` was never set (all zeros), instead of returning a zero position. Outside
a solve use `r_intor_p!(r_i, v_i, planet, et, ephemerides_model)`.
"""
function r_intor_p!(r_i::SVector{3, Float64}, v_i::SVector{3, Float64}, planet::T)::Tuple{SVector{3, Float64}, SVector{3, Float64}} where T
    # Legacy fallback when the caller does not have an explicit ephemeris time.
    # From J2000 inertial to PCPF (planet centered/planet fixed).
    # planet.ω is the spin vector in planet-fixed axes (pole = +z), so the
    # transport term is applied after rotating into that frame.
    l_pi = _set_frame(planet)
    r_p = SVector{3, Float64}(l_pi * r_i)
    v_p = SVector{3, Float64}(l_pi * v_i - cross(planet.ω, r_p))
    return r_p, v_p
end

"""
    r_pintor_i(r_p, v_p, planet)

Inverse of the 3-argument [`r_intor_p!`](@ref): planet-fixed to inertial using
`planet.L_PI`. Throws an `ErrorException` when `L_PI` was never set. Outside a
solve use `r_pintor_i(r_p, v_p, planet, et)`.
"""
function r_pintor_i(r_p::SVector{3, Float64}, v_p::SVector{3, Float64}, planet::T)::Tuple{SVector{3, Float64}, SVector{3, Float64}} where T
    # From PCPF (planet centered/planet fixed) to J2000 inertial.
    l_pi = _set_frame(planet)
    r_j2000 = SVector{3, Float64}(l_pi' * r_p)
    v_j2000 = SVector{3, Float64}(l_pi' * (v_p + cross(planet.ω, r_p)))
    return r_j2000, v_j2000
end

@inline function _spice_body_fixed_frame(planet)::String
    return planet.name == "Moon" ? MOON_BODY_FIXED_FRAME[] : (planet.name == "Earth" ? _EARTH_HIGH_PREC_BODY_FIXED_FRAME : "IAU_" * uppercase(planet.name))
end

# Process-wide count of `sxform` calls; see `direct_spice_call_counts` in
# EphemeridesModels for how it is read alongside the pxform and spkpos counts.
const _DIRECT_SXFORM_CALLS = Base.Threads.Atomic{Int}(0)

@inline function _body_fixed_state_xform(from_frame::String, to_frame::String, et::Float64)::SMatrix{6, 6, Float64}
    Base.Threads.atomic_add!(_DIRECT_SXFORM_CALLS, 1)
    return lock(_spice_frame_lock()) do
        SMatrix{6, 6, Float64}(sxform(from_frame, to_frame, et))
    end
end

function _j2000_to_body_fixed_state(
    r_i::SVector{3, Float64},
    v_i::SVector{3, Float64},
    planet,
    et::Float64
)::SVector{6, Float64}
    state = SVector{6, Float64}(r_i[1], r_i[2], r_i[3], v_i[1], v_i[2], v_i[3])
    if planet.name == "Earth"
        try
            return _body_fixed_state_xform("J2000", _EARTH_HIGH_PREC_BODY_FIXED_FRAME, et) * state
        catch
            return _body_fixed_state_xform("J2000", _EARTH_FALLBACK_BODY_FIXED_FRAME, et) * state
        end
    end
    return _body_fixed_state_xform("J2000", _spice_body_fixed_frame(planet), et) * state
end

function _body_fixed_to_j2000_state(
    r_p::SVector{3, Float64},
    v_p::SVector{3, Float64},
    planet,
    et::Float64
)::SVector{6, Float64}
    state = SVector{6, Float64}(r_p[1], r_p[2], r_p[3], v_p[1], v_p[2], v_p[3])
    if planet.name == "Earth"
        try
            return _body_fixed_state_xform(_EARTH_HIGH_PREC_BODY_FIXED_FRAME, "J2000", et) * state
        catch
            return _body_fixed_state_xform(_EARTH_FALLBACK_BODY_FIXED_FRAME, "J2000", et) * state
        end
    end
    return _body_fixed_state_xform(_spice_body_fixed_frame(planet), "J2000", et) * state
end

@inline function _planet_flattening(planet)::Float64
    return (planet.Rp_e - planet.Rp_p) / planet.Rp_e
end

function r_intor_p!(r_i::SVector{3, Float64}, v_i::SVector{3, Float64}, planet, et::Float64)::Tuple{SVector{3, Float64}, SVector{3, Float64}}
    state_fixed = _j2000_to_body_fixed_state(r_i, v_i, planet, et)
    return SVector{3, Float64}(state_fixed[1], state_fixed[2], state_fixed[3]),
        SVector{3, Float64}(state_fixed[4], state_fixed[5], state_fixed[6])
end

function r_intor_p!(
    r_i::SVector{3, Float64},
    v_i::SVector{3, Float64},
    planet,
    et::Float64,
    ephemerides_model
)::Tuple{SVector{3, Float64}, SVector{3, Float64}}
    if ephemerides_requires_spice(ephemerides_model)
        return r_intor_p!(r_i, v_i, planet, et)
    end

    l_pi = ephemerides_frame_lpi(ephemerides_model, planet, et)
    r_p = SVector{3, Float64}(l_pi * r_i)
    # planet.ω is the spin vector in planet-fixed axes; apply the transport term
    # after rotating (identical for the z-spin simple-ephemerides frame).
    v_p = SVector{3, Float64}(l_pi * v_i - cross(planet.ω, r_p))
    return r_p, v_p
end

function r_pintor_i(r_p::SVector{3, Float64}, v_p::SVector{3, Float64}, planet, et::Float64)::Tuple{SVector{3, Float64}, SVector{3, Float64}}
    state_inertial = _body_fixed_to_j2000_state(r_p, v_p, planet, et)
    return SVector{3, Float64}(state_inertial[1], state_inertial[2], state_inertial[3]),
        SVector{3, Float64}(state_inertial[4], state_inertial[5], state_inertial[6])
end

function orbitalelemtorv(oe::SVector{7, Float64}, planet)
    # From orbital element to ECI (Planet Centered Inertial)

    a, e, i, Ω, ω, vi = oe[1], oe[2], oe[3], oe[4], oe[5], oe[6]

    p = a*(1 - e^2)
    h = sqrt(planet.μ * p)

    r_x = (h^2) / planet.μ * (1 / (1 + e * cos(vi))) * SVector{3, Float64}([cos(vi); sin(vi); 0])
    v_x = planet.μ / h * SVector{3, Float64}([-sin(vi); e + cos(vi); 0])
    
    Q = OrbitalGeometry._perifocal_from_inertial(i, ω, Ω)

    R = OrbitalGeometry._inertial_from_perifocal(Q, r_x)
    V = OrbitalGeometry._inertial_from_perifocal(Q, v_x)

    return collect(R), collect(V)
end

function orbitalelemtorv(oe, planet)
    # Overload for InitialCondition struct
    a, e, i, Ω, ω, ν = oe.a, oe.e, oe.i, oe.Ω, oe.ω, oe.ν
    return orbitalelemtorv(SVector{7, Float64}([a, e, i, Ω, ω, ν, 0.0]), planet)
end

"""
    orbital_elements_to_cartesian(initial_condition, planet)

Convert a classical `InitialCondition` to inertial Cartesian position (m) and
velocity (m/s), using the same conversion as the simulation initializer.
`InitialCondition` stores its angular elements in radians; its public
constructor accepts degrees. This is a general orbital-state conversion,
independent of the KS or MPC dynamics.
"""
orbital_elements_to_cartesian(initial_condition, planet) =
    orbitalelemtorv(initial_condition, planet)


@inline function _wrap_2pi(θ::Float64)::Float64
    θw = mod(θ, 2pi)
    return θw < 0 ? θw + 2pi : θw
end

@inline function _safe_acos(x::Float64)::Float64
    return acos(clamp(x, -1.0, 1.0))
end

function _rvtoorbitalelement_core(r::SVector, v::SVector, planet)
    # Robust conversion from inertial Cartesian state to classical orbital elements.
    # Handles circular/equatorial singular cases by setting ω = 0 and using
    # argument of latitude (or true longitude) as ν.
    r64 = SVector{3, Float64}(r)
    v64 = SVector{3, Float64}(v)

    rmag = norm(r64)
    h = cross(r64, v64)
    hmag = norm(h)
    k̂ = SVector{3, Float64}(0.0, 0.0, 1.0)
    n = cross(k̂, h)
    nmag = norm(n)

    ϵ = dot(v64, v64) / 2 - planet.μ / rmag
    a = -planet.μ / (2 * ϵ)

    e_vec = cross(v64, h) / planet.μ - r64 / rmag
    e = norm(e_vec)

    i = _safe_acos(h[3] / hmag)

    tol_e = 1e-12
    tol_n = 1e-12
    circular = e <= tol_e
    equatorial = nmag <= tol_n

    if equatorial
        Ω = 0.0
    else
        Ω = _wrap_2pi(atan(n[2], n[1]))
    end

    if circular
        ω = 0.0
    elseif equatorial
        # Equatorial elliptical: argument of periapsis from x-axis.
        ω = _wrap_2pi(atan(e_vec[2], e_vec[1]))
    else
        ω = _safe_acos(dot(n, e_vec) / (nmag * e))
        if e_vec[3] < 0
            ω = 2pi - ω
        end
    end

    if circular
        if equatorial
            # Circular equatorial: use true longitude.
            ν = _wrap_2pi(atan(r64[2], r64[1]))
        else
            # Circular inclined: use argument of latitude.
            ν = _safe_acos(dot(n, r64) / (nmag * rmag))
            if r64[3] < 0
                ν = 2pi - ν
            end
        end
    else
        ν = _safe_acos(dot(e_vec, r64) / (e * rmag))
        if dot(r64, v64) < 0
            ν = 2pi - ν
        end
    end

    return a, e, i, Ω, ω, ν
end

function rvtoorbitalelement(r::SVector, v::SVector, m::Float64, planet)
    a, e, i, Ω, ω, ν = _rvtoorbitalelement_core(r, v, planet)
    return SVector{7, Float64}([a, e, i, Ω, ω, ν, m])
end

function rvtoorbitalelement(r::SVector, v::SVector, planet)
    a, e, i, Ω, ω, ν = _rvtoorbitalelement_core(r, v, planet)
    return SVector{6, Float64}([a, e, i, Ω, ω, ν])
end

@noinline function rtolatlong(r_p::SVector{3, Float64}, planet, spherical_harmonic_topography::Bool=false)
    # From PCPF to LLA through Bowring's method https://www.mathworks.com/help/aeroblks/ecefpositiontolla.html;jsessionid=2ae36964c7d5f2115d2c21286db0?nocookie=true
    x_p = r_p[1]
    y_p = r_p[2]
    z_p = r_p[3]

    f = _planet_flattening(planet)
    e2 = 1 - (1 - f)^2
    ep2 = e2 / (1 - e2)
    p_xy = sqrt(x_p^2 + y_p^2)

    lat = Geodesy._bowring_latitude(z_p, p_xy, e2, ep2, planet)

    #Calculate longitude
    lon = atan(y_p, x_p)
    # Calculate Altitude
    if !spherical_harmonic_topography
        N = planet.Rp_e / sqrt(1 - e2*sin(lat)^2)
        # Bowring closed form: h = p·cosφ + (z + e²·N·sinφ)·sinφ − N.
        alt = Geodesy._bowring_altitude(p_xy, z_p, e2, N, lat)
    else
        # Legacy duck-typed topography contract (see the sandbox test in suite
        # 03): the 6-arg planet.topography_function receives the includer
        # module's `args` global when one exists; previously an includer
        # without that global got an UndefVarError here.
        topo_args = isdefined(@__MODULE__, :args) ? getfield(@__MODULE__, :args) : nothing
        alt = norm(r_p) - planet.topography_function(topo_args,
                                                     planet.Clm_topo,
                                                     planet.Slm_topo,
                                                     lat,
                                                     lon,
                                                     planet.A_topo)
    end

    # Built from its elements: a vector literal converted to a static vector
    # is a heap allocation that only some compilations elide, and this runs
    # on every planet-frame sample of the right-hand side.
    return SVector{3, Float64}(alt, lat, lon)
end

function rtolatlong(r_p::SVector{3, Float64}, planet, ephemerides_model)
    return rtolatlong(r_p, planet)
end
function rtolatlongrad(r_p, planet)
    # Same as previous function, but returns radius instead of altitude and planetocentric latitude and longitude
    # From PCPF to LLA through Bowring's method https://www.mathworks.com/help/aeroblks/ecefpositiontolla.html;jsessionid=2ae36964c7d5f2115d2c21286db0?nocookie=true
    x_p = r_p[1]
    y_p = r_p[2]
    z_p = r_p[3]

    r = sqrt(x_p^2 + y_p^2)
    lat = asin(z_p / norm(r_p))

    #Calculate longitude
    lon = atan(y_p, x_p)
    
    r = norm(r_p)
    
    return SVector{3, Float64}(r, lat, lon)
end

function latlongtoNED(H_LAN_LON)
    lon = H_LAN_LON[3]
    lat = H_LAN_LON[2]

    # Compute first in xyz coordinates(z: north pole, x - z plane: contains r, y: completes right - handed set)
    uDxyz = SVector{3, Float64}(-cos(lat), 0.0, -sin(lat))
    uNxyz = SVector{3, Float64}(-sin(lat), 0.0, cos(lat))
    uExyz = SVector{3, Float64}(0.0, 1.0, 0.0)

    # Rotate by longitude to change to PCPF frame
    L3 = @SMatrix [cos(lon) -sin(lon) 0.0;
          sin(lon) cos(lon) 0.0;
          0.0 0.0 1.0]

    uN = L3 * uNxyz
    uE = L3 * uExyz
    uD = L3 * uDxyz

    return SVector{3, SVector{3, Float64}}(uD, uN, uE)
end

# function inertialToLVLHFromOE(a::Float64, e::Float64, i::Float64, ω::Float64, Ω::Float64, ν::Float64)::SVector{4, Float64}
#     """
#     Determine the quaternion from the inertial frame to the LVLH frame based on the orbital elements

#     Args:
#         a::Float64 : Semimajor axis
#         e::Float64 : Eccentricity
#         i::Float64 : Inclination, rad
#         ω::Float64 : Argument of periapsis, rad
#         Ω::Float64 : RAAN, rad 
#         ν::Float64 : True anomaly, rad

#     Returns:
#         q::SVector{4, Float64} : Quaternion expressing rotation from inertial to body frame
    # """


"""
    orbital_elements_to_lvlh_quaternion(raan, inclination, arg_of_perigee, true_anomaly)

Calculates the quaternion representing the rotation from the inertial frame to the 
Local-Vertical/Local-Horizontal (LVLH) frame.

The LVLH frame is defined as:
- Z-axis: Points from the satellite to the Earth's center (nadir).
- Y-axis: Opposite to the orbital angular momentum vector.
- X-axis: Completes the right-handed system (generally in the velocity direction).

The resulting quaternion `q` transforms a vector `v_inertial` to `v_lvlh`.

# Arguments
- `raan::Float64`: Right Ascension of the Ascending Node (Ω) in radians.
- `inclination::Float64`: Inclination (i) in radians.
- `arg_of_perigee::Float64`: Argument of Perigee (ω) in radians.
- `true_anomaly::Float64`: True Anomaly (ν) in radians.

# Returns
- `Vector{Float64}`: A 4-element quaternion `[qx, qy, qz, qw]`.
"""
function orbital_elements_to_lvlh_quaternion(
    raan::Float64,
    inclination::Float64,
    arg_of_perigee::Float64,
    true_anomaly::Float64
)::SVector{4, Float64}

    # 1. Calculate Argument of Latitude (u)
    u = arg_of_perigee + true_anomaly

    # Pre-compute sines and cosines for clarity and efficiency
    su = sin(u)
    cu = cos(u)
    si = sin(inclination)
    ci = cos(inclination)
    sO = sin(raan)
    cO = cos(raan)

    # 2. Find LVLH axes in the inertial frame
    
    # Position unit vector (r_hat) in inertial frame
    r_hat_inertial = SVector{3, Float64}([
        cO * cu - sO * su * ci;
        sO * cu + cO * su * ci;
        su * si
    ])

    # Angular momentum unit vector (h_hat) in inertial frame
    h_hat_inertial = SVector{3, Float64}([
        sO * si;
        -cO * si;
        ci
    ])

    # Define LVLH axes based on r_hat and h_hat
    z_lvlh = -r_hat_inertial
    y_lvlh = -h_hat_inertial
    x_lvlh = cross(y_lvlh, z_lvlh)
    
    # Normalize to ensure perfect orthogonality due to potential floating point errors
    x_lvlh = normalize(x_lvlh)

    # 3. Construct the Direction Cosine Matrix (DCM) from Inertial to LVLH
    # The rows of the DCM are the basis vectors of the new frame (LVLH)
    # expressed in the old frame's (Inertial) coordinates.
    C = SMatrix{3, 3, Float64}([
        x_lvlh';
        y_lvlh';
        z_lvlh'
    ])

    # 4. Convert DCM to a quaternion (numerically stable method)
    trace = tr(C) # Trace of the matrix
    
    if trace > 0
        S = sqrt(trace + 1.0) * 2
        qw = 0.25 * S
        qx = (C[3, 2] - C[2, 3]) / S
        qy = (C[1, 3] - C[3, 1]) / S
        qz = (C[2, 1] - C[1, 2]) / S
    elseif (C[1, 1] > C[2, 2]) && (C[1, 1] > C[3, 3])
        S = sqrt(1.0 + C[1, 1] - C[2, 2] - C[3, 3]) * 2
        qw = (C[3, 2] - C[2, 3]) / S
        qx = 0.25 * S
        qy = (C[1, 2] + C[2, 1]) / S
        qz = (C[1, 3] + C[3, 1]) / S
    elseif C[2, 2] > C[3, 3]
        S = sqrt(1.0 + C[2, 2] - C[1, 1] - C[3, 3]) * 2
        qw = (C[1, 3] - C[3, 1]) / S
        qx = (C[1, 2] + C[2, 1]) / S
        qy = 0.25 * S
        qz = (C[2, 3] + C[3, 2]) / S
    else
        S = sqrt(1.0 + C[3, 3] - C[1, 1] - C[2, 2]) * 2
        qw = (C[2, 1] - C[1, 2]) / S
        qx = (C[1, 3] + C[3, 1]) / S
        qy = (C[2, 3] + C[3, 2]) / S
        qz = 0.25 * S
    end

    quaternion = SVector{4, Float64}([qx, qy, qz, qw])
    return normalize(quaternion) # Final normalization for safety
end

# -----------------------------------------------------------------------------
# RPO / HCW reference-frame utilities
# -----------------------------------------------------------------------------

"""
    rtn_dcm_from_inertial(r_target_ii, v_target_ii)

Return the direction-cosine matrix whose columns are the RTN basis vectors
expressed in the inertial frame. The RTN convention used here is the HCW/RPO
convention: radial, along-track, cross-track.
"""
function rtn_dcm_from_inertial(r_target_ii, v_target_ii)::SMatrix{3, 3, Float64}
    r = SVector{3, Float64}(r_target_ii)
    v = SVector{3, Float64}(v_target_ii)
    r_norm = norm(r)
    h = cross(r, v)
    h_norm = norm(h)
    if r_norm <= eps(Float64) || h_norm <= eps(Float64)
        throw(ArgumentError("RTN frame requires nonzero target position and angular momentum."))
    end

    r_hat = r / r_norm
    n_hat = h / h_norm
    t_hat = normalize(cross(n_hat, r_hat))
    return SMatrix{3, 3, Float64}(hcat(r_hat, t_hat, n_hat))
end

@inline function _rtn_rate_rad_s(r_target_ii, v_target_ii)::Float64
    r = SVector{3, Float64}(r_target_ii)
    v = SVector{3, Float64}(v_target_ii)
    r2 = dot(r, r)
    r2 <= eps(Float64) && throw(ArgumentError("RTN frame rate requires nonzero target position."))
    return norm(cross(r, v)) / r2
end

"""
    inertial_to_rtn_relative_state(r_chaser_ii, v_chaser_ii, r_target_ii, v_target_ii)

Convert inertial chaser/target states to an HCW-style RTN relative state
`[r_R, r_T, r_N, v_R, v_T, v_N]`.
"""
function inertial_to_rtn_relative_state(
    r_chaser_ii,
    v_chaser_ii,
    r_target_ii,
    v_target_ii,
)::SVector{6, Float64}
    C = rtn_dcm_from_inertial(r_target_ii, v_target_ii)
    n = _rtn_rate_rad_s(r_target_ii, v_target_ii)
    r_rel_ii = SVector{3, Float64}(r_chaser_ii) - SVector{3, Float64}(r_target_ii)
    v_rel_ii = SVector{3, Float64}(v_chaser_ii) - SVector{3, Float64}(v_target_ii)
    r_rel_rtn = C' * r_rel_ii
    v_rel_rtn = C' * v_rel_ii - cross(SVector{3, Float64}(0.0, 0.0, n), r_rel_rtn)
    return SVector{6, Float64}(
        r_rel_rtn[1], r_rel_rtn[2], r_rel_rtn[3],
        v_rel_rtn[1], v_rel_rtn[2], v_rel_rtn[3],
    )
end

"""
    rtn_to_inertial_relative_state(r_rel_rtn, v_rel_rtn, r_target_ii, v_target_ii)

Convert an RTN relative position/velocity into inertial chaser position and
velocity using the target inertial state.
"""
function rtn_to_inertial_relative_state(
    r_rel_rtn,
    v_rel_rtn,
    r_target_ii,
    v_target_ii,
)::Tuple{SVector{3, Float64}, SVector{3, Float64}}
    C = rtn_dcm_from_inertial(r_target_ii, v_target_ii)
    n = _rtn_rate_rad_s(r_target_ii, v_target_ii)
    r_rel = SVector{3, Float64}(r_rel_rtn)
    v_rel = SVector{3, Float64}(v_rel_rtn)
    r_chaser = SVector{3, Float64}(r_target_ii) + C * r_rel
    v_chaser = SVector{3, Float64}(v_target_ii) +
        C * (v_rel + cross(SVector{3, Float64}(0.0, 0.0, n), r_rel))
    return r_chaser, v_chaser
end

"""
    rtn_accel_to_inertial(a_rtn, r_target_ii, v_target_ii)

Rotate an acceleration command from RTN coordinates to the inertial frame.
"""
function rtn_accel_to_inertial(a_rtn, r_target_ii, v_target_ii)::SVector{3, Float64}
    return rtn_dcm_from_inertial(r_target_ii, v_target_ii) * SVector{3, Float64}(a_rtn)
end

"""
    planet_fixed_to_geodetic(planet, position_pp) -> (altitude_m, latitude_rad, longitude_rad)

Convert a planet-fixed Cartesian position in metres to altitude above the
planet's reference ellipsoid and geodetic latitude/longitude in radians.
Uses the same ellipsoid conversion as simulation atmosphere sampling; terrain
height is not subtracted. The position must contain three components.
"""
planet_fixed_to_geodetic(planet, position_pp) =
    rtolatlong(SVector{3,Float64}(position_pp), planet)
