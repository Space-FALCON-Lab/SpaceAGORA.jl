# Interpolation of the sampled ephemeris tables (`SRPSunEphemerisCache`,
# `NBodyEphemerisCache`, `PlanetFrameEphemerisCache`).
#
# A Runge-Kutta stage evaluates the right-hand side at several times inside one
# step, so the tables are read at arbitrary times between samples. Each lookup
# fits the cubic Lagrange polynomial through the four samples nearest the query
# (two on each side; shifted inward at the two ends of the table, so the edge
# segments are cubic too). The error is O(h^4) in the sample spacing h, against
# O(h^3) for the Catmull-Rom spline this replaced and O(h^2) for the linear fit
# it used on the first and last segment; the measured errors are pinned in
# test/unit/dynamics/ephemeris_interpolation_tests.jl. The spacing need not be
# uniform.

@inline function _interp_vec3_linear(
    p0::SVector{3, Float64},
    p1::SVector{3, Float64},
    tau::Float64
)::SVector{3, Float64}
    return p0 + tau * (p1 - p0)
end

# Index of the first of the four samples used for a query between samples `idx`
# and `idx + 1` of an `n`-sample table (`n >= 4`).
@inline _lagrange4_first(idx::Int, n::Int)::Int = clamp(idx - 1, 1, n - 3)

@inline function _interp_lagrange4(
    t0::Float64, t1::Float64, t2::Float64, t3::Float64,
    v0::SVector{N, Float64}, v1::SVector{N, Float64}, v2::SVector{N, Float64}, v3::SVector{N, Float64},
    t::Float64,
)::SVector{N, Float64} where {N}
    w0 = (t - t1) * (t - t2) * (t - t3) / ((t0 - t1) * (t0 - t2) * (t0 - t3))
    w1 = (t - t0) * (t - t2) * (t - t3) / ((t1 - t0) * (t1 - t2) * (t1 - t3))
    w2 = (t - t0) * (t - t1) * (t - t3) / ((t2 - t0) * (t2 - t1) * (t2 - t3))
    w3 = (t - t0) * (t - t1) * (t - t2) / ((t3 - t0) * (t3 - t1) * (t3 - t2))
    return w0 * v0 + w1 * v1 + w2 * v2 + w3 * v3
end

# `positions(k)` is the table's k-th sample; the four-sample window and the
# linear fallback for a table too short for it are shared by the Sun and
# third-body tables.
@inline function _interp_position_table(
    positions,
    ets::Vector{Float64},
    idx::Int,
    et::Float64,
)::SVector{3, Float64}
    n = length(ets)
    if n < 4
        tau = (et - ets[idx]) / (ets[idx + 1] - ets[idx])
        return _interp_vec3_linear(positions(idx), positions(idx + 1), tau)
    end
    j = _lagrange4_first(idx, n)
    return _interp_lagrange4(
        ets[j], ets[j + 1], ets[j + 2], ets[j + 3],
        positions(j), positions(j + 1), positions(j + 2), positions(j + 3), et,
    )
end

# The planet's inertial-to-fixed rotation at `et` from the quaternion table, or
# `nothing` outside the table.
#
# Compiled once and never inlined: the serial route and the flat route's
# pre-fill call this from different sites, and LLVM decides per compilation
# context whether the muladd products inside StaticArrays operations are fused.
# One body keeps the two routes bit-identical.
@noinline function _planet_lpi_from_cache(cache::PlanetFrameEphemerisCache, et::Float64)::Union{Nothing, SMatrix{3, 3, Float64}}
    ets = cache.ets
    n = length(ets)
    n >= 2 || return nothing
    if et < ets[1] || et > ets[n]
        return nothing
    end

    idx = searchsortedlast(ets, et)
    if idx <= 0
        return nothing
    elseif idx >= n
        return rot(cache.quaternions[n])
    end
    if ets[idx + 1] <= ets[idx]
        return rot(cache.quaternions[idx])
    end

    qs = cache.quaternions
    if n < 4
        α = (et - ets[idx]) / (ets[idx + 1] - ets[idx])
        q0 = qs[idx]
        q1 = dot(q0, qs[idx + 1]) < 0.0 ? -qs[idx + 1] : qs[idx + 1]
        return rot(normalize((1.0 - α) * q0 + α * q1))
    end
    # q and -q are one rotation: put each neighbor on the hemisphere of the
    # previous one so the fit does not pass through the antipode.
    j = _lagrange4_first(idx, n)
    q0 = qs[j]
    q1 = dot(q0, qs[j + 1]) < 0.0 ? -qs[j + 1] : qs[j + 1]
    q2 = dot(q1, qs[j + 2]) < 0.0 ? -qs[j + 2] : qs[j + 2]
    q3 = dot(q2, qs[j + 3]) < 0.0 ? -qs[j + 3] : qs[j + 3]
    q = _interp_lagrange4(ets[j], ets[j + 1], ets[j + 2], ets[j + 3], q0, q1, q2, q3, et)
    return rot(normalize(q))
end

# The planet's inertial-to-fixed rotation at epoch `et`: the table when it
# covers `et`, otherwise the ephemerides backend (counted as a SPICE call when
# the backend is SPICE). The one lookup every right-hand-side consumer of the
# planet frame goes through, so a table hit means the same on every route.
@inline function _planet_lpi_at_et(planet, ephemerides_model, shared, et::Float64)::SMatrix{3, 3, Float64, 9}
    cache = shared.planet_frame_ephemeris_cache[]
    if cache isa PlanetFrameEphemerisCache
        cached = _planet_lpi_from_cache(cache, et)
        cached === nothing || return cached
    end
    if ephemerides_requires_spice(ephemerides_model)
        Base.Threads.atomic_add!(shared.spice_runtime_counters.planet_pxform_runtime_calls, 1)
    end
    return ephemerides_frame_lpi(ephemerides_model, planet, et)
end

# Planet-fixed position and velocity from inertial ones and the frame `l_pi`.
# The one body of this arithmetic, kept `@noinline` so every route that reads the
# planet frame (the right-hand side, callbacks, guidance queries) runs the same
# compiled code and agrees to the last bit.
@noinline function _planet_relative_state(
    pos_ii::SVector{3, Float64},
    vel_ii::SVector{3, Float64},
    planet,
    l_pi::SMatrix{3, 3, Float64}
)::Tuple{SVector{3, Float64}, SVector{3, Float64}}
    pos_pp = SVector{3, Float64}(l_pi * pos_ii)
    # planet.ω is the spin vector in the planet-fixed frame (pole = +z there), so
    # the transport term must be evaluated AFTER rotating into that frame; taking
    # the cross product in J2000 axes points the co-rotation velocity along the
    # J2000 pole instead of the body pole (~250 m/s misdirected at Mars periapsis).
    vel_pp = SVector{3, Float64}(l_pi * vel_ii - cross(planet.ω, pos_pp))
    return pos_pp, vel_pp
end

# Planet-fixed state at epoch `et`, from the same frame lookup and rigid-spin
# transport as the right-hand side. Callbacks and guidance queries that need the
# fixed state during a solve use this, so they see the planet the dynamics see
# instead of an exact SPICE frame that differs from the table by its fit error.
@inline function _planet_fixed_state_at_et(
    pos_ii::SVector{3, Float64},
    vel_ii::SVector{3, Float64},
    planet,
    ephemerides_model,
    shared,
    et::Float64
)::Tuple{SVector{3, Float64}, SVector{3, Float64}}
    return _planet_relative_state(pos_ii, vel_ii, planet, _planet_lpi_at_et(planet, ephemerides_model, shared, et))
end

# Unit vector from the planet to the Sun at epoch `et`: from the Sun table when
# the run has one and it covers `et`, otherwise from the ephemerides backend (a
# direct SPICE call), which is also the answer when the run has no Sun table.
@inline function _sun_direction_at_et(planet, ephemerides_model, shared, et::Float64)::Union{Nothing, SVector{3, Float64}}
    cache = shared.srp_sun_ephemeris_cache[]
    if cache isa SRPSunEphemerisCache
        position = _srp_sun_position_from_cache_j2000_m(cache, et)
        if position !== nothing
            distance = norm(position)
            isfinite(distance) && distance > 0.0 && return position / distance
        end
    end
    return ephemerides_sun_ii(ephemerides_model, planet, et)
end
