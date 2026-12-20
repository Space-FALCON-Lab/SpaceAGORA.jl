struct SpiceEphemeridesModel <: AbstractEphemeridesModel
end

"""
    SimpleEphemeridesModel(; reference_epoch_seconds=0.0, prime_meridian_at_reference_rad=NaN)

Analytic ephemerides/frame backend for onboarding and open-data runs that should
not depend on local SPICE kernels.

By default (`prime_meridian_at_reference_rad = NaN`) the planet-fixed frame uses
the planet's true prime-meridian convention: Earth's rotation angle is GMST
(IAU-82, treating the model's leap-second-free UTC timeline as UT1), so
geographic longitude-keyed models — IGRF and tilted-dipole magnetic fields,
lat/lon-dependent atmospheres, tesseral gravity harmonics — sample the correct
longitudes. Other planets keep a zero prime-meridian angle at the reference
epoch. Passing an explicit finite `prime_meridian_at_reference_rad` selects the
legacy linear rotation `θ = pm + ω₃·(et − reference_epoch_seconds)` exactly as
given.
"""
@kwdef struct SimpleEphemeridesModel <: AbstractEphemeridesModel
    reference_epoch_seconds::Float64 = 0.0
    # NaN is a sentinel meaning "planet-true prime meridian": Earth uses GMST
    # (see ephemerides_frame_lpi below), other planets keep a zero angle at the
    # reference epoch. An explicit finite value selects the legacy linear model
    # θ = pm + ω₃·(et − reference_epoch_seconds) exactly as given.
    prime_meridian_at_reference_rad::Float64 = NaN
end

const _J2000_UTC = DateTime(2000, 1, 1, 12, 0, 0)
const _SPICE_POSITION_KM_TO_M = 1.0e3
const _EARTH_HIGH_PREC_BODY_FIXED_FRAME = "ITRF93"
const _EARTH_FALLBACK_BODY_FIXED_FRAME = "IAU_EARTH"

# Process-wide counts of the SPICE calls made by `spice_position_j2000_m` and
# `ephemerides_frame_lpi(::SpiceEphemeridesModel, ...)`, the two entry points
# that run outside the ephemeris tables. Table builds use them too, so a run
# resets the counts once its tables exist (`reset_direct_spice_call_counts!`),
# and a read afterward counts what the solve itself sent to SPICE. Shared by
# concurrent runs in one process, so use it as a single-run diagnostic.
const _DIRECT_SPKPOS_CALLS = Base.Threads.Atomic{Int}(0)
const _DIRECT_PXFORM_CALLS = Base.Threads.Atomic{Int}(0)

direct_spice_call_counts() = (spkpos=_DIRECT_SPKPOS_CALLS[], pxform=_DIRECT_PXFORM_CALLS[])

function reset_direct_spice_call_counts!()
    Base.Threads.atomic_xchg!(_DIRECT_SPKPOS_CALLS, 0)
    Base.Threads.atomic_xchg!(_DIRECT_PXFORM_CALLS, 0)
    return nothing
end

@inline function _spice_position_j2000_m_unlocked(
    target::AbstractString,
    et::Float64,
    observer::AbstractString
)::SVector{3, Float64}
    # NAIF SPK position outputs are in km; convert once at the SPICE boundary.
    return SVector{3, Float64}(spkpos(target, et, "J2000", "none", observer)[1]) * _SPICE_POSITION_KM_TO_M
end

@inline function spice_position_j2000_m(
    target::AbstractString,
    et::Float64,
    observer::AbstractString
)::SVector{3, Float64}
    Base.Threads.atomic_add!(_DIRECT_SPKPOS_CALLS, 1)
    return lock(tracked_lock(:spice_ephemeris)) do
        _spice_position_j2000_m_unlocked(target, et, observer)
    end
end

@inline ephemerides_requires_spice(::SpiceEphemeridesModel)::Bool = true
@inline ephemerides_requires_spice(::SimpleEphemeridesModel)::Bool = false

@inline function _initial_time_datetime(initial_time)::DateTime
    base = DateTime(
        Int(initial_time.year),
        Int(initial_time.month),
        Int(initial_time.day),
        Int(initial_time.hour),
        Int(initial_time.minute),
        0
    )
    return base + Millisecond(round(Int, 1000 * Float64(initial_time.second)))
end

const _INITIAL_TIME_UTC_FORMAT = dateformat"yyyy-mm-ddTHH:MM:SS.sss"

"""
    _initial_time_utc_string(initial_time) -> String

The `InitialTime` calendar fields as an ISO UTC string on the engine's
millisecond clock (`yyyy-mm-ddTHH:MM:SS.sss`), the form SPICE's `utc2et`
parses. The SPICE ephemerides method and engine fallback share this helper. It
deliberately does not pass through a TAI epoch: AstroTime's UTC round trip
is inexact before 1972, where the TAI-UTC offset is fractional, and its
string form then rendered `20:05:05` as the malformed `20:05:04.1000`,
which SPICE read as 4.1 s.
"""
@inline function _initial_time_utc_string(initial_time)::String
    return Dates.format(_initial_time_datetime(initial_time), _INITIAL_TIME_UTC_FORMAT)
end

@inline function ephemerides_epoch_seconds(::SpiceEphemeridesModel, initial_time)::Float64
    utc = _initial_time_utc_string(initial_time)
    return lock(tracked_lock(:spice_body)) do
        utc2et(utc)
    end
end

@inline function ephemerides_epoch_seconds(model::SimpleEphemeridesModel, initial_time)::Float64
    start_time = _initial_time_datetime(initial_time)
    elapsed_ms = Dates.value(start_time - _J2000_UTC)
    return model.reference_epoch_seconds + elapsed_ms / 1000.0
end

@inline function _rotation_about_spin_axis(θ::Float64)::SMatrix{3, 3, Float64}
    c = cos(θ)
    s = sin(θ)
    return @SMatrix [
        c  s  0.0
       -s  c  0.0
        0.0  0.0  1.0
    ]
end

# `"IAU_" * uppercase(name)` allocates two strings, and every direct frame lookup
# paid it (22-38% of the allocations of the 1-spacecraft rows in the profiling
# record of 2026-12-14 at commit 57bd13a44). The planets the library defines
# are resolved once here; the dictionary is never mutated, so concurrent reads
# are safe. Any other name still builds its frame name on demand.
const _IAU_BODY_FIXED_FRAMES = Dict{String, String}(
    name => "IAU_" * uppercase(name) for name in
    ("Mercury", "Venus", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune", "Pluto", "Titan")
)

@inline function _spice_body_fixed_frame(planet)::String
    name = planet.name
    name == "Moon" && return MOON_BODY_FIXED_FRAME[]
    name == "Earth" && return _EARTH_HIGH_PREC_BODY_FIXED_FRAME
    return get(_IAU_BODY_FIXED_FRAMES, name) do
        "IAU_" * uppercase(name)
    end
end

function _spice_planet_frame_lpi(planet, et::Float64)::SMatrix{3, 3, Float64}
    Base.Threads.atomic_add!(_DIRECT_PXFORM_CALLS, 1)
    return lock(tracked_lock(:spice_frame)) do
        if planet.name == "Earth"
            try
                return SMatrix{3, 3, Float64}(pxform("J2000", _EARTH_HIGH_PREC_BODY_FIXED_FRAME, et))
            catch
                return SMatrix{3, 3, Float64}(pxform("J2000", _EARTH_FALLBACK_BODY_FIXED_FRAME, et))
            end
        end
        return SMatrix{3, 3, Float64}(pxform("J2000", _spice_body_fixed_frame(planet), et))
    end
end

@inline function ephemerides_frame_lpi(::SpiceEphemeridesModel, planet, et::Float64)::SMatrix{3, 3, Float64}
    return _spice_planet_frame_lpi(planet, et)
end

# IAU-82 GMST as a function of the simple model's own timeline: leap-second-free
# UTC seconds past the J2000 epoch (2000-01-01T12:00 UTC), used directly as UT1
# (|UT1 − UTC| < 0.9 s, under 4e-3 deg of Earth rotation).
@inline function _earth_gmst_iau82_rad(ut1_seconds_past_j2000::Float64)::Float64
    Tu = ut1_seconds_past_j2000 / (36525.0 * 86400.0)
    gmst_s = @evalpoly(Tu, 67310.54841, 3.164400184812866e9, 0.093104, -6.2e-6)
    return mod2pi(rem(gmst_s, 86400.0) * (2π / 86400.0))
end

@inline function ephemerides_frame_lpi(model::SimpleEphemeridesModel, planet, et::Float64)::SMatrix{3, 3, Float64}
    elapsed = et - model.reference_epoch_seconds
    pm = model.prime_meridian_at_reference_rad
    θ = if isnan(pm)
        # Planet-true default. The J2000 x-axis is the vernal equinox, not the
        # Greenwich meridian: Earth's rotation angle relative to it is GMST
        # (280.46 deg at the J2000 epoch), so a zero angle here would misplace
        # every geographic (lat/lon-keyed) model evaluation in longitude.
        planet.name == "Earth" ? _earth_gmst_iau82_rad(elapsed) : planet.ω[3] * elapsed
    else
        pm + planet.ω[3] * elapsed
    end
    # With J2000 as the internal inertial frame, the spin-axis rotation is the
    # direct J2000→PCPF transform for the simple ephemeris model.
    return _rotation_about_spin_axis(θ)
end

@inline ephemerides_cache_key(::SpiceEphemeridesModel) = (:spice,)

@inline function ephemerides_cache_key(model::SimpleEphemeridesModel)
    pm = model.prime_meridian_at_reference_rad
    return (
        :simple,
        round(Int64, model.reference_epoch_seconds * 1e6),
        # NaN is the planet-true-default sentinel (round would throw on it);
        # typemin is unreachable from any physically sane explicit override.
        isnan(pm) ? typemin(Int64) : round(Int64, pm * 1e12)
    )
end

# ---------------------------------------------------------------------------
# Sun direction
# ---------------------------------------------------------------------------

# Low-precision solar coordinates (Astronomical Almanac, section C): the Sun's
# apparent geocentric direction to about 0.01 degrees over 1950-2050, as a unit
# vector on the mean equator and equinox of date. `days` is days past the
# J2000 epoch. The difference between the mean equinox of date and J2000 is
# precession, under 0.4 degrees over the model's own validity span, which is
# well inside what a light direction needs.
@inline function _low_precision_sun_direction_eme(days::Float64)::SVector{3, Float64}
    mean_longitude = deg2rad(280.460 + 0.9856474 * days)
    mean_anomaly = deg2rad(357.528 + 0.9856003 * days)
    ecliptic_longitude = mean_longitude + deg2rad(1.915) * sin(mean_anomaly) + deg2rad(0.020) * sin(2.0 * mean_anomaly)
    obliquity = deg2rad(23.439 - 4.0e-7 * days)
    sin_lambda = sin(ecliptic_longitude)
    return SVector{3, Float64}(
        cos(ecliptic_longitude),
        cos(obliquity) * sin_lambda,
        sin(obliquity) * sin_lambda
    )
end

@inline _sun_observer_name(planet)::String = replace(lowercase(strip(String(planet.name))), ' ' => '_')

# The Sun direction (`ephemerides_sun_ii`): SPICE for any body whose SPK is
# furnished, the low-precision analytic Sun above for Earth only.
function ephemerides_sun_ii(::SpiceEphemeridesModel, planet, et::Float64)::Union{Nothing, SVector{3, Float64}}
    observer = _sun_observer_name(planet)
    position = try
        spice_position_j2000_m("sun", et, observer)
    catch
        # A body whose own SPK is absent (its barycenter is the only target the
        # generic kernel carries): the direction to the Sun is the same to well
        # under an arcsecond either way.
        try
            spice_position_j2000_m("sun", et, observer * "_barycenter")
        catch
            return nothing
        end
    end
    distance = norm(position)
    isfinite(distance) && distance > 0.0 || return nothing
    return position / distance
end

function ephemerides_sun_ii(model::SimpleEphemeridesModel, planet, et::Float64)::Union{Nothing, SVector{3, Float64}}
    _sun_observer_name(planet) == "earth" || return nothing
    return _low_precision_sun_direction_eme((et - model.reference_epoch_seconds) / 86400.0)
end
