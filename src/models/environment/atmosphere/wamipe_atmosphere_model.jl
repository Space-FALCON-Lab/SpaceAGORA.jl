"""
    WAMIPEAtmosphereModel(interpolator; temperature_k=900.0)

NOAA WAM-IPE neutral density, queried at the simulated position and time
through WamIPEDensity.jl. Load that package (`using WamIPEDensity`) and pass a
`WamIPEDensity.WAMInterpolator` or `HybridDensityInterpolator` as
`interpolator`.

The first query for each 10-minute WAM-IPE file downloads it from the public
NOAA S3 bucket (`noaa-nws-wam-ipe-pds`) into WamIPEDensity's cache, so a run
needs network access the first time and is much slower than the analytic
models. Queries serialize on one lock, because the NetCDF reads are not
thread-safe.

WAM-IPE supplies density only: the reported temperature is the constant
`temperature_k` (the same default as [`TimeTabulatedAtmosphereModel`](@ref)) and
winds are zero. The model is calendar-dependent, so only the seven-argument
`getDensity(model, h, lat, lon, el_time, wind, p)` is defined; it takes the
epoch from `p.args.initial_time`.
"""
struct WAMIPEAtmosphereModel{I} <: AbstractDensityModel
    interpolator::I
    temperature_k::Float64
end

function WAMIPEAtmosphereModel(interpolator; temperature_k::Real=900.0)
    temp_f = Float64(temperature_k)
    isfinite(temp_f) && temp_f > 0.0 || throw(ArgumentError(
        "WAMIPEAtmosphereModel temperature_k must be finite and > 0, got $temp_f."
    ))
    return WAMIPEAtmosphereModel(interpolator, temp_f)
end

# Implemented by the SpaceAGORAWamIPEDensityExt package extension.
function _wamipe_point_density(interpolator, instant::DateTime, lat_deg::Float64, lon_deg::Float64, alt_km::Float64)
    throw(ArgumentError(
        "WAMIPEAtmosphereModel needs `using WamIPEDensity` and an interpolator from it " *
        "(WAMInterpolator or HybridDensityInterpolator), got $(typeof(interpolator))."
    ))
end

# Calendar-dependent like NRLMSISE-00: there is no scenario epoch without `p`.
function getDensity(model::WAMIPEAtmosphereModel, h::Float64, lat::Float64, lon::Float64, el_time::Float64, wind::Bool)::Tuple{Float64, Float64, SVector{3, Float64}}
    throw(ArgumentError(
        "getDensity(::WAMIPEAtmosphereModel, h, lat, lon, el_time, wind) has no scenario epoch. " *
        "Call the 7-argument method getDensity(model, h, lat, lon, el_time, wind, p), " *
        "which maps el_time from p.args.initial_time."
    ))
end

function getDensity(model::WAMIPEAtmosphereModel, h::Float64, lat::Float64, lon::Float64, el_time::Float64, wind::Bool, p::params)::Tuple{Float64, Float64, SVector{3, Float64}} where params
    zero_wind = SVector{3, Float64}(0.0, 0.0, 0.0)
    # A non-finite state is an integrator trial step; return NaN so the solver rejects it.
    isfinite(h) && isfinite(el_time) || return (NaN, NaN, zero_wind)
    instant = _nrlmsise_eval_datetime(p.args.initial_time, el_time)
    # lat/lon are radians and h is meters here, as for nrlmsise00; WamIPEDensity takes degrees and km.
    rho = _wamipe_point_density(model.interpolator, instant, rad2deg(lat), rad2deg(lon), h / 1000.0)
    return (rho, model.temperature_k, zero_wind)
end
