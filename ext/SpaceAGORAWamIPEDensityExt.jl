module SpaceAGORAWamIPEDensityExt
using SpaceAGORA
using Dates: DateTime
using WamIPEDensity: WAMInterpolator, HybridDensityInterpolator, get_density
import SpaceAGORA.SimulationModel.EnvironmentModels: _wamipe_point_density

# One process-wide lock: NetCDF-C reads are not thread-safe and get_density does
# its hyperslab reads without a lock. Per-file locks would let threads scale.
const _WAMIPE_LOCK = ReentrantLock()

_wamipe_point_density(itp::Union{WAMInterpolator,HybridDensityInterpolator}, instant::DateTime,
    lat_deg::Float64, lon_deg::Float64, alt_km::Float64) =
    lock(() -> Float64(get_density(itp, instant, lat_deg, lon_deg, alt_km)), _WAMIPE_LOCK)
end
