module SimulationCampaigns

using ..ParallelProfiles
using ..ParallelProfiles: OuterRouteFeatures, OuterRouteTuning
using ..ParallelProcess: ProcessPool, campaign_process_pool, ensure_process_workers!, _grow_process_pool!, PROCESS_WARMUP
import Distributed
import TOML
using Distributed: remotecall_fetch, CachingPool
using ..SimulationModel.EnvironmentModels: _gram_lock_scope

include(joinpath(@__DIR__, "monte_carlo.jl"))
include(joinpath(@__DIR__, "adaptive_routing.jl"))
include(joinpath(@__DIR__, "earned_dispatch.jl"))
include(joinpath(@__DIR__, "constellation_ensemble.jl"))
include(joinpath(@__DIR__, "constellation_results.jl"))
include(joinpath(@__DIR__, "monte_carlo_visualization.jl"))

export MonteCarloSpec
export MonteCarloSampleResult
export MonteCarloResult
export run_monte_carlo
export run_constellation_ensemble
export ConstellationEnsembleResult
export read_constellation_results
export run_monte_carlo_visualization
export campaign_route_features
export start_campaign_pool

end # module SimulationCampaigns
