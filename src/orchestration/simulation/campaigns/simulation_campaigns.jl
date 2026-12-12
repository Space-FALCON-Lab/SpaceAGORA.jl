module SimulationCampaigns

using ..ParallelProfiles
using ..ParallelProfiles: OuterRouteFeatures, OuterRouteTuning
using ..ParallelProcess: ProcessPool, campaign_process_pool, ensure_process_workers!, PROCESS_WARMUP
import Distributed
using Distributed: remotecall_fetch, CachingPool

include(joinpath(@__DIR__, "monte_carlo.jl"))
include(joinpath(@__DIR__, "predictive_planner.jl"))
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
export PredictivePlannerConfig
export PredictivePlan, PredictivePlanning, predictive_plan

end # module SimulationCampaigns
