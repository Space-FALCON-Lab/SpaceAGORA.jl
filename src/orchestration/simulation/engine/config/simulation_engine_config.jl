"""
    SimulationEngineConfig

Top-level typed runtime configuration consumed by `SimulationEngine.run_simulation`.
It composes solver, runtime policy, and artifact settings into one
configuration object. Parallelism is not configured here: it is the default,
and the policy chooses serial or parallel for each run.
"""
Base.@kwdef struct SimulationEngineConfig
    solver::SolverConfig = SolverConfig()
    runtime_policy::RuntimePolicyConfig = RuntimePolicyConfig()
    artifacts::ArtifactConfig = ArtifactConfig()
    env_overrides::Dict{String, String} = Dict{String, String}()
end
