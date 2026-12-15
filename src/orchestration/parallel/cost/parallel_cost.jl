module ParallelCost

export ContentionInputs, alloc_bytes_per_second, lock_duty_cycle, lock_wait_hold_ratio
export timed_min, paired_compare, PairedComparison
export CALIBRATION_EPSILON, CALIBRATION_DELTA, CI_LOOKS
export median_interval, ci_verdict, paired_ci_compare
export StreamingPairedTrial, next_arm, observe!, trial_active, trial_verdict
export trial_rounds, trial_speedups
export usl_speedup
export timing_noise_floor

include(joinpath(@__DIR__, "cost_terms.jl"))
include(joinpath(@__DIR__, "robust_timing.jl"))

end # module ParallelCost
