Base.@kwdef struct PPCModeSpec
    name::String
    profile::String
    backend::String
    outer_active::Bool
    policy_adaptive::Bool
    rhs_batch::String
    density::String
    control::String
    thermal::String
    multibody::String
    effector::String
    scheduler::String = "static"
    allow_inner_with_outer::Bool = false
    # Overrides the SPACEAGORA_RHS_CALIBRATE value that policy_adaptive would
    # otherwise imply. Exists so pre-solve plan calibration can be separated from
    # the rest of the adaptive machinery in an attribution run; `nothing` keeps
    # the derived behaviour and is what every shipped mode uses.
    calibrate::Union{Nothing, String} = nothing
    # Overrides all five inner callback/effector parallel-mode knobs at once
    # (density/control/thermal/multibody/effector). Exists so an attribution run
    # can switch off the *inner* policy surface -- and with it the per-callback
    # decision and observation bookkeeping -- without touching the outer route
    # selection, which is a separate axis. `nothing` keeps each mode's own
    # per-knob values and is what every shipped mode uses.
    inner_modes::Union{Nothing, String} = nothing
    # Appended last to the mode's environment. Empty for every shipped mode;
    # set only by the route-exploration arms below.
    extra_env::Vector{Pair{String, String}} = Pair{String, String}[]
end

# Route-exploration arms (2026-10-02). Each is the `predictive` mode with one
# plan pinned through an environment override, so a plan the adaptive policy
# never chooses can be timed beside it. Not part of any paper phase.
#   force_<key>: campaign plan pinned by SPACEAGORA_PREDICTIVE_FORCE_PLAN=<key>
#   rhs_<mode>:  constellation RHS plan pinned by SPACEAGORA_RHS_EXECUTION_MODE,
#                with the pre-solve calibration sweep off so nothing overrides it
const PPC_FORCED_CAMPAIGN_PLANS = [
    "process@w32+l1", "process@w32+l2", "process@w32+l4", "process@w32+l8", "process@w32+l15",
    "threads@w16+l0+b2", "threads@w8+l0+b4", "threads@w4+l0+b8", "threads@w2+l0+b16",
    "none@w1+l0+b32",
]
const PPC_FORCED_RHS_PLANS = ["serial", "satellite", "per_satellite", "flat"]

function ppc_mode_specs()::Dict{String, PPCModeSpec}
    serial = PPCModeSpec(
        name="serial",
        profile="R0",
        backend="none",
        outer_active=false,
        policy_adaptive=false,
        rhs_batch="off",
        density="off",
        control="off",
        thermal="off",
        multibody="off",
        effector="off"
    )
    return Dict(
        "serial" => serial,
        "outer_threads" => PPCModeSpec(
            name="outer_threads",
            profile="R1a",
            backend="threads",
            outer_active=true,
            policy_adaptive=false,
            rhs_batch="auto",
            density="off",
            control="off",
            thermal="off",
            multibody="off",
            effector="off"
        ),
        "outer_process" => PPCModeSpec(
            name="outer_process",
            profile="R1b",
            backend="process",
            outer_active=true,
            policy_adaptive=false,
            rhs_batch="auto",
            density="off",
            control="off",
            thermal="off",
            multibody="off",
            effector="off"
        ),
        "inner_only" => PPCModeSpec(
            name="inner_only",
            profile="R2",
            backend="none",
            outer_active=false,
            policy_adaptive=false,
            rhs_batch="auto",
            density="auto",
            control="auto",
            thermal="auto",
            multibody="auto",
            effector="auto"
        ),
        "outer_inner_static" => PPCModeSpec(
            name="outer_inner_static",
            profile="R3",
            # Stays pinned even though R3 also declares :auto -- this mode is the
            # fixed hybrid baseline the adaptive profiles are scored against, so
            # it must not move with the router.
            backend="threads",
            outer_active=true,
            policy_adaptive=false,
            rhs_batch="auto",
            density="auto",
            control="auto",
            thermal="auto",
            multibody="auto",
            effector="auto",
            allow_inner_with_outer=true
        ),
        # R7, the only adaptive profile: the mode `SolverConfig(parallel=true)`
        # corresponds to.
        "predictive" => PPCModeSpec(
            name="predictive",
            profile="R7",
            backend="auto",
            outer_active=true,
            policy_adaptive=true,
            rhs_batch="auto",
            density="auto",
            control="auto",
            thermal="auto",
            multibody="auto",
            effector="auto",
            scheduler="static",
            allow_inner_with_outer=true
        ),
        # `predictive` with mixed plans explicitly allowed (the adaptive-policy default is off).
        "predictive_mixed" => PPCModeSpec(
            name="predictive_mixed",
            profile="R7",
            backend="auto",
            outer_active=true,
            policy_adaptive=true,
            rhs_batch="auto",
            density="auto",
            control="auto",
            thermal="auto",
            multibody="auto",
            effector="auto",
            scheduler="static",
            allow_inner_with_outer=true,
            extra_env=["SPACEAGORA_PLANNER_ALLOW_MIXED" => "1"]
        ),
        # Alias for explicit ALLOW_MIXED=0 (same plan space as `predictive` under the adaptive policy).
        "predictive_nomixed" => PPCModeSpec(
            name="predictive_nomixed",
            profile="R7",
            backend="auto",
            outer_active=true,
            policy_adaptive=true,
            rhs_batch="auto",
            density="auto",
            control="auto",
            thermal="auto",
            multibody="auto",
            effector="auto",
            scheduler="static",
            allow_inner_with_outer=true,
            extra_env=["SPACEAGORA_PLANNER_ALLOW_MIXED" => "0"]
        ),
        # `predictive` with only the pre-solve plan sweep turned off.
        "predictive_nocalib" => PPCModeSpec(
            name="predictive_nocalib",
            profile="R7",
            backend="auto",
            outer_active=true,
            policy_adaptive=true,
            rhs_batch="auto",
            density="auto",
            control="auto",
            thermal="auto",
            multibody="auto",
            effector="auto",
            scheduler="static",
            allow_inner_with_outer=true,
            calibrate="off"
        ),
        # `predictive_nocalib` (calibration off) with the per-region width tuner also off.
        "predictive_nocalib_notuner" => PPCModeSpec(
            name="predictive_nocalib_notuner",
            profile="R7",
            backend="auto",
            outer_active=true,
            policy_adaptive=true,
            rhs_batch="auto",
            density="auto",
            control="auto",
            thermal="auto",
            multibody="auto",
            effector="auto",
            scheduler="static",
            allow_inner_with_outer=true,
            calibrate="off",
            extra_env=["SPACEAGORA_RHS_REGION_WIDTH" => "off"]
        ),
        # Full `predictive` (calibration on) with only the per-region width tuner off.
        "predictive_notuner" => PPCModeSpec(
            name="predictive_notuner",
            profile="R7",
            backend="auto",
            outer_active=true,
            policy_adaptive=true,
            rhs_batch="auto",
            density="auto",
            control="auto",
            thermal="auto",
            multibody="auto",
            effector="auto",
            scheduler="static",
            allow_inner_with_outer=true,
            extra_env=["SPACEAGORA_RHS_REGION_WIDTH" => "off"]
        ),
        # `predictive_notuner` plus the A/B confirmation of freshly pinned plans and the
        # sweep_ns floor (the control arm is predictive_notuner + SWEEP_NS_FLOOR=1).
        "predictive_notuner_confirm" => PPCModeSpec(
            name="predictive_notuner_confirm",
            profile="R7",
            backend="auto",
            outer_active=true,
            policy_adaptive=true,
            rhs_batch="auto",
            density="auto",
            control="auto",
            thermal="auto",
            multibody="auto",
            effector="auto",
            scheduler="static",
            allow_inner_with_outer=true,
            extra_env=["SPACEAGORA_RHS_REGION_WIDTH" => "off",
                       "SPACEAGORA_RHS_CALIBRATE_CONFIRM" => "1",
                       "SPACEAGORA_RHS_CALIBRATE_SWEEP_NS_FLOOR" => "1"]
        ),
        # The former `predictive` default: region width tuner auto, no sweep_ns
        # floor, no plan confirmation. Identical to `predictive` under the
        # earlier library defaults, kept so that default can still be measured.
        "predictive_legacy" => PPCModeSpec(
            name="predictive_legacy",
            profile="R7",
            backend="auto",
            outer_active=true,
            policy_adaptive=true,
            rhs_batch="auto",
            density="auto",
            control="auto",
            thermal="auto",
            multibody="auto",
            effector="auto",
            scheduler="static",
            allow_inner_with_outer=true,
            extra_env=["SPACEAGORA_RHS_REGION_WIDTH" => "auto",
                       "SPACEAGORA_RHS_CALIBRATE_CONFIRM" => "0",
                       "SPACEAGORA_RHS_CALIBRATE_SWEEP_NS_FLOOR" => "0"]
        ),
        (("force_" * key) => PPCModeSpec(
            name="force_" * key, profile="R7", backend="auto", outer_active=true,
            policy_adaptive=true, rhs_batch="auto", density="auto", control="auto",
            thermal="auto", multibody="auto", effector="auto", scheduler="static",
            allow_inner_with_outer=true,
            extra_env=["SPACEAGORA_PREDICTIVE_FORCE_PLAN" => key])
         for key in PPC_FORCED_CAMPAIGN_PLANS)...,
        (("rhs_" * m) => PPCModeSpec(
            name="rhs_" * m, profile="R7", backend="auto", outer_active=true,
            policy_adaptive=true, rhs_batch="auto", density="auto", control="auto",
            thermal="auto", multibody="auto", effector="auto", scheduler="static",
            allow_inner_with_outer=true, calibrate="off",
            extra_env=["SPACEAGORA_RHS_EXECUTION_MODE" => m])
         for m in PPC_FORCED_RHS_PLANS)...,
    )
end

# `outer_tasks` is how many outer units of work (MC samples / constellation
# members dispatched by this harness) will run concurrently under this mode.
# Pass it wherever it is known; -1 means "unknown", which keeps the mode's own
# declared value.
#
# It exists because the forced plan's `outer_active` (see ppc_mode_forced_plan)
# is not a label for "this is a parallel profile" -- the RHS router reads it as
# the factual claim "an enclosing outer split already owns the thread pool, so
# do not start a nested one", and responds by clamping the RHS to a single
# worker (setup.jl's outer_serialized branches). Asserting it unconditionally for every
# threads/process-backed mode therefore pinned the RHS at allotment 1 for the
# single-simulation constellation cases that make up most of B1/B2/B3/B5/B6 --
# cases that dispatch exactly one outer task and so have no outer split at all.
# The claim has to track the actual sample count, not the mode name.
function ppc_mode_env_pairs(
    mode::PPCModeSpec,
    cfg::PPCConfig;
    outer_tasks::Int=-1,
)::Vector{Pair{String, Union{Nothing, String}}}
    outer_active = mode.outer_active && outer_tasks != 1
    inner_override = mode.inner_modes
    density_mode = inner_override === nothing ? mode.density : inner_override
    control_mode = inner_override === nothing ? mode.control : inner_override
    thermal_mode = inner_override === nothing ? mode.thermal : inner_override
    multibody_mode = inner_override === nothing ? mode.multibody : inner_override
    effector_mode = inner_override === nothing ? mode.effector : inner_override

    merged = Dict{String, Union{Nothing, String}}()
    order = String[]
    put!(k::String, v::Union{Nothing, String}) = begin
        haskey(merged, k) || push!(order, k)
        merged[k] = v
    end

    for (k, v) in Pair{String, Union{Nothing, String}}[
        "SPACEAGORA_PARALLEL_PROFILE" => mode.profile,
        "SPACEAGORA_PERF_PARALLEL_BACKEND" => mode.backend,
        "SPACEAGORA_PERF_PROCS" => string(cfg.process_workers),
        "SPACEAGORA_OUTER_PARALLEL_ACTIVE" => (outer_active ? "1" : "0"),
        "SPACEAGORA_PARALLEL_POLICY_ADAPTIVE" => (mode.policy_adaptive ? "1" : "0"),
        # The V2 policy switch is what the R7 profile adds to its modes.
        "SPACEAGORA_PARALLEL_POLICY_V2" => (mode.profile == "R7" ? "1" : "0"),
        "SPACEAGORA_RHS_BATCH_PARALLEL" => mode.rhs_batch,
        "SPACEAGORA_DENSITY_CALLBACK_PARALLEL" => density_mode,
        "SPACEAGORA_CONTROL_CALLBACK_PARALLEL" => control_mode,
        "SPACEAGORA_THERMAL_CALLBACK_PARALLEL" => thermal_mode,
        "SPACEAGORA_MULTIBODY_PARALLEL" => multibody_mode,
        "SPACEAGORA_EFFECTOR_PARALLEL" => effector_mode,
        "SPACEAGORA_DENSITY_CALLBACK_PARALLEL_ALLOW_WITH_OUTER" => (mode.allow_inner_with_outer ? "1" : "0"),
        "SPACEAGORA_CONTROL_CALLBACK_PARALLEL_ALLOW_WITH_OUTER" => (mode.allow_inner_with_outer ? "1" : "0"),
        "SPACEAGORA_THERMAL_CALLBACK_PARALLEL_ALLOW_WITH_OUTER" => (mode.allow_inner_with_outer ? "1" : "0"),
        "SPACEAGORA_MULTIBODY_PARALLEL_ALLOW_WITH_OUTER" => (mode.allow_inner_with_outer ? "1" : "0"),
        "SPACEAGORA_EFFECTOR_PARALLEL_ALLOW_WITH_OUTER" => (mode.allow_inner_with_outer ? "1" : "0"),
        "SPACEAGORA_HARMONICS_BATCH_ENABLED" => "1",
        "SPACEAGORA_PARALLEL_POLICY_INNER_SCHEDULER" => mode.scheduler,
        # Pre-solve RHS-plan auto-calibration follows the mode's own adaptive
        # flag rather than being disabled everywhere.
        #
        # It was previously forced off for every mode, on the reasoning that it
        # short-circuits the routing policy via rhs_plan_override and so
        # contaminates a profile-ladder comparison. That reasoning holds for the
        # *static* profiles (R0-R3), which are meant to measure one fixed route.
        # Applying it to R4/R5 as well disabled the very mechanism those profiles
        # exist to evaluate -- calibration IS part of "the full adaptive routing
        # policy SpaceAGORA ships with".
        #
        # The cost of getting this wrong was large. On heavy_1024sat_fullstack_1hr
        # at 12 threads: 29.90 s with calibration off vs 5.71 s with it on (5.2x),
        # i.e. 0.96x vs 4.2x against the serial baseline. Every "multi-effector
        # constellations do not scale" measurement taken with the blanket-off
        # setting understated the shipped configuration by that factor.
        "SPACEAGORA_SOLVER_MODE" => cfg.solver_mode,
        "SPACEAGORA_SAVE_BUNDLE" => "0",
        "SPACEAGORA_WARN_DEPRECATED_CONFIG" => "0",
        "OPENBLAS_NUM_THREADS" => "1",
        "GKSwstype" => "100"
    ]
        put!(k, v)
    end
    # The static modes run the default RHS plan with the pre-solve trial off;
    # that is a forced plan (ppc_mode_forced_plan), not a variable.
    if mode.calibrate !== nothing || mode.policy_adaptive
        put!("SPACEAGORA_RHS_CALIBRATE", mode.calibrate === nothing ? "auto" : mode.calibrate)
    end
    # The threads backend runs every sample of the batch concurrently
    # (Threads.@threads over sample_indices in ppc_run_sample_batch), so each
    # sample's share of the pool is fld(nthreads, outer_tasks). Left unset, a
    # sample resolves its inner budget to the WHOLE pool and the V2 static
    # width rule threads its callbacks at that width beside outer_tasks-1
    # siblings doing the same: 8 x 12 on 12 cores, measured 10.33 s/sample
    # against 3.07 s with the share set (B15 mcgrid_16sat_8mc, 12 threads).
    # The production runner (run_monte_carlo) now sets this itself; this
    # harness dispatches with Threads.@threads directly, so it must say the
    # same thing. Process workers are --threads=1 and run one sample each --
    # their own pool IS their share -- so nothing is emitted for that backend,
    # and a mode that pins its own budget keeps it.
    if outer_active && mode.backend == "threads" && outer_tasks > 1 &&
       !haskey(merged, "SPACEAGORA_INNER_THREAD_BUDGET")
        put!("SPACEAGORA_INNER_THREAD_BUDGET", string(max(1, fld(Threads.nthreads(), outer_tasks))))
    end
    # The library defaults under the adaptive policy are now region-width tuner
    # off, sweep_ns floor on, plan confirmation on (what `predictive` measures).
    # Every other adaptive mode keeps its earlier meaning by pinning the former
    # defaults here; its own extra_env below still wins.
    if mode.policy_adaptive && !(mode.name in ("predictive", "predictive_nomixed", "predictive_mixed"))
        put!("SPACEAGORA_RHS_REGION_WIDTH", "auto")
        put!("SPACEAGORA_RHS_CALIBRATE_SWEEP_NS_FLOOR", "0")
        put!("SPACEAGORA_RHS_CALIBRATE_CONFIRM", "0")
    end
    for (k, v) in mode.extra_env
        put!(k, v)
    end
    return Pair{String, Union{Nothing, String}}[k => merged[k] for k in order]
end

function ppc_effective_env_string(mode::PPCModeSpec, cfg::PPCConfig; outer_tasks::Int=-1)::String
    env = ppc_mode_env_pairs(mode, cfg; outer_tasks=outer_tasks)
    forced = ["forced_$(k)=$(v)" for (k, v) in pairs(ppc_mode_forced_plan(mode))]
    return join(vcat(["$(p.first)=$(p.second)" for p in env], forced), ";")
end

# The fixed baselines (serial and the four static profiles' modes) run the
# default RHS plan with the pre-solve trial off, so the router cannot move
# what they measure. Adaptive modes leave the trial to the policy. The campaign
# route and width of a static mode are the harness's own dispatch (`backend`),
# so the plan fixes nothing else.
ppc_mode_forced_plan(mode::PPCModeSpec) =
    (mode.policy_adaptive || mode.calibrate !== nothing) ? NamedTuple() : (trial=false,)

"""
    ppc_with_envpairs(f, mode, envpairs)

Run `f` under `envpairs` and the forced plan of `mode`. Tasks `f` spawns
(the threaded sample batch) inherit the plan.
"""
function ppc_with_envpairs(f, mode::PPCModeSpec, envpairs)
    return withenv(envpairs...) do
        SpaceAGORA.ParallelProfiles.with_forced_plan(f; ppc_mode_forced_plan(mode)...)
    end
end

ppc_with_mode(f, mode::PPCModeSpec, cfg::PPCConfig; outer_tasks::Int=-1) =
    ppc_with_envpairs(f, mode, ppc_mode_env_pairs(mode, cfg; outer_tasks=outer_tasks))
