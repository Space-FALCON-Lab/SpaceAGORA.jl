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
    # Retained for reporting only. Env construction derives persistent hints
    # from the shipped profile; use persistent_override to change them.
    persistent::Bool = false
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
    # `nothing` inherits the shipped profile's value; set only by attribution
    # arms that need to isolate one of these knobs. See ppc_mode_env_pairs.
    measured_reward::Union{Nothing, Bool} = nothing
    persistent_override::Union{Nothing, Bool} = nothing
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
        "outer_inner_adaptive" => PPCModeSpec(
            name="outer_inner_adaptive",
            profile="R4",
            # "auto" hands the outer-route choice to the campaign planner, which
            # is what R4 declares (profile_definitions.jl: outer_backend=:auto).
            # It was pinned to "threads" here, which silently removed the
            # process route from R4/R5's reachable set. See
            # ppc_resolve_outer_backend.
            backend="auto",
            outer_active=true,
            policy_adaptive=true,
            rhs_batch="auto",
            density="auto",
            control="auto",
            thermal="auto",
            multibody="auto",
            effector="auto",
            # Mirrors profile_definitions.jl, which moved R4/R5 to the static
            # scheduler after the dynamic default measured 7.0% slower on
            # gravity-only constellations (paired probe, 21 pairs, p = 0.0072).
            # The harness must not diverge from the shipped profile or it
            # measures a configuration nobody actually runs. Dynamic is still
            # reachable through calibration, which crosses both schedulers with
            # the allotment ladder and pins whichever measurably wins.
            scheduler="static",
            allow_inner_with_outer=true
        ),
        "full_smart" => PPCModeSpec(
            name="full_smart",
            profile="R5",
            # See outer_inner_adaptive above: R5 declares outer_backend=:auto.
            backend="auto",
            outer_active=true,
            policy_adaptive=true,
            rhs_batch="auto",
            density="auto",
            control="auto",
            # Tracks R5's shipped thermal_mode, which is "auto".
            #
            # This table hard-coded "on" and so measured a profile SpaceAGORA
            # does not ship. R5's thermal_mode was reverted to "auto" because
            # forcing it was an unmeasured profile constant pre-empting a routed
            # decision -- worth -16.2% on interact_256_aero and -25.3% on a
            # 64-satellite aero constellation, paired probe, two independent
            # runs. None of that could reach this harness while the value was
            # duplicated here.
            #
            # This is the same drift the paired probe's header describes: it
            # used to duplicate this table too, the duplicate went stale within
            # the hour, and it now derives from
            # ParallelProfiles.profile_env_pairs instead. This table should do
            # the same; until it does, test/gates/ci_ppc_mode_profile_parity_gate.jl
            # fails the build when a value here disagrees with the shipped profile.
            thermal="auto",
            multibody="auto",
            effector="auto",
            scheduler="static",
            persistent=true,
            allow_inner_with_outer=true
        ),

        # R6: full_smart with SPACEAGORA_PARALLEL_POLICY_V2. Every routing knob
        # below is identical to full_smart by construction (profile_config
        # derives R6 from R5's settings); the switch itself arrives through
        # ppc_mode_env_pairs' profile_env_pairs(mode.profile) call, so it is not
        # duplicated here. The parity gate checks this block against R6.
        "policy_v2" => PPCModeSpec(
            name="policy_v2",
            profile="R6",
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
            persistent=true,
            allow_inner_with_outer=true
        ),

        # R7: policy_v2 with SPACEAGORA_CAMPAIGN_PLANNER=predictive. Same
        # construction as policy_v2 above -- profile_config derives R7 from R6's
        # settings, so every knob in this block is identical by construction and
        # the planner switch arrives through ppc_mode_env_pairs' call to
        # profile_env_pairs(mode.profile). The parity gate checks this block
        # against R7.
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
            persistent=true,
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
            persistent=true,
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
            persistent=true,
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
            persistent=true,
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
            persistent=true,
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
            persistent=true,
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
            persistent=true,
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
            persistent=true,
            allow_inner_with_outer=true,
            extra_env=["SPACEAGORA_RHS_REGION_WIDTH" => "auto",
                       "SPACEAGORA_RHS_CALIBRATE_CONFIRM" => "0",
                       "SPACEAGORA_RHS_CALIBRATE_SWEEP_NS_FLOOR" => "0"]
        ),
        (("force_" * key) => PPCModeSpec(
            name="force_" * key, profile="R7", backend="auto", outer_active=true,
            policy_adaptive=true, rhs_batch="auto", density="auto", control="auto",
            thermal="auto", multibody="auto", effector="auto", scheduler="static",
            persistent=true, allow_inner_with_outer=true,
            extra_env=["SPACEAGORA_PREDICTIVE_FORCE_PLAN" => key])
         for key in PPC_FORCED_CAMPAIGN_PLANS)...,
        (("rhs_" * m) => PPCModeSpec(
            name="rhs_" * m, profile="R7", backend="auto", outer_active=true,
            policy_adaptive=true, rhs_batch="auto", density="auto", control="auto",
            thermal="auto", multibody="auto", effector="auto", scheduler="static",
            persistent=true, allow_inner_with_outer=true, calibrate="off",
            extra_env=["SPACEAGORA_RHS_EXECUTION_MODE" => m])
         for m in PPC_FORCED_RHS_PLANS)...,
        # Attribution variants of policy_v2, mirroring the full_smart_* set:
        "policy_v2_nocalib" => PPCModeSpec(
            name="policy_v2_nocalib",
            profile="R6", backend="auto", outer_active=true, policy_adaptive=true,
            rhs_batch="auto", density="auto", control="auto", thermal="auto",
            multibody="auto", effector="auto", scheduler="static", persistent=true,
            allow_inner_with_outer=true,
            # Only difference from policy_v2: no pre-solve plan sweep.
            calibrate="off"
        ),
        "policy_v2_innermodes_off" => PPCModeSpec(
            name="policy_v2_innermodes_off",
            profile="R6", backend="auto", outer_active=true, policy_adaptive=true,
            rhs_batch="auto", density="auto", control="auto", thermal="auto",
            multibody="auto", effector="auto", scheduler="static", persistent=true,
            allow_inner_with_outer=true,
            # Only difference from policy_v2: the five inner parallel-mode knobs
            # are off, so no inner decision or observation bookkeeping is entered
            # at all. Outer route selection is untouched -- backend is still
            # "auto" and SPACEAGORA_PERF_OUTER_ROUTE_ADAPTIVE is still 1 -- so
            # this arm is still routing adaptively.
            inner_modes="off"
        ),

        "policy_v2_nopersist" => PPCModeSpec(
            name="policy_v2_nopersist",
            profile="R6", backend="auto", outer_active=true, policy_adaptive=true,
            rhs_batch="auto", density="auto", control="auto", thermal="auto",
            multibody="auto", effector="auto", scheduler="static", persistent=true,
            allow_inner_with_outer=true,
            # Only difference from policy_v2: no persisted hints / state (and
            # so no measured reward), on the coordinator and on every pool
            # worker. Attribution arm for the process route's per-sample
            # bookkeeping.
            persistent_override=false
        ),

        # --- Attribution variants of full_smart -------------------------------
        # Not part of any reported ladder. R5 on a process-routed Monte Carlo
        # workload is ~60% slower per sample than the pinned process route, and
        # three mechanisms are switched on together in R5 and off together in
        # outer_process, so the raw pair cannot say which one costs. These two
        # peel them apart one at a time against an otherwise identical R5.
        "full_smart_nocalib" => PPCModeSpec(
            name="full_smart_nocalib",
            profile="R5", backend="auto", outer_active=true, policy_adaptive=true,
            rhs_batch="auto", density="auto", control="auto", thermal="auto",
            multibody="auto", effector="auto", scheduler="static", persistent=true,
            allow_inner_with_outer=true,
            # Only difference from full_smart: no pre-solve plan sweep.
            calibrate="off"
        ),
        "full_smart_noinner" => PPCModeSpec(
            name="full_smart_noinner",
            profile="R5", backend="auto", outer_active=true, policy_adaptive=true,
            rhs_batch="auto", density="auto", control="auto", thermal="auto",
            multibody="auto", effector="auto", scheduler="static", persistent=true,
            # Only difference from full_smart: the inner policy is not consulted
            # while an outer split is active, which is what outer_process does.
            allow_inner_with_outer=false
        ),
        # Third attribution arm. nocalib and noinner between them recovered only
        # 2-3% of the 63.5% gap to the pinned process route, so neither plan
        # calibration nor inner-policy consultation is the cost; both of those
        # variants left policy_adaptive on. This one turns it off and changes
        # nothing else, which isolates the adaptive decision machinery itself
        # (SPACEAGORA_PARALLEL_POLICY_ADAPTIVE and MEASURED_REWARD, the latter
        # timing candidate configurations rather than merely branching).
        # Deliberately incoherent as a shipped profile -- an adaptive profile
        # with adaptation disabled -- which is exactly what makes it a probe.
        "full_smart_nopolicy" => PPCModeSpec(
            name="full_smart_nopolicy",
            profile="R5", backend="auto", outer_active=true,
            policy_adaptive=false,
            rhs_batch="auto", density="auto", control="auto", thermal="auto",
            multibody="auto", effector="auto", scheduler="static", persistent=true,
            allow_inner_with_outer=true,
            # policy_adaptive=false would otherwise drag calibration off with it;
            # pinning it to auto keeps this arm's only difference the policy itself.
            calibrate="auto"
        ),
        # Fourth and fifth attribution arms, added for the post-fix re-run on
        # montecarlo_heavy_aerobraking.
        #
        # The three arms above cannot separate the remaining gap on a
        # *process-routed* workload, because every Distributed worker is launched
        # with --threads=1 and therefore has inner thread budget 1. At budget 1
        # pre-solve calibration returns immediately (rhs_calibration.jl:334) and
        # allow_inner_with_outer cannot change any answer (thread_policy_decision
        # forces use_threads=false), so `nocalib` and `noinner` are expected to be
        # no-ops there by construction rather than by measurement. What is *not*
        # a no-op at budget 1 is the per-callback bookkeeping: the decision path
        # still records telemetry under a lock on every call, and
        # record_policy_observation! -- which has no budget<=1 short-circuit --
        # still runs its adaptive branch whenever the knob is "auto". Both are
        # driven by the five inner mode knobs being non-"off", which is an axis
        # none of the three arms above vary.
        "full_smart_innermodes_off" => PPCModeSpec(
            name="full_smart_innermodes_off",
            profile="R5", backend="auto", outer_active=true, policy_adaptive=true,
            rhs_batch="auto", density="auto", control="auto", thermal="auto",
            multibody="auto", effector="auto", scheduler="static", persistent=true,
            allow_inner_with_outer=true,
            # Only difference from full_smart: the five inner parallel-mode knobs
            # are off, so no inner decision or observation bookkeeping is entered
            # at all. Outer route selection is untouched -- backend is still
            # "auto" and SPACEAGORA_PERF_OUTER_ROUTE_ADAPTIVE is still 1 -- so
            # this arm is still routing adaptively.
            inner_modes="off"
        ),
        # Attribution arms. Env construction derives from the shipped profile,
        # so an arm differs from full_smart in exactly the knob it names. The
        # former full_smart_notailguard arm went with the AIMD controller
        # (2026-09-03).
        "full_smart_noreward" => PPCModeSpec(
            name="full_smart_noreward",
            profile="R5", backend="auto", outer_active=true, policy_adaptive=true,
            rhs_batch="auto", density="auto", control="auto", thermal="auto",
            multibody="auto", effector="auto", scheduler="static", persistent=true,
            allow_inner_with_outer=true,
            # Only difference from full_smart: measured-reward allotment
            # selection, with the persistent hint store still loaded. Separates
            # "timing candidate configurations" from "reusing what was learned",
            # which full_smart_nohints removes together.
            measured_reward=false
        ),
        "full_smart_nohints" => PPCModeSpec(
            name="full_smart_nohints",
            profile="R5", backend="auto", outer_active=true, policy_adaptive=true,
            rhs_batch="auto", density="auto", control="auto", thermal="auto",
            multibody="auto", effector="auto", scheduler="static",
            # Only difference from full_smart: persistent hints (and with them
            # the measured-reward branch, which requires persistent_hints_enabled)
            # are off. Separates the hint/measured-reward machinery from the base
            # per-callback decision+observation bookkeeping that innermodes_off
            # removes wholesale.
            #
            # persistent_override, not persistent: the latter is now inert for
            # env construction, which derives from the shipped profile.
            persistent=true, persistent_override=false,
            allow_inner_with_outer=true
        )
    )
end

# `outer_tasks` is how many outer units of work (MC samples / constellation
# members dispatched by this harness) will run concurrently under this mode.
# Pass it wherever it is known; -1 means "unknown", which keeps the mode's own
# declared value.
#
# It exists because SPACEAGORA_OUTER_PARALLEL_ACTIVE is not a label for "this is
# a parallel profile" -- the RHS router reads it as the factual claim "an
# enclosing outer split already owns the thread pool, so do not start a nested
# one", and responds by clamping the RHS to a single worker (setup.jl's
# outer_serialized branches). Asserting it unconditionally for every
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

    # Start from what the profile actually ships, then override only what this
    # harness legitimately controls.
    #
    # This table used to construct the whole environment by hand, and it got
    # three knobs wrong in ways no test could see:
    #
    #   SPACEAGORA_PARALLEL_POLICY_WINDOW was never emitted at all, so R5's
    #     shipped window of 4 was silently measured as the default 8.
    #   SPACEAGORA_PARALLEL_POLICY_MEASURED_REWARD was derived from
    #     policy_adaptive, so R4 -- which ships it OFF -- was measured with it on.
    #   SPACEAGORA_PARALLEL_POLICY_CONTROL_TAIL_GUARD was keyed on the literal
    #     string `mode.name == "full_smart"`, so every full_smart_* attribution
    #     arm differed from full_smart in TWO knobs at once: the one it meant to
    #     isolate, and the tail guard. Every attribution number taken with those
    #     arms is confounded to that extent.
    #
    #   SPACEAGORA_PARALLEL_POLICY_HINT_EXPLORATION and _HINT_MIN_SAMPLES were
    #     also never emitted (R5 ships 1.8/3, R4 1.5/2).
    #
    # scripts/calibration/paired_profile_probe.jl already derives from
    # ParallelProfiles.profile_env_pairs for exactly this reason, and its header
    # records that a duplicated table drifted within an hour of being written.
    # This one drifted for longer because nothing compared it to the source of
    # truth. ci_ppc_mode_profile_parity_gate now does, and this function now
    # starts from the source of truth rather than re-deriving it.
    merged = Dict{String, Union{Nothing, String}}()
    order = String[]
    put!(k::String, v::Union{Nothing, String}) = begin
        haskey(merged, k) || push!(order, k)
        merged[k] = v
    end
    for (k, v) in SpaceAGORA.ParallelProfiles.profile_env_pairs(mode.profile; preserve_existing=false)
        put!(String(k), String(v))
    end

    # Persistent hints follow the profile unless an attribution arm overrides
    # them. Turning them off also turns off measured reward, which depends on
    # them (adaptive_measured_reward_enabled defaults to persistent_hints_enabled
    # but an explicit profile value would otherwise keep it on).
    if mode.persistent_override !== nothing
        persist = mode.persistent_override ? "1" : "0"
        put!("SPACEAGORA_PARALLEL_POLICY_PERSISTENT_HINTS", persist)
        put!("SPACEAGORA_PARALLEL_POLICY_STATE_PERSIST", persist)
        mode.persistent_override || put!("SPACEAGORA_PARALLEL_POLICY_MEASURED_REWARD", "0")
    end
    if mode.measured_reward !== nothing
        put!("SPACEAGORA_PARALLEL_POLICY_MEASURED_REWARD", mode.measured_reward ? "1" : "0")
    end

    for (k, v) in Pair{String, Union{Nothing, String}}[
        "SPACEAGORA_PARALLEL_PROFILE" => mode.profile,
        "SPACEAGORA_PERF_PARALLEL_BACKEND" => mode.backend,
        "SPACEAGORA_PERF_PROCS" => string(cfg.process_workers),
        "SPACEAGORA_OUTER_PARALLEL_ACTIVE" => (outer_active ? "1" : "0"),
        "SPACEAGORA_PERF_OUTER_ROUTE_ADAPTIVE" => (mode.policy_adaptive ? "1" : "0"),
        "SPACEAGORA_PARALLEL_POLICY_ADAPTIVE" => (mode.policy_adaptive ? "1" : "0"),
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
        "SPACEAGORA_RHS_CALIBRATE" => (mode.calibrate === nothing ?
            (mode.policy_adaptive ? "auto" : "off") : mode.calibrate),
        "SPACEAGORA_SOLVER_MODE" => cfg.solver_mode,
        "SPACEAGORA_SAVE_BUNDLE" => "0",
        "SPACEAGORA_WARN_DEPRECATED_CONFIG" => "0",
        "OPENBLAS_NUM_THREADS" => "1",
        "GKSwstype" => "100"
    ]
        put!(k, v)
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
    pairs = ppc_mode_env_pairs(mode, cfg; outer_tasks=outer_tasks)
    return join(["$(p.first)=$(p.second)" for p in pairs], ";")
end
