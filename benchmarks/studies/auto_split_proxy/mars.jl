# Mars timing proxy for `run_constellation_ensemble(args; split=:auto)`: the
# mixed-regime Mars constellation of benchmarks/studies/mars_mixed_regime_constellation
# (MarsGRAM, 50x50 harmonics, n-body, facet SRP, aerodynamics, gravity gradient,
# 6-DOF) without energy-depletion guidance, whose shared state cannot be split,
# and with each spacecraft's attitude controller declared on the spacecraft, so
# `split=:auto` is free to split. Each layout runs once as one shared solve and once
# split, after a warm-up of both, and prints one CSV row per run. The walls show
# trends, not paper numbers: the machine must be otherwise idle, and one repeat
# says nothing about run-to-run spread.
#
#   julia --project=<env> --threads=12 benchmarks/studies/auto_split_proxy/mars.jl [arc_s] [edg|noedg] [layouts]
#
# With `edg`, the aerobrakers also fly the study's energy-depletion guidance and
# control, one pair sharing one state, declared on each aerobraker.
#
# <env> needs SpaceAGORA, SpaceAGORAEDG (the scenario builds, then discards, its
# EDG models) and the vendored GRAMSuite, as the study's README describes.
#
# Aerobrakers start on their approach to periapsis (true anomaly -30 deg, minus
# 1.5 deg per aerobraker so the passes do not coincide) instead of the study's
# apoapsis, so even the default short arc flies the whole pass. ESTIMATE, by
# two-body geometry for the study's orbit (periapsis 100 km, apoapsis radius 6500 km,
# period about 10700 s) and not measured: from -30 deg periapsis is about 470 s away
# and the 160 km interface is crossed about 340 s before it and 340 s after it; the
# eighth aerobraker (-40.5 deg) needs about 980 s to leave the atmosphere. The
# default arc, 1100 s, therefore holds every pass. Estimated total, ESTIMATE:
# 20 timed and warm-up solves of a few to about 30 s each plus 1 to 2 minutes of
# first-run compilation, under 5 minutes on 12 threads.
using SpaceAGORA, Logging, Printf
using SpaceAGORAEDG
const REPO_ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
# GRAMSuite must be imported at top level before the scenario is included.
if !isdefined(SpaceAGORA, :GRAMSuite)
    SpaceAGORA.RuntimeServices._prepare_gramsuite_load_path!(joinpath(REPO_ROOT, "data", "GRAMSuite.jl"); prepend=true)
    @eval import GRAMSuite
end
SpaceAGORA.EDGServices.require_provider()
include(joinpath(@__DIR__, "..", "mars_mixed_regime_constellation", "scenario.jl"))
const MM = MarsMixedConstellation
const SM = SpaceAGORA.SimulationModel

const ARC_S = length(ARGS) >= 1 ? parse(Float64, ARGS[1]) : 1100.0
const WITH_EDG = length(ARGS) >= 2 && ARGS[2] == "edg"
# Each layout: (aerobrakers, vacuum).
# Override with a third argument, e.g. "4+12,8+8".
const LAYOUTS = length(ARGS) >= 3 ?
    Tuple(Tuple(parse.(Int, split(l, '+'))) for l in split(ARGS[3], ',')) :
    ((1, 15), (4, 0), (4, 12), (8, 8), (0, 16))

# Moves aerobraker k to its approach to periapsis, keeping the study's orbit and
# its body = LVLH attitude.
function approach_periapsis!(sc, k, planet)
    ic = sc.initial_condition
    ν = deg2rad(-30.0 - 1.5 * (k - 1))
    moved = SM.InitialCondition(ic.a, ic.e, ic.i, ic.ω, ic.Ω, ν, ic.q, ic.ang_vel, Val(:radians))
    r, v = SpaceAGORA.orbital_elements_to_cartesian(moved, planet)
    q, ω_body = MM.lvlh_attitude(MM.SVector{3, Float64}(r), MM.SVector{3, Float64}(v))
    # dcm_to_quaternion can return a Vector; the constructor needs an SVector.
    sc.initial_condition = SM.InitialCondition(ic.a, ic.e, ic.i, ic.ω, ic.Ω, ν, MM.SVector{4, Float64}(q),
        MM.SVector{3, Float64}(ω_body), Val(:radians))
end

function configuration(n_atm, n_vac)
    # The study needs one aerobraker; a vacuum-only layout takes its 16 vacuum
    # spacecraft from a 1 + 16 layout (members 2:17), keeping their study orbits.
    members = n_atm == 0 ? (2:n_vac+1) : (1:n_atm+n_vac)
    args, _, info = MM.build_scenario(; n_aerobrakers=max(n_atm, 1), n_vacuum=n_vac, spacecraft=members,
        mission_time_s=ARC_S, results=false, results_directory=mktempdir())
    # The study's EDG pair, whose state is sized for every spacecraft of the run.
    edg_guidance = args.guidance_model.guidance_effectors[1]
    edg_control = args.control_model.control_effectors[1]
    coast = MM.GNC_GATE === :in_atmosphere ? MM.COAST_PERIOD_S : Inf
    for (i, sc) in enumerate(args.dynamics_model.spacecraft)
        i <= n_atm && approach_periapsis!(sc, i, info.planet)
        # bind_spacecraft rebinds each model to the run position of its spacecraft.
        attitude = MM.attitude_controller(sc, i)
        if WITH_EDG && i <= n_atm
            sc.guidance = SM.GuidanceModel(guidance_effectors=(edg_guidance,), guidance_rates=[MM.CONTROL_PERIOD_S],
                guidance_gates=[MM.GNC_GATE])
            sc.control = SM.ControlModel(control_effectors=(edg_control, attitude),
                control_rates=fill(MM.CONTROL_PERIOD_S, 2), control_gates=fill(MM.GNC_GATE, 2),
                control_coast_periods=[Inf, coast])
        else
            sc.control = SM.ControlModel(control_effectors=(attitude,), control_rates=[MM.CONTROL_PERIOD_S],
                control_gates=[MM.GNC_GATE], control_coast_periods=[coast])
        end
    end
    # Configuration-level GNC empty: what the study declares there is now declared on
    # the spacecraft, or dropped (EDG without `edg`), so `split=:auto` may split.
    return SM.SimConfig._with_configuration(args;
        guidance_model=SM.GuidanceModel(guidance_effectors=(), guidance_rates=Float64[]),
        control_model=SM.ControlModel(control_effectors=(), control_rates=Float64[]))
end

# `shared`: a threshold no layout reaches keeps one solve; 1 splits any
# atmospheric layout. A vacuum-only layout always stays shared under :auto, so
# its split row uses split=:always.
function timed(args, shared::Bool, n_atm)
    kw = shared ? (split=:auto, min_atmospheric=typemax(Int)) :
         n_atm == 0 ? (split=:always,) : (split=:auto, min_atmospheric=1)
    t = @elapsed res = with_logger(NullLogger()) do
        run_constellation_ensemble(args; merge_results=true, kw...)
    end
    c = res.constellation
    # A failed member has no rows, so no last time: name the first failure.
    failed = findall(!, c.success)
    isempty(failed) || println(stderr, "member $(c.spacecraft[failed[1]]) failed: ", first(c.error[failed[1]], 3000))
    # The earliest last saved time: below ARC_S means some spacecraft stopped early.
    return t, length(res.campaign.samples), length(failed), minimum(skipmissing(c.time); init=Inf)
end

MM.set_gram_environment!()
println("n_atm,n_vac,threads,arc_s,edg,mode,wall_s,samples,failed,min_end_time_s")
for (n_atm, n_vac) in LAYOUTS
    args = configuration(n_atm, n_vac)
    timed(args, true, n_atm); timed(args, false, n_atm)   # warm-up, not reported
    for shared in (true, false)
        t, samples, n_failed, ended = timed(args, shared, n_atm)
        @printf("%d,%d,%d,%.0f,%s,%s,%.3f,%d,%d,%.1f\n", n_atm, n_vac, Threads.nthreads(), ARC_S, WITH_EDG,
                shared ? "shared" : "split", t, samples, n_failed, ended)
        flush(stdout)
    end
end
