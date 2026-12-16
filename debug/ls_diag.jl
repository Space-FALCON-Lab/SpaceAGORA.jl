module LSDiag
# A long-layout run with checkpoints streams its results: each checkpoint
# appends its rows to the results streams and the CSV, and the run keeps only
# its last row in memory. The streamed files hold the rows an unstreamed run
# writes, also when thinned, after a crash and its resume, and across layouts.
using Test
using SpaceAGORA
using SpaceAGORA.SimulationModel
using DataFrames
using Arrow
using CSV
using TOML
using JSON
using Logging
using OrdinaryDiffEq: DiscreteCallback
import SpaceAGORA.TelemetryVerification: make_example_config, make_three_body_spacecraft

const SM = SpaceAGORA.SimulationModel
const SE = SpaceAGORA.SimulationEngine
const PLANET = make_no_gram_planet(:earth)

quiet(f) = with_logger(f, ConsoleLogger(stderr, Logging.Error))

# Three spacecraft, 500 s, a checkpoint every 100 s, written to `dir` in `layout`.
function config(dir; layout=:long, checkpoints=true, resume=false, mission_time=500.0)
    spacecraft(index) = make_three_body_spacecraft(bus_dims=(1.0, 1.0, 1.0), panel_dims=(0.01, 1.0, 0.5),
        bus_mass=200.0, panel_mass_each=5.0, panel_offset_y=1.0,
        ic=InitialCondition(ra=7.0e6, rp=7.0e6, i=53.0, ω=0.0, Ω=0.0, ν=30.0 * index), prop_mass=0.0, id=index)
    base = make_example_config(planet=PLANET, spacecraft=spacecraft(1), mission_time=mission_time,
        initial_time=InitialTime(year=2020, month=1, day=1, hour=0, minute=0, second=0.0),
        dynamic_effectors=(SM.InverseSquaredJ2GravityModel(),), density_model=SM.NoAtmosphereModel(),
        ephemerides_model=SM.SimpleEphemeridesModel(), orientation_sim=false, keplerian=true, EI_km=120.0,
        verbose=false, results=true, results_directory=dir, solver_config=SM.SolverConfig(solver_mode=:tsit5))
    settings = SM.SimConfig._with_fields(base.simulation_settings; results_layout=layout,
        checkpoint_enabled=checkpoints, checkpoint_interval_s=100.0, resume_from_checkpoint=resume)
    return SM.SimConfig._with_configuration(base; simulation_settings=settings,
        dynamics_model=SM.DynamicsModel([spacecraft(k) for k in 1:3], base.dynamics_model.dynamic_effectors))
end

# The default fields plus a run-wide field, so that both tables are streamed.
fields(args) = vcat(SM.default_save_fields(args), [SM.SaveField(:clock, (u, t, integrator) -> t^2)])

run(args; kwargs...) = quiet(() -> run_simulation(args; return_results=true, save_fields=fields(args), kwargs...))

csvs(dir) = (read(joinpath(dir, "simulation_results_spacecraft.csv")), read(joinpath(dir, "simulation_results_run.csv")))
feather(dir, part) = DataFrame(Arrow.Table(joinpath(dir, "simulation_results_$(part).feather")))
entry(args) = SE._load_checkpoint(args).runtime_state.results_rows

# The same run unstreamed: written without the bundle, which a streamed run needs.
unstreamed(args) = withenv(() -> run(args), "SPACEAGORA_SAVE_BUNDLE" => "0")

# Rows of the spacecraft stream beside the checkpoint while the run goes on.
struct Watch
    at::Vector{Float64}
    rows::Vector{Int}
end
function watcher(watch::Watch, path)
    return DiscreteCallback((u, t, integrator) -> any(s -> t > s && !(s in watch.at), (150.0, 250.0, 350.0)),
        integrator -> begin
            push!(watch.at, maximum(s for s in (150.0, 250.0, 350.0) if integrator.t > s))
            push!(watch.rows, isfile(path) ? length(Arrow.Table(path).time) : 0)
        end; save_positions=(false, false))
end


function report(label, restored, wide)
    names(restored) == names(wide) || Set(names(restored)) == Set(names(wide)) || (println(label, " COLUMNS differ: ", setdiff(names(wide), names(restored)), setdiff(names(restored), names(wide))); return)
    nbad = 0
    for name in names(wide)
        a, b = restored[!, name], wide[!, name]
        length(a) == length(b) || (println(label, " ", name, " LENGTH ", length(a), " vs ", length(b)); nbad += 1; continue)
        bad = findall(i -> !isequal(a[i], b[i]), eachindex(a))
        isempty(bad) && continue
        nbad += 1
        i = first(bad)
        println(label, " DIFF col=", name, " nrows=", length(bad), " first_row=", i, " time=", wide[i, "time"] , " got=", repr(a[i]), " want=", repr(b[i]))
    end
    println(label, nbad == 0 ? " SAME" : " ncols_bad=$nbad")
end
for short in (1, 3)
    with_scene(args) = SM.SimConfig._with_configuration(args;
        simulation_settings=SM.SimConfig._with_fields(args.simulation_settings; save_visualization_scene=true))
    gap = SM.SaveField(:gap, (u, t, integrator) -> [i == short ? missing : t for i in 1:3];
        per_satellite=true, column_prefix="gap")
    ragged = SM.SaveField(:ragged, (u, t, integrator) -> [i == short ? Float64[] : [t] for i in 1:3];
        per_satellite=true, column_prefix="ragged")
    run_channels(args; kwargs...) = quiet(() -> run_simulation(args; return_results=true,
        save_fields=vcat(fields(args), [gap, ragged]), kwargs...))
    wide_dir, straight_dir, resumed_dir, nocb_dir = mktempdir(), mktempdir(), mktempdir(), mktempdir()
    wide = run_channels(with_scene(config(wide_dir; layout=:wide)))
    straight = run_channels(with_scene(config(straight_dir)))
    noop = DiscreteCallback((u, t, integrator) -> false, integrator -> nothing; save_positions=(false, false))
    withcb = run_channels(with_scene(config(nocb_dir)); extra_callbacks=(noop,))
    crash = DiscreteCallback((u, t, integrator) -> t > 350.0,
        integrator -> error("metadata resume interruption"); save_positions=(false, false))
    try; run_channels(with_scene(config(resumed_dir)); extra_callbacks=(crash,)); catch; end
    resumed = run_channels(with_scene(config(resumed_dir; resume=true)))
    again = run_channels(with_scene(config(resumed_dir; resume=true)))
    for (label, result) in (("straight", straight), ("withcb", withcb), ("resumed", resumed), ("again", again))
        restored = SM.SceneVisualization._wide_view(result.table, run_table(result), 3)
        report("short=$short $label", restored, wide.table)
    end
end
end
