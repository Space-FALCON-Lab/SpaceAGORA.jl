module BenchmarkPaperPlotColumnsTests
using Test
using CSV
using DataFrames
using Statistics
using Logging

const RUNTIME = normpath(joinpath(@__DIR__, "..", "..", "..", "benchmarks", "studies", "performance_runtime_analysis"))
const CORE_FIXTURE = joinpath(@__DIR__, "benchmark_plot_columns_tests.jl")

# Reuse only the recording renderer and definition loader. No core testset,
# setup invocation or other fixture statement is evaluated here.
function load_core_definition(wanted::Symbol)
    parsed = Meta.parseall(read(CORE_FIXTURE, String))
    outer = only(filter(x -> x isa Expr && x.head == :module, parsed.args))
    for expr in outer.args[end].args
        expr isa Expr || continue
        name = expr.head == :module ? expr.args[2] :
            expr.head == :function ? expr.args[1].args[1] : nothing
        if name == wanted
            Core.eval(@__MODULE__, expr)
            return
        end
    end
    error("Required recording definition $wanted not found")
end
load_core_definition(:Plots)
load_core_definition(:load_definition)

include(joinpath(RUNTIME, "reporting", "runtime_reports.jl"))
using .RuntimeReports: ProfileSpec, summarize_per_orbit_results, summarize_entry_duration_results,
    summarize_density_backend_breakdown
using .RuntimeReports: _parse_bool_env, _safe_stat
const HELPERS = joinpath(RUNTIME, "case_catalog", "profile_types_and_helpers.jl")
for name in (:_mode_token, :_is_adaptive_mode_token)
    load_definition(HELPERS, name)
end
for name in (:_plot_label, :_plot_axis_label, :_plot_number)
    load_definition(joinpath(RUNTIME, "reporting", "plots_and_reporting.jl"), name)
end
struct BenchmarkCase end
const PERF_BASELINE_SCENARIO = "baseline_fixture"
include(joinpath(@__DIR__, "..", "..", "support", "runtime_report_fixtures.jl"))
_plot_ready() = true
const _runtime_plot_theme_applied = Ref(false)
const DEFAULT_OUTPUT_DIR = "unused_fixture_default"
const REPO_ROOT = dirname(RUNTIME)
for name in (:_plot_wrapped_label, :_ensure_runtime_plot_theme!, :_plot_margins,
             :_plot_metric_pairs, :_has_row_fields, :_save_runtime_plot!,
             :_paper_figure_pack_enabled, :_sorted_orbit_groups, :generate_runtime_plots)
    load_definition(joinpath(RUNTIME, "reporting", "plots_and_reporting.jl"), name)
end
const SPEC = ProfileSpec(name="quick", repeats=1, warmup=0, max_attempts=1,
    mission_short_s=120.0, mission_long_s=600.0, montecarlo_samples=0,
    montecarlo_mission_s=120.0)
empty_raw() = DataFrame([raw_row(seed=missing)])[1:0, :]
function route_raw(routes; markers=nothing)
    raw = DataFrame([raw_row(seed=missing, outer_route=route) for route in routes])
    markers === nothing || (raw[!, :is_terminal_attempt] = markers)
    return raw
end

function record_paper(; density=DataFrame(),
                      raw=empty_raw(), split=nothing, multirate=nothing, enabled=true)
    # Baseline plots use real summaries of the existing synthetic reporting row.
    # Optional inputs are independently supplied artifacts, as in production.
    summary = summarize_results(DataFrame([raw_row(seed=missing)]))
    before = deepcopy((density, raw, split, multirate, summary))
    empty!(Plots.SAVED)
    paths = String[]
    err = nothing
    mktempdir() do dir
        try
            paths = withenv("SPACEAGORA_PERF_PAPER_FIGURE_PACK" => string(enabled)) do
                @test_logs min_level=Logging.Warn generate_runtime_plots(dir, SPEC, "fixture", raw,
                    summary, DataFrame(), DataFrame();
                    density_backend_breakdown_df=density, split_gate_df=split, multirate_gate_df=multirate)
            end
        catch caught
            caught isa InterruptException && rethrow()
            err = caught
        end
        @test all(path -> dirname(path) == dir && endswith(path, "_quick_fixture.png"), paths)
    end
    @test err === nothing
    @test isequal((density, raw, split, multirate, summary), before)
    @test Set(paths) == Set(keys(Plots.SAVED))
    plots = Dict(replace(basename(path), "_quick_fixture.png" => "") => plt for (path, plt) in Plots.SAVED)
    return plots
end

function titled_panels(plots, artifact)
    found = Dict{String,Plots.RecordedPlot}()
    function visit(plt)
        plt isa Plots.RecordedPlot || return
        haskey(plt.attrs, :title) && (found[plt.attrs.title] = plt)
        foreach(visit, plt.args)
    end
    haskey(plots, artifact) && visit(plots[artifact])
    return found
end
const ADAPT = "runtime_plot_paper_adaptivity_behavior"
const DENSITY = "runtime_plot_paper_density_backend"
const ACCURACY = "runtime_plot_paper_accuracy_suite"
const ARTIFACTS = (ADAPT, DENSITY, ACCURACY)

@testset "raw route fallback preserves terminal outcomes and legacy rows" begin
    title = "Observed Outer-Route Distribution"
    for (markers, expected) in ((nothing, [0.0, 25.0, 25.0, 50.0]),
            ([false, true, missing, true], [0.0, 0.0, 100/3, 200/3]),
            ([false, false, false, false], nothing))
        raw = route_raw(["threads", " PROCESS ", "legacy_unknown", "other"]; markers=markers)
        panels = titled_panels(record_paper(raw=raw), ADAPT)
        @test haskey(panels, title) == (expected !== nothing)
        if expected !== nothing && haskey(panels, title)
            @test panels[title].args[1] == ["none", "threads", "process", "other"]
            @test panels[title].args[2] ≈ expected
            @test panels[title].attrs.ylabel == "Share of Runs [%]"
        end
    end
    # Only the Boolean false marker is excluded. Integer zero and missing retain
    # the compatibility behavior of a row that is not explicitly intermediate.
    panels = titled_panels(record_paper(raw=route_raw(["none", "process", "threads"];
        markers=Any[0, missing, false])), ADAPT)
    @test haskey(panels, title)
    haskey(panels, title) && (@test panels[title].args[2] == [50.0, 0.0, 50.0, 0.0])
end

density_table() = DataFrame(density_backend_bucket=["non_gram", "gram_point_to_point", "gram_surrogate"],
    total_time_mean_s=[8.0, 20.0, missing], sim_seconds_per_wall_second_mean=[2.0, 5.0, missing],
    success_rate_pct=[100.0, 50.0, 0.0])

@testset "density panels retain existing metrics and ordering" begin
    plots = record_paper(density=density_table())
    panels = titled_panels(plots, DENSITY)
    titles = ("Density Backend Benchmark: Runtime", "Density Backend Benchmark: Throughput", "Density Backend Benchmark: Solve Success")
    @test Set(keys(panels)) == Set(titles)
    for (title, expected) in zip(titles, ([20.0, NaN, 8.0], [5.0, NaN, 2.0], [50.0, 0.0, 100.0]))
        if haskey(panels, title)
            @test panels[title].args[1] == ["gram\npoint\nto\npoint", "gram\nsurrogate", "non\ngram"]
            @test isequal(panels[title].args[2], expected)
        end
    end
    failed = density_table()
    failed.total_time_mean_s .= missing
    failed.sim_seconds_per_wall_second_mean .= missing
    failed.success_rate_pct .= 0.0
    panels = titled_panels(record_paper(density=failed), DENSITY)
    @test Set(keys(panels)) == Set(titles)
    if haskey(panels, titles[1])
        @test all(isnan, panels[titles[1]].args[2])
        @test panels[titles[3]].args[2] == [0.0, 0.0, 0.0]
    end
end

const GATE_TITLE = "Accuracy Gate Fallback: Trajectory Relative Error Maxima"

@testset "accuracy gate fallback plots the split and multirate maxima" begin
    split = DataFrame(scenario=["split_case"], pos_rel_max=[0.1], vel_rel_max=[0.2])
    multirate = DataFrame(scenario=["failed_case"], pos_rel_max=[missing], vel_rel_max=[missing])
    @test !haskey(record_paper(), ACCURACY)
    panels = titled_panels(record_paper(split=split, multirate=multirate), ACCURACY)
    @test Set(keys(panels)) == Set((GATE_TITLE,))
    if haskey(panels, GATE_TITLE)
        @test panels[GATE_TITLE].args[1] == ["split\ncase", "failed\ncase"]
        @test isequal(panels[GATE_TITLE].args[2], [0.1 0.2; NaN NaN])
        @test panels[GATE_TITLE].attrs.ylabel == "Relative Error"
    end
end

@testset "optional panels skip absent, empty and incomplete supported schemas" begin
    @test all(name -> !haskey(record_paper(), name), ARTIFACTS)
    for df in (density_table()[1:0, :], (select(density_table(), Not(col)) for col in
            (:density_backend_bucket, :total_time_mean_s, :sim_seconds_per_wall_second_mean))...)
        @test !haskey(record_paper(density=df), DENSITY)
    end
    # A disabled pack keeps every artifact absent despite complete input.
    plots = record_paper(density=density_table(), raw=route_raw(["threads"]),
        split=DataFrame(scenario=["s"], pos_rel_max=[0.1], vel_rel_max=[0.2]), enabled=false)
    @test all(name -> !haskey(plots, name), ARTIFACTS)
end

@testset "paper plotting fixture stays native-free" begin
    @test Plots.RECORDING_BACKEND
    for name in (:SpaceAGORA, :SimulationModel, :GRAMSuite, :SPICE)
        @test !isdefined(@__MODULE__, name)
    end
end
end # module
