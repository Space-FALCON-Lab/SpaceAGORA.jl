module SolveWidthTests

# The search is driven with made-up step times, never a clock, so the outcomes
# depend only on the seeds.

using Test
using Random
using LinearAlgebra: diag
using SpaceAGORA
using StaticArrays

const SM = SpaceAGORA.SimulationModel
const SE = SpaceAGORA.SimulationEngine
const PP = SM.ParallelPolicy

# Plays `steps` accepted steps of three kinds. A step costs its kind's base time
# times the factor of the arm it ran on, with log-normal noise and, after a
# change of arm, an excess of `switch_s` that dies away over about 10 ms. Returns
# the trial, the seconds the solve took, how many of its steps ran on each arm and the longest
# stretch of steps off the first arm.
function play(seed; routes=[:start], factor=Dict{Tuple{Int, Int}, Float64}(), noise=0.1, steps=20000,
              step_s=0.002, switch_s=0.005, budget=64, kinds=3, drift=0.0, matching=true)
    t = PP.SolveWidthTrial(budget; routes, seed)
    rng = Random.Xoshiro(seed + 1)
    base = step_s .* (1.0, 3.0, 0.2)
    total = 0.0
    excess = 0.0
    on_arm = zeros(Int, length(t.arms))
    away = longest = 0
    for i in 1:steps
        k = kinds == 1 ? 1 : 1 + (i % 7 == 0 ? 1 : (i % 3 == 0 ? 2 : 0))
        arm = t.arms[t.running]
        on_arm[t.running] += 1
        away = t.running == 1 ? 0 : away + 1
        longest = max(longest, away)
        s = base[k] * get(factor, (arm.route, arm.count), 1.0) * (1 - drift * i / steps) * exp(noise * randn(rng))
        e = excess * (1 - exp(-s / 0.010))
        excess -= e
        s += e
        total += s
        # Without `matching`, no step kind of one arm is a kind of another.
        t.kind = UInt64(matching ? k : k + 10 * t.running)
        before = t.running
        after = PP.observe!(t, s; elapsed_s=total, progress=i / steps)
        after == before || (excess += switch_s)
    end
    return (; t, total, on_arm, longest)
end

final_arm(r) = r.t.arms[r.t.running]
# What the solve takes on the first arm throughout, on average (noise of 0.1 in log).
ideal(steps, step_s) = exp(0.1^2 / 2) * steps * step_s * (1.0 * (1 - 1 / 7 - 1 / 3 + 1 / 21) + 3.0 / 7 + 0.2 * (1 / 3 - 1 / 21))

@testset "thread counts are the budget, its halvings and their whole midpoints" begin
    @test PP.solve_width_counts(64) == [64, 48, 32, 24, 16, 12, 8, 6, 4, 3, 2, 1]
    @test PP.solve_width_counts(12) == [12, 9, 6, 3, 2, 1]
    @test PP.solve_width_counts(2) == [2, 1]
end

@testset "arms cross the routes with the counts, starting at the first route's full budget" begin
    t = PP.SolveWidthTrial(8; routes=[:start, :flat, :batch])
    @test length(t.arms) == 3 * length(PP.solve_width_counts(8))
    @test t.arms[1] == (route=1, count=8)
    # Arms of one other route share an offset; the starting route's do not.
    same = findfirst(==((route=2, count=8)), t.arms)
    other = findfirst(==((route=3, count=8)), t.arms)
    @test t.prior[same, same] > t.prior[same, other] + 0.5 * PP.SOLVE_WIDTH_SD^2
    @test t.prior[1, same] == t.prior[1, other]
end

@testset "a count 10% faster is found" begin
    # Counts near it are 5% faster: the effect of a count is smooth in its log.
    runs = [play(s; factor=Dict((1, 32) => 0.9, (1, 24) => 0.95, (1, 48) => 0.95)) for s in 1:10]
    @test count(r -> final_arm(r).count == 32, runs) >= 7
    @test sum(r -> r.total, runs) / length(runs) < 0.95 * ideal(20000, 0.002)
end

@testset "a count next to the budget is judged by its own blocks, not by the slow counts beyond it" begin
    factor = Dict((1, 9) => 0.95, (1, 6) => 1.13, (1, 3) => 2.0, (1, 2) => 2.4, (1, 1) => 4.0)
    runs = [play(s; budget=12, step_s=0.008, steps=7000, factor) for s in 1:10]
    @test count(r -> final_arm(r).count == 9, runs) >= 9
end

@testset "identical arms cost less than 1.5% of the solve" begin
    runs = [play(s) for s in 1:10]
    @test maximum(r.total for r in runs) < 1.015 * ideal(20000, 0.002)
end

@testset "a short solve never leaves the starting arm" begin
    runs = [play(s; steps=300, kinds=1) for s in 1:10]
    @test all(r -> r.on_arm[1] == 300, runs)
    # 0.4 s, as 4096 spacecraft take on 64 threads: one block elsewhere would cost up to 10%.
    runs = [play(s; steps=220, kinds=1, routes=[:start, :batch]) for s in 1:20]
    @test all(r -> r.on_arm[1] == 220, runs)
end

@testset "few threads far slower than many are never run far below the best" begin
    # Time proportional to 1/count below 24 threads: no arm below one past 16 may run.
    factor = Dict((1, c) => 24 / c for c in PP.solve_width_counts(64) if c < 24)
    runs = [play(s; factor, steps=8000) for s in 1:10]
    for r in runs
        @test all(i -> r.on_arm[i] == 0, findall(a -> a.count < 12, r.t.arms))
        @test final_arm(r).count >= 24
    end
end

@testset "a much worse arm is left after one block" begin
    factor = Dict((1, c) => 3.0 for c in PP.solve_width_counts(64)[2:end])
    r = play(1; factor, steps=5000)
    # A block is 28 to 64 ms after its settling steps, so a visit is a few dozen steps at most.
    @test r.longest <= 40
    @test r.on_arm[1] > 0.9 * 5000
end

# Staying on the first arm takes `ideal` (times the mean drift); trying may cost 1.5%
# of that and one block with its settling steps (about 0.1 s at 2 ms steps).
loss(r, steps, mean_drift=1.0) = r.total - mean_drift * ideal(steps, 0.002)
bound(steps, mean_drift=1.0) = 0.015 * mean_drift * ideal(steps, 0.002) + 0.15

@testset "an arm whose steps never match costs at most the cap and a block" begin
    runs = [play(s; matching=false, steps=20000) for s in 1:5]
    @test all(r -> loss(r, 20000) <= bound(20000), runs)
    # No arm is retried without end.
    @test all(r -> all(<=(30), r.t.misses), runs)
    @test all(r -> final_arm(r) == (route=1, count=64), runs)
end

@testset "an arm 20 times slower is left after a block and costs at most the cap" begin
    factor = Dict((1, c) => 20.0 for c in PP.solve_width_counts(64)[2:end])
    runs = [play(s; factor, steps=20000) for s in 1:5]
    @test all(r -> loss(r, 20000) <= bound(20000), runs)
    @test all(r -> final_arm(r).count == 64, runs)
end

@testset "step times that drift by 30% over the solve do not fool the search" begin
    runs = [play(s; drift=0.3, steps=20000) for s in 1:5]
    @test all(r -> loss(r, 20000, 0.85) <= bound(20000, 0.85), runs)
end

@testset "quiet pairs of two equal arms do not make a third arm's single look sure" begin
    t = PP.SolveWidthTrial(64)
    at(c) = findfirst(a -> a.count == c, t.arms)
    pair!(a, b, y) = (push!(t.pair_a, at(a)); push!(t.pair_b, at(b)); push!(t.pair_y, y))
    error_of(a, b) = sqrt(t.covariance[a, a] + t.covariance[b, b] - 2 * t.covariance[a, b])
    pair!(64, 32, -0.1); pair!(32, 24, 0.0); pair!(24, 8, 0.17)
    PP._solve_width_posterior!(t)
    once = error_of(at(24), at(8))
    for _ in 1:50
        pair!(24, 32, 0.001); pair!(32, 24, -0.001)
    end
    PP._solve_width_posterior!(t)
    @test error_of(at(24), at(8)) > 0.6 * once
end

@testset "a count with one bad look is tried again before a near tie is tried once more" begin
    t = PP.SolveWidthTrial(64; counts=[64, 32, 24, 8])
    at(c) = findfirst(a -> a.count == c, t.arms)
    pair!(a, b, y) = (push!(t.pair_a, at(a)); push!(t.pair_b, at(b)); push!(t.pair_y, y))
    for _ in 1:5
        pair!(64, 32, -0.15); pair!(32, 64, 0.15)
    end
    pair!(24, 8, 0.2); pair!(8, 32, -0.2)
    for _ in 1:10
        pair!(32, 24, 0.005); pair!(24, 32, -0.005)
    end
    t.tried .= true
    t.measured .= true
    PP._solve_width_posterior!(t)
    t.current = at(32)
    @test PP._decide!(t, 5.0, 0.16) == at(8)
end

@testset "noise in a region's re-checks is not counted as a cost of trying" begin
    t = PP.SolveWidthTrial(64; counts=[64, 32])
    t.current = t.running = t.best = 2
    PP.note_region!(t, :gram_batch, 8, true)
    t.kind_time[hash(0, t.kind)] = (10, 0.1)        # a mean of 10 ms
    t.kind = UInt64(0)
    for i in 1:200
        PP.note_region!(t, :gram_batch, 8, true)
        PP.observe!(t, isodd(i) ? 0.008 : 0.012)
    end
    @test PP.trying_cost(t) < 1e-9
    for _ in 1:10
        PP.note_region!(t, :gram_batch, 8, true)
        PP.observe!(t, 0.030)
    end
    @test PP.trying_cost(t) ≈ 0.2 atol = 1e-9
end

@testset "a solve that may try no more leaves a count that one wild block made the best" begin
    t = PP.SolveWidthTrial(64; counts=[64, 32, 2])
    pair!(a, b, y) = (push!(t.pair_a, a); push!(t.pair_b, b); push!(t.pair_y, y))
    for _ in 1:4
        pair!(1, 2, -0.1); pair!(2, 1, 0.1)
    end
    pair!(2, 3, -1.0)
    t.tried .= true
    t.measured .= true
    PP._solve_width_posterior!(t)
    @test argmin(t.estimate) == 3
    t.current = 3
    t.overhead_s = 1.0                              # over the cap
    @test PP._decide!(t, 5.0, 0.5) == 2
    empty!(t.pair_a); empty!(t.pair_b); empty!(t.pair_y)
    pair!(1, 3, -1.0)
    @test PP._confirmed_best(t) == 1                # nothing confirmed: the starting count
end

@testset "a few heavy steps in a block do not move its ratio" begin
    t = PP.SolveWidthTrial(64)
    t.previous_arm, t.current = 1, 2
    kind = UInt64(1)
    t.kind_time[kind] = (40, 0.04)
    t.previous[kind] = fill(log(0.001), 20)
    t.sample[kind] = vcat(fill(log(0.001), 17), fill(log(0.01), 3))
    @test PP._pair_blocks!(t)
    @test t.pair_y[end] == 0
end

@testset "a faster route is found" begin
    factor = Dict((2, c) => 0.8 for c in PP.solve_width_counts(64))
    runs = [play(s; routes=[:start, :flat, :batch], factor) for s in 1:10]
    @test count(r -> final_arm(r).route == 2, runs) >= 9
end

@testset "estimates are finite with one kind of step and with several" begin
    for kinds in (1, 3)
        r = play(1; routes=[:start, :flat], kinds, steps=4000)
        @test all(isfinite, r.t.estimate)
        @test all(isfinite, r.t.covariance)
        @test all(>=(0), diag(r.t.covariance))
    end
end

@testset "a step in which a callback region is trying widths is not a sample" begin
    t = PP.SolveWidthTrial(8)
    PP.note_region!(t, :thermal_callback, 5, true)
    PP.observe!(t, 0.002)
    @test !t.last_sampled
    PP.note_region!(t, :thermal_callback, 5, false)
    PP.observe!(t, 0.002)
    @test t.last_sampled
    # Its extra time counts as lost, but only on an arm the search moved to.
    trying_step!() = (PP.note_region!(t, :thermal_callback, 5, true); PP.observe!(t, 0.005))
    before = PP.trying_cost(t)
    trying_step!()
    @test PP.trying_cost(t) == before
    t.current = 2
    trying_step!()
    @test PP.trying_cost(t) ≈ before + 0.003
end

@testset "no other arm is tried while a region tries its options on the best one" begin
    t = PP.SolveWidthTrial(8)
    step!(trying) = (PP.note_region!(t, :gram_batch, 5, trying); PP.observe!(t, 0.002; elapsed_s=1.0, progress=0.01))
    for _ in 1:200
        step!(true)
    end
    @test t.switches == 0
    for _ in 1:200
        step!(false)
    end
    @test t.switches > 0
end

@testset "the steps after a change of arm are not samples until it has settled" begin
    t = PP.SolveWidthTrial(8)
    step = 0
    while true
        step += 1
        before = t.running
        PP.observe!(t, 0.002; elapsed_s=0.002 * step, progress=0.01)
        t.running == before || break
        step < 5000 || error("the search never left the first arm")
    end
    flags = [(PP.observe!(t, 0.002; elapsed_s=1.0, progress=0.01); t.last_sampled) for _ in 1:7]
    # 12 ms of 2 ms steps pass before the seventh.
    @test flags == [false, false, false, false, false, false, true]
end

@testset "the forced cycle changes arm block by block and never finishes" begin
    t = PP.SolveWidthTrial(8; routes=[:start, :flat], forced=[(1, 8), (2, 4)])
    seen = Set{Int}()
    for i in 1:200
        push!(seen, PP.observe!(t, 0.001))
    end
    @test length(seen) == 2
    @test !PP.solve_width_finished(t)
end

@testset "the kind of a step folds in its regions and force evaluations" begin
    t = PP.SolveWidthTrial(8)
    PP.note_region!(t, :density_callback, 5)
    PP.observe!(t, 0.001; forces=3)
    first_kind = t.last_kind
    PP.observe!(t, 0.001; forces=3)
    @test t.last_kind != first_kind
end

# A constellation of `n` spacecraft with the two effectors that the flat queue and the
# satellite batch both run.
function constellation(n, mission)
    planet = SM.make_no_gram_planet(:earth)
    spacecraft = map(1:n) do i
        root = SM.Link(root=true, m=400.0 + i, ref_area=4.0)
        initial = SM.CartesianInitialCondition(
            SVector(planet.Rp_e + 300_000.0 + 1000.0 * i, 0.0, 0.0), SVector(0.0, 7_700.0 + i, 0.0);
            q=SVector(0.0, 0.0, 0.0, 1.0), ang_vel=SVector(0.01, -0.02, 0.03))
        SM.SpacecraftModel(; joints=SM.Joint[], links=[root], root, initial_condition=initial, inertia_tensor=root.inertia)
    end
    base = SpaceAGORA.TelemetryVerification.make_example_config(
        planet=planet, spacecraft=first(spacecraft), mission_time=mission,
        initial_time=SM.InitialTime(year=2021, month=3, day=4, hour=5),
        dynamic_effectors=(SM.InverseSquaredGravityModel(), SM.AerodynamicCoefficientfM()),
        density_model=SM.ExponentialAtmosphereModel(planet), ephemerides_model=SM.SimpleEphemeridesModel(),
        EI_km=400.0, orientation_sim=false, results=false, verbose=false)
    return SM.SimConfig._with_configuration(base;
        dynamics_model=SM.DynamicsModel(spacecraft, base.dynamics_model.dynamic_effectors))
end

@testset "a solve that changes route and count in the middle ends where the plain one does" begin
    Threads.nthreads() >= 4 || return @test_skip "needs julia --threads>=4"
    full = PP.effective_inner_thread_budget()
    log = tempname()
    # The cycle waits for the spin-barrier probe, whose length depends on timing; with
    # the barrier off it starts at the first step and reaches every arm.
    no_probe = "SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER" => "off"
    plain = withenv(no_probe, "SPACEAGORA_SOLVE_WIDTH_TRIAL" => "0") do
        run_simulation(constellation(8, 3000.0); return_solution=true)
    end
    forced = withenv(no_probe, "SPACEAGORA_SOLVE_WIDTH_FORCE" => "$full,2/2,3/3,1/1",
                     "SPACEAGORA_SOLVE_WIDTH_LOG" => log) do
        run_simulation(constellation(8, 3000.0); return_solution=true)
    end
    @test forced.t == plain.t
    @test forced.u[end] == plain.u[end]
    rows = split.(readlines(log)[2:end], ",")
    # The rules start on one of the two threaded routes at some thread counts, which
    # leaves two routes to cycle through instead of three.
    routes = forced.prob.p.shared_buffers.solve_width[].routes
    @test length(routes) >= 2
    @test Set(r[end] for r in rows) == Set(string.(routes))
    @test PP.effective_inner_thread_budget() == full
end

# Drives the run's callback with a stand-in integrator, no solver.
@testset "the trace line names the count the solve ended on and what trying cost" begin
    p = (; shared_buffers=(; solve_width=Ref{Any}(play(1; steps=2000).t)))
    line = mktemp() do path, io
        redirect_stdout(() -> SE._print_solve_width_trace(p), io)
        flush(io)
        read(path, String)
    end
    @test occursin(r"trying cost [0-9.e-]+ s over [0-9]+ switches; ended on start/[0-9]+", line)
end

@testset "the callback pins the starting plan, moves between routes and gives back what it took" begin
    Threads.nthreads() >= 4 || return @test_skip "needs julia --threads>=4"
    args = constellation(8, 300.0)
    p = SM.ODEParams(n_sats=8, args=args)
    p.is_active .= true
    SE._initialize_runtime_env_config!(p)
    sb = p.shared_buffers
    full = PP.effective_inner_thread_budget()
    integrator(i) = (; sol=(; prob=(; tspan=(0.0, 1.0e4))), stats=(; nf=7i), t=Float64(i))
    function drive(force)
        sb.solve_width[] = nothing   # a new solve
        withenv("SPACEAGORA_SOLVE_WIDTH_FORCE" => force) do
            cb = SE._solve_width_callback(p)
            cb.initialize(cb, nothing, 0.0, integrator(0))
            seen = []
            for i in 1:100
                cb.affect!(integrator(i))
                push!(seen, (sb.rhs_plan_override[], PP.effective_inner_thread_budget()))
            end
            cb.finalize(cb, nothing, 0.0, integrator(101))
            return cb, seen
        end
    end
    # No search: the rules' own plan is pinned at the full budget from the first step.
    start = SE._rhs_execution_plan_uncached(args, p, args.dynamics_model.dynamic_effectors, 8)
    start = start.mode === :flat_constellation_effector_queue ? merge(start, (scheduler=:static,)) : start
    _, seen = drive("")
    @test first(seen)[1] == start
    @test first(seen)[2] == full
    @test sb.rhs_plan_override[] === nothing
    @test PP.effective_inner_thread_budget() == full
    # A forced cycle through the other routes and counts.
    _, seen = drive("$full,2/2,3/3")
    plans = unique(first.(seen))
    # Which of the two the rules start on depends on the thread count; the search adds the other(s).
    others = filter(!=(start.mode), [:flat_constellation_effector_queue, :satellite_batch])
    for (i, mode) in enumerate(others)
        @test any(q -> q.mode === mode && q.allotment == i + 1, plans)
    end
    @test all(q -> q.scheduler === :static, filter(q -> q.mode === :flat_constellation_effector_queue, plans))
    @test Set(last.(seen)) == Set([full; 2:length(others) + 1])
    @test sb.rhs_plan_override[] === nothing
    @test PP.effective_inner_thread_budget() == full
end

@testset "the knob is per context, narrows the budget, and is cleared after an error" begin
    full = PP.effective_inner_thread_budget()
    seen = Int[]
    other = Ref(0)
    with_error = try
        PP.with_policy_context() do
            PP._active_policy_context().solve_width_budget = 1
            push!(seen, PP.effective_inner_thread_budget())
            # Another solve's context does not see it.
            PP.with_policy_context() do
                other[] = PP.effective_inner_thread_budget()
            end
            error("solve failed")
        end
    catch err
        err
    end
    @test with_error isa ErrorException
    @test seen == [1]
    @test other[] == full
    @test PP.effective_inner_thread_budget() == full
    # The knob only narrows: a value above the rules' budget changes nothing.
    PP.with_policy_context() do
        PP._active_policy_context().solve_width_budget = full + 5
        @test PP.effective_inner_thread_budget() == full
    end
end

end # module
