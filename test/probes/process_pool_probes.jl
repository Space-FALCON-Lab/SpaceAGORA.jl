using Test
using Distributed

const _WP_REPO_ROOT = isdefined(Main, :REPO_ROOT) ? Main.REPO_ROOT : normpath(joinpath(@__DIR__, "..", ".."))

if !isdefined(@__MODULE__, :ParallelProcess)
    using SpaceAGORA
    const ParallelProcess = SpaceAGORA.ParallelProcess
    using .ParallelProcess
end

@testset "Process Pool Coverage Debt Probes" begin
    @testset "pure helpers" begin
        cmd = ParallelProcess._process_worker_exeflags(_WP_REPO_ROOT)
        @test cmd isa Cmd
        @test "--threads=1" in cmd.exec
        @test "--startup-file=no" in cmd.exec
        @test "--project=$(_WP_REPO_ROOT)" in cmd.exec

        fresh_pool = ProcessPool(_WP_REPO_ROOT)
        @test fresh_pool.workers == Int[]
        @test fresh_pool.project_path == _WP_REPO_ROOT

        # shutdown on an already-empty pool is a documented no-op, not an error.
        @test shutdown_process_pool!(fresh_pool) === nothing
        @test isempty(fresh_pool.workers)
    end

    @testset "campaign_process_pool singleton" begin
        p1 = campaign_process_pool()
        p2 = campaign_process_pool()
        @test p1 === p2
        @test p1 isa ProcessPool
    end

    Sys.isunix() && @testset "a worker exits when its coordinator is killed" begin
        # The coordinator is a plain child Julia; SIGKILL runs no exit hook.
        script = """
            using Distributed
            w = only(addprocs(1; exeflags=`--threads=1 --startup-file=no`))
            remotecall_eval(Main, [w], $(repr(ParallelProcess._EXIT_WITH_PARENT)))
            println(remotecall_fetch(getpid, w)); flush(stdout)
            sleep(600)
            """
        alive(pid) = ccall(:kill, Cint, (Int32, Cint), pid, 0) == 0
        coordinator = open(`$(Base.julia_cmd()) --startup-file=no -e $script`)
        worker_pid = nothing
        # A failure must not leave the coordinator sleeping or its worker orphaned.
        try
            line = @async readline(coordinator)
            ready = timedwait(() -> istaskdone(line), 120.0) === :ok
            @test ready
            if ready
                worker_pid = parse(Int32, fetch(line))
                @test alive(worker_pid)
                kill(coordinator, Base.SIGKILL)
                deadline = time() + 20
                while alive(worker_pid) && time() < deadline
                    sleep(0.5)
                end
                @test !alive(worker_pid)
            end
        finally
            process_running(coordinator) && kill(coordinator, Base.SIGKILL)
            worker_pid !== nothing && alive(worker_pid) &&
                ccall(:kill, Cint, (Int32, Cint), worker_pid, Base.SIGKILL)
        end
    end

    @testset "ensure_process_workers! real bootstrap" begin
        pool = ProcessPool(_WP_REPO_ROOT)
        try
            ids1 = ensure_process_workers!(pool, 1)
            @test length(ids1) == 1
            @test ids1[1] in Distributed.procs()
            # Bootstrapped with `using SpaceAGORA` and --threads=1, regardless of
            # whether the best-effort GRAMSuite/SPICE furnishing steps succeeded
            # in this (GRAM-less) test environment.
            @test remotecall_fetch(() -> isdefined(Main, :SpaceAGORA), ids1[1])
            @test remotecall_fetch(() -> Threads.nthreads(), ids1[1]) == 1

            # Requesting <= the current worker count spawns nothing new.
            ids_same = ensure_process_workers!(pool, 1)
            @test ids_same == ids1

            # Growing the pool only spawns the shortfall; existing workers are reused.
            ids2 = ensure_process_workers!(pool, 2; warmup_fn=() -> 1 + 1)
            @test length(ids2) == 2
            @test ids2[1] == ids1[1]
            @test ids2[2] in Distributed.procs()
            @test remotecall_fetch(() -> isdefined(Main, :SpaceAGORA), ids2[2])

            # A warmup_fn that throws is best-effort: the new worker still joins the pool.
            ids3 = ensure_process_workers!(pool, 3; warmup_fn=() -> error("probe-injected warmup failure"))
            @test length(ids3) == 3
            @test ids3[1:2] == ids2
        finally
            shutdown_process_pool!(pool)
            @test isempty(pool.workers)
        end
    end
    @testset "threads_per_worker: hybrid workers run samples concurrently" begin
        SCamp = SpaceAGORA.SimulationCampaigns
        spec = SCamp.MonteCarloSpec(seeds=1:8, threads=1)
        # Pure Julia and cheap; the sleep makes overlap measurable.
        f = seed -> (seed^2, myid(), Threads.threadid(), time(), (sleep(0.3); time()))
        run(pool) = SCamp._run_monte_carlo_process(
            f, collect(spec.seeds), spec, pool.workers; slots_per_worker=pool.threads_per_worker)

        single = ProcessPool(_WP_REPO_ROOT)
        hybrid = ProcessPool(_WP_REPO_ROOT)
        try
            ensure_process_workers!(single, 1)
            ensure_process_workers!(hybrid, 1; threads_per_worker=2)
            @test single.threads_per_worker == 1
            @test remotecall_fetch(() -> Threads.nthreads(), single.workers[1]) == 1
            @test remotecall_fetch(() -> Threads.nthreads(), hybrid.workers[1]) == 2

            # A later default call keeps the pool's thread count; an explicit
            # different one is refused.
            @test ensure_process_workers!(hybrid, 1) == hybrid.workers
            @test_throws ArgumentError ensure_process_workers!(hybrid, 2; threads_per_worker=3)
            @test_throws ArgumentError ensure_process_workers!(ProcessPool(_WP_REPO_ROOT), 1; threads_per_worker=0)

            budget(seeds) = [x.value for x in SCamp._run_monte_carlo_process(
                _ -> SpaceAGORA.SimulationModel.ParallelPolicy.effective_inner_thread_budget(),
                seeds, spec, hybrid.workers[1:1]; slots_per_worker=hybrid.threads_per_worker)]
            @test budget([1, 2]) == [1, 1]   # two samples share the worker's 2 threads
            @test budget([1]) == [2]         # one has both

            run(single); run(hybrid)   # compile outside the timed comparison
            serial = run(single)
            threaded = run(hybrid)
            @test [x.index for x in threaded] == 1:8
            @test [x.value[1] for x in threaded] == [x.value[1] for x in serial] == (1:8) .^ 2
            @test all(x -> x.success, threaded)

            # Samples on the one hybrid worker overlapped on different threads.
            @test length(unique(x.value[3] for x in threaded)) == 2
            spans = [(x.value[4], x.value[5]) for x in threaded]
            @test any(i -> any(j -> i != j && spans[i][1] < spans[j][2] && spans[j][1] < spans[i][2],
                               eachindex(spans)), eachindex(spans))
            # Without extra threads the worker runs its samples one at a time.
            sspans = sort!([(x.value[4], x.value[5]) for x in serial])
            @test all(k -> sspans[k][2] <= sspans[k + 1][1], 1:7)
        finally
            shutdown_process_pool!(single)
            shutdown_process_pool!(hybrid)
        end
    end
    @testset "campaign sizes a hybrid pool in workers" begin
        SCamp = SpaceAGORA.SimulationCampaigns
        pool = campaign_process_pool()
        try
            ensure_process_workers!(pool, 2; threads_per_worker=2)
            # Native GRAM point density routes to the process pool.
            features = SCamp.campaign_route_features(samples=4, density_family="gram_pt")
            tuning = SpaceAGORA.ParallelProfiles.OuterRouteTuning(process_max_workers=8, memory_aware=false)
            f = seed -> (seed^2, myid(), Threads.threadid(), time(), (sleep(0.3); time()))
            # A worker's first call compiles for seconds; a second campaign
            # keeps the placement check from racing that.
            SCamp._run_campaign_earned(f, collect(1:4), features, tuning; fail_fast=false)
            r = SCamp._run_campaign_earned(f, collect(1:4), features, tuning; fail_fast=false)
            # Four samples at two per worker need two workers, which the pool
            # already holds: the warm-pool route runs, not the coordinator.
            @test r.route === :process
            @test sort!(unique(x.value[2] for x in r.samples)) == sort(pool.workers)
            # Each worker ran its two samples at once.
            for w in pool.workers
                sp = [(x.value[4], x.value[5]) for x in r.samples if x.value[2] == w]
                @test length(sp) == 2 && sp[1][1] < sp[2][2] && sp[2][1] < sp[1][2]
            end
            @test length(pool.workers) == 2
        finally
            shutdown_process_pool!(pool)
            pool.threads_per_worker = 1
        end
    end
    @testset "static process route sizes a hybrid pool in workers" begin
        SCamp = SpaceAGORA.SimulationCampaigns
        pool = campaign_process_pool()
        try
            ensure_process_workers!(pool, 2; threads_per_worker=2)
            f = seed -> (seed^2, myid(), time(), (sleep(0.3); time()))
            plan = (route=:process, threads=4, inner_thread_budget=1, local_slots=0, gc_first=false)
            spec = SCamp.MonteCarloSpec(seeds=collect(1:4), threads=4)
            SCamp._run_campaign_with_route_env(f, spec, plan)   # warm the workers
            r = SCamp._run_campaign_with_route_env(f, spec, plan)
            # Four concurrent samples at two per worker are two workers.
            @test r.route === :process
            @test r.threads == 2
            @test length(pool.workers) == 2
            @test sort!(unique(x.value[2] for x in r.samples)) == sort(pool.workers)
        finally
            shutdown_process_pool!(pool)
            pool.threads_per_worker = 1
        end
    end
end
