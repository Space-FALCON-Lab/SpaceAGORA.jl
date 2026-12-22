using Test
using SpaceAGORA

const _CS_PP = SpaceAGORA.SimulationModel.ParallelPolicy

# The caller runs one share of a callback dispatch (see _threaded_foreach_persistent!).
@testset "persistent foreach caller share" begin
    run(src, n, allot, f; kw...) =
        _CS_PP.threaded_foreach_persistent(f, src, n, allot; caller_share=true, kw...)

    @testset "every index once" begin
        for sched in (:static, :dynamic), n in 0:20, allot in (1, 2, 3, 4)
            hits = zeros(Int, max(n, 1))
            lk = ReentrantLock()
            run(:cs_cover, n, allot, i -> lock(() -> hits[i] += 1, lk); scheduler=sched, chunk=2)
            n > 0 && @test all(==(1), hits[1:n])
        end
    end

    # With one thread or the persistent workers off, the dispatch runs serially
    # on the caller, so there is no worker to compare against.
    pooled = Threads.nthreads() > 1 && _CS_PP.callback_persistent_workers_enabled()

    @testset "caller runs item 1" begin
        if pooled
            tasks = Vector{Any}(nothing, 2)
            run(:cs_caller, 2, 2, i -> (tasks[i] = current_task()); scheduler=:static)
            @test tasks[1] === current_task()
            @test tasks[2] !== current_task()
        end
    end

    @testset "caller error waits for workers" begin
        if pooled
            done = Threads.Atomic{Bool}(false)
            f = i -> i == 1 ? error("caller boom") : (sleep(0.05); done[] = true)
            err = try
                run(:cs_cerr, 2, 2, f; scheduler=:static)
                nothing
            catch e
                e
            end
            @test err !== nothing
            @test done[]
        end
    end

    @testset "worker error rethrown" begin
        @test_throws Exception run(:cs_werr, 2, 2, i -> i == 2 && error("worker boom"); scheduler=:static)
    end

    @testset "nested call on same source" begin
        seen = zeros(Int, 3)
        t = Threads.@spawn run(:cs_nest, 2, 2, i -> begin
            i == 1 && run(:cs_nest, 3, 2, j -> (seen[j] += 1))
        end; scheduler=:static)
        @test timedwait(() -> istaskdone(t), 30.0) === :ok
        fetch(t)
        @test seen == [1, 1, 1]
    end

    @testset "default path unchanged" begin
        hits = zeros(Int, 7)
        lk = ReentrantLock()
        _CS_PP.threaded_foreach_persistent(i -> lock(() -> hits[i] += 1, lk), :cs_default, 7, 3)
        @test all(==(1), hits)
    end
end
