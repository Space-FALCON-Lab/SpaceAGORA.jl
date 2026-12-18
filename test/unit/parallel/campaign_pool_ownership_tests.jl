module CampaignPoolOwnershipTests

# A pool the caller sized and set up itself is used as it is, and a worker that
# cannot read the campaign's sample function ends the pool's part in the
# campaign at once instead of stalling it. Workers here are real processes: the
# failure is in how Distributed ships the sample function to them.

using Test
using Distributed
using SpaceAGORA

const SC = SpaceAGORA.SimulationCampaigns
const PP = SpaceAGORA.ParallelProfiles
const PW = SpaceAGORA.ParallelProcess

# Defined in Main, as a study's sample function is, so a worker that did not
# evaluate this cannot deserialize it.
const SAMPLE_DEFINITION = quote
    struct PoolOwnershipSolve end
    (::PoolOwnershipSolve)(seed) = (sleep(0.2); 2seed)
end
Core.eval(Main, SAMPLE_DEFINITION)

function start_worker(; with_sample::Bool)
    flags = ["--threads=2", "--startup-file=no", "--project=$(Base.active_project())"]
    w = only(addprocs(1; exeflags=flags))
    remotecall_eval(Main, [w], :(using SpaceAGORA))
    with_sample && remotecall_eval(Main, [w], SAMPLE_DEFINITION)
    return w
end

# A hang regresses to a timeout instead of stalling the suite.
function within(f; seconds)
    task = @async f()
    timedwait(() -> istaskdone(task), seconds) === :ok || return nothing
    return fetch(task)
end

# The pool is the process-global one the campaign runner uses, restored on exit.
function with_caller_pool(f, ids::Vector{Int})
    pool = SC.campaign_process_pool()
    saved = (copy(pool.workers), pool.threads_per_worker)
    empty!(pool.workers)
    pool.threads_per_worker = 2
    PW.adopt_process_workers!(pool, ids)
    saved_rent = SC._POOL_RENT_S[]
    SC._POOL_RENT_S[] = 1.0e6      # a started pool is earned at the first wave
    try
        return f(pool)
    finally
        SC._POOL_RENT_S[] = saved_rent
        rmprocs(ids)
        empty!(pool.workers)
        append!(pool.workers, saved[1])
        pool.threads_per_worker = saved[2]
        hasproperty(pool, :caller_sized) && (pool.caller_sized = false)
    end
end

const FEATURES = SC.campaign_route_features(samples=24, density_family="exponential", mission_time_s=1000.0)
const TUNING = PP.OuterRouteTuning(process_max_workers=4)

dispatch(seeds, pool_cap) = Base.invokelatest() do
    SC._dispatch_earned(Main.PoolOwnershipSolve(), seeds, min(length(seeds), Threads.nthreads()), pool_cap,
                        FEATURES, TUNING; fail_fast=false)
end

@testset "campaign pool ownership" begin

@testset "the router does not grow a pool the caller sized" begin
    pool = PW.ProcessPool(Base.active_project())
    @test !pool.caller_sized
    @test SC._router_pool_cap(pool, 8) == 8       # no caller setup: the router sizes the pool
    push!(pool.workers, 101, 102)                 # ids nothing contacts
    PW.ensure_process_workers!(pool, 2)           # no shortfall: nothing is spawned
    @test pool.caller_sized
    @test SC._router_pool_cap(pool, 8) == 2
    @test SC._router_pool_cap(pool, 1) == 1
    adopted = PW.ProcessPool(Base.active_project())
    PW.adopt_process_workers!(adopted, [101])
    @test adopted.caller_sized
    @test SC._router_pool_cap(adopted, 8) == 1
    empty!(adopted.workers)
    PW.shutdown_process_pool!(adopted)
    @test !adopted.caller_sized
end

@testset "a campaign on workers the caller set up returns every sample in order" begin
    seeds = collect(1:24)
    r = with_caller_pool([start_worker(with_sample=true), start_worker(with_sample=true)]) do pool
        before = copy(pool.workers)
        r = within(() -> dispatch(seeds, 2); seconds=240)
        @test r !== nothing
        @test pool.workers == before
        r
    end
    @test [s.value for s in r.samples] == 2 .* seeds
end

@testset "workers that cannot read the sample function leave the campaign to the threads" begin
    seeds = collect(1:24)
    r = with_caller_pool([start_worker(with_sample=false), start_worker(with_sample=false)]) do pool
        within(() -> @test_logs((:warn, r"process-pool worker failed"), match_mode=:any, dispatch(seeds, 2)); seconds=240)
    end
    @test r !== nothing
    @test [s.value for s in r.samples] == 2 .* seeds
    @test r.route !== :process
end

@testset "the process route raises when workers cannot read the sample function" begin
    seeds = collect(1:8)
    spec = SC.MonteCarloSpec(seeds=seeds, threads=1)
    ids = [start_worker(with_sample=false), start_worker(with_sample=false)]
    outcome = try
        within(seconds=240) do
            try
                SC._run_monte_carlo_process(Main.PoolOwnershipSolve(), seeds, spec, ids; slots_per_worker=2)
                :returned
            catch
                :raised
            end
        end
    finally
        rmprocs(ids)
    end
    @test outcome === :raised
end

end # campaign pool ownership

end # module
