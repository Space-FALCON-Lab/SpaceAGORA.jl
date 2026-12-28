using Test
using SpaceAGORA

const PP = SpaceAGORA.ParallelProfiles

@testset "thread pinning topology" begin
    @testset "linux order: SMT siblings non-adjacent, restricted set" begin
        # 4 cores, siblings are cpu i and i + 4, as on many Intel parts.
        map = Dict(i => (0, i % 4) for i in 0:7)
        @test PP._core_order(map, Set(0:7)) == [0, 1, 2, 3]
        # Core 0's first sibling is not allowed, so its second one stands in;
        # core 2 has no allowed CPU and is skipped.
        @test PP._core_order(map, Set([1, 3, 4, 5, 7])) == [4, 1, 3]
    end

    @testset "linux order: packages and NUMA nodes are contiguous" begin
        # Two packages, two nodes each; core ids repeat across packages.
        map = Dict{Int, Tuple{Int, Int}}()
        nodes = Dict{Int, Int}()
        for cpu in 0:7
            map[cpu] = (cpu < 4 ? 0 : 1, cpu % 2)   # cpus 0-3 pkg 0, 4-7 pkg 1
            nodes[cpu] = cpu ÷ 2                    # node 0..3
        end
        @test PP._core_order(map, Set(0:7), nodes) == [0, 1, 2, 3, 4, 5, 6, 7]
        # Node numbering interleaved with CPU numbering: node 0 comes first.
        map2 = Dict(cpu => (0, cpu ÷ 2) for cpu in 0:3)
        nodes2 = Dict(0 => 1, 1 => 0, 2 => 1, 3 => 0)
        @test PP._core_order(map2, Set(0:3), nodes2) == [1, 3, 0, 2]
    end

    @testset "windows masks" begin
        masks = UInt64[0x3, 0xC, 0x30, 0xC0]
        @test PP._cores_from_masks(masks, UInt64(0xFF)) == [0, 2, 4, 6]
        # Process restricted to CPUs 2..5: core 0 is out, core 3 is out.
        @test PP._cores_from_masks(masks, UInt64(0x3C)) == [2, 4]
        # A core whose lowest sibling is excluded still contributes the other.
        @test PP._cores_from_masks(masks, UInt64(0xA)) == [1, 3]
    end

    @testset "pinnable_cores on this machine" begin
        cores = PP.pinnable_cores()
        @test allunique(cores)
        Sys.islinux() && @test all(c -> c in PP.allowed_cpus(), cores)
        Sys.isapple() && @test isempty(cores)
    end
end

@testset "thread pinning plan" begin
    cores = collect(10:10:80)   # 8 cores
    @testset "pin plan" begin
        @test PP._pin_plan(cores, 3) == [10, 20, 30]
        @test PP._pin_plan(cores, 8) == cores
        # More threads than cores: pin nothing.
        @test isempty(PP._pin_plan(cores, 9))
    end

    @testset "worker slices" begin
        # Slot s takes the s-th block of 2 counted back from the last core.
        @test PP._worker_pin_slice(cores, 1, 2) == [70, 80]
        @test PP._worker_pin_slice(cores, 2, 2) == [50, 60]
        @test PP._worker_pin_slice(cores, 4, 2) == [10, 20]
        @test PP._worker_pin_slice(cores, 2, 3) == [30, 40, 50]
        # Blocks never overlap, whatever the pool size.
        @test isempty(intersect(PP._worker_pin_slice(cores, 3, 2), PP._worker_pin_slice(cores, 4, 2)))
        # Workers alone do not fit: unpinned.
        @test isempty(PP._worker_pin_slice(cores, 5, 2))
        @test isempty(PP._worker_pin_slice(cores, 3, 3))
        @test isempty(PP._worker_pin_slice(Int[], 1, 2))
    end
end

# CPU the calling thread is running on right now.
current_cpu() = Sys.islinux() ? Int(ccall(:sched_getcpu, Cint, ())) :
    Int(ccall((:GetCurrentProcessorNumber, "kernel32"), stdcall, UInt32, ()))

# Spin a few ms inside every default thread, so the scheduler has had the
# chance to move an unpinned one, and return the CPU seen by each thread id.
function cpu_by_thread()
    seen = Dict{Int, Int}()
    lk = ReentrantLock()
    Threads.@threads :static for _ in 1:Threads.nthreads(:default)
        t0 = time_ns()
        while time_ns() - t0 < 5_000_000
        end
        cpu = current_cpu()
        lock(() -> seen[Threads.threadid()] = cpu, lk)
    end
    return seen
end

@testset "thread pinning live" begin
    cores = PP.pinnable_cores()
    tids = Threads.threadpooltids(:default)
    if (Sys.islinux() || Sys.iswindows()) && length(cores) >= length(tids)
        want = cores[1:length(tids)]
        n = Sys.islinux() ? Int(ccall(:uv_cpumask_size, Cint, ())) : 0
        getmask(tid) = (m = zeros(UInt8, n);
                        @assert ccall(:jl_getaffinity, Cint, (Int16, Ptr{UInt8}, Cint), tid - 1, m, n) == 0; m)
        saved = Sys.islinux() ? [getmask(t) for t in tids] : nothing
        proc_mask = Ref{UInt64}(0)
        if Sys.iswindows()
            sys_mask = Ref{UInt64}(0)
            ccall((:GetProcessAffinityMask, "kernel32"), stdcall, Int32,
                  (Ptr{Cvoid}, Ptr{UInt64}, Ptr{UInt64}),
                  ccall((:GetCurrentProcess, "kernel32"), stdcall, Ptr{Cvoid}, ()), proc_mask, sys_mask)
        end
        try
            topology = PP.machine_topology()
            PP._TOPOLOGY_CACHE[] = nothing
            @test PP._pin_threads!(want)
            # Read before the pins, not by the first caller after them.
            @test PP._TOPOLOGY_CACHE[] !== nothing
            @test PP.machine_topology().physical_cores_per_socket == topology.physical_cores_per_socket
            seen = cpu_by_thread()
            @test [seen[t] for t in tids] == want
            if Sys.islinux()
                masks = [getmask(t) for t in tids]
                @test all(m -> count(!iszero, m) == 1, masks)
                @test [findfirst(!iszero, m) - 1 for m in masks] == want
            end
        finally
            if Sys.islinux()
                for (t, m) in zip(tids, saved)
                    ccall(:jl_setaffinity, Cint, (Int16, Ptr{UInt8}, Cint), t - 1, m, n)
                end
            else
                Threads.@threads :static for _ in 1:length(tids)
                    ccall((:SetThreadAffinityMask, "kernel32"), stdcall, UInt, (Ptr{Cvoid}, UInt),
                          ccall((:GetCurrentThread, "kernel32"), stdcall, Ptr{Cvoid}, ()), UInt(proc_mask[]))
                end
            end
        end
        Sys.islinux() && @test [getmask(t) for t in tids] == saved
    else
        @info "Skipping live pinning test (needs Linux or Windows and a core per default thread)"
    end
end

# The switch and its fallbacks, on any machine: nothing here leaves a thread pinned.
@testset "thread pinning switch and fallbacks" begin
    tids = Threads.threadpooltids(:default)
    @test PP._pin_self(-1) != 0
    @test !PP._pin_threads!(fill(0, length(tids) + 1))   # one CPU per thread, or nothing
    @test !PP._pin_threads!(fill(-1, length(tids)))      # every pin fails, reported
    if Sys.islinux() && !isempty(PP.allowed_cpus())
        # Pin every default thread to one allowed CPU, then restore the masks.
        n = Int(ccall(:uv_cpumask_size, Cint, ()))
        getmask(tid) = (m = zeros(UInt8, n);
                        @assert ccall(:jl_getaffinity, Cint, (Int16, Ptr{UInt8}, Cint), tid - 1, m, n) == 0; m)
        saved = [getmask(t) for t in tids]
        cpu = minimum(PP.allowed_cpus())
        try
            @test PP._pin_threads!(fill(cpu, length(tids)))
            @test all(t -> findall(!iszero, getmask(t)) == [cpu + 1], tids)
        finally
            for (t, m) in zip(tids, saved)
                ccall(:jl_setaffinity, Cint, (Int16, Ptr{UInt8}, Cint), t - 1, m, n)
            end
        end
        @test [getmask(t) for t in tids] == saved
    end
    saved_state = (PP._PIN_THREADS[], PP._PINNABLE_CORES[])
    try
        PP._PIN_THREADS[] = false
        @test PP.pin_worker_threads!(1, 1, 1) === nothing    # switched off: no work
        PP._PIN_THREADS[] = true
        PP._PINNABLE_CORES[] = Int[]
        @test PP.pin_worker_threads!(1, 1, 1) === nothing    # no slice: unpinned
        # This process stands in for the worker; a slice one longer than its thread
        # count is refused there, so nothing is pinned.
        PP._PINNABLE_CORES[] = collect(0:length(tids))
        @test PP.pin_worker_threads!(1, 1, length(tids) + 1) === nothing
        @test PP.pin_worker_threads!(Int(typemax(Int32)), 1, 1) === nothing   # unknown worker
        # Switching on pins the coordinator only when it has a core per thread.
        if isempty(PP._pin_plan(PP.pinnable_cores(), Threads.nthreads(:default)))
            @test !PP.enable_thread_pinning!()
            @test PP.pin_threads_enabled()
        end
    finally
        PP._PIN_THREADS[], PP._PINNABLE_CORES[] = saved_state
    end
end

@testset "whole-core pinning mode" begin
    @testset "mode parsing" begin
        @test PP.pin_mode("") == :off
        @test PP.pin_mode("0") == :off
        @test PP.pin_mode(" Off ") == :off
        @test PP.pin_mode("1") == :thread
        @test PP.pin_mode("true") == :thread
        @test PP.pin_mode("core") == :core
        @test PP.pin_mode(" CORE ") == :core
        @test_throws ArgumentError PP.pin_mode("cores")
        @test_throws ArgumentError PP.pin_mode("2")
    end

    @testset "placement" begin
        cores = collect(10:10:80)   # 8 cores
        # Caller outside the pool: solver on the first core, threads after it.
        plan = PP._whole_core_plan(cores, 3, false)
        @test plan.caller == 10
        @test plan.threads == [20, 30, 40]
        # As many threads as cores: the last shares the solver's core.
        plan = PP._whole_core_plan(cores, 8, false)
        @test plan.threads == [20, 30, 40, 50, 60, 70, 80, 10]
        @test plan.caller == plan.threads[end]
        # Caller is default thread 1: it owns the first core, nothing wraps.
        plan = PP._whole_core_plan(cores, 8, true)
        @test plan.caller == 10
        @test plan.threads == cores
        # Each thread has its own core, apart from the wrap.
        @test allunique(PP._whole_core_plan(cores, 7, false).threads)
        # More threads than cores, or no cores: pin nothing.
        @test isempty(PP._whole_core_plan(cores, 9, false).threads)
        @test isempty(PP._whole_core_plan(Int[], 1, false).threads)
        # The one-CPU mode is unchanged.
        @test PP._pin_plan(cores, 3) == [10, 20, 30]
    end

    # Runs on any Linux machine, however few cores: the "planned" CPUs are the
    # caller's current ones, so nothing is pinned for real.
    @testset "with_unpinned_caller restores the planned mask" begin
        if Sys.islinux()
            tid = Threads.threadid()
            n = Int(ccall(:uv_cpumask_size, Cint, ()))
            here = PP._thread_mask(tid)
            planned = findall(!iszero, here) .- 1
            @test PP._cpus_mask(planned) == here
            saved_state = (PP._PIN_THREADS[], PP._PIN_WHOLE_CORE[], PP._UNPINNED_MASK[])
            saved_planned = copy(PP._PLANNED_CPUS)
            try
                PP._PIN_THREADS[] = true
                PP._UNPINNED_MASK[] = here
                PP._PLANNED_CPUS[tid] = planned
                # Entered with a narrower mask: the planned CPUs come back, not that one.
                if length(planned) > 1
                    @test PP._set_thread_mask(tid, PP._cpus_mask(planned[1:1])) == 0
                end
                @test PP.with_unpinned_caller(() -> PP._thread_mask(tid)) == here
                @test PP._thread_mask(tid) == here
                @test_throws ErrorException PP.with_unpinned_caller(() -> error("worker start failed"))
                @test PP._thread_mask(tid) == here
                @test PP.with_unpinned_caller(() -> 42) == 42
                PP._PIN_THREADS[] = false
                @test PP.with_unpinned_caller(() -> 7) == 7
            finally
                PP._PIN_THREADS[], PP._PIN_WHOLE_CORE[], PP._UNPINNED_MASK[] = saved_state
                empty!(PP._PLANNED_CPUS); merge!(PP._PLANNED_CPUS, saved_planned)
                PP._set_thread_mask(tid, here)
            end
            cpu = first(PP.allowed_cpus())
            @test cpu in PP.core_cpus(cpu)
            @test all(in(PP.allowed_cpus()), PP.core_cpus(cpu))
        end
        # A CPU list that does not match the default pool pins nothing.
        @test !PP._pin_threads!(Int[]; whole_core=true)
        @test PP.with_unpinned_caller(() -> :ran) == :ran
    end

    @testset "live: threads and caller get whole cores, workers the original mask" begin
        cores = PP.pinnable_cores()
        tids = Threads.threadpooltids(:default)
        if Sys.islinux() && length(cores) >= length(tids)
            n = Int(ccall(:uv_cpumask_size, Cint, ()))
            getmask(tid) = (m = zeros(UInt8, n);
                            @assert ccall(:jl_getaffinity, Cint, (Int16, Ptr{UInt8}, Cint), tid - 1, m, n) == 0; m)
            caller = Threads.threadid()
            touched = unique([tids; caller])
            saved = Dict(t => getmask(t) for t in touched)
            saved_state = (PP._PIN_THREADS[], PP._PIN_WHOLE_CORE[], PP._UNPINNED_MASK[])
            saved_planned = copy(PP._PLANNED_CPUS)
            try
                plan = PP._whole_core_plan(cores, length(tids), Threads.threadpool() == :default)
                # Read before pinning: allowed CPUs shrink once thread 1 is pinned.
                want = [PP.core_cpus(c) for c in plan.threads]
                want_caller = PP.core_cpus(plan.caller)
                PP._THREADS_PINNED[] = false
                @test PP._pin_threads!(plan.threads; whole_core=true, caller_cpu=plan.caller)
                @test PP.threads_pinned()
                for (t, w) in zip(tids, want)
                    @test findall(!iszero, getmask(t)) .- 1 == w
                end
                Threads.threadpool() == :default ||
                    @test findall(!iszero, getmask(caller)) .- 1 == want_caller
                # A child started from a pinned thread sees the original mask.
                PP._PIN_THREADS[] = true
                PP._PIN_WHOLE_CORE[] = true
                PP._UNPINNED_MASK[] = saved[tids[1]]
                inner = nothing
                pinned_tid = Threads.threadid()
                pinned = getmask(pinned_tid)
                PP.with_unpinned_caller() do
                    inner = getmask(pinned_tid)
                end
                @test inner == saved[tids[1]]
                @test getmask(pinned_tid) == pinned     # pinned again afterwards
                # Two tasks on this thread: the second enters while the first has the
                # thread unpinned, and leaves last. The planned mask still comes back.
                a_go, b_go = Channel{Nothing}(1), Channel{Nothing}(1)
                a = @async PP.with_unpinned_caller(() -> take!(a_go))
                b = @async PP.with_unpinned_caller(() -> take!(b_go))
                yield()
                put!(a_go, nothing); wait(a)
                put!(b_go, nothing); wait(b)
                @test getmask(pinned_tid) == pinned
                # The planned mask comes back when the wrapped call throws.
                @test_throws ErrorException PP.with_unpinned_caller(() -> error("worker start failed"))
                @test getmask(pinned_tid) == pinned
                # One-CPU mode (=1) unpins the caller too: a worker's collector
                # threads would otherwise share the caller's single CPU.
                PP._PIN_WHOLE_CORE[] = false
                PP.with_unpinned_caller() do
                    inner = getmask(pinned_tid)
                end
                @test inner == saved[tids[1]]
                @test getmask(pinned_tid) == pinned
                # Pinning off: the caller's mask is left alone.
                PP._PIN_THREADS[] = false
                PP.with_unpinned_caller() do
                    inner = getmask(pinned_tid)
                end
                @test inner == pinned
            finally
                PP._PIN_THREADS[], PP._PIN_WHOLE_CORE[], PP._UNPINNED_MASK[] = saved_state
                empty!(PP._PLANNED_CPUS); merge!(PP._PLANNED_CPUS, saved_planned)
                for (t, m) in saved
                    ccall(:jl_setaffinity, Cint, (Int16, Ptr{UInt8}, Cint), t - 1, m, n)
                end
            end
            @test all(t -> getmask(t) == saved[t], touched)
        else
            @info "Skipping live whole-core test (needs Linux and a core per default thread)"
        end
    end
end
