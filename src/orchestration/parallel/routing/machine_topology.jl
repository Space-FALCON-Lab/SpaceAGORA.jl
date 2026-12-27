# How many cores this process may actually use.
#
# `Sys.CPU_THREADS` answers a different question than the one routing asks. It
# reports the logical CPUs the kernel exposes on the host, not the cores this
# process is allowed to run on and not the cores that add throughput:
#
#   - SMT siblings are counted. On the 12-physical/24-logical reference box every
#     workload measured regressed from 16 to 24 threads.
#   - An affinity mask is ignored. Under `taskset -c 0-3` the process sees 24 and
#     may use 4.
#   - A cgroup quota is ignored. In a container the host's core count is visible
#     while the process is throttled to a fraction of it.
#
# `usable_core_budget` therefore sizes the outer process pool and the local
# slots (outer_route_state.jl, outer_route_selection.jl).

# Readings are cached because they cannot change within a process for the two
# that matter (topology, quota) and because the third (affinity) is only ever
# changed deliberately. `refresh_machine_topology!` exists for the deliberate
# case and for tests.
const _TOPOLOGY_CACHE = Ref{Union{Nothing, NamedTuple}}(nothing)
const _TOPOLOGY_LOCK = ReentrantLock()

@inline function _topology_env(name::String)::String
    return strip(get(ENV, name, ""))
end

function _positive_int_env(name::String)::Int
    raw = _topology_env(name)
    isempty(raw) && return -1
    value = tryparse(Int, raw)
    if value === nothing || value <= 0
        throw(ArgumentError("$name must be a positive integer, got '$raw'"))
    end
    return value
end

# ── Physical cores ────────────────────────────────────────────────────────────

# (package, core) pairs keyed by logical CPU id, from sysfs. Empty when sysfs is
# unavailable (non-Linux, or a kernel built without topology export).
function _sysfs_core_map()::Dict{Int, Tuple{Int, Int}}
    out = Dict{Int, Tuple{Int, Int}}()
    base = "/sys/devices/system/cpu"
    isdir(base) || return out
    for entry in readdir(base)
        m = match(r"^cpu(\d+)$", entry)
        m === nothing && continue
        cpu = parse(Int, m.captures[1])
        core_path = joinpath(base, entry, "topology", "core_id")
        pkg_path = joinpath(base, entry, "topology", "physical_package_id")
        (isfile(core_path) && isfile(pkg_path)) || continue
        try
            core = parse(Int, strip(read(core_path, String)))
            pkg = parse(Int, strip(read(pkg_path, String)))
            out[cpu] = (pkg, core)
        catch
            # A single unreadable CPU must not void the whole map; it only makes
            # the count conservative.
            continue
        end
    end
    return out
end

# Fallback for kernels that expose /proc/cpuinfo but not the sysfs topology
# tree. Same (physical id, core id) pairing, parsed from the flat record format.
function _proc_cpuinfo_core_map()::Dict{Int, Tuple{Int, Int}}
    out = Dict{Int, Tuple{Int, Int}}()
    isfile("/proc/cpuinfo") || return out
    processor = -1
    pkg = 0
    core = -1
    try
        for line in eachline("/proc/cpuinfo")
            if isempty(strip(line))
                if processor >= 0 && core >= 0
                    out[processor] = (pkg, core)
                end
                processor = -1; pkg = 0; core = -1
                continue
            end
            parts = split(line, ':'; limit=2)
            length(parts) == 2 || continue
            key = strip(parts[1]); val = strip(parts[2])
            if key == "processor"
                processor = something(tryparse(Int, val), -1)
            elseif key == "physical id"
                pkg = something(tryparse(Int, val), 0)
            elseif key == "core id"
                core = something(tryparse(Int, val), -1)
            end
        end
        if processor >= 0 && core >= 0
            out[processor] = (pkg, core)
        end
    catch
        return Dict{Int, Tuple{Int, Int}}()
    end
    return out
end

function _darwin_physical_cores()::Int
    try
        raw = read(`sysctl -n hw.physicalcpu`, String)
        value = tryparse(Int, strip(raw))
        return value === nothing ? -1 : max(1, value)
    catch
        return -1
    end
end

"""
    physical_core_count() -> Int

Number of distinct physical cores visible to this process, ignoring SMT
siblings. Falls back to `Sys.CPU_THREADS` where topology cannot be read, which
is conservative in the wrong direction but never zero.

`SPACEAGORA_PHYSICAL_CORES` overrides. The benchmark harness has needed that
override under `taskset` since the B-series runs; this is the same knob, read by
the runtime rather than duplicated in the harness.
"""
function physical_core_count()::Int
    override = _positive_int_env("SPACEAGORA_PHYSICAL_CORES")
    override > 0 && return override

    if Sys.islinux()
        map = _sysfs_core_map()
        isempty(map) && (map = _proc_cpuinfo_core_map())
        if !isempty(map)
            return max(1, length(Set(values(map))))
        end
    elseif Sys.isapple()
        n = _darwin_physical_cores()
        n > 0 && return n
    end
    return max(1, Sys.CPU_THREADS)
end

# ── Affinity ──────────────────────────────────────────────────────────────────

# Parse a kernel CPU list ("0-3,8,12-15") into the set of logical CPU ids.
function _parse_cpu_list(raw::AbstractString)::Set{Int}
    out = Set{Int}()
    for token in split(strip(raw), ',')
        t = strip(token)
        isempty(t) && continue
        if occursin('-', t)
            bounds = split(t, '-'; limit=2)
            lo = tryparse(Int, strip(bounds[1]))
            hi = tryparse(Int, strip(bounds[2]))
            (lo === nothing || hi === nothing) && continue
            for c in lo:hi
                push!(out, c)
            end
        else
            v = tryparse(Int, t)
            v === nothing || push!(out, v)
        end
    end
    return out
end

"""
    allowed_cpus() -> Set{Int}

Logical CPU ids this process may be scheduled on, from
`/proc/self/status`'s `Cpus_allowed_list`. Empty when unreadable, which callers
must treat as "unknown", never as "none".

Read from `/proc` rather than through `sched_getaffinity` so this needs no
`ccall` and no libc struct layout assumption.
"""
function allowed_cpus()::Set{Int}
    isfile("/proc/self/status") || return Set{Int}()
    try
        for line in eachline("/proc/self/status")
            if startswith(line, "Cpus_allowed_list:")
                return _parse_cpu_list(split(line, ':'; limit=2)[2])
            end
        end
    catch
        return Set{Int}()
    end
    return Set{Int}()
end

# NUMA node of each logical CPU, from sysfs. Empty when the kernel exports no
# node information.
function _sysfs_numa_nodes()::Dict{Int, Int}
    out = Dict{Int, Int}()
    base = "/sys/devices/system/node"
    isdir(base) || return out
    for entry in readdir(base)
        m = match(r"^node(\d+)$", entry)
        m === nothing && continue
        path = joinpath(base, entry, "cpulist")
        isfile(path) || continue
        try
            for cpu in _parse_cpu_list(read(path, String))
                out[cpu] = parse(Int, m.captures[1])
            end
        catch
            continue
        end
    end
    return out
end

# One logical CPU per physical core, ordered so that the cores of a memory
# domain are contiguous: sorted by (package, node, core). `core_map` is
# `_sysfs_core_map()`'s shape, `node_of` `_sysfs_numa_nodes()`'s, `allowed` the
# affinity set. An SMT sibling is dropped in favor of the lowest-numbered allowed
# CPU of its core, and a core with no allowed CPU is skipped. The domain is the
# NUMA node, or the package when the kernel exports no nodes.
function _core_order(
    core_map::Dict{Int, Tuple{Int, Int}},
    allowed::Set{Int},
    node_of::Dict{Int, Int} = Dict{Int, Int}(),
)::Vector{Int}
    domain(cpu) = isempty(node_of) ? core_map[cpu][1] : get(node_of, cpu, -1)
    first_cpu = Dict{Tuple{Int, Int, Int}, Int}()
    for cpu in sort!(collect(keys(core_map)))
        cpu in allowed || continue
        pkg, core = core_map[cpu]
        get!(first_cpu, (pkg, domain(cpu), core), cpu)
    end
    return [first_cpu[k] for k in sort!(collect(keys(first_cpu)))]
end

# Windows reports each physical core as a bit mask of its logical processors
# (SMT siblings are usually adjacent bits, not CPU i and i + n/2 as on Linux).
# Pure so that it is tested on any OS: the lowest bit of each core mask that the
# process may use, in CPU order.
function _cores_from_masks(core_masks::Vector{UInt64}, process_mask::UInt64)::Vector{Int}
    cpus = Int[]
    for m in core_masks
        usable = m & process_mask
        usable == 0 && continue
        push!(cpus, trailing_zeros(usable))
    end
    return sort!(cpus)
end

const _RELATION_PROCESSOR_CORE = Int32(0)
# sizeof(SYSTEM_LOGICAL_PROCESSOR_INFORMATION) on 64-bit Windows: ULONG_PTR mask,
# Int32 relationship, 4 bytes of padding, a 16-byte union.
const _SLPI_BYTES = 32

# Core masks and the process mask, or nothing when they cannot be read.
function _windows_core_masks()::Union{Nothing, Tuple{Vector{UInt64}, UInt64}}
    # One processor group holds at most 64 logical CPUs; beyond that the masks
    # below describe only group 0 and pinning by thread index would mislead.
    (Sys.WORD_SIZE == 64 && Sys.CPU_THREADS <= 64) || return nothing
    try
        len = Ref{UInt32}(0)
        # The first call fails with ERROR_INSUFFICIENT_BUFFER and sets `len`.
        ccall((:GetLogicalProcessorInformation, "kernel32"), stdcall, Int32,
              (Ptr{Cvoid}, Ptr{UInt32}), C_NULL, len)
        len[] >= _SLPI_BYTES || return nothing
        buf = zeros(UInt8, len[])
        ok = ccall((:GetLogicalProcessorInformation, "kernel32"), stdcall, Int32,
                   (Ptr{UInt8}, Ptr{UInt32}), buf, len)
        ok != 0 || return nothing
        core_masks = UInt64[]
        for off in 0:_SLPI_BYTES:(Int(len[]) - _SLPI_BYTES)
            rel = reinterpret(Int32, buf[off + 9:off + 12])[1]
            rel == _RELATION_PROCESSOR_CORE || continue
            push!(core_masks, reinterpret(UInt64, buf[off + 1:off + 8])[1])
        end
        proc = Ref{UInt64}(0)
        sys = Ref{UInt64}(0)
        h = ccall((:GetCurrentProcess, "kernel32"), stdcall, Ptr{Cvoid}, ())
        ok = ccall((:GetProcessAffinityMask, "kernel32"), stdcall, Int32,
                   (Ptr{Cvoid}, Ptr{UInt64}, Ptr{UInt64}), h, proc, sys)
        ok != 0 || return nothing
        return core_masks, proc[]
    catch
        return nothing
    end
end

function _windows_core_cpus()::Vector{Int}
    info = _windows_core_masks()
    return info === nothing ? Int[] : _cores_from_masks(info...)
end

# The CPUs of `cpu`'s physical core that this process may use (SMT siblings,
# `cpu` included), or just `cpu` when the siblings cannot be read.
function core_cpus(cpu::Int)::Vector{Int}
    try
        if Sys.islinux()
            path = "/sys/devices/system/cpu/cpu$cpu/topology/thread_siblings_list"
            sibs = intersect(_parse_cpu_list(read(path, String)), allowed_cpus())
            return cpu in sibs ? sort!(collect(sibs)) : [cpu]
        elseif Sys.iswindows()
            info = _windows_core_masks()
            if info !== nothing
                for m in info[1]
                    (m >> cpu) & 1 == 1 && return [c for c in 0:63 if ((m & info[2]) >> c) & 1 == 1]
                end
            end
        end
    catch
    end
    return [cpu]
end

"""
    pinnable_cores() -> Vector{Int}

One logical CPU per physical core this process may run on, ordered so that
neighbors share a memory domain (Linux: package, NUMA node, core; Windows: CPU
order). Empty when the topology cannot be read, on macOS (which has no thread
affinity), and on Windows machines with more than one processor group; callers
treat empty as "do not pin".
"""
function pinnable_cores()::Vector{Int}
    if Sys.islinux()
        map = _sysfs_core_map()
        isempty(map) && (map = _proc_cpuinfo_core_map())
        return _core_order(map, allowed_cpus(), _sysfs_numa_nodes())
    elseif Sys.iswindows()
        return _windows_core_cpus()
    end
    return Int[]
end

# ── Memory ────────────────────────────────────────────────────────────────────
#
# What a process worker costs and what the machine can hold. Every campaign
# worker is a full Julia process with SpaceAGORA, the SPICE kernels, the native
# GRAM image and the workload's own state resident, so a pool sized from cores
# alone can exceed the machine: twelve 2 GB workers on an 18 GB laptop fit
# nowhere. Cores bound the USEFUL width of the process route; memory bounds the
# AFFORDABLE width, and the smaller of the two is the cap.
#
# The per-worker estimate is this process's own resident set (a worker loads the
# same package and builds the same state), never below a floor, plus a
# per-spacecraft term for native GRAM. It is read live rather than cached
# because it grows as the coordinator builds its first workload, which is
# exactly when the estimate becomes informative.
#
# Both terms are MEASURED. `benchmarks/studies/gram_memory_footprint` runs one
# `--threads=1` subprocess per (density path, constellation size) -- the
# configuration a pool worker is started in -- and records its peak resident
# set; the committed CSVs under that study's `results/` are what the constants
# below are read off, and `docs/architecture/gram_memory_footprint.md` carries
# the fit, the cross-machine check against the paper_scenarios S1/S2 rows, and
# the before/after routing tables.

const _MEMORY_RESERVE_FRACTION = 0.10
const _MEMORY_RESERVE_MIN_BYTES = 1 << 30

# SpaceAGORA + SPICE + the native GRAM image + one solve's fixed working set,
# with no per-spacecraft term in it. MEASURED at 16 spacecraft, the smallest
# size the study ran and the one where the per-spacecraft term is far below the
# reading's own spread: 1903.8 MB (1.86 GiB) peak on the direct native path
# (gram_point, N=16, space-falcon-1). Rounded up to 2 GB.
#
# This raises a floor that was 1.5 GB and had never been measured. It applies to
# every workload, not only GRAM ones, and it makes the estimate MORE
# conservative -- a bare worker really does hold close to 1.9 GB, so pricing it
# at 1.5 GB started workers that did not fit.
const _WORKER_MEMORY_FLOOR_BYTES = 2 * (1 << 30)

# Per-spacecraft resident memory, by native GRAM calling method.
#
# MEASURED. Across 16..4096 spacecraft the three native methods are
# indistinguishable from each other and from the no-atmosphere control: on a
# 60 s arc the peak moves by tens of megabytes over a 256-fold change in
# constellation size. The term that does scale with spacecraft count is the
# solver's retained trajectory state, and it is the SAME with and without GRAM:
# the largest slope measured anywhere, across this study and the committed
# paper_scenarios S1/S2 rows on two machines, is 1.14 MB per spacecraft.
# 2 MB is that largest measured slope carried up with a safety factor, which is
# DERIVED, not measured; every path is charged it because the measurement does
# not separate them. The table exists so that a future per-path measurement
# changes one line instead of the shape of the model.
#
# It replaces a single 90 MB constant that was never measured: it came from a
# reported 22 GB single-process footprint at 256 spacecraft for which no
# instrumentation, CSV or log exists anywhere in this repository, and it is
# about eighty times what the same workload actually costs.
#
# MEASURED DOMAIN, and what lies outside it. Every reading behind the 2 MB is a
# solve of at most 1800 s of mission time (60 s, 600 s and 1800 s arcs), with
# the study's save settings (`num_steps_to_save = 20`), `return_solution`
# left false, and at most four solves per process. Within that domain the
# slope did not grow with arc length (1.14 MB/sat at 600 s, 0.96 MB/sat at
# 1800 s). Longer missions, denser saving, and a sample that returns or keeps
# its solution were not measured; no reading in the repository says how the
# retained trajectory state grows there, so no term for it is added here, and
# the charge may undercount such workloads. The worker's base charge is the
# coordinator's own resident set when that is larger than the floor, which
# covers a coordinator that already holds such solutions, but not a worker
# that builds them. An operator running long missions that keep solutions on
# a tight memory budget should set `SPACEAGORA_GRAM_SAT_MEMORY_MB` or
# `SPACEAGORA_PERF_WORKER_MEMORY_GB` from a measured worker footprint
# (benchmarks/studies/gram_memory_footprint measures one).
const _GRAM_SAT_MEMORY_BYTES_BY_PATH = (
    point = 2 * (1 << 20),
    freeze_per_step = 2 * (1 << 20),
    lookahead = 2 * (1 << 20),
    surrogate = 0,
)

# The charge for a caller that cannot say which method it is on: the worst
# native one, never zero.
const _GRAM_SAT_MEMORY_BYTES = max(
    _GRAM_SAT_MEMORY_BYTES_BY_PATH.point,
    _GRAM_SAT_MEMORY_BYTES_BY_PATH.freeze_per_step,
    _GRAM_SAT_MEMORY_BYTES_BY_PATH.lookahead,
)

_total_memory_bytes()::Int = Int(Sys.total_memory())

@inline function _memory_reserve_bytes(total::Int)::Int
    return max(_MEMORY_RESERVE_MIN_BYTES, round(Int, _MEMORY_RESERVE_FRACTION * total))
end

function _positive_float_env(name::String)::Float64
    raw = _topology_env(name)
    isempty(raw) && return -1.0
    value = tryparse(Float64, raw)
    if value === nothing || value <= 0.0
        throw(ArgumentError("$name must be a positive number, got '$raw'"))
    end
    return value
end

"""
    cgroup_memory_limit() -> Int

Memory limit of this process's cgroup in bytes, or `-1` when unlimited or
unreadable. cgroup v2 (`memory.max`) first, then v1 (`memory.limit_in_bytes`,
whose "unlimited" is a sentinel larger than physical memory).
"""
function cgroup_memory_limit()::Int
    try
        for path in ("/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory/memory.limit_in_bytes")
            isfile(path) || continue
            raw = strip(read(path, String))
            raw == "max" && return -1
            v = tryparse(Int, raw)
            v === nothing && continue
            v >= _total_memory_bytes() && return -1
            return v
        end
    catch
        # An unreadable limit is "no limit known", not an error.
    end
    return -1
end

"""
    available_memory_bytes() -> Int

Memory the kernel could hand out right now, in bytes: `MemAvailable` on Linux
(which counts reclaimable page cache as available), else `Sys.free_memory()`.
Read live.
"""
function available_memory_bytes()::Int
    if Sys.islinux() && isfile("/proc/meminfo")
        try
            for line in eachline("/proc/meminfo")
                startswith(line, "MemAvailable:") || continue
                kb = tryparse(Int, first(split(strip(split(line, ":", limit=2)[2]))))
                kb === nothing || return kb * 1024
            end
        catch
        end
    end
    return Int(Sys.free_memory())
end

"""
    process_rss_bytes() -> Int

This process's resident set in bytes: `/proc/self/statm` on Linux, else the
peak from `Sys.maxrss()`. Read live.
"""
function process_rss_bytes()::Int
    if Sys.islinux() && isfile("/proc/self/statm")
        try
            fields = split(read("/proc/self/statm", String))
            pages = length(fields) >= 2 ? tryparse(Int, fields[2]) : nothing
            pages === nothing || return pages * 4096
        catch
        end
    end
    return Int(Sys.maxrss())
end

"""
    memory_budget_bytes() -> Int

Memory a run may spend across all of its processes: `SPACEAGORA_MEMORY_BUDGET_GB`
when set, else the topology snapshot's `usable_memory` (the smaller of physical
memory and the cgroup limit, less a reserve for the OS).
"""
function memory_budget_bytes()::Int
    forced = forced_plan().memory_gb
    gb = forced === nothing ? _positive_float_env("SPACEAGORA_MEMORY_BUDGET_GB") : forced
    gb > 0.0 && return round(Int, gb * (1 << 30))
    return machine_topology().usable_memory
end

"""
    memory_headroom_bytes() -> Int

Bytes the caps have left to spend: the memory budget less this process's own
resident set, or what the kernel reports available, whichever is smaller.

`SPACEAGORA_MEMORY_AVAILABLE_GB` replaces the kernel reading. It exists so the
memory model can be exercised for a machine profile other than the host --
the before/after tables in `docs/architecture/gram_memory_footprint.md` and the
unit tests both state a 250 GB machine's headroom on a 60 GB one -- and it is
the only term of the model that cannot otherwise be supplied from outside.
"""
function memory_headroom_bytes()::Int
    gb = _positive_float_env("SPACEAGORA_MEMORY_AVAILABLE_GB")
    available = gb > 0.0 ? round(Int, gb * (1 << 30)) : available_memory_bytes()
    return min(memory_budget_bytes() - process_rss_bytes(), available)
end

"""
    worker_memory_estimate_bytes(; extra=0) -> Int

Bytes one process worker is expected to hold: `SPACEAGORA_PERF_WORKER_MEMORY_GB`
when set, else the larger of this process's resident set and a 1.5 GB floor;
plus `extra` for workload state the estimate cannot see.
"""
function worker_memory_estimate_bytes(; extra::Int=0)::Int
    gb = _positive_float_env("SPACEAGORA_PERF_WORKER_MEMORY_GB")
    base = gb > 0.0 ? round(Int, gb * (1 << 30)) : max(_WORKER_MEMORY_FLOOR_BYTES, process_rss_bytes())
    return base + max(0, extra)
end

"""
    gram_sat_memory_bytes(path::Symbol) -> Int

Per-spacecraft resident memory charged for one native GRAM calling method:
`:point` (direct native point density), `:freeze_per_step`, `:lookahead` (the
vacuum-predicted cache) or `:surrogate` (the offline table, which holds no
per-spacecraft native state and is charged nothing).

An unrecognized name is charged the worst native method rather than nothing, so
a path this function has not been taught about cannot make a worker look free.
`SPACEAGORA_GRAM_SAT_MEMORY_MB` overrides every path at once.
"""
function gram_sat_memory_bytes(path::Symbol)::Int
    raw = _topology_env("SPACEAGORA_GRAM_SAT_MEMORY_MB")
    if !isempty(raw)
        mb = tryparse(Float64, raw)
        (mb === nothing || mb < 0.0) &&
            throw(ArgumentError("SPACEAGORA_GRAM_SAT_MEMORY_MB must be non-negative, got '$raw'"))
        return round(Int, mb * (1 << 20))
    end
    return hasproperty(_GRAM_SAT_MEMORY_BYTES_BY_PATH, path) ?
        getproperty(_GRAM_SAT_MEMORY_BYTES_BY_PATH, path) : _GRAM_SAT_MEMORY_BYTES
end

"""
    native_gram_worker_extra_bytes(n_sats; path=:point) -> Int

Per-worker memory a native GRAM constellation adds on top of the package
footprint: [`gram_sat_memory_bytes`](@ref) per spacecraft. `path` names the
calling method; the default is the worst native one, so a caller that does not
know is charged conservatively.

`SPACEAGORA_GRAM_SAT_MEMORY_MB` overrides the per-spacecraft term.
"""
function native_gram_worker_extra_bytes(n_sats::Int; path::Symbol=:point)::Int
    return max(0, n_sats) * gram_sat_memory_bytes(path)
end

"""
    memory_worker_cap(; extra_per_worker=0, resident=0) -> Int

How many process workers fit beside this process: the smaller of the memory
budget less this process's resident set and what the kernel reports available,
divided by the per-worker estimate. `0` means no worker fits, which routing
treats as "the process route is not affordable".

`resident` is how many pool workers are already alive. Their package footprint
is already spent -- it is part of what the kernel reports as used -- so the
headroom pays only for their workload term (`extra_per_worker`) and for the
full estimate of any worker beyond them. Without it the cap answered "how
many more could be spawned" for a pool that already existed: on a 60 GB box
with twelve 2 GB workers adopted from the harness it said 10, the campaign ran
on 10 of the 12 and took four rounds instead of three (B15/L15 at (12,1),
+24 %), while the 250 GB TRX50 ran the same point on all 12.
"""
function memory_worker_cap(; extra_per_worker::Int=0, resident::Int=0)::Int
    per = max(1, worker_memory_estimate_bytes(extra=extra_per_worker))
    headroom = memory_headroom_bytes()
    alive = max(0, resident)
    if alive > 0
        extra = max(0, extra_per_worker)
        owed = alive * extra
        # Not even the alive workers' working sets fit: as many of them as do.
        headroom < owed && return extra > 0 ? Int(fld(max(0, headroom), extra)) : alive
        return alive + Int(fld(headroom - owed, per))
    end
    headroom <= 0 && return 0
    return Int(fld(headroom, per))
end

"""
    memory_local_slot_cap(workers; extra_per_worker=0) -> Int

How many samples the coordinator can run beside `workers` pool processes and
stay inside the memory budget. A local sample adds only its workload's working
set -- the package footprint is already resident in this process -- so the cap
is the headroom left once the workers are charged, divided by that working
set. `extra_per_worker` is that estimate (native GRAM's per-spacecraft term);
with none there is nothing measurable to reserve and the cap is unbounded.
"""
function memory_local_slot_cap(workers::Int; extra_per_worker::Int=0, resident::Int=0)::Int
    extra_per_worker > 0 || return typemax(Int) >> 1
    headroom = memory_headroom_bytes()
    # Workers already alive are charged their workload term only (see
    # memory_worker_cap); the rest the full estimate.
    alive = clamp(resident, 0, max(0, workers))
    headroom -= alive * max(0, extra_per_worker)
    headroom -= max(0, workers - alive) * worker_memory_estimate_bytes(extra=extra_per_worker)
    headroom <= 0 && return 0
    return Int(fld(headroom, extra_per_worker))
end

# ── cgroup quota ──────────────────────────────────────────────────────────────

"""
    cgroup_cpu_quota() -> Float64

Effective CPU quota as a fractional core count, or `-1.0` when unlimited or
unreadable. cgroup v2 (`cpu.max`) first, then v1
(`cpu.cfs_quota_us` / `cpu.cfs_period_us`).

This is the canonical implementation, so a container's quota cannot be
described two ways in one process.
"""
function cgroup_cpu_quota()::Float64
    try
        v2 = "/sys/fs/cgroup/cpu.max"
        if isfile(v2)
            parts = split(strip(read(v2, String)))
            length(parts) == 2 || return -1.0
            parts[1] == "max" && return -1.0
            return parse(Float64, parts[1]) / parse(Float64, parts[2])
        end
        quota_p = "/sys/fs/cgroup/cpu/cpu.cfs_quota_us"
        period_p = "/sys/fs/cgroup/cpu/cpu.cfs_period_us"
        if isfile(quota_p) && isfile(period_p)
            q = parse(Float64, strip(read(quota_p, String)))
            p = parse(Float64, strip(read(period_p, String)))
            q <= 0 && return -1.0
            return q / p
        end
    catch
        return -1.0
    end
    return -1.0
end

# ── Combined budget ───────────────────────────────────────────────────────────

# Physical cores reachable under the affinity mask.
#
# Counting the mask's entries directly would answer in logical CPUs and mix
# units with the physical count: pinned to 4 SMT threads of 2 cores, the mask
# says 4 and the machine delivers 2. Mapping the mask through the topology and
# counting distinct (package, core) pairs answers in the same unit as
# `physical_core_count`, which is the unit the budget is expressed in.
function _affinity_physical_cores(total_physical::Int)::Int
    allowed = allowed_cpus()
    isempty(allowed) && return -1
    map = _sysfs_core_map()
    isempty(map) && (map = _proc_cpuinfo_core_map())
    if isempty(map)
        # No topology to map through: the mask's own size is the only bound
        # available, and it is an upper bound in physical terms.
        return max(1, length(allowed))
    end
    cores = Set{Tuple{Int, Int}}()
    for cpu in allowed
        entry = get(map, cpu, nothing)
        entry === nothing && continue
        push!(cores, entry)
    end
    isempty(cores) && return -1
    return min(max(1, length(cores)), max(1, total_physical))
end

# Distinct physical cores per package (socket) from (cpu, package, core)
# triples, SMT siblings collapsed. Returns (sockets, cores_on_largest_socket);
# (0, 0) for no triples.
function _package_core_counts(triples)::Tuple{Int, Int}
    per_package = Dict{Int, Set{Int}}()
    for (_, pkg, core) in triples
        push!(get!(() -> Set{Int}(), per_package, pkg), core)
    end
    isempty(per_package) && return (0, 0)
    return (length(per_package), maximum(length, values(per_package)))
end

# Sockets and largest-socket physical cores among the CPUs this process may
# use. Without a topology map there is nothing to split, so the node counts as
# one socket of `total_physical` cores and behavior is unchanged.
function _affinity_socket_cores(total_physical::Int)::Tuple{Int, Int}
    map = _sysfs_core_map()
    isempty(map) && (map = _proc_cpuinfo_core_map())
    isempty(map) && return (1, total_physical)
    allowed = allowed_cpus()
    triples = [(cpu, pc[1], pc[2]) for (cpu, pc) in map if isempty(allowed) || cpu in allowed]
    sockets, largest = _package_core_counts(triples)
    sockets == 0 && return (1, total_physical)
    return (sockets, min(largest, max(1, total_physical)))
end

"""
    machine_topology(; refresh = false) -> NamedTuple

Everything known about this machine's usable parallelism, measured once and
cached:

  - `cpu_threads`       `Sys.CPU_THREADS`, the number every current caller uses.
  - `physical_cores`    distinct physical cores, SMT siblings collapsed.
  - `sockets`           packages (sockets) among the CPUs the affinity mask
                        allows; `1` when the topology cannot be read.
  - `physical_cores_per_socket`  physical cores on the largest of those sockets.
  - `affinity_cores`    physical cores reachable under the affinity mask, or
                        `-1` when no mask could be read.
  - `cgroup_quota`      fractional core quota, or `-1.0` when unlimited.
  - `usable_cores`      the binding minimum of the above — the budget.
  - `total_memory`      physical memory in bytes.
  - `cgroup_memory`     the cgroup memory limit in bytes, or `-1` when unlimited.
  - `usable_memory`     the smaller of the two, less a reserve for the OS
                        (10%, at least 1 GB). `SPACEAGORA_MEMORY_BUDGET_GB`
                        overrides it at read time (see `memory_budget_bytes`).
  - `memory_source`     `:total` or `:cgroup`, whichever bound `usable_memory`.
  - `smt_ratio`         `cpu_threads / physical_cores`; `1.0` means no SMT.
  - `source`            `:override` when `SPACEAGORA_CORE_BUDGET` set the
                        budget, otherwise which term bound it (`:physical`,
                        `:affinity`, `:quota`).
"""
function machine_topology(; refresh::Bool = false)::NamedTuple
    if !refresh
        cached = _TOPOLOGY_CACHE[]
        cached === nothing || return cached
    end
    return lock(_TOPOLOGY_LOCK) do
        if !refresh
            cached = _TOPOLOGY_CACHE[]
            cached === nothing || return cached
        end
        threads = max(1, Sys.CPU_THREADS)
        physical = physical_core_count()
        affinity = _affinity_physical_cores(physical)
        sockets, cores_per_socket = _affinity_socket_cores(physical)
        quota = cgroup_cpu_quota()
        total_mem = _total_memory_bytes()
        cg_mem = cgroup_memory_limit()
        usable_mem = total_mem
        mem_source = :total
        if cg_mem > 0 && cg_mem < usable_mem
            usable_mem = cg_mem
            mem_source = :cgroup
        end
        usable_mem = max(1, usable_mem - _memory_reserve_bytes(usable_mem))

        usable = physical
        source = :physical
        if affinity > 0 && affinity < usable
            usable = affinity
            source = :affinity
        end
        if quota > 0.0
            quota_cores = max(1, Int(floor(quota)))
            if quota_cores < usable
                usable = quota_cores
                source = :quota
            end
        end

        override = _positive_int_env("SPACEAGORA_CORE_BUDGET")
        if override > 0
            usable = override
            source = :override
        end

        snapshot = (
            cpu_threads = threads,
            physical_cores = physical,
            sockets = sockets,
            physical_cores_per_socket = cores_per_socket,
            affinity_cores = affinity,
            cgroup_quota = quota,
            usable_cores = max(1, usable),
            smt_ratio = physical > 0 ? threads / physical : 1.0,
            source = source,
            total_memory = total_mem,
            cgroup_memory = cg_mem,
            usable_memory = usable_mem,
            memory_source = mem_source,
        )
        _TOPOLOGY_CACHE[] = snapshot
        return snapshot
    end
end

"""
    usable_core_budget() -> Int

The number of cores an allocation may spend, as opposed to the number the host
advertises. This is the quantity `w · k ≤ P` is written against.
"""
@inline function usable_core_budget()::Int
    forced = forced_plan().cores
    return forced === nothing ? machine_topology().usable_cores : forced
end

"""
    refresh_machine_topology!() -> NamedTuple

Re-read topology, affinity and quota. Affinity is the only one that can move
within a process (a deliberate re-pin), and tests need to observe env overrides
taking effect.
"""
refresh_machine_topology!()::NamedTuple = machine_topology(refresh = true)

@inline function _machine_parallel_class()::Symbol
    override_raw = lowercase(strip(get(ENV, "SPACEAGORA_PERF_HARDWARE_CLASS", "auto")))
    if override_raw in ("small", "medium", "large")
        return Symbol(override_raw)
    end
    # Cores this process may actually use, not logical CPUs the host advertises.
    # The thresholds are unchanged, so what moves is only which machines meet
    # them: the 12-physical/24-logical reference box classified :large on a
    # count that included SMT siblings it measurably could not use, and a
    # 4-core cgroup on a 64-core host classified :large outright.
    cores = usable_core_budget()
    if cores >= 24
        return :large
    elseif cores >= 12
        return :medium
    end
    return :small
end
