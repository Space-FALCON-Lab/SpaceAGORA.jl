# What a run inherits from the campaign or flag around it. These travel as
# scoped values, not environment variables: `ENV` is process-global, so a
# campaign that wrote it for its samples also changed every concurrent run in
# the process, and two overlapping campaigns could not restore it in any order.
# A scoped value belongs to the task that set it and the tasks that task
# spawns, so it cannot reach a concurrent run.
#
# Tasks created before the scope (a persistent worker pool, say) do not see it;
# the snapshot structs are filled in the run's own task for that reason.

using Base.ScopedValues: ScopedValue, with

"""
    OuterSplit

Marks a run as one of several samples a campaign runs side by side.
`inner_thread_budget` is this sample's share of the thread pool, or `nothing`
to leave `SPACEAGORA_INNER_THREAD_BUDGET` in charge.
"""
struct OuterSplit
    inner_thread_budget::Union{Nothing, Int}
end

const _OUTER_SPLIT = ScopedValue{Union{Nothing, OuterSplit}}(nothing)

# True inside a run that `SolverConfig(parallel=true)` applies its settings to.
# The settings are fixed (every inner mode on auto, the adaptive and V2 policy,
# the static inner scheduler, no enclosing split), and they replace whatever
# the shell exported, so a stale variable cannot change which policy the flag
# selects.
const _FLAG_POLICY = ScopedValue(false)

@inline outer_split()::Union{Nothing, OuterSplit} = _OUTER_SPLIT[]
@inline flag_policy_active()::Bool = _FLAG_POLICY[]

with_flag_policy(f) = with(f, _FLAG_POLICY => true)

"""
    with_outer_split(f, inner_thread_budget)

Run `f` as a campaign's samples run: inside an outer split, each with
`inner_thread_budget` threads (see [`OuterSplit`](@ref)). A `nothing` budget
keeps the one an enclosing split declared, as an inherited environment value
would have been kept.
"""
function with_outer_split(f, inner_thread_budget::Union{Nothing, Int})
    enclosing = _OUTER_SPLIT[]
    if inner_thread_budget === nothing && enclosing !== nothing
        inner_thread_budget = enclosing.inner_thread_budget
    end
    return with(f, _OUTER_SPLIT => OuterSplit(inner_thread_budget))
end

"""
    parallel_flag_nested() -> Bool

Whether the current process is already inside an enclosing outer split: a
campaign's threaded split, `SPACEAGORA_OUTER_PARALLEL_ACTIVE` set true, or a
`Distributed` worker process (a process split; pool workers run one sample at
a time on `--threads=1`). A nested run or campaign keeps the enclosing split's
settings instead of applying the flag's, so the thread budget the split
declared is not allocated a second time.
"""
function parallel_flag_nested()::Bool
    Distributed.myid() == 1 || return true
    _OUTER_SPLIT[] === nothing || return true
    raw = lowercase(strip(get(ENV, "SPACEAGORA_OUTER_PARALLEL_ACTIVE", "")))
    return raw in ("1", "true", "yes", "on")
end
