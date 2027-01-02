# What a run inherits from the campaign around it. These travel as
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

@inline outer_split()::Union{Nothing, OuterSplit} = _OUTER_SPLIT[]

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
    inside_outer_split() -> Bool

Whether the current process is already inside an enclosing outer split: a
campaign's threaded split or a `Distributed` worker process (a process split; a
pool worker runs as many samples at once as it has threads). A nested run or
campaign yields to the enclosing split, so the thread budget the split declared
is not allocated a second time. A forced plan can declare the same for a run no
campaign wraps.
"""
function inside_outer_split()::Bool
    Distributed.myid() == 1 || return true
    _OUTER_SPLIT[] === nothing || return true
    return something(forced_plan().outer_active, false)
end
