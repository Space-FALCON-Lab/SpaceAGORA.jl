"""
The solver's state vector seen through the run's named layout.

The state is built as `ComponentVector(sc=[...], gs=[...])`, whose type carries
the spacecraft count. Handing that type to the solver compiles the solver,
integrator and callback stack once per count. The solver instead holds the plain
data vector, and the simulation's own code reads it through a `StateView`, whose
type carries only one spacecraft's layout (and one ground station's): `u.sc[i]`
is the same per-spacecraft `ComponentVector` view as before, and its type does
not depend on how many spacecraft the run has.
"""
module StateViews

using ComponentArrays

export StateLayout, StateView, hook_state, solver_data, state_layout, state_view

"""
    StateLayout

The block structure of a run's state: `n_sc` spacecraft blocks of `sc_stride`
entries named by `sc_axis`, then `n_gs` ground-station blocks of `gs_stride`
entries named by `gs_axis` (`nothing` without stations). `axes` are the whole
state's axes, untyped: they carry the count, and only `hook_state` reads them.
"""
struct StateLayout{A, G}
    n_sc::Int
    sc_stride::Int
    sc_axis::A
    n_gs::Int
    gs_stride::Int
    gs_axis::G
    axes::Any
end

function _block_layout(blocks)
    n = length(blocks)
    n == 0 && return 0, 0, nothing
    first_block = blocks[1]
    return n, length(first_block), only(getaxes(first_block))
end

"""
    state_layout(u0::ComponentVector) -> StateLayout

The layout of a state built by `build_initial_conditions`. ComponentArrays
admits only identical blocks, so block `i` starts at `(i - 1) * stride`.
"""
function state_layout(u0::ComponentVector)
    n_sc, sc_stride, sc_axis = _block_layout(u0.sc)
    n_gs, gs_stride, gs_axis = hasproperty(u0, :gs) ? _block_layout(u0.gs) : (0, 0, nothing)
    length(u0) == n_sc * sc_stride + n_gs * gs_stride || throw(ArgumentError(
        "State has entries outside its sc and gs blocks; StateLayout cannot describe it."))
    return StateLayout(n_sc, sc_stride, sc_axis, n_gs, gs_stride, gs_axis, getaxes(u0))
end

"""
    StateView(data, layout)

`data` (the solver's vector, any element type) indexed as a vector and, through
`.sc[i]` and `.gs[j]`, as named per-block views that write through to `data`.
"""
struct StateView{T, V <: AbstractVector{T}, L <: StateLayout} <: AbstractVector{T}
    data::V
    layout::L
    function StateView(data::V, layout::L) where {T, V <: AbstractVector{T}, L <: StateLayout}
        # The blocks' views skip their bounds checks on the strength of this one.
        length(data) == layout.n_sc * layout.sc_stride + layout.n_gs * layout.gs_stride || throw(DimensionMismatch(
            "State of length $(length(data)) does not fit its layout."))
        return new{T, V, L}(data, layout)
    end
end

"""Consecutive equal blocks of a `StateView`'s data, indexed as named views."""
struct StateBlocks{V, A}
    data::V
    n::Int
    offset::Int
    axis::A
end

Base.size(u::StateView) = size(getfield(u, :data))
Base.@propagate_inbounds Base.getindex(u::StateView, i::Int) = getfield(u, :data)[i]
Base.@propagate_inbounds Base.setindex!(u::StateView, v, i::Int) = (getfield(u, :data)[i] = v)
Base.IndexStyle(::Type{<:StateView}) = IndexLinear()
# A vector of another length is not this state, so it gets no layout.
Base.similar(u::StateView, ::Type{T}, dims::Dims{1}) where {T} = dims == size(u) ?
    StateView(similar(getfield(u, :data), T, dims), getfield(u, :layout)) : similar(getfield(u, :data), T, dims)
Base.dataids(u::StateView) = Base.dataids(getfield(u, :data))
ComponentArrays.getdata(u::StateView) = getfield(u, :data)

Base.propertynames(u::StateView) =
    getfield(u, :layout).n_gs > 0 ? (:sc, :gs) : (:sc,)

@inline function Base.getproperty(u::StateView, name::Symbol)
    data = getfield(u, :data)
    layout = getfield(u, :layout)
    name === :sc && return StateBlocks(data, layout.n_sc, 0, layout.sc_axis)
    name === :gs && layout.n_gs > 0 &&
        return StateBlocks(data, layout.n_gs, layout.n_sc * layout.sc_stride, layout.gs_axis)
    return getfield(u, name)
end

Base.length(b::StateBlocks) = b.n
Base.firstindex(::StateBlocks) = 1
Base.lastindex(b::StateBlocks) = b.n
Base.eachindex(b::StateBlocks) = Base.OneTo(b.n)
Base.keys(b::StateBlocks) = Base.OneTo(b.n)
@inline Base.@propagate_inbounds function Base.getindex(b::StateBlocks, i::Int)
    @boundscheck 1 <= i <= b.n || throw(BoundsError(b, i))
    # The block length read from the axis type, a compile-time constant, so the
    # offsets compile as they did with the count-typed ComponentVector.
    # ponytail: last_index is ComponentArrays-internal; if it goes, store the
    # stride as a StateLayout type parameter instead.
    stride = ComponentArrays.last_index(b.axis)
    start = b.offset + (i - 1) * stride
    return ComponentVector(@inbounds(view(b.data, (start + 1):(start + stride))), (b.axis,))
end
Base.iterate(b::StateBlocks, i::Int=1) = i > b.n ? nothing : (@inbounds(b[i]), i + 1)

"""
    state_view(u, p)
    state_view(integrator)

The run's state `u` with its named layout: a `StateView` when the solver holds
the plain vector (`p.state_layout` set), otherwise `u` itself.

A callback passed in `extra_callbacks` or `priority_callbacks` gets the
solver's plain vector; `state_view(integrator).sc[i].pos` reads spacecraft
`i`'s position, and writes through to the solver's state.
"""
@inline state_view(u, p) = _state_view(u, _state_layout(p))
# Stand-in parameters (tests, direct model calls) may have no layout field.
@inline _state_layout(p) = hasproperty(p, :state_layout) ? getfield(p, :state_layout) : nothing
@inline state_view(integrator) = state_view(integrator.u, integrator.p)
@inline _state_view(u, ::Nothing) = u
@inline _state_view(u::StateView, ::StateLayout) = u
# A ComponentVector's data, so code reached from engine-level ComponentVectors
# compiles for the same view type as code reached from the solver.
@inline _state_view(u::ComponentVector, layout::StateLayout) = StateView(getdata(u), layout)
@inline _state_view(u::AbstractVector, layout::StateLayout) = StateView(u, layout)
@inline _state_view(x, ::StateLayout) = x   # a scalar tolerance, or a test's NamedTuple state

"""
    solver_data(x)

What the solver holds for `x`: a `StateView`'s plain vector, anything else as is.
"""
@inline solver_data(x) = x
@inline solver_data(x::StateView) = getfield(x, :data)

"""
    hook_state(u, p)

The state as a model hook receives it (`update_guidance!` and the other ticks):
the run's `ComponentVector`, sharing `u`'s data. Its type carries the count, so
the call into the hook dispatches at run time; only the hook compiles per count.
"""
@inline hook_state(u, p) = _hook_state(u, _state_layout(p))
@inline _hook_state(u, ::Nothing) = u
@inline _hook_state(u::ComponentVector, ::StateLayout) = u
@inline _hook_state(u::AbstractVector, layout::StateLayout) = ComponentArray(solver_data(u), layout.axes)

end # module StateViews
