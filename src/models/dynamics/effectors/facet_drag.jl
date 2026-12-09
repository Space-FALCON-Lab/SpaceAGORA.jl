"""
    FacetDragModel(; drag_coefficient=2.2)

Flat-plate aerodynamic drag on the facets attached to each link with
[`add_facet!`](@ref) (`link.SRP_facets`, the same plates the facet solar-pressure
model uses). A facet of area `A` and outward unit normal `n̂` facing the flow
(`cosθ = n̂ · û > 0`, `û` the unit velocity relative to the co-rotating atmosphere,
including the sampled wind) feels

    F = -½ ρ v² C_D A cosθ û,

applied at its centre of pressure (`facet.cp`, link frame), so the model returns
the torque about the root body's centre of mass in the root body frame as well as
the force. No shadowing between facets, no lift or accommodation: a flat-plate
(Newtonian) estimate for the aerodynamic disturbance torque of an attitude-held
vehicle, where `ρ` comes from the run's atmosphere model.

The model returns the translational drag force as well as the torque. A spacecraft
that also carries another drag model (`AerodynamicCoefficientfM`,
`AerodynamicCoefficientConstant`, `AerodynamicCommandedAreaDragModel`, the mesh
surrogate) would feel drag twice: use this model or one of those, not both.

Facets are oriented by the propagated attitude. Without one (`orientation_sim = false`)
the body axes are taken as J2000, so the force is still computed and no torque is
returned (the same convention as the facet solar-pressure model). A spacecraft with no
facets feels no force from this model.
"""
struct FacetDragModel <: AbstractForceTorqueModel
    drag_coefficient::Float64
    function FacetDragModel(drag_coefficient::Real)
        cd = Float64(drag_coefficient)
        (isfinite(cd) && cd > 0.0) || throw(ArgumentError("FacetDragModel.drag_coefficient must be > 0, got $cd."))
        return new(cd)
    end
end
FacetDragModel(; drag_coefficient::Real=2.2) = FacetDragModel(drag_coefficient)

@inline environment_requirements(::FacetDragModel) = EffectorEnvironmentRequirements(planet_frame=true, atmosphere=true)

@inline function wrench(
    model::FacetDragModel,
    x::StateSample,
    env::EnvironmentSample,
    t::Float64,
)::Tuple{SVector{3, Float64}, SVector{3, Float64}}
    zero3 = SVector{3, Float64}(0.0, 0.0, 0.0)
    spacecraft = x.spacecraft
    spacecraft === nothing && return zero3, zero3
    frame, atm = env.planet_frame, env.atmosphere
    (frame === nothing || atm === nothing) && throw(ArgumentError("FacetDragModel wrench requires env.planet_frame and env.atmosphere."))
    rho = atm.rho_kg_m3
    (isfinite(rho) && rho > 0.0) || return zero3, zero3
    v_rel_ii = frame.l_pi' * (frame.vel_pp - atm.wind_pp)
    v = norm(v_rel_ii)
    v > 0.0 || return zero3, zero3
    u_ii = v_rel_ii / v
    q_dyn = 0.5 * rho * v^2                 # dynamic pressure
    return facet_wrench_sum(spacecraft, x.q_ib, u_ii) do facet, n_ii, cosθ
        -q_dyn * model.drag_coefficient * facet.area * cosθ * u_ii
    end
end
