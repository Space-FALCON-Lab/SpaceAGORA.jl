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
vehicle, where `ρ` comes from the run's atmosphere model. Facets are oriented by
the propagated attitude; without one (`orientation_sim = false`) no torque is
returned. A spacecraft with no facets feels no force from this model.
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
    q_dyn = 0.5 * rho * v * v * model.drag_coefficient
    has_attitude = x.q_ib !== nothing
    R_ib = has_attitude ? rot(x.q_ib) : SMatrix{3, 3, Float64}(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0)
    force_ii = zero3
    torque_body = zero3
    @inbounds for link in spacecraft.links
        isempty(link.SRP_facets) && continue
        R_root_link = link.root ? SMatrix{3, 3, Float64}(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0) :
            rot(SVector{4, Float64}(link.q...))'
        for facet in link.SRP_facets
            n_link = rot(SVector{4, Float64}(facet.attitude))' * SVector{3, Float64}(facet.normal_vector)
            n_ii = normalize(R_ib' * (R_root_link * n_link))
            cosθ = dot(n_ii, u_ii)
            cosθ > 0.0 || continue
            F_ii = -q_dyn * facet.area * cosθ * u_ii
            force_ii += F_ii
            if has_attitude
                cp = SVector{3, Float64}(facet.cp)
                lever_root = link.root ? cp : SVector{3, Float64}(link.r) + R_root_link * cp
                torque_body += cross(lever_root, R_ib * F_ii)
            end
        end
    end
    return force_ii, torque_body
end
