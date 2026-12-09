# The facet loop shared by the facet solar-pressure and facet drag wrenches, so the orientation and
# lever-arm conventions live in one place.

"""
    facet_wrench_sum(facet_force, spacecraft, q_ib, direction_ii) -> (force_ii, torque_body)

Sum the force and torque of the flat plates attached to every link of `spacecraft` with `add_facet!`
(`link.SRP_facets`). `direction_ii` is the unit vector the plates are tested against (toward the Sun, or
along the relative airflow): a facet whose inertial outward normal `n_ii` has `cosθ = n_ii · direction_ii <= 0`
contributes nothing. For the others `facet_force(facet, n_ii, cosθ)` returns the inertial force on that facet.

Facets are oriented by the propagated attitude `q_ib` (a facet normal is rotated link frame to root body
frame to inertial). The force acts at the facet's centre of pressure (`facet.cp`, link frame, relative to the
link's centre of mass; for a non-root link the link offset `link.r` and its rotation to the root frame are
applied), and the torque is about the root body's centre of mass, in the root body frame. Without an attitude
(`q_ib === nothing`) the body axes are taken as J2000 and no torque is returned.
"""
@inline function facet_wrench_sum(facet_force::F, spacecraft, q_ib, direction_ii::SVector{3, Float64}) where {F}
    zero3 = SVector{3, Float64}(0.0, 0.0, 0.0)
    has_attitude = q_ib !== nothing
    R_ib = has_attitude ? rot(q_ib) : SMatrix{3, 3, Float64}(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0)
    force_ii = zero3
    torque_body = zero3
    @inbounds for link in spacecraft.links
        isempty(link.SRP_facets) && continue
        # Link frame -> root body frame (the aero wrench's convention).
        R_root_link = link.root ? SMatrix{3, 3, Float64}(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0) :
            rot(SVector{4, Float64}(link.q...))'
        for facet in link.SRP_facets
            n_link = rot(SVector{4, Float64}(facet.attitude))' * SVector{3, Float64}(facet.normal_vector)
            n_ii = normalize(R_ib' * (R_root_link * n_link))
            cosθ = dot(n_ii, direction_ii)
            cosθ > 0.0 || continue
            F_ii = facet_force(facet, n_ii, cosθ)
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
