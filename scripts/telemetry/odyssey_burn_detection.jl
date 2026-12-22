# Find the trim burns in the Odyssey NAV kernel and match them to the burn list.
#
# The kernel carries each burn as a short velocity change that point-mass plus
# J2 gravity does not explain. These functions take that residual
# acceleration (kernel velocity differenced minus modeled gravity) and are free
# of SPICE so that they can be tested with synthetic data.
using LinearAlgebra, Statistics

# A flown burn is mostly along the velocity; kernel segment artifacts are not.
const MIN_ALONG_TRACK_FRACTION = 0.5

"""
    detect_burns(t, residual, velocity; threshold_mps2=5e-3, merge_gap_s=60.0, floor_window_s=1000.0)

Group the samples whose residual magnitude exceeds its running median over
`floor_window_s` either side by more than `threshold_mps2` into burns (samples
closer than `merge_gap_s` form one burn). The window must exceed twice the
longest burn (the terminal raise runs 325 s), or the median becomes the burn.
The median removes the slowly
varying floor that the gravity model leaves at high altitude, which is of the
size of a burn's threshold there. `t` is uniformly spaced in seconds,
`residual` is a 3xN matrix in m/s^2 and `velocity` a 3xN matrix in any units.
Each burn is a NamedTuple with `t_start`, `t_end` (the first and last flagged
sample), `dv_mps` (the magnitude of the integrated raw residual) and
`dv_tan_mps` (its signed component along the velocity).
"""
function detect_burns(t, residual, velocity; threshold_mps2=5e-3, merge_gap_s=60.0, floor_window_s=1000.0)
    h = t[2] - t[1]
    half = round(Int, floor_window_s / h)
    magnitude = [norm(@view residual[:, k]) for k in eachindex(t)]
    burns = NamedTuple[]
    start = stop = 0
    close_burn!() = start == 0 || push!(burns, _summarize(t, residual, velocity, start, stop, h))
    for k in eachindex(t)
        floor = median(@view magnitude[max(1, k - half):min(end, k + half)])
        magnitude[k] - floor > threshold_mps2 || continue
        if start == 0 || t[k] - t[stop] > merge_gap_s
            close_burn!()
            start = k
        end
        stop = k
    end
    close_burn!()
    return burns
end

function _summarize(t, residual, velocity, start, stop, h)
    dv = vec(sum(@view(residual[:, start:stop]); dims=2)) .* h
    dv_tan = sum(dot(residual[:, k], velocity[:, k]) / norm(velocity[:, k]) for k in start:stop) * h
    return (t_start=t[start], t_end=t[stop], dv_mps=norm(dv), dv_tan_mps=dv_tan)
end

"""
    locate_listed_burn(burns, listed_dv_mps, t_window_start, t_window_end; rel_tol=0.3)

Return the one detected burn that starts inside the window and matches the
listed burn: |dv| within `rel_tol` of `abs(listed_dv_mps)`, the listed sign
along the velocity, and mostly along the velocity. Throw, naming every burn
detected within two window lengths of the window, when none or several match.
"""
function locate_listed_burn(burns, listed_dv_mps, t_window_start, t_window_end; rel_tol=0.3)
    matches = filter(burns) do b
        t_window_start <= b.t_start <= t_window_end &&
            abs(b.dv_mps - abs(listed_dv_mps)) <= rel_tol * abs(listed_dv_mps) &&
            sign(b.dv_tan_mps) == sign(listed_dv_mps) &&
            abs(b.dv_tan_mps) >= MIN_ALONG_TRACK_FRACTION * b.dv_mps
    end
    length(matches) == 1 && return only(matches)
    margin = 2 * (t_window_end - t_window_start)
    nearby = filter(b -> t_window_start - margin <= b.t_start <= t_window_end + margin, burns)
    listing = join(("  ET $(round(b.t_start; digits=1)) s: |dv| $(round(b.dv_mps; digits=3)) m/s, along-track $(round(b.dv_tan_mps; digits=3)) m/s" for b in nearby), "\n")
    error("Listed burn $(listed_dv_mps) m/s: $(length(matches)) kernel burns match in the window ET [$(round(t_window_start; digits=1)), $(round(t_window_end; digits=1))] s. Detected within two windows:\n", listing)
end
