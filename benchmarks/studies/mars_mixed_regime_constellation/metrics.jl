# Pass metrics of one spacecraft in a results table, shared by the pilot and the
# campaign driver. `k` is the spacecraft's column index in the table (`sc<k>_...`).
using CSV
using DataFrames
using LinearAlgebra
using SHA
using Statistics


col(df, k, name) = df[!, Symbol("sc$(k)_$(name)")]
vec3(df, k, name) = hcat((col(df, k, "$(name)_$i") for i in 1:3)...)

function energy_and_apoapsis(df, k, μ)
    r, v = vec3(df, k, "pos"), vec3(df, k, "vel")
    rn = norm.(eachrow(r))
    vn = norm.(eachrow(v))
    ε = vn .^ 2 ./ 2 .- μ ./ rn
    ra = map(eachrow(r), eachrow(v), rn, vn) do ri, vi, rni, vni
        evec = ((vni^2 - μ / rni) .* ri .- dot(ri, vi) .* vi) ./ μ
        a = -μ / (2 * (vni^2 / 2 - μ / rni))
        a * (1 + norm(evec))
    end
    return ε, ra, rn
end

# Time of the lowest altitude, refined by a parabola through its neighbors.
function periapsis_time(t, alt)
    i = argmin(alt)
    (i == 1 || i == length(alt)) && return t[i]
    y0, y1, y2 = alt[i - 1], alt[i], alt[i + 1]
    d = y0 - 2y1 + y2
    return d > 0 ? t[i] + 0.5 * (y0 - y2) / d * (t[i + 1] - t[i]) : t[i]
end

# One pass of spacecraft k: the apoapsis before, the periapsis and the apoapsis
# after (the arc starts and ends away from the pass, and a spacecraft that starts
# at apoapsis has it at its first sample).
# Sample indices of the periapsis and of the apoapses before and after it.
function apsis_indices(alt, rn)
    ip = argmin(alt)
    return ip, argmax(rn[1:ip]), ip - 1 + argmax(rn[ip:end])
end

# The two pass metrics the campaign reads, from position, velocity and altitude
# alone (the default save fields), so a campaign need not save the diagnostics.
function energy_change(df, k, μ)
    alt = col(df, k, "altitude")
    ε, _, rn = energy_and_apoapsis(df, k, μ)
    _, ib, ia = apsis_indices(alt, rn)
    return (min_alt_m=minimum(alt), dE=ε[ia] - ε[ib])
end

function pass_metrics(df, k, planet, ei_m)
    t, alt = df.time, col(df, k, "altitude")
    ε, ra, rn = energy_and_apoapsis(df, k, planet.μ)
    ip, ib, ia = apsis_indices(alt, rn)
    inside = alt .<= ei_m
    in_pass = findall(inside)
    # Contiguous segments above the interface: one means a single pass in the arc.
    segments = isempty(in_pass) ? 0 : 1 + count(>(1), diff(in_pass))
    heat_rate_edg = col(df, k, "edg_controlled_heat_rate_w_cm2")
    heat_load_edg = col(df, k, "edg_controlled_heat_load_j_cm2")
    α1, α2 = rad2deg.(col(df, k, "panel_alpha_rad_1")), rad2deg.(col(df, k, "panel_alpha_rad_2"))
    rng(x, idx) = isempty(idx) ? (NaN, NaN) : extrema(x[idx])
    out = findall(.!inside)
    return (min_alt_m=minimum(alt), t_periapsis=periapsis_time(t, alt), segments=segments,
        t_apo_before=t[ib], t_apo_after=t[ia], apoapsis_reached=ia < length(t),
        dE=ε[ia] - ε[ib], ra_before=ra[ib], ra_after=ra[ia], dRa=ra[ia] - ra[ib],
        edg_heat_rate_max=isempty(in_pass) ? NaN : maximum(heat_rate_edg[in_pass]),
        edg_heat_load_max=isempty(in_pass) ? NaN : maximum(filter(isfinite, heat_load_edg[in_pass])),
        heat_rate_max=isempty(in_pass) ? NaN : maximum(col(df, k, "heat_rate")[in_pass]),
        link_rate_max=[isempty(in_pass) ? NaN : maximum(col(df, k, "heat_rate_link_w_cm2_$l")[in_pass]) for l in 1:3],
        link_load_max=[isempty(in_pass) ? NaN : maximum(col(df, k, "heat_load_link_j_cm2_$l")[in_pass]) for l in 1:3],
        heat_load_max=isempty(in_pass) ? NaN : maximum(col(df, k, "heat_load")[in_pass]),
        alpha_pass=(rng(α1, in_pass), rng(α2, in_pass)), alpha_out=(rng(α1, out), rng(α2, out)),
        pass_start=isempty(in_pass) ? NaN : t[first(in_pass)], pass_end=isempty(in_pass) ? NaN : t[last(in_pass)])
end


# SHA-256 (hex) over the bytes of every spacecraft's final state, in spacecraft order:
# position, velocity, attitude quaternion, body rates, mass, all Float64. Identical hashes
# mean bit-identical final states. The wheel momentum is not in the solver state (it is a
# field of the attitude controller), so it is not hashed.
# Final position and velocity of every spacecraft of `sol`, one row each, numbered by
# `members` (the scenario's spacecraft numbers), for comparing runs state by state.
final_state_table(sol, members) = DataFrame(:spacecraft => members,
    (Symbol(n, c) => [getproperty(s, n)[i] for s in sol.u[end].sc] for n in (:pos, :vel) for (i, c) in enumerate("xyz"))...)

function final_state_sha256(sol)
    io = IOBuffer()
    for s in sol.u[end].sc
        for field in (s.pos, s.vel, s.q, s.ω)
            write(io, reinterpret(UInt8, collect(Float64, field)))
        end
        write(io, Float64(s.mass))
    end
    return bytes2hex(sha256(take!(io)))
end
