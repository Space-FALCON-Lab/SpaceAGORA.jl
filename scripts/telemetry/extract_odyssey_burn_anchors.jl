# Extract the Odyssey NAV-kernel states that anchor the aerobraking replay after
# each trim burn, and print the manifest's [scenarios.state_anchors] block.
#
# Periapses are numbered from P19 (the scenario epoch sits 16 min after P19, so
# the first periapsis after the epoch is P20). Each listed burn B must be
# flown between P(B) and P(B+1): the kernel residual acceleration (finite-
# differenced kernel velocity minus point-mass plus J2 gravity, less its running
# median) is scanned for burns from P(B-1) to P(B+2), and the script fails if a
# listed burn has no matching kernel burn between P(B) and P(B+1). The anchor
# sits 600 s after the later of the modeled burn end
# (the apoapsis after P(B) plus the burn duration at the manifest's thrust and
# dry-plus-propellant mass) and the kernel burn end, so the replayed burn has
# finished and the kernel state already contains it. An anchor within a quarter
# period of the next periapsis is an error, except for the terminal walk-out
# raise (the last listed burn), which is not anchored.
#
# Usage:
#   SPACEAGORA_SPICE_PATH=<dir with lsk/ pck/ spk/> julia --project=. scripts/telemetry/extract_odyssey_burn_anchors.jl <anchored manifest.toml>
# The kernel m01_ab_v2.bsp (NAIF ody-m-spice-6-v1.0) must sit in spk/missions/.
using SPICE, LinearAlgebra, Printf, TOML
include(joinpath(@__DIR__, "odyssey_burn_detection.jl"))
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const SP = get(ENV, "SPACEAGORA_SPICE_PATH", joinpath(ROOT, "data", "GRAMSuite.jl", "GRAM Suite 2.0", "SPICE"))
furnsh(joinpath(SP, "lsk", "naif0012.tls"))
furnsh(joinpath(SP, "pck", "pck00011.tpc"))
for f in readdir(joinpath(SP, "spk", "planets"); join=true); endswith(lowercase(f), ".bsp") && furnsh(f); end
furnsh(joinpath(SP, "spk", "missions", "m01_ab_v2.bsp"))

# Mars gravity of the residual: point mass plus J2 (km, s).
const GM_KM3_S2 = 42828.375214
const J2 = 1.96045e-3
const RE_KM = 3396.19
const MIN_ALT_KM = 250.0     # below this the kernel residual is dominated by drag
const SCAN_STEP_S = 1.0

length(ARGS) == 1 || error("usage: extract_odyssey_burn_anchors.jl <anchored manifest.toml>")
manifest_path = ARGS[1]
ody = first(TOML.parsefile(manifest_path)["scenarios"])
it = ody["initial_time"]
epoch = @sprintf("%04d-%02d-%02dT%02d:%02d:%06.3f", it["year"], it["month"], it["day"], it["hour"], it["minute"], it["second"])
et0 = str2et(epoch)
state(et) = spkezr("-53", et, "J2000", "NONE", "MARS")[1]
radius(et) = 1000.0 * norm(state(et)[1:3])
println("manifest=", manifest_path, " epoch=", epoch, " et0=", et0)

burns = ody["maneuvers"]["orbit_numbers"]; dvs = ody["maneuvers"]["delta_v_mps"]
thrust = ody["maneuvers"]["thrust_n"]
m0 = ody["spacecraft"]["bus_mass_kg"] + 2 * ody["spacecraft"]["panel_mass_each_kg"] + ody["spacecraft"]["prop_mass_kg"]

function refine(f, a, b; tol=1e-3, maximize=true)   # golden-section
    g = (sqrt(5) - 1) / 2
    c = b - g * (b - a); d = a + g * (b - a)
    while abs(b - a) > tol
        better = maximize ? (f(c) > f(d)) : (f(c) < f(d))
        if better; b = d; else; a = c; end
        c = b - g * (b - a); d = a + g * (b - a)
    end
    return (a + b) / 2
end
peri = Float64[]; apo = Float64[]
let ts = collect(et0:30.0:(et0 + 80 * 86400.0)), rs = radius.(ts)
    for k in 2:length(ts)-1
        rs[k] < rs[k-1] && rs[k] <= rs[k+1] && push!(peri, refine(radius, ts[k-1], ts[k+1]; maximize=false))
        rs[k] > rs[k-1] && rs[k] >= rs[k+1] && push!(apo, refine(radius, ts[k-1], ts[k+1]; maximize=true))
    end
end
pnum(idx) = 19 + idx
println("periapses found: ", length(peri), "  apoapses found: ", length(apo), "  first periapsis after epoch: P", pnum(1))

function gravity(et, r)
    M = pxform("J2000", "IAU_MARS", et); x, y, z = M * r; rn = norm((x, y, z))
    a = -GM_KM3_S2 * [x, y, z] / rn^3
    k = 1.5 * J2 * GM_KM3_S2 * RE_KM^2 / rn^5; f = 5z^2 / rn^2
    return M' * (a + k * [x * (f - 1), y * (f - 1), z * (f - 3)])
end

# Kernel burns from the residual acceleration, from one orbit before P(B) to
# P(B+2) so that a burn flown in a neighboring orbit is seen too.
function kernel_burns_around(ip)
    ts = collect(peri[max(ip - 1, 1)]:SCAN_STEP_S:peri[min(ip + 2, length(peri))])
    S = reduce(hcat, state.(ts))               # km, km/s
    residual = zeros(3, length(ts))
    for k in 2:length(ts)-1
        norm(S[1:3, k]) - RE_KM > MIN_ALT_KM || continue
        residual[:, k] = 1e3 .* ((S[4:6, k+1] - S[4:6, k-1]) / (2 * SCAN_STEP_S) - gravity(ts[k], S[1:3, k]))
    end
    return detect_burns(ts, residual, S[4:6, :])
end

old = Dict{Int,Float64}()
if haskey(ody, "state_anchors")
    old = Dict(Int.(ody["state_anchors"]["burn_orbit_numbers"]) .=> ody["state_anchors"]["elapsed_s"])
end

rows = []
println("\nB     listed_dv  kernel_burn_utc      kernel_dv  anchor_elapsed_s   change_vs_manifest_s")
for (B, dv) in zip(burns, dvs)
    B >= 20 || continue                       # pre-epoch burns are in the initial condition
    ip = B - 19                               # index of P(B) in peri
    tpB, tpB1 = peri[ip], peri[ip + 1]
    kb = locate_listed_burn(kernel_burns_around(ip), dv, tpB, tpB1)
    t_apo = apo[findfirst(t -> tpB < t < tpB1, apo)]
    t_anchor = max(t_apo + abs(dv) * m0 / thrust, kb.t_end) + 600.0
    period = tpB1 - tpB
    if t_anchor >= tpB1 - 0.25 * period
        B == burns[end] || error("burn P$B: anchor too close to the next periapsis (period $(round(period/3600; digits=2)) h)")
        @printf("P%-4d %7.3f  %s %8.3f  not anchored (terminal walk-out raise)\n", B, dv, et2utc(kb.t_start, "ISOC", 0), kb.dv_mps)
        continue
    end
    x = 1000.0 .* state(t_anchor)
    r, v = x[1:3], x[4:6]
    push!(rows, (B=B, t_anchor=t_anchor, r=r, v=v))
    change = haskey(old, B) ? @sprintf("%+.3f", t_anchor - et0 - old[B]) : "new"
    @printf("P%-4d %7.3f  %s %8.3f  %16.3f   %s\n", B, dv, et2utc(kb.t_start, "ISOC", 0), kb.dv_mps, t_anchor - et0, change)
end

out_path = get(ENV, "SPACEAGORA_ANCHORS_OUT", joinpath(ROOT, "output", "odyssey_state_anchors.toml"))
mkpath(dirname(out_path))
open(out_path, "w") do io
    println(io, "[scenarios.state_anchors]")
    println(io, "enabled = true")
    println(io, "burn_orbit_numbers = [", join(string.(r.B for r in rows), ", "), "]")
    println(io, "elapsed_s = [", join((@sprintf("%.3f", r.t_anchor - et0) for r in rows), ", "), "]")
    println(io, "states_j2000_m = [")
    for r in rows
        @printf(io, "    [%.6f, %.6f, %.6f, %.9f, %.9f, %.9f],\n", r.r[1], r.r[2], r.r[3], r.v[1], r.v[2], r.v[3])
    end
    println(io, "]")
end
println("\nanchors: ", length(rows), "  wrote ", out_path)
