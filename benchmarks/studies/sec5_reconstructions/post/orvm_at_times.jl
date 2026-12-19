# ORVM Venus-centred J2000 state (km, km/s) at seconds after 2014-05-19T04:00:00 UTC.
# usage: julia --project=<SpaceAGORA> orvm_at_times.jl <ORVM.BSP> <naif0012.tls> <in.csv with column t_s> <out.csv>
using SPICE, CSV, DataFrames
bsp, lsk, inp, out = ARGS
furnsh(lsk); furnsh(bsp)
et0 = str2et("2014-05-19T04:00:00")
d = CSV.read(inp, DataFrame)
S = [spkezr("-248", et0 + t, "J2000", "NONE", "VENUS")[1] for t in d.t_s]
for (c, n) in enumerate(("x_km", "y_km", "z_km", "vx_kmps", "vy_kmps", "vz_kmps")); d[!, n] = [s[c] for s in S]; end
CSV.write(out, d)
