# Shipped SPICE kernels

NAIF generic kernels that the GRAM SPICE bundle (`data/GRAMSuite.jl`) does not
contain. NAIF generic kernels are public US-government data.

| File | Source | Retrieved | md5 |
|---|---|---|---|
| `moon_de440_250416.tf` | https://naif.jpl.nasa.gov/pub/naif/generic_kernels/fk/satellites/moon_de440_250416.tf | 2026-12-20 | `3556dde4bb7ca54a89917c301e650bbf` |
| `gm_de431.tpc` | https://naif.jpl.nasa.gov/pub/naif/generic_kernels/pck/gm_de431.tpc | 2026-12-09 | `6445f12003d1effcb432ea2671a51f18` |
| `gm_de440.tpc` | https://naif.jpl.nasa.gov/pub/naif/generic_kernels/pck/gm_de440.tpc | 2026-12-09 | `a6bb37afab6815c9573a3ec208a8199a` |

`gm_de431.tpc` (DE430 and DE431) and `gm_de440.tpc` (DE440, DE440s, DE440_GRAM and
DE441) hold the GM values of the planetary ephemeris they are named for. The
planet constructors furnish the one that matches the loaded planetary SPK, from
`<SPICE>/pck` when it is there and from this directory otherwise, and every body's
GM, third bodies included, is read from it (`_GM_KERNEL_FOR_DE` in
`src/models/environment/ephemerides/planets.jl`). A DE with no entry (DE405,
DE421, DE442) keeps the built-in values and warns once per body; adding its
`gm_deXXX.tpc` here and one line to the table removes the warning.

`moon_de440_250416.tf` defines the lunar frame `MOON_PA_DE440` for the binary
lunar PCK `moon_pa_de440_200625.bpc`, which the GRAM bundle does carry. The
Moon constructor loads the pair whenever the loaded planetary SPK is a DE440
file (see `_lunar_orientation_for` in
`src/models/environment/ephemerides/planets.jl`).
