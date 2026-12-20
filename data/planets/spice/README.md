# Shipped SPICE kernels

NAIF generic kernels that the GRAM SPICE bundle (`data/GRAMSuite.jl`) does not
contain. NAIF generic kernels are public US-government data.

| File | Source | Retrieved | md5 |
|---|---|---|---|
| `moon_de440_250416.tf` | https://naif.jpl.nasa.gov/pub/naif/generic_kernels/fk/satellites/moon_de440_250416.tf | 2026-12-20 | `3556dde4bb7ca54a89917c301e650bbf` |

`moon_de440_250416.tf` defines the lunar frame `MOON_PA_DE440` for the binary
lunar PCK `moon_pa_de440_200625.bpc`, which the GRAM bundle does carry. The
Moon constructor loads the pair whenever the loaded planetary SPK is a DE440
file (see `_lunar_orientation_for` in
`src/models/environment/ephemerides/planets.jl`).
