# Gravity harmonics inputs

CSV files of fully normalized spherical-harmonic coefficients, with columns
`degree,order,C,S` (`egm96.csv` adds `C_error,S_error` and `MGNP180U.csv` adds
`C_uncertainty,S_uncertainty`). `GravitationalHarmonicsModel(degree, order,
file, planet)` reads them; the verification study's scenarios name a file with
the `gravity_harmonics_file` key. The degree 0 and 1 rows are zero, because the
point-mass term is applied separately.

Every file starts with a `# gravity_harmonics_source_metadata_v1` comment block
that records the model's own `reference_radius_m` and `gm_m3s2` (m and m^3/s^2),
plus source model, normalization, citation, origin and, where the distribution
states it, `tide_system`. The coefficients are normalized to exactly that GM and
radius, so the harmonic potential, including its n = 0 term, is computed with
them and not with the planet's own `μ` or `Rp_e`. `GravitationalHarmonicsModel`
reads both from the header; a file that lacks either is an error unless the
caller passes `reference_radius_m` and `gm_m3s2`. A run whose central-body
harmonics model includes the central term (`include_central=true`, the default)
also uses that GM for the planet's `μ`, so two-body propagation, orbital
elements, energy and guidance agree with the potential. Without such a model,
and for third bodies, GMs come from the GM kernel of the loaded planetary
ephemeris (`data/planets/spice/README.md`).

Header values, each checked against the model's primary distribution
(ICGEM `.gfc` for EGM96 and GGM05C, PDS Geosciences Node for GMM-2B, MGNP180U,
Mars50c and LP165P, NASA GSFC PGDA for Titan):

| File | GM (m^3/s^2) | Radius (m) | Tide system |
|---|---|---|---|
| `egm96.csv`, `EGM96_GMAT_L50*.csv` | 3.986004415e14 | 6378136.3 | tide-free (zero-tide variant converts C(2,0)) |
| `EarthGGM05C.csv` | 3.986004415e14 | 6378136.3 | zero-tide |
| `GMM2B.csv` | 4.2828371901284e13 | 3397000 | not stated |
| `Mars50c.csv` | 4.2828370371e13 | 3394200 | not stated; the PDS file header rounds GM to 4.282837e13; 4.2828370371e13 is GMAT's value and is what Lyons (1999), JPL 312/99.DTL-1, NTRS 20010056226, lists for Mars50c |
| `MGNP180U.csv` | 3.24858592079e14 | 6051000 | not stated |
| `LP165P.csv` | 4.902801056e12 | 1738000 | not stated |
| `titan5.csv` | 8.97812691923897e12 | 2575000 | zero-tide |

| File | Body | Source |
|---|---|---|
| `EarthGGM05C.csv` | Earth | GGM05C |
| `egm96.csv` | Earth | EGM96 |
| `EGM96_GMAT_L50.csv` | Earth | EGM96 as distributed with GMAT R2025a (`data/gravity/earth/EGM96.cof` in the release tarball), degree and order 50, with that file's GM and radius. Its coefficients equal those of `egm96.csv`. Used for the GMAT comparisons in `test/gmat_scenario_matrix.jl` (target `:gmat`). |
| `EGM96_GMAT_L50_zerotide.csv` | Earth | `EGM96_GMAT_L50.csv` with only C(2,0) moved to the zero-tide convention by the IERS 2010 permanent-tide term (−4.200675e-9). Used for the STK comparison (target `:stk`); the tide convention of the STK reference runs is not known. |
| `Mars50c.csv` | Mars | Mars50c |
| `GMM2B.csv` | Mars | GMM-2B |
| `MGNP180U.csv` | Venus | MGNP180U |
| `LP165P.csv` | Moon | LP165P |
| `LP165P_permtide.csv` | Moon | `LP165P.csv` with the Earth-raised permanent tide added to C(2,0) and C(2,2) (IERS 2010 form; k2 = 0.02405 from GRAIL GL0660B; not fitted). Used for the STK comparison (target `:stk`); that does not establish the tide convention of the reference runs. |
| `titan5.csv` | Titan | NASA GSFC PGDA product 91, `sha.titan_unnormalized` (Goossens et al. 2024, Nature Astronomy, doi:10.1038/s41550-024-02253-4), degree and order 5, zero-tide convention, converted from unnormalized to fully normalized coefficients. GM and radius are the product's own (first line of the file). |

`titan5.csv` is the Titan file the aerobraking-perturbation study (now in the
SpaceAGORAAtmosphereStudies research repository) names. The file that study
was first run with was never tracked, so results with this field may differ
from the published ones.

The GMAT and STK comparisons depend on more than these coefficients. The older
GMAT generator scripts that are available select JGM2 for Earth and have no
Moon-centred case, while these comparisons select EGM96 and LP165P, and the
record of the full-arc reference rerun has not been found. Until the scripts,
input files and tool settings are pinned to the exact reference files, treat
the GMAT and STK results as conditional comparisons. Smaller residuals alone
cannot establish a gravity or tide convention, nor attribute the whole error to
body-fixed rotations; runs with substituted frames are sensitivity results.
