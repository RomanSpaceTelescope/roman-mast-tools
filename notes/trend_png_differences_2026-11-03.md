# Why 01043_aper_dumo_trend.png differs between analysis/trend* folders (2026-11-03)

The plot is the median over stars of each star's flux change vs the reference
epoch (`changes_vs_reference` → `trend`, roman_trend.py). The photometry
per detection is the same, but each run changes *which numbers go in*:

| folder | catalog (epochs) | other options |
|---|---|---|
| trend_ep3_dumo | catalog_ep3_incl_dumo (EP3 only) | --flux aper (old run, old file name) |
| trend_ep3_dumo_forced | same | --forced (forced photometry) |
| trend_ep3_ep4_dumo(_cell1024) | catalog_ep3_ep4 | drops F062 exp 1 per EP3 pass |
| trend_ep34_color | catalog_ep3_ep4 | colour groups |
| trend | catalog_ep3_ep4 | --cell 1024 (2026-10-26 code: segments auto) |
| trend_ep3_ep4_p3 | catalog_ep3_ep4_p3 (more EP4 passes) | --stitch stars |
| trend_clean7/{plain,ee}, trend_cell7_ee*, clean/trend | catalog_ep3_ep4 | --sources (star subset), --ee-correct, drop 'EP4 O1' |

Causes: different catalogs (matching / stars / epochs); star set (--sources,
max_err < 0.02 in both epochs, star must exist in reference); dropped
exposures; --ee-correct / --forced change the fluxes; segments + stitching
(EP4 roll change) re-reference EP4; code version (segments added 2026-10-2x).

## Follow-up: s3-nexus/01043/analysis/ice_public/trends

The user meant these folders. Every run uses the same stars
(`ice_public/snapshot/stars.csv`), `--drop-exposures F062:1:EP3`, `--cell 1024`. What differs is the input:
- R0_* reads `catalog_ice` (raw L2 photometry); R1_vN* reads `icecorr_vN_factor`
  (from `roman-ice-public apply`: each detection's flux divided by release vN's
  ice factor P(t)/P(t_ref)), so R1 = what's left after the model correction.
- Model variants: pickles / flatsed (SED), qe_noS0 (flight QE, no S(0) weighting), m10, v2xv3.
- Folder suffixes: ee = --ee-correct, cogR = --cog-correct --cog-radius R, auto/none = --segments, groups = colour groups.
