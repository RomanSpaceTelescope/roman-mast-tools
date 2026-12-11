# Handoff: PID 1084 deep 1° × 1°: photometry on the finished mosaics (2026-12-11)

Start here in a new panel. Goal (user): get the paper photometry going on the deep-field products.
Nothing in this note has been run yet: it is the starting point and plan.
Before running anything: `cd` to the repo root, `source ~/env.sh`, `export MAST_API_TOKEN="$(cat mast_api_token.txt)"`, and use SLURM
(the shell is the login node). Write the work up in a new dated note `notes/phot1084_deep_<date>.md`, with commands and figures.

## 1. What exists

```mermaid
flowchart LR
  L2[01084/l2 L2 files<br/>romancal 1.2.0] --> MOS[roman-mosaic satjump run 88412<br/>destripe, selfcal strong, sky overlap+plane,<br/>SATURATED as jump, L-flat, no clean]
  MOS --> T[tiles/ 4096² SCI ERR NEXP<br/>bin1.fits SCI NEXP]
  T --> QA[qa/: bin8, blocks.csv, apcorr.json]
  QA --> DEP[qa/depth/: depth5 maps, .reg contours,<br/>area_deg2_deeper_than.json]
  L2 --> RC[romancal drizzle 0.055″, in progress]
```

`M=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/mosaics_deep1deg2_satjump_20261211` (same as `s3-nexus/01084/...` in the repo).

| product | where | notes |
|---|---|---|
| Mosaics, 5 filters | `$M/filter_{F087_n12,F106_n24,F129_n48,F158_n213,F184_n108}/` | **All on one grid** (`roman-grids/p01084_20261210_deep1deg2.json`): 32730² px at 0.110″, rotated TAN (not north-up). The same (x, y) is the same sky in every filter. |
| Full-res tiles | `<filter dir>/tiles/<label>_xNNyNN.fits` | HDU0 SCI (MJy/sr), ERR, NEXP (int16); header MOSX0/MOSY0 = tile origin on the grid. 42–65 tiles per filter. |
| Single FITS | `<label>_bin1.fits` | SCI + NEXP only (no ERR), 8.6 GB; memmap it. |
| Inputs, sky solution | `mosaic_inputs.csv`, `mosaic_overlaps.csv`, `mosaic_selfcal.csv` | per input SCA: weight, sky offset/gain, PHOTMJSR, zp_k (= 1: the zp table is skipped for romancal ≥ 1.2.0) |
| Selfcal patterns | `$M/patterns/filter_*/` | F087 has none (4 pointings < 5). |
| QA | `$M/qa/` | notes/deep1deg2_1084_qa_2026-12-11.md |
| Depth maps + contours | `$M/qa/depth/` | notes/handoff_1084_depth_contours_2026-12-11.md ("Result") |

Numbers to start from (QA note):

| filter | exposures | deepest 5σ AB (r=0.33″, apcorr to 1.1″) | apcorr r3/r10 (measured on the mosaic) |
|---|---|---|---|
| F087 | 12 | 27.35 | 0.795 |
| F106 | 24 | 27.30 | 0.714 |
| F129 | 48 | 27.65 | 0.683 |
| F158 | 213 | ≈ 28.0 | 0.668 |
| F184 | 108 | 27.36 | 0.623 |

- Noise falls as NEXP^−0.41…−0.44 (not −0.5), and F158 levels off above N ≈ 60.
- The CR streaks on SATURATED pixels are gone (`--saturated-as-jump`). No other cross-exposure outlier rejection was done, so
  rare single-input artefacts are still in the image.
- Mosaics are resampled bilinearly, so the noise is correlated between pixels and **ERR underestimates aperture noise**.
  The random-aperture σ in `qa/<label>_blocks.csv` is the true one. Measure the ratio and apply it to catalogue errors.

## 2. Existing tool: `roman-phot --mosaic-dir` (single band, per tile)
Docs: docs/reference/roman-phot.md "Mosaic tiles" (read it). In short:
- One worker per tile, padded 128 px from its neighbours (`--mosaic-pad`); a source belongs to the tile its centre is in, so there
  are no duplicates. NEXP = 0 is masked; no other DQ.
- zp from the WCS pixel area (`zp = −2.5 log10(1e6 Ω) + 8.90`), so no CRDS. The WFI zp table is not applied, which is correct here.
- ePSF built from each tile's own stars; point/extended split; outputs `point_sources.csv`, `extended_sources.csv`,
  `bright_stars.csv`, with `tile`, `x_mosaic`, `y_mosaic`, `nexp` columns, in `<root>/01084/mosaic_phot/<MOSLABEL>/`.
- **Caveat:** the aperture correction is one STPSF value (centre of WFI10) per tile, not the mosaic's own (above).
  Compare the two; on a mosaic of many dithers/SCAs the real PSF is broader than one SCA's STPSF.
- `--crowdphot`, zodi/rbt and image mosaics are refused in this mode.
- Earlier test (older 91-exposure F158 mosaic, `01084/mosaic_phot/filter_F158_n91`): 2 tiles in 200 s on 2 workers, ≤ 2.8 GB per
  worker, ~8–9k point sources per tile, no duplicates across tile edges, Roman − Gaia RP = +0.08 mag at G − RP = 0.8.
  So the full F158 (65 tiles) is about 1–2 h on one 16-CPU node.

First command to try (check flags against `roman-phot --help`; do one filter, a few tiles first):
```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
M=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/mosaics_deep1deg2_satjump_20261211
sbatch --partition=cpun-2xlg --ntasks=1 --cpus-per-task=16 --mem=64G --time=4:00:00 -o _runs/deep1084/phot-%j.out \
  --wrap "roman-phot --mosaic-dir $M/filter_F158_n213 --mosaic-tiles x03y03,x03y04"   # pilot: 2 central tiles
```
The output lands under the config.ini root as `01084/mosaic_phot/filter_F158_n213/`, so it does not clash with the old `filter_F158_n91`.

## 3. What is missing for a paper catalogue (proposed plan)

```mermaid
flowchart TD
  A[pilot roman-phot --mosaic-dir F158, 2 tiles] --> B[check: Gaia, per-exposure roman-phot of 1084,<br/>MAST L4, apcorr vs mosaic-measured]
  B --> C[all 5 filters, all tiles, SLURM]
  C --> D[detection image: F158, or inverse-variance<br/>sum of all 5 on the shared grid]
  D --> E[forced photometry in all 5 bands at the same pixels:<br/>matched apertures + per-band apcorr, or PSF-matched]
  E --> F[errors × correlated-noise factor<br/>from random apertures]
  F --> G[completeness: inject stars/galaxies,<br/>recover vs depth map]
  G --> H[paper: catalogue, number counts,<br/>colour-colour/CMD, area vs depth]
```

1. **Pilot and checks** (single band, existing tool). Checks:
   - zero point against Gaia (as before) and against the per-exposure roman-phot catalogues of 1084 (`01084/exposures/`, check which
     CRDS/romancal they used: don't mix roman_0077 and roman_0104, notes/crds_conversion_change_1043_2026-12-03.md);
   - against MAST L4 catalogues (`roman-l4`, notes/ice_l4_1043_2026-12-11.md);
   - the aperture correction (STPSF WFI10 vs the mosaic's measured r3/r10);
   - quoted errors vs scatter (ERR vs random-aperture σ).
2. **All tiles, all filters**: one SLURM job per filter, or `--mosaic-tiles` chunks as an array.
3. **Multi-band catalogue** (new code, nothing in the repo does this for mosaics; `roman_catalog_force.py` works on exposures).
   The shared grid makes this simple: detect once and measure every band at the same (x, y), no WCS matching.
   - Detection image: F158 (deepest), or an inverse-variance-weighted sum of the five (more complete for blue/red objects).
     Use ERR² × the correlated-noise factor for the weights.
   - Photometry: fixed apertures (e.g. 0.33″, 0.55″, 1.1″) in each band with each band's own aperture correction, and Kron for
     extended sources. For colours of galaxies, PSF-match to F184 (broadest) or use the per-band apcorr only for point sources.
   - Flags: NEXP per band, distance to saturated stars (`bright_stars.csv`), footprint edge, GW-corner blocks
     (notes/gw_corner_blocks_1084_f129_2026-12-01.md).
   - Probably a new module (`roman_mosaic_phot.py`? check the CLAUDE.md "add a module" rules) or a script under `scripts/phot1084/`
     first.
4. **Completeness**: inject ePSF stars (and simple Sérsic galaxies) into the tiles at known magnitudes, re-detect, give
   50 %/90 % completeness against the `qa/depth` 5σ maps.
5. **Paper figures**: number counts vs literature (deep NIR fields), star/galaxy split (zoo class model, `calib/zoo/`),
   colour-colour diagram, area-vs-depth curve (`qa/depth/area_deg2_deeper_than.json`), colour image with the depth contours.

## 4. Things to know
- **F158 depth is not just NEXP**: 189 exposures of 294 s + 24 of 601 s. The depth maps model σ vs NEXP, so in places where the
  601 s exposures land they are approximate. Use the measured noise, or make an exposure-time map on this grid
  (`scripts/depth1084/exptime_map.py` did it on the old grid).
- **F087** covers less sky (12 exposures, 4 pointings) and has no selfcal pattern.
- **Edges**: the top edge of the box was clipped in the old grid. The new grid includes the later visits (0108410002/0108413001),
  but NEXP drops quickly toward the box edges.
- **Sky**: there are ±4–6 % sky domes per SCA in other programs (notes/hips_color_match_1060_1061_2026-12-05.md §13). On 1084 the
  overlap sky + plane anchor removes most of it (rc skycell test: 0.2 % plane residual). Use a local annulus or a background map
  anyway.
- **Bright stars**: diffraction spikes and wings shred into fake sources (notes/m13_sca02_v2_newpin_2026-11-13.md). Mask around
  `bright_stars.csv` before counts.
- **Drizzle mosaics** (0.055″, sharper EE50 by ~6 %) are being made: notes/rc_drizzle_1084_deep1deg2_2026-12-11.md
  (pilot job 90441; patterns rebuild 90423–90425). They are on romancal skycells, **not** on this grid, so keep the catalogue on the
  0.11″ mosaics and use the drizzle ones as a cross-check, or for morphology.
- Serif fonts in all figures; plot SEDs with Roman magnitudes overplotted (user preferences).
