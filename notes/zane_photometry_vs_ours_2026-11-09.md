# Zane's 1043 photometry vs ours, and the v3 ice correction on it (2026-11-09)

Data: `s3-nexus/01043/analysis/zane_photometry/ep{3,4}_pass*_master.parquet` (10 passes: EP3 P1-6,
EP4 P1-4; 8 filters, 18 SCAs, ~13.6k Gaia stars per pass; one row per star x filter x SCA x pass;
columns `gaia_id, filter, sca, mjd, dq_flag, x_pixel, y_pixel, mag_obs, mag_err`; no ice correction).
Ours: `catalog_ice/01043_detections.csv` (raw) and `icecorr_v3boszqe_noS0_p7_factor/` (v3-corrected),
point rows, matched by Gaia id -> `roman_source_id`.

```mermaid
flowchart LR
  Z[Zane parquet x10] --> M[compare_zane_phot.py: pass-mean mag of ours per gaia,filter,sca,pass]
  R[our raw detections] --> M
  C[our v3-corrected detections] --> M
  M --> X[matched.csv, abs_offsets.csv, change_compare_*.csv, PNGs]
  X --> S[zane_ice_score.py: Zane mag + (v3 - raw) = Zane corrected]
  S --> T[ice_score_*.csv, ice_score.png]
```

## Commands
All via SLURM from the repo root (`source ~/env.sh; conda activate roman-mast-tools`):
- `sbatch _runs/zane_cmp.sh` (job 43412; `-p mem-lg -c 4 --mem=120G -t 01:00:00`) runs
  `python -I notebooks/ice_public/compare_zane_phot.py .../zane_photometry/compare`.
- `sbatch _runs/zane_ice.sh` (job 43429; `-p cpu-lg -c 1 --mem=16G -t 00:20:00`) runs
  `python -I notebooks/ice_public/zane_ice_score.py .../zane_photometry/compare`.
Outputs in `s3-nexus/01043/analysis/zane_photometry/compare/`.

## How the two photometries differ
Our side = `flux_aper_dumo` (3.75 px aperture on data + dumo), pass-mean (inverse-variance over the
pass's exposures), AB mag from uJy. **Two runs**: `compare/` (first, all exposures, no COG) and
**`compare_clean/`** (same cuts as the v3 trends: snapshot star list, EP3 F062 exposure 1 dropped,
roman-cog 10 px factor; `compare_zane_phot.py OUT clean`, job 43433 `-p mem-lg -c 4 --mem=120G -t 01:00:00`,
scoring job 43434 `-p cpu-lg -c 1 --mem=16G`). The drop is essential: it removed the F062 disagreement.
- Absolute (clean, mag < 21, err < 0.02): Zane 7 mmag brighter than our aperture-dumo mags (median),
  rms of the difference 14 mmag (PSF-dumo 6 / 17 mmag).
- Changes vs EP3 P1, Zane minus ours, % (clean; `change_compare_by_filter_pass.csv`): within 0.1 %
  for every filter and pass except F213 at EP3 P5 and later (-0.13 to -0.30 %, Zane has the more negative change
  ) and F087/F106 at about -0.05 to -0.12 %. SCA scatter of the difference
  0.03-0.08 % through EP3 P4, 0.06-0.28 % at P5-EP4 P1 (F213 worst). F062: -0.09 to 0.00 %,
  was 0.2-1 % (3.5 % at EP3 P6) before the drop, so Zane's pass F062 does not contain the bad first
  exposure either.
- Star-level scatter of the difference 0.07-0.23 % (0.16-0.19 % at F062), larger at F184/F213.
- EP4 P2-P4 columns of that table (SCA scatter 1.2-1.3 %) compare against EP3 P1 on a different
  pointing, so few stars share an SCA: use the segment-aware scoring below instead.

## v3 ice correction applied to Zane's photometry
Zane corrected mag = `mag_obs` + (our v3 - our raw pass-mean mag) = + 2.5 log10(factor). Segments:
EP3 P1 -> EP4 P1 (reference EP3 P1); EP4 P2-P4 referenced to EP4 P2, linked by the per filter x
SCA change at EP4 P1 (back to back, same ice). Table = `ice_score_summary.csv`
(over the 9 later passes; bias = field median of SCA medians, targets 0.2 % bias / 0.5 % SCA rms):

| filter | raw bias max (Zane) | v3 bias max (Zane) | v3 bias max (ours) | v3 SCA rms (Zane / ours) |
|---|---|---|---|---|
| F062 | 2.35 | 0.73 | 0.63 | 0.91 / 0.92 |
| F087 | 4.90 | 0.30 | 0.25 | 0.18 / 0.15 |
| F106 | 1.19 | 0.23 | 0.28 | 0.13 / 0.09 |
| F129 | 4.09 | 0.09 | 0.09 | 0.12 / 0.11 |
| F146 | 0.91 | 0.16 | 0.16 | 0.14 / 0.11 |
| F158 | 2.20 | 0.19 | 0.17 | 0.13 / 0.10 |
| F184 | 2.13 | 0.05 | 0.07 | 0.20 / 0.16 |
| F213 | 2.90 | 0.81 | 0.51 | 0.34 / 0.27 |

(table is from `compare_clean/ice_score_summary.csv`; Zane's raw column is unchanged by the cuts' COG.)

- v3 removes 80-99 % of the largest ice signal on Zane's photometry at F087-F184 (max bias 0.05-0.31 %);
  residual bias is under the 0.2 % target for F129, F146, F158, F184 and slightly above for F087, F106; SCA rms 0.12-0.20 % (target 0.5 %).
- F062 (0.6-0.7 % bias, 0.9 % SCA rms, fails the 0.5 % target) and F213 (0.5-0.8 % bias) are the weak
  bands on both photometries. F213 is better on ours (0.51 vs 0.81 %): Zane's F213 lacks the COG-type
  PSF-change correction, matching the -0.2 to -0.3 % Zane-minus-ours difference at P5+.
- Zane's raw changes track ours so closely that the correction performs the same on both:
  the residuals are the ice model, not the aperture/PSF choice.
- Star-level scatter (`star_rms`) is 0.3-0.6 % (F062 1.6 %), set by the photometric errors.

## Caveats / next
- The factors are OUR per-pass factors (SED from our BOSZ fits, position from our catalog), applied to
  Zane's stars; not an independent evaluation of the SED choice.
- Zane's photometry has no aperture-ratio (PSF change) correction; ours does. Applying roman-cog
  to Zane's stars is not possible (no per-exposure info), so remaining F213/F184 differences at EP3 P5+ are expected.
- Not done: Paterson factors on Zane's photometry (same recipe with
  `icecorr_paterson_qe_noS0_p7_factor`).
