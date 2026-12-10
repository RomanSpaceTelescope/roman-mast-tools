# DN/s → MJy/sr change with the new CRDS context: 1043 ice field, before vs after (2026-12-03)

**Question.** The DN/s → MJy/sr conversion seems to have changed a lot with the new CRDS context.
Compare an ice dataset processed before 11/15 with one processed after 11/29.

**Answer.**
- In the new L2s (romancal 1.2.0 / roman_0102), the same stars are **0.18–0.40 mag fainter** than in the
  old L2s (1.0.3 / roman_0077). Numbers are per filter, before our WFI zp correction.
- After our zp correction they are still **0.07–0.25 mag fainter** than in the old, corrected catalog.
- The photom PHOTMJSR change explains only **0.08–0.14 mag**, and that part is smooth over SCAs.
- The rest has strong **per-SCA structure** (SCA 1 and 15: +0.6 mag; SCA 17 and 18: about 0),
  so the flat files must also have changed their per-SCA level.
- The control (two old-calibration epochs 3 days apart) agrees to **±6 mmag**, so ice and the method are not the cause.
- **Do not trend the 11-30 epoch against earlier 1043 epochs.** The catalog mixes calibrations
  (this is the "EP5 unusable" seen in notes/ice_v4_scorecard_1043_2026-12-01.md).

## Data

Same field, same 33 pointings (9 visits × up to 4 dithers, 8 filters):

| pass | visits | date | romancal | CRDS | our zp correction |
|---|---|---|---|---|---|
| 003 | 0104305003001* | 2026-11-15 | 1.0.3 | roman_0077 | applied (`wfi_zp_correction_2026-11-06.ecsv`) |
| 004 | 0104305004001* | 2026-11-18 | 1.0.3 | roman_0077 | applied (control) |
| 005 | 0104305005001* | 2026-11-30 | 1.2.0 | roman_0102 | not applied (new-cal rule) |

These are the existing roman-phot outputs in `<root>/01043/exposures/`. Nothing was re-reduced.

## Method

```mermaid
flowchart TD
  A["CRDS getreferences(photom), WFI01..18<br/>contexts roman_0077 / 0102 / 0104"] --> B["PHOTMJSR per filter x SCA<br/>ratio new/old → predicted Δmag"]
  C["pass 003 point_sources.csv"] --> M
  D["pass 005 (or 004 control) same exposure label"] --> M["match RA/Dec < 0.1″, same SCA<br/>class=point, SNR>50, σ<0.02, no bright-star flag"]
  M --> E["median Δmag per exposure x SCA (psf and aper)"]
  E --> F["raw Δ = Δ + old zp dmag<br/>(undo our correction on pass 003)"]
  B --> G["money plot + predicted vs measured"]
  F --> G
```

A matched star's Δmag in a given SCA is the change in that SCA's total flux scale. That scale is
PHOTMJSR × flat level × anything else romancal does, so the star comparison measures everything at once.
The CRDS part separates out the photom-file part.

## Commands

```bash
cd ~/roman-mast-tools; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
OUT=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01043/analysis/crds_conv_2026-12-03
sbatch --parsable --partition=cpun-2xlg --output=$OUT/%x-%j.out --export=ALL,OUT=$OUT \
       scripts/crds_conv/run.sbatch          # job 73799 (crashed: bs_flag filter), rerun 73800
# run.sbatch: 4 CPUs, 32 GB, 1 h; runs scripts/crds_conv/compare_1043_conv.py $OUT
```

## Results

![money plot](figures/crds_conv1043/money_photmjsr_vs_stars.png)

*Left:* PHOTMJSR change (roman_0102 vs roman_0077; roman_0104 is identical). It is 7–12 % lower
(about 0.08–0.15 mag fainter) and smooth over SCAs.
*Right:* measured star change, new minus old, raw. Crosses = control pass 004 − 003 (about 0).

![predicted vs measured](figures/crds_conv1043/pred_vs_meas.png)

| filter | PHOTMJSR ratio | pred Δm | star Δm raw | star Δm vs our corrected old | SCA-to-SCA σ (raw / corr) | old zp dmag | control 004−003 |
|---|---|---|---|---|---|---|---|
| F062 | 0.930 | 0.079 | 0.227 | 0.152 | 0.17 / 0.08 | 0.070 | −0.004 |
| F087 | 0.910 | 0.102 | 0.314 | 0.231 | 0.16 / 0.08 | 0.091 | +0.006 |
| F106 | 0.901 | 0.113 | 0.176 | 0.069 | 0.15 / 0.07 | 0.108 | +0.003 |
| F129 | 0.877 | 0.142 | 0.398 | 0.248 | 0.16 / 0.08 | 0.152 | +0.003 |
| F146 | 0.888 | 0.129 | 0.330 | 0.210 | 0.15 / 0.07 | 0.123 | −0.002 |
| F158 | 0.883 | 0.136 | 0.353 | 0.212 | 0.14 / 0.07 | 0.140 | −0.006 |
| F184 | 0.876 | 0.144 | 0.261 | 0.113 | 0.16 / 0.08 | 0.148 | −0.003 |
| F213 | 0.881 | 0.138 | 0.185 | 0.069 | 0.17 / 0.08 | 0.118 | +0.004 |

Medians over SCAs. 50 000–93 000 matched stars per filter. Per-SCA values:
[matched_dmag_filter_sca.csv](figures/crds_conv1043/matched_dmag_filter_sca.csv),
[photmjsr_ratio.csv](figures/crds_conv1043/photmjsr_ratio.csv).

Checks:
- Aperture and PSF photometry give the same Δ (within 2 mmag). The change is in the L2 pixels, not in our PSF fit.
- roman-phot's own `zp_ab` (pixel area only) and `psf_flux_scale` are the same in both reductions (within 0.002).
- Sky: `bkg_level_mjysr` is about 6 % lower in pass 005, while zodipy predicts about 9 % more zodi.
  So bkg/zodi drops by about 13 %, the same sign as the stars but smaller.

## Interpretation and caveats

- The new flux scale goes the **same way** as our WD-based correction: old raw L2s were too bright.
  But it **overshoots** that correction by 0.07–0.25 mag, with a 0.07–0.08 mag SCA-to-SCA spread.
  If the WD correction was right, the new L2s are now too faint. Check the 1.2.0 data against WDs / Gaia.
- The per-SCA pattern is not in the photom files, so it must be in the new flats
  (e.g. WFI01 F062 flat_0303 → flat_0500). I did not download the flats to measure their levels.
- 15 days of ice is far smaller than this (control ±6 mmag over 3 days; v3 model a few mmag over 2 weeks).
