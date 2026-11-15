# v3 ice correction: all-star scorecard and public money plots — 2026-11-11

Decision (user, 2026-11-11): ship **v3** (car-190) as the public ice model and report its performance honestly
on **all stars** (no curated subsets). CAR-201 is kept for comparison only
([paterson_code_vs_recipe_2026-11-11.md](paterson_code_vs_recipe_2026-11-11.md)).

## What "fair" means here: one number per kind of user

| user | metric | centring | hides |
|---|---|---|---|
| light curve (relative photometry) | scatter about the star's own mean over **all** its epochs, **not split at the roll** | per star, whole light curve | a constant per star (irrelevant to them) |
| drift / long baseline | change since the star's first visit **at the same detector position** | none | the first visit's own error |
| catalog / single epoch | field bias (median over all stars) + the above | none | the absolute ice level common to all epochs (needs an external anchor; not measured here) |

Not used for the headline: centring per roll group (removes the roll step and the decon-3 grey, which the
recipe does not correct) and our own `--segments auto` stitching (same effect). The stitched numbers are
kept in the CSV, labelled, for comparison with earlier notes.

## Data and method

- Input: `money/v3boszqe_noS0_p7_aper_dumo_cog10/sca_epoch/star_changes_cog.parquet`: 49,042 stars, every
  detection of the 1043 snapshot, aper_dumo × COG10, v3 factors, epoch means per star × filter × SCA.
- **Calibrated fluxes.** The catalog CSV fluxes do not include the WFI flux-scale correction
  (`calib/wfi_zp_correction_2026-11-06.ecsv`, 0.05–0.3 mag per filter × SCA; roman-phot applies it to
  magnitudes only). Without it, a star that the roll moves to another SCA jumps by ~9 % rms (first run, job 44114:
  cross-roll scatter 11.7 % on different SCAs; 1.7 % once a per-SCA-pair offset was removed). A user applies
  that correction, so the scorecard does: flux × k(filter, SCA), k = 10^(−0.4 dmag).  
- Model range: v3 last epoch 2026-10-29T15:03 UTC. EP4 P3–P7 (23 % of rows) are **extrapolated**.
- Robust std = 1.4826 × MAD. "Bright" = catalog mag < 19.5.

```mermaid
flowchart LR
  C[star_changes_cog.parquet<br/>fc, fr per star x filter x SCA x epoch] --> K[x k filter,SCA<br/>wfi_zp_correction_2026-11-06]
  K --> U[since first visit<br/>fc / fc EP3 P1, any SCA]
  K --> L[light-curve centred<br/>ln fc - star mean, all epochs]
  C --> S[stitched corr_pct<br/>for comparison]
  U & L & S --> M[per filter x epoch:<br/>field bias, SCA rms, star rstd all / bright]
  M --> CSV[scorecard_by_epoch.csv<br/>scorecard_summary.csv]
  U & L --> P[public_1_time, public_2_by_mag,<br/>public_3_focalplane]
```

## Commands

```bash
cd ~/roman-mast-tools; source ~/env.sh
sbatch slurm/v3_public_scorecard.sbatch     # jobs 44114 (no zp), 44115-44116 (bands), 44130 (catalog SNR, no effect),
                                            # 44132-44133 (per-detection SNR, error bars: final); ~3 min each
#   --partition=cpun-2xlg --cpus-per-task=1 --mem=8G --time=01:00:00
#   python -I notebooks/ice_public/public_scorecard.py \
#     --changes $R/money/v3boszqe_noS0_p7_aper_dumo_cog10/sca_epoch/star_changes_cog.parquet \
#     --segments $T/01043_aper_dumo_segments.csv --repeat-mag $T/01043_aper_dumo_repeat_mag.csv \
#     --catalog s3-nexus/01043/catalog_ice/01043_catalog.csv --model-last-utc 2026-10-29T15:03:00 \
#     --zp-table calib/wfi_zp_correction_2026-11-06.ecsv --label v3 --out-dir $R/money/v3_public_scorecard
#   R=s3-nexus/01043/analysis/ice_public, T=$R/trends/R1_v3boszqe_noS0_p7_aper_dumo_cog10_auto
```

## Headline numbers (all 49,042 stars, inside the model range), %

SNR > 100 per detection (in `scorecard_summary.csv`, sample column): light-curve scatter, median over epochs:
F062 1.58, F087 0.96, F106 0.92, F129 0.82, F146 0.71, F158 0.77, F184 0.83, F213 0.83 % (raw 0.77–1.17 %).

| filter | field bias, raw → v3 (max over epochs, since first visit) | light-curve scatter, bright stars, raw → v3 | light-curve scatter, all stars, v3 | worst SCA median (roll removed) |
|---|---|---|---|---|
| F062 | 2.75 → **0.81** | 1.06 → 1.52 | 2.47 | 0.6–3.9 |
| F087 | 4.74 → 0.66 | 1.05 → 0.87 | 1.67 | 0.1–0.5 |
| F106 | 1.03 → 0.31 | 0.88 → 0.80 | 1.41 | 0.2–0.4 |
| F129 | 4.06 → 0.20 | 0.81 → 0.70 | 1.22 | 0.1–0.4 |
| F146 | 1.19 → 0.18 | 0.61 → 0.51 | 0.90 | 0.1–0.4 |
| F158 | 2.13 → 0.35 | 0.79 → 0.66 | 1.17 | 0.1–0.4 |
| F184 | 2.18 → 0.11 | 0.86 → 0.81 | 1.40 | 0.1–0.5 |
| F213 | 3.13 → 0.46 | 0.80 → 0.81 | 1.60 | 0.1–1.0 |

(Median over epochs for the scatter columns; `scorecard_summary.csv` has every combination.)

### 1. What the correction does over time (SNR > 100 per detection)

![time](figures/v3_public_scorecard_2026-11-11/public_1_time.png)

Plotted with error bars (16–84 % of stars) instead of shaded bands, plus the median per SCA as small dots.

**Sample: SNR > 100 per detection** (32,393 of 49,042 stars, 36 % of rows). Per-detection SNR = catalog
flux / flux_err / √nobs. The catalog SNR combines ~30 detections, so a cut on it kept 98 % of rows and did
nothing (job 44130). The cut is declared in advance, does not depend on the model, and a user can reproduce it.
It is not a curated list. Plot 2 and the "all stars" rows of the CSV keep every star.

- The ice trend (grey, 2–5 %) is removed to within ±0.5 % in F087–F213. F062 still dips to −0.6 % at EP4 P1.
- Each star is compared with itself **at the same detector position** (same pointing). EP4 P1 → P2 is re-joined per SCA.

**Correction (later the same day): the "roll step" is flux calibration, not ice, and not a user issue.**
EP4 P1 and EP4 P2 are **1 hour apart** (MJD 61331.361 / 61331.403), with no decon in between (decon 3 is at day 38.8,
~2.5 days later). So the ice is identical; only the pointing changes. An earlier version of this note compared
EP4 P2 with EP3 P1, which mixed 20 days of ice with the change of position, and called it a "per-detector step". That was wrong.
Clean test, the same star at EP4 P1 vs EP4 P2, SNR > 100 per detection, calibrated fluxes (×k), robust %:

| filter | raw rstd | v3 rstd | per-SCA-pair offset rms (raw / v3) | after one offset per SCA pair (raw / v3) |
|---|---|---|---|---|
| F062 | 3.20 | 3.23 | 3.51 / 3.59 | 1.18 / 1.78 |
| F087 | 2.27 | 2.98 | 4.89 / 5.85 | 0.91 / 0.91 |
| F106 | 2.57 | 2.83 | 5.89 / 5.89 | 0.89 / 0.87 |
| F129 | 2.19 | 2.49 | 5.98 / 5.85 | 0.88 / 0.88 |
| F146 | 2.14 | 2.27 | 5.88 / 5.96 | 0.86 / 0.86 |
| F158 | 2.25 | 2.29 | 6.33 / 6.64 | 0.89 / 0.87 |
| F184 | 2.47 | 2.30 | 6.74 / 6.83 | 0.97 / 1.01 |
| F213 | 2.04 | 2.05 | 7.13 / 7.07 | 0.96 / 1.28 |

- Raw ≈ v3: a star landing elsewhere on the focal plane changes by 2–3 % whether or not the ice is corrected.
  This is flats / zeropoints across detector positions. 1043 shows it only because it re-pointed.
- The WFI flux-scale table halves the SCA-to-SCA offsets (12.4 → 6.8 % pair rms, different SCAs, raw), but ~7 % remain.
  This is an **open flux-calibration issue** (flats / photom for these aper_dumo fluxes), for the calibration notes, not the ice model.
- Hence re-joining per SCA at a re-pointing is legitimate for scoring the ice model: it removes calibration only. The ice
  scorecard measures changes in time at a fixed detector position, which is what any user's ice error is.
  (CAR-201's post-roll zeropoints absorbed the same calibration offsets.)
- The "across pointings" rows in `scorecard_summary.csv` are kept as a calibration test, labelled as such.

### 2. How well, by brightness (light-curve centring, no roll split)

![by mag](figures/v3_public_scorecard_2026-11-11/public_2_by_mag.png)

- Bright-star systematic floor with v3: **0.5–0.9 %** (F087–F213), 1.5 % in F062. Raw: 1–3 %.
- F062: corrected is **not** better than raw for bright stars (1.5 vs 1.1 %): v3's F062 adds scatter.
- The dashed line is the noise of one detection × √2, an **upper bound** (each epoch point averages several
  exposures), so faint stars sit below it. A proper per-epoch noise model is a follow-up.

### 3. Where it is weakest

![focal plane](figures/v3_public_scorecard_2026-11-11/public_3_focalplane.png)

F062 everywhere (worst on SCAs 1, 2, 13, 14, 16: 2–4 %); F213 on SCAs 1, 4, 8, 10, 12, 18 (0.8–1.0 %).

## What to tell users (draft caveats)

- Inside the model range, v3 removes the ice trend to ≤ 0.5 % field bias in F087–F213, with a bright-star floor of 0.5–0.9 %.
- F062: field bias up to 0.8 %, and it adds per-star scatter. Use a wider error, or don't use F062 for < 2 % work.
- Epochs after 2026-10-29 are extrapolated; their bias is similar here (≤ 0.4 %), but this is not guaranteed.
- Apply the WFI flux-scale correction (per filter × SCA) to the fluxes as well as the magnitudes.
  Otherwise light curves that span detectors are off by ~9 %.
- The absolute ice level common to all epochs is not tested by any repeat-visit metric. It needs an external anchor (calibration stars / clean-detector zeropoint).

## Follow-ups

- Per-epoch noise model (number of exposures per star × epoch) so the noise curve in plot 2 is exact.
- Absolute anchor for single-epoch users. Which zeropoint convention goes with the corrected fluxes?
- Flux calibration: ~7 % SCA-to-SCA offsets remain after the WFI flux-scale table for aper_dumo fluxes. Investigate with the calibration work (roman-lflat, zp table), separately from ice.
- F062: the blue-only hybrid (CAR-201 r below ~900 nm, pinned at 853 nm), scored with this same scorecard.
