# Ice corrections: extinction in the SEDs, PS1 subset, Pickles as default, zp correction (2026-11-06)

Question (collaborator): include extinction when fitting the star SEDs?

## What exists already

- The roman-seds SEDs used by `roman-ice-public factors` are *observed* (Gaia XP / PS1 / 2MASS /
  Roman mags), so they already carry the reddening; no extinction term is needed for them.
- Of the 49,480 ice stars (`analysis/ice_public/snapshot/stars.csv`), the optical part of the SED
  comes from: Roman mags only (log-linear between pivots) 41,008; PS1 8,445; XP 22; none 5 (median
  SED). Near-IR: Roman 49,424, 2MASS 37. Every star is used in the trends (no SED cut).
- The extinction fit was already done on 2026-11-02: `notebooks/ice_public/fit_seds.py`, Pickles (131)
  x CCM89 A_V 0-2 (R_V 3.1), on Roman (ice-corrected means) + PS1 + Gaia + 2MASS, job 39111 ->
  `analysis/ice_public/seds_pickles/`. Median n_bands = 8 (Roman only for most stars).
  Scorecard: Pickles vs pivot <= 0.1 % in every band; F062 residual mostly common to every Teff
  bin, A_V bins differ <= 0.6 % (`notebooks/ice_public_model_framework.md`, 2026-11-02 entries).

## Done today

1. **Sample-SED plot** `notebooks/ice_public/plot_sed_samples.py` (any number of SED npz files,
   Roman points overplotted; rows: Roman-only optical, PS1, A_V >= 1; `--zp-dmag` shows the
   zp-corrected Roman points filled and the raw ones hollow). Now made by every Pickles fit in
   `submit_pipeline.sh` (`sed_samples.png`). The old `sed_fit_examples.png` only showed
   n_bands >= 10 stars, i.e. never the 83 % with Roman-only optical SEDs.
2. **Zeropoint correction** (user): `fit_seds.py --zp-correction calib/wfi_zp_correction_2026-11-06.ecsv`
   adds the per filter x SCA `dmag` to the Roman mags before the fit, per star the median over the
   SCAs of its detections (from the factors table's `sca`; needs `--factors`); per-star values in
   `roman_zp_dmag.csv`. Why only here: a constant per filter x SCA offset cancels in every trend
   `pct` (each star vs itself, same SCA), but the SED colours come from catalogue means that carry
   the SCA steps (F087 SCA 1 +0.29 mag, F062 SCA 17 -0.19 mag). The fit's own per-band zp
   self-calibration removes only the common per-filter part.
   Caveat: the table is valid for its listed CRDS flats; the roman-phot outputs don't record the
   flat, so not checked for 1043 (the table was measured on 2026-10 data, same period).
3. **Pickles default**: `submit_pipeline.sh` (`SED_KIND=pickles`, `SEDTAG=pickleszp`, newest
   `calib/wfi_zp_correction_*.ecsv` or `ZP_TABLE=`): roman-seds -> v3 bootstrap factors (pivot
   SEDs, only to ice-correct the means) -> fit_seds + sample plot -> releases. `submit_qe.sh`
   default `SEDS=snapshot/seds_pickleszp/01043_seds.npz`, `SEDTAG=pickleszp`, `AFTER=JOB`.
   `SED_KIND=pivot SEDTAG=` / `SEDS=... SEDTAG=` give the old behaviour; old run names untouched.
4. **Runs** (2026-11-06):
   - zp-corrected Pickles fit, job 41363 -> `snapshot/seds_pickleszp/` (bootstrap = v3qe_noS0 factors);
     then `AFTER=41363 QE_SPECS="noS0:" submit_qe.sh`: factors 41364 -> merge 41365 -> apply 41366
     (`icecorr_v3pickleszpqe_noS0_factor`) -> trends 41367-41370 `trends/R1_v3pickleszpqe_noS0_*`
     -> score 41371 (`score/`).
   - PS1 subset test `notebooks/ice_public/submit_ps1_subset.sh` -> `analysis/ice_public/sed_checks/`:
     8,467 PS1/XP stars (`stars_ps1.csv`); trends with 3 colour groups for raw / v3qe_noS0 pivot /
     v3picklesqe_noS0 / v3pickleszpqe_noS0, all vs ps1 stars (41356-41361 + 2 after 41366) ->
     score 41374 (`sed_checks/score/`).

## Results

Scorecards: `sed_checks/score/` (subset runs, aper_dumo, segments auto, 3 colour groups) and
`score/scorecard_summary.csv` (all runs). Numbers = field bias rms / median SCA rms (%).

| filter | raw all | pivot all | pivot PS1 | Pickles all | Pickles PS1 | Pickles+zp all | Pickles+zp PS1 |
|---|---|---|---|---|---|---|---|
| F062 | 1.10 / 0.89 | 0.32 / 0.89 | 0.30 / 0.84 | 0.42 / 0.94 | 0.33 / 0.86 | 0.41 / 0.96 | 0.32 / 0.84 |
| F087 | 2.52 / 1.35 | 0.13 / 0.17 | 0.17 / 0.21 | 0.12 / 0.17 | 0.14 / 0.19 | 0.12 / 0.18 | 0.14 / 0.19 |
| F106-F184 | | within 0.03 of each other in every column | | | | | |
| F213 | 1.36 / 0.81 | 0.58 / 0.66 | 0.57 / 0.65 | 0.59 / 0.66 | 0.57 / 0.66 | 0.59 / 0.66 | 0.58 / 0.66 |

F062 colour slope (field, mmag of change per mag of F062 - F213; `*_color_slope.csv`):

| epoch | raw all | pivot all | pivot PS1 | Pickles all | Pickles PS1 | Pickles+zp all | Pickles+zp PS1 |
|---|---|---|---|---|---|---|---|
| EP3 P4 | -4.4 | -6.8 | -5.0 | -5.6 | -5.2 | -6.0 | -5.7 |
| EP3 P5 | -2.6 | -8.1 | -5.2 | -5.7 | -4.9 | -6.2 | -5.4 |
| EP4 P1 | +5.2 | +1.7 | +2.5 | +3.0 | +3.5 | +2.8 | +3.3 |
| EP4 P5 | -3.1 | -7.1 | -3.9 | -4.7 | -3.7 | -5.4 | -4.0 |

Reading:
- SED choice moves the scorecard by <= 0.1 % (F062 field bias 0.32 pivot vs 0.42 Pickles); the
  PS1-only stars score the same as all stars.
- The F062 colour term is where SEDs show: for all stars pivot has the largest slope
  (-8.1 mmag/mag at EP3 P5); Pickles cuts it to -5.7. On the PS1 stars the pivot slope is
  already -5.2 (real optical photometry), about what Pickles gives for everyone: the pivot
  SEDs of the Roman-only stars add part of the colour term, Pickles removes it.
- The 2026-11-06 zp correction does not help: scorecard within 0.02 %, colour slope 0.3-0.7
  mmag/mag worse. Expected for the trend (cancels), and the SED colours barely move after the
  fit's own per-band zp self-calibration (pass-4 zp steps all <= 1 mmag with it, vs up to
  24 mmag in PS1/Gaia without). Better SED fits though: median chi2r 1.73 -> 1.63, good fits
  34,559 -> 34,859; in the sample plot the corrected Roman points match PS1 where the raw ones
  were 0.1-0.2 mag off.
- Remaining F062 colour term (~ -5 mmag/mag, sign flipping with epoch) is the 645-794 nm phase
  issue already documented, not SEDs.

Next: model-atmosphere SEDs with the line-of-sight extinction, notes/ice_model_seds_plan_2026-11-06.md.

## Which SCAs are worse? (2026-11-06)

`notebooks/ice_public/plot_sca_resid.py` -> `analysis/ice_public/sed_checks/sca/sca_resid.{png,csv}`: per
filter x SCA, rms over epochs of (SCA change - field change), v3 + QE noS0, aper_dumo, segments auto.

- **SEDs don't change the SCA picture**: pivot / Pickles / Pickles + zp agree to <= 0.07 % in every cell.
- **F062 is the outlier band, and a few SCAs carry it**: SCA 2 (2.0 %), 1 (1.75), 14 (1.16), 13, 10, 16
  (~1.0); 5, 7, 8, 11 are 0.3-0.5 %. Same with EE. So the F062 per-SCA rms (0.9 % median) is mostly
  six SCAs: the release's F062 response on those SCAs, not star SEDs.
- **SCA 6**: 0.22-0.33 % in F087-F213 without EE, 0.07-0.12 with `--ee-correct` (F087 excepted: 0.67
  with EE): the PSF change from EP3 P5 (notes/ice_public_sca_scatter_2026-11-02.md), not ice.
- **F213**: SCAs 13, 14, 16 (0.53-0.59 %) and 3, 4, 12 (~0.38), only partly helped by EE.
- **EE correction hurts SCA 16** (F158 0.20 -> 0.47, F184 0.23 -> 0.44, F106 0.13 -> 0.25) and SCA 8
  (F184 0.12 -> 0.27, F213 0.26 -> 0.40): the per-SCA EE estimate is noisy there.
- Raw: the uncorrected ice is largest on SCAs 18, 6, 1, 16 (0.5-0.7 % median over filters).
