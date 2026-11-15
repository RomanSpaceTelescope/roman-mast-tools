# Why applying the Paterson (CAR-201) recipe does not reproduce their results — 2026-11-11

Question: their code is now at `/mnt/roman-s3-romcom/rges-pit/ice_model/zane_gaussian_reproduction_code/`.
How does it use its products, and why does `paterson_factors.py --recipe car201`
([car201_recipe_correction_2026-11-10.md](car201_recipe_correction_2026-11-10.md)) not give their results?

This was all read-only: source code, `INPUTS.json`, `reference_results/`, and the bundle `metadata_json`.
Nothing was run on SLURM. The only computation was a ~1 s pandas summary of our existing per-SCA tables.

## 1. What their code does

Main file: `fit_car201_zane_star_reflectance_modulation.py` (class `RealPhotometryFit`,
`make_real_fit_residual`, `fit_actual_photometry`, `main`).

```mermaid
flowchart TD
  P[Zane photometry<br/>11 passes, Sep 28 - Oct 31] --> Q[cuts: drop any star with a saturated row,<br/>DO_NOT_USE, repeat outliers, >= 2 visits]
  S[BT-Settl SED posteriors] --> W
  A[ONE effective area<br/>SCA05 v8, 5 nm grid] --> W[weight W = SED x A]
  O[per-tile optical states<br/>20261020 caches: r_TMM, transfer matrix,<br/>substrate admittance, ice index<br/><b>not shipped</b>] --> F
  D[per-tile 20261106 d t<br/>at the MEDIAN MJD of each filter x pass] --> F
  F[exact TMM: r_TMM x exp a+i phi B<br/>P_mod d / P_unmod clean] --> L[log rate per star x filter x pass<br/><b>minus pass 1</b>]
  W --> L
  L --> R[residual = obs - pred<br/><b>minus per-star weighted mean</b>]
  Z[<b>free post-roll zeropoint<br/>per filter, +/-0.25 in ln flux</b>] --> R
  R --> M[least squares + MaxEnt 1000 + phase smoothness 100<br/>bounds a +/-0.3, phi +/-1]
  M --> OUT[a_j, phi_j, roll zeropoints, chi2]
```

Key lines:

- Prediction: `return log_response - log_response[:, :, :1]` — only the change since the first pass.
- Residual: `raw = raw - np.sum(weights * raw) / np.sum(weights)` — one free constant per star × filter.
- One `zpt` per filter for EP4 passes 2–5 (`ep3v2_ep4`: `zero_point_group_ids (0,…,0,1,1,1,1)`).
- Thickness: one d per tile × filter × pass, at the median MJD of that filter in that pass.
- Normalisation: `substrate_power / clean_substrate_power_by_tile`, where the clean power is the *unmodulated*
  TMM. This is the same P_mod(d)/P_unmod(0) as our `--recipe car201`, so that part we did copy correctly.

## 2. Why applying the recipe cannot reproduce it

| # | reason | evidence | how much it matters |
|---|---|---|---|
| 1 | **Their "result" is the fit quality of a joint fit, not a correction scored afterwards.** Only within-window changes since pass 1, with per-star constants and post-roll zeropoints free, are tested | code above; reduced χ² ≈ 79 on WFI01 (`reference_results/WFI01/…summary.json`); README: "compare predicted changes rather than treating those offsets as measured" | fundamental: there is no number of theirs that our scorecard should reproduce |
| 2 | **The current bundle is not the fit in this code package.** The bundle was replaced on **2026-11-10 21:03 UTC**: now `amber-student-t-support-aligned` (Amber's photometry, Student-t ν = 4, per-SCA effective area, 9 modes incl. free blue/red endpoints, bound ±0.6). The package reproduces the **Gaussian** Zane fit (7 modes, ±0.3). Our car201 factors were made at 04:29 UTC the same day, from the *old* (Gaussian) bundle | `metadata_json.modulation_fit_family`, `generated_utc 2026-11-10T20:43:50`, file mtime; `MANIFEST.txt` source `…_amber_support_aligned_endpoints.npz`; our `factors.json` mtime | coefficients differ between the two fits, sometimes in sign: WFI01 red gap +0.30 (bundle) vs −0.30 (Gaussian), both at a bound; WFI01 1039–1270 nm −0.13 vs +0.003. The Student-t fitter is not in the package |
| 3 | **The modulation is conditioned on post-roll zeropoints that are not shipped** (`roll_zeropoints_embedded: False`) | Gaussian fit: WFI07 ±150–270 mmag, WFI16 ±130–270 mmag. Current bundle: all 8 roll zeropoints pinned at the bound on WFI07, 08, 09, 16, 17, 18 (no star bridges the roll) | small for *our* scoring, because `--segments auto` stitches across the roll, which does the same job. Per-SCA check below: the pinned SCAs are not worse |
| 4 | **The static part is weakly constrained.** C_mod/C_unmod and the pass-1 level cancel for every star that stays in one tile; only stars that move between tiles see them (289 of 574 on WFI01) | residual formula | our 11-10 ablation found the score is driven by exactly this normalisation |
| 5 | **Time window.** Their fit covers 11 passes, Sep 28 – Oct 31. We score through EP4 P7: 15 % of detections fall after the bundle's last epoch (2026-11-05), where d is extrapolated. The third decon (day 38.8 = Oct 21) falls between EP4 P1 and P2, at the roll, so their post-roll zeropoint absorbs the decon-3 grey as well | bundle `third_decon_day`, pass list | affects EP4 P6/P7 directly |
| 6 | **Different inputs.** Photometry (Zane/Amber catalogs vs our aper_dumo + COG10); stars (574 on WFI01, all saturated stars dropped, vs our ~49k snapshot); SEDs (BT-Settl posteriors vs BOSZ fits); effective area (SCA05 v8 in the Gaussian code, per-SCA v8 for the current bundle, **embedded WFI01 stpsf in our recipe**); time sampling (median MJD per pass vs per exposure) | `INPUTS.json`, `modulation_fit_sources`, `group_factors_car201` | each is a few 0.1 %; the coefficients are regularisation- and bound-dominated (red gap at −0.3 on 17/18 SCAs, red endpoint at −0.6), so they do not carry over to other photometry |
| 7 | Not a reason: the rank-16 compression of the bundle | `response_svd_max_abs_error_by_detector` ≤ 1.5 × 10⁻⁴; the inversion in [r_complex_paterson_vs_v3_2026-11-11.md](r_complex_paterson_vs_v3_2026-11-11.md) fits it at 2 × 10⁻⁴ | negligible |

### Per-SCA check of reason 3 (existing tables, no new run)

Mean |field-median change| over EP4 P3–P7, %, from `money/*/sca_epoch/sca_epoch_corrected.csv`:

| filter | their recipe, 6 pinned SCAs | their recipe, other 12 | v3 pinned | v3 others |
|---|---|---|---|---|
| F062 | 0.40 | 0.39 | 0.56 | 1.16 |
| F087 | 0.54 | 0.75 | 0.08 | 0.14 |
| F158 | 0.18 | 0.26 | 0.20 | 0.19 |
| F184 | 0.18 | 0.33 | 0.14 | 0.15 |
| F213 | 0.35 | 0.42 | 0.37 | 0.27 |

The pinned SCAs are not worse, so missing roll zeropoints do not explain our scorecard.

## 3. Bottom line

- Applying their a_j, φ_j as a correction can at best reproduce the in-window, per-star-relative changes their
  fit was built for. Their likelihood never constrained the cross-roll level, the static tile-to-tile part, or epochs after Oct 31.
- An exact replication needs three things: the per-tile optical states, the current (Student-t) fitter, and Amber's photometry. None of these are in the package.
  With the package as shipped, the best possible is to rerun the **Gaussian** fit (that is what
  [stellar_modfit_2026-11-10.md](stellar_modfit_2026-11-10.md) did, with v3 r substituted for r_TMM).
- **Caveat on earlier notes**: the 11-10 scorecard ("bundle, their recipe") used the old Gaussian bundle. The complex-r
  plots of [r_complex_paterson_vs_v3_2026-11-11.md](r_complex_paterson_vs_v3_2026-11-11.md) used the new Student-t
  bundle. They are not the same model.

## Follow-ups (not done)

- Rerun `paterson_factors.py --recipe car201` + trend + score on the current bundle (jobs as in the 11-10 note).
- Switch our recipe's throughput from embedded WFI01 stpsf to per-SCA `Roman_effarea_v8_SCAnn`, which is what the current bundle fit used.
- Score both bundles only on their window (EP3 P1 – EP4 P5), per-star relative to EP3 P1, with a free post-roll offset. That is like-for-like with their χ².

## 4. Why their published per-detector plot is tighter than ours with their recipe

Read from `plot_high_cadence_photometry_model` and the pass-summary block in `main`, and from the
bundle doc (`WFI_MODULATED_WAVELENGTH_RESPONSE_BUNDLE.md` lines 99–104).

1. **The plot comes from the fitter, not from the bundle, and their forward models differ.** The fitter
   (`mock_fit….clean_stack_boundary`) uses **s-polarised admittances only**, with the ice phase at normal incidence
   (`2π n d / λ`). The bundle propagates s **and** p. Their own doc: the bundle agrees with direct TMM to < 0.005 mmag,
   but "differed from the saved photometry-fit predictions by about 1.6–9.8 mmag RMS ... the photometry-fit residual
   plots must not be presented as validation of identical residual performance when applying the exported bundle."
   So a_j, φ_j are optimal for the s-only model; pushed through the bundle they give a different prediction.
2. **In-sample.** It shows the same 574 stars (WFI01) and the same rows the fit minimised. "These are in-sample
   diagnostics, not held-out predictive validation."
3. **Display convention.** `group_centered_magnitude_series` subtracts each star's weighted mean **within each roll
   group**. The points are *uncorrected* observed medians; the model is a line of its median. A drift relative to the
   first pass becomes an excursion about the group mean, roughly half as large, and the medians are forced to average to ~0.
   The post-roll group (EP4 P2–P5) is centred separately, so the roll step and the third-decon grey
   (day 38.8, between EP4 P1 and P2) both disappear.
4. **Sample and window.** Unsaturated stars only, repeat outliers > max(0.25 mag, 4σ) removed, valid EP3 P1 required.
   Sep 28 – Oct 31 only.
5. The current bundle is yet another fit (Amber Student-t, section 2), so it does not match even the Gaussian plot.

Items 1 and 3 are the testable ones. Item 3 is cheap: replot our corrected trend with their convention.

## 5. Test: our corrected data redrawn with their display convention (job 44113)

`sbatch slurm/their_convention.sbatch` (`-p cpun-2xlg -c 1 --mem=8G -t 01:00:00`, ~3 min) runs
`notebooks/ice_public/plot_their_convention.py` on the existing per-star tables
`money/{v3boszqe_noS0_p7,paterson_car201recipe_p7}_aper_dumo_cog10/sca_epoch/star_changes_cog.parquet`.
Our segments are exactly their roll groups (seg 1 = EP3 P1–EP4 P1, seg 2 = EP4 P2 on); window cut to EP3 P1–EP4 P5;
"their convention" = subtract each star's mean ln flux over its roll group (unweighted; ≥ 2 passes).
Samples: all ~49k stars, or their fit stars (`car201_modulation_fit_stars.csv`, matched by Gaia id + detector).

```mermaid
flowchart LR
  C[star_changes_cog.parquet<br/>fc, fc_ref per star x epoch] --> L[ln flux per star x filter x SCA x segment]
  L --> O[ours: minus first pass of segment]
  L --> T[theirs: minus mean over roll group]
  S[their star list] --> O & T
  O & T --> Q[SCA medians, p16/p84] --> P[plots + convention_stats.csv]
```

Their recipe on the old (Gaussian) bundle, **their fit stars**, %:

| filter | max \|SCA median\| ours → theirs conv. | field bias ours → theirs | star half-spread (all stars → their stars, their conv.) |
|---|---|---|---|
| F062 | 0.92 → 0.66 | 0.50 → 0.34 | 1.84 → 0.50 |
| F087 | 0.93 → 0.54 | 0.66 → 0.34 | 1.20 → 0.36 |
| F158 | 1.26 → 0.69 | 0.65 → 0.41 | 0.75 → 0.29 |
| F184 | 1.49 → 1.06 | 0.83 → 0.58 | 1.04 → 0.38 |
| F213 | 1.74 → 1.18 | 0.97 → 0.69 | 1.34 → 0.46 |

![their convention, their stars](figures/their_convention_2026-11-11/conv_theirs_car201.png)

- The display convention alone shrinks the SCA excursions by ~30–45 %. Their star list shrinks the star-to-star bars ~3×.
  Together they explain most of why their plot *looks* tighter.
- What is left: F158/F184/F213 still peak at +0.4…+0.7 % (SCAs up to ~1.1 %) at EP4 P1–P2, outside ±0.5 %.
  That is 4–7 mmag — inside their own stated bundle-vs-fitter gap (1.6–9.8 mmag RMS), so the remainder is the
  s-only fitter vs the s+p bundle (and the post-roll Z / decon-3 grey), not our photometry.
- v3, same convention and stars: F087–F213 within ±0.35 % field bias; F062 is v3's problem (EP4 P1 −0.8 %).
