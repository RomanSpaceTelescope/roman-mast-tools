# Their (CAR-201) ice correction recipe on all our stars (2026-11-10)

Goal: understand the colleague's way to correct photometry for the ice
([methodology](../notebooks/ice_public/stellar_photometry_fit_methodology.md)) and compare it with ours
(`money/v3boszqe_noS0_p7_aper_dumo_cog10`). No fitting here: their published model is applied as a
fixed correction to every detection of the ~49k clean stars (`snapshot/stars.csv`), then put through
the same chain as v3 (the flow in [ice_public_flow.svg](../notebooks/ice_public/ice_public_flow.svg); only the orange
"public model" box changes). The fitting replication is a separate thread: notes/stellar_modfit_2026-11-10.md.

## Their recipe, in words

1. Each measurement sits on a 256 x 256 px tile (16 x 16 tiles per detector).
2. The tile has a fixed clean optical state (its own TMM AR-stack reflection r_clean) and a fixed
   ice thickness history d(t) (20261106 LED spline fits).
3. Their star fit changed r_clean by a detector-wide factor exp(Σ (a_j + iφ_j) B_j(λ)), with
   B_j = sin² bumps between LED wavelengths. The ice film goes on top of this modified surface.
4. Signal I = ∫ S_photon(λ) A_f(λ) P_mod(λ, d(t)) / P_clean,unmod(λ, 0) dλ on a 5 nm grid:
   the star's photon spectrum, a reference effective area, and the modelled power relative to the
   ORIGINAL (unmodulated, no-ice) power, so the ratio replaces the detector response built into A_f.
5. Correction between two visits: Δm_ice = −2.5 log10 I(t)/I(t0). After the roll they also subtract a
   fitted offset per detector x filter (in lieu of an L-flat).

## Theirs vs ours vs this run

| piece | v3 (ours) | Paterson, our recipe (11-09) | **this run: their recipe** | their doc |
|---|---|---|---|---|
| model | car-190 v3, 16 px | CAR-201 modulated bundle, 256 px tiles | same bundle | same |
| d(t) | v3 | 20261106 per tile | same | same |
| modulation a, φ | none | theirs (in the bundle) | theirs | theirs |
| response | S(d)/S(0) | P_mod(d)/P_mod(0) | **(C_mod/C_unmod) e^{R_mod(d)} = P_mod(d)/P_clean,unmod(0)** | same |
| band weight | SED x per-SCA stpsf x flight QE (noS0) | same as v3 | **SED x one reference throughput (embedded WFI01 stpsf), no QE** | "reference effective area" (file not named) |
| grid | 2 nm | 2 nm | **5 nm** | 5 nm |
| grey (decon steps) | v3 gray | bundle grey | **none** (`factor_gray_incl` kept) | none |
| SED | our BOSZ fits | ours | ours | their faint-v2 posteriors (not available) |
| roll | segments stitched EP4 P1 → P2 | same | same | fitted offset per detector x filter (not published) |
| photometry / stars | ours, ~49k | ours | ours | Zane's, ~10k Gaia fit stars |

The rank-16 bundle reproduces their direct TMM to < 0.005 mmag (bundle README), so using it is not a
recipe change. The remaining gaps to their exact recipe: the reference effective-area file, the SEDs,
and the roll offsets.

## Code

`notebooks/ice_public/paterson_factors.py --recipe car201` (new; `--recipe ours` = 11-09 behaviour):
`group_factors_car201` reads both bundles (`--bundle` modulated, `--bundle-unmod`), and writes
`factor` (their recipe), `factor_gray_incl`, `factor_modclean` (= C_mod/C_unmod band average: the
time-independent flat-like part), `factor_ice_only` (= factor / factor_modclean).

```mermaid
flowchart LR
  S[snapshot: ~49k stars, all detections] --> F[paterson_factors.py --recipe car201<br>18-task array]
  B1[modulated bundle] --> F
  B2[unmodulated bundle: C_unmod] --> F
  F --> M[--merge] --> A[roman-ice-public apply --column factor] --> T[roman-trend aper_dumo, cog10, segments auto]
  T --> P[roman-ice-public plots + plot_sca_epoch_changes.py]
```

## Commands (repo root; `source ~/env.sh`, `export MAST_API_TOKEN=$(cat mast_api_token.txt)`)

`R=s3-nexus/01043/analysis/ice_public`, `N=paterson_car201recipe_p7`, env python/CLIs from `~/.conda/envs/roman-mast-tools/bin`.

| job | command | SLURM |
|---|---|---|
| 43631 (SCA 1 test), 43633 (SCA 2-18) | `_runs/c201_fac.sh`: `python -I notebooks/ice_public/paterson_factors.py s3-nexus/01043/catalog_ice --recipe car201 --seds $R/model_seds/full/01043_seds.npz --sources $R/snapshot/stars.csv --sca $SLURM_ARRAY_TASK_ID --out-dir $R/$N/factors` | `--array=1` / `--array=2-18 -p cpu-lg -c 1 --mem=30G -t 01:30:00` |
| 43634 | `paterson_factors.py s3-nexus/01043/catalog_ice --merge --out-dir $R/$N/factors` | `-p cpu-lg -c 1 --mem=30G -t 00:30:00` |
| 43635 | `roman-ice-public apply s3-nexus/01043/catalog_ice --factors $R/$N/factors --column factor --out-dir s3-nexus/01043/icecorr_${N}_factor` | `-p cpu-lg -c 1 --mem=50G -t 01:00:00` |
| 43636 | `roman-trend s3-nexus/01043/icecorr_${N}_factor --flux aper_dumo --drop-exposures F062:1:EP3 --sources $R/snapshot/stars.csv --cell 1024 --cog-correct --cog-radius 10 --segments auto --out-dir $R/trends/R1_${N}_aper_dumo_cog10_auto` | `-p mem-lg -c 8 --mem=100G -t 03:00:00` |
| 43637 | `roman-ice-public plots --raw $R/trends/R0_aper_dumo_cog10_auto_p7 --corr <trend> --out-dir $R/money/${N}_aper_dumo_cog10`; `python -I notebooks/ice_public/plot_sca_epoch_changes.py --corr-table … --factors … --trend-dir … --raw-trend-dir … --stars … --out-dir …/sca_epoch` | `-p cpu-lg -c 2 --mem=60G -t 01:00:00` |

All jobs chained with `--dependency=afterok`.

## SCA 1 test (job 43631)

807,497 detections, 73 s; 15.3 % of detections (EP4 P6/P7) after the bundle's last epoch
(2026-11-05), d(t) extrapolated at the last rate. Their recipe / our recipe on the same bundle, per
filter: mean 0.985-1.022 (a constant, cancels in changes), spread 0.09-0.37 % (F087-F213),
2.0 % at F062. The spread is what can change the trends.

## Results

(pending, filled in when job 43637 finishes)

## SCA 1: three models side by side (no trends yet)

`notebooks/ice_public/plot_recipe_compare.py --sca 1 --out-dir $R/money/paterson_car201recipe_p7_aper_dumo_cog10/recipe_compare`
(job 43655, `sbatch --wrap … -p cpu-lg -c 1 --mem=16G -t 00:20:00`). Per star: % change of each model's
factor since the star's own EP3 P1 factor (the quantity roman-trend sees; constants cancel), then
the median per pass. Models: v3 (`v3boszqe_noS0_p7`), CAR-201 bundle with our recipe
(`paterson_qe_noS0_p7`), CAR-201 bundle with their recipe (`paterson_car201recipe_p7`).

Max |median difference| before the roll, % points:

| filter | their − our recipe (same bundle) | their recipe − v3 | our recipe on bundle − v3 |
|---|---|---|---|
| F062 | 1.25 | 2.44 | 1.78 |
| F087 | 0.08 | 0.31 | 0.38 |
| F106 | 0.02 | 0.41 | 0.40 |
| F129 | 0.05 | 0.15 | 0.15 |
| F146 | 0.05 | 0.26 | 0.22 |
| F158 | 0.03 | 0.45 | 0.43 |
| F184 | 0.00 | 0.34 | 0.34 |
| F213 | 0.00 | 0.27 | 0.27 |

- Before the roll the recipe is second order (≤ 0.08 points at F087-F213); the model (bundle vs v3)
  is what differs, 0.15-0.45 points, and F062 up to 2.4 points.
- After the roll their recipe adds a 0.15-0.3 point step at EP4 P2 (F087, F129, F184, F213): the
  time-independent C_mod/C_unmod term seen at the stars' new positions. Their fitted post-roll offsets
  absorb it; our segment stitching does too.
- Star by star (EP3 P6): tight 1:1 at F087-F184 with a 0.2-0.4 % offset (F106, F146, F158); at F213 their
  prediction is nearly the same for every star (256 px tiles) where v3 spreads 1.2 %; F062 barely correlates.
- Gotcha: `sbatch --wrap` runs `sh`, so `source ~/env.sh` fails there ("source: not found"); harmless
  here (env binaries called by full path), but use `--wrap "bash -c '…'"` or a script.

## Which corrects the ice better? Direct score on the photometry (job 43664)

`notebooks/ice_public/score_recipes.py` (`_runs/score_recipes.sh`, `-p mem-lg -c 2 --mem=100G -t 01:30:00`):
per star, observed raw aper_dumo change since its own segment reference (EP3 P1 for EP3 P2-EP4 P1;
EP4 P2 for EP4 P3-P7; same pixels) minus each model's predicted change; EP3 F062 exposure 1
dropped; no COG (it is common to all models). Outputs `money/paterson_car201recipe_p7_aper_dumo_cog10/score_recipes/`.

Segment 1, % (bias = max over passes of the field median; SCA rms; star robust std):

| filter | bias v3 / bundle-ours / bundle-theirs | SCA rms v3 / ours / theirs | star rstd v3 / theirs |
|---|---|---|---|
| F062 | 0.98 / 1.09 / **0.17** | 0.78 / 0.29 / **0.16** | 2.69 / **2.24** |
| F087 | **0.31** / 0.80 / 0.62 | **0.13** / 0.20 / 0.17 | 1.48 / 1.47 |
| F106 | 0.24 / 0.06 / 0.07 | 0.09 / 0.07 / 0.07 | 1.14 / 1.14 |
| F129 | 0.08 / 0.08 / 0.06 | 0.10 / 0.10 / 0.10 | 1.04 / 1.04 |
| F146 | **0.11** / 0.30 / 0.30 | 0.10 / 0.08 / 0.08 | 0.66 / 0.66 |
| F158 | **0.10** / 0.70 / 0.79 | 0.13 / 0.13 / 0.13 | 0.98 / 0.99 |
| F184 | **0.23** / 0.90 / 0.92 | **0.16** / 0.21 / 0.20 | 1.34 / 1.33 |
| F213 | **1.03** / 1.34 / 1.34 | 0.27 / 0.28 / 0.28 | 1.72 / 1.65 |

Segment 2: F062 theirs 0.60 / 0.20 (bias / SCA rms) vs v3 1.03 / 1.27; F087-F213 v3 lower.

- F062: their approach is clearly better, mostly through their recipe (same bundle: bias 1.09 → 0.17 %)
  and their model's spatial pattern (SCA rms 0.78 → 0.29 → 0.16 %); per-star scatter 2.69 → 2.24 %.
- F087-F213: v3 equal or better; the bundle's 0.6-0.9 % bias at F087/F158/F184 is the model (both
  recipes agree), not the recipe. F106/F129 even.
- Next: full roman-trend chain with COG (jobs 43635-43637); unmodulated bundle through the same
  scorer to split d(t) from modulation; a hybrid (their recipe/bundle at F062, v3 elsewhere).

## Full chain result (jobs 43634-43637) and 3-way scorecard

`roman-ice-public score raw=trends/R0_aper_dumo_cog10_auto_p7 v3=trends/R1_v3boszqe_noS0_p7_aper_dumo_cog10_auto
bundle_ours=trends/R1_paterson_qe_noS0_p7_aper_dumo_cog10_auto bundle_theirs=trends/R1_paterson_car201recipe_p7_aper_dumo_cog10_auto
--out-dir money/paterson_car201recipe_p7_aper_dumo_cog10/scorecard_3way` (`sbatch --wrap`, `-p cpu-lg -c 1 --mem=16G -t 00:20:00`).
With COG + stitching, all passes (bias max / SCA rms median, %):

| filter | raw | v3 | bundle, our recipe | bundle, their recipe |
|---|---|---|---|---|
| F062 | 2.46 / 0.99 | 0.55 / 0.96 | 1.52 / 0.69 | **0.47 / 0.30** |
| F087 | 4.76 / 2.98 | **0.23 / 0.16** | 1.04 / 0.78 | 0.89 / 0.58 |
| F106 | 1.03 / 0.66 | 0.35 / 0.21 | 0.23 / 0.17 | 0.29 / 0.18 |
| F129 | 4.06 / 2.70 | 0.19 / 0.15 | 0.17 / 0.15 | 0.22 / 0.15 |
| F146 | 0.93 / 0.23 | 0.22 / 0.19 | 0.22 / 0.16 | 0.23 / 0.15 |
| F158 | 2.02 / 0.49 | **0.27 / 0.18** | 0.57 / 0.26 | 0.65 / 0.29 |
| F184 | 2.35 / 1.75 | **0.11 / 0.17** | 0.72 / 0.28 | 0.76 / 0.28 |
| F213 | 3.13 / 1.59 | **0.46 / 0.34** | 0.95 / 0.31 | 0.93 / 0.30 |

With COG the F062 field bias is even (0.55 vs 0.47); their win is the SCA rms (0.96 → 0.30).

## What makes their F062 good? Ablation (F062 only; scorer = score_recipes.py, no COG)

Factors: `paterson_factors.py --variants … --filters f062` (one column per variant; `_runs/abl_fac.sh`,
job 43674 `--array=1-18 -p cpu-lg -c 1 --mem=30G -t 01:30:00`), scored by job 43675
(`_runs/abl_score.sh`, `-p mem-lg -c 2 --mem=100G`). Segment 1, bias / SCA rms (%):

| variant | F062 |
|---|---|
| bundle, our recipe | 1.09 / 0.29 |
| + their normalisation (C_mod/C_unmod weight) | **0.19 / 0.15** |
| − QE, reference throughput, 5 nm, no grey (each alone) | 0.96-1.11 / 0.29-0.32 |
| their recipe | 0.17 / 0.16 |
| their recipe − their normalisation | 1.05 / 0.32 |

Only the normalisation matters. But it is not "add S0" (job 43701, `_runs/abl_score2.sh`): v3 with
S0 weight 2.78 / 0.69, S0 x QE 2.81 / 0.70 (vs noS0 1.07 / 0.76); bundle with full C_mod 0.74 / 0.18.
And it does not transfer: v3 x C_mod/C_unmod (`notebooks/ice_public/v3_modweight.py`, jobs 43706-43709
`--array=1-18 -p cpu-lg -c 1 --mem=30G -t 02:00:00`, score 43710) is worse: per tile 1.86 / 0.83, per SCA
1.83 / 0.83, field mean 1.80 / 0.78; `--ratio none` reproduces v3 exactly (0.98 / 0.78, wrapper check).

Chain of evidence (incl. stellar_modfit runs on Zane's photometry, segment 1):
v3 optics + v3 d(t) 0.98 / 0.78 → v3 optics + their d(t) 0.85 / 0.75 → their optics, unmodulated
0.38 / 0.41 → + their modulation 0.17 / 0.16.

**Conclusion: our F062 problem is v3's clean detector reflection below the bluest LED (624 nm; F062
spans ~480-760 nm), extrapolated and detector-dependent.** Their per-tile TMM AR-stack optics fix most of
it and their star-fitted 400-624 nm modulation the rest; the modulation is tied to their optics.
Their d(t) and their recipe's QE / throughput / grid / grey choices do not matter at F062.

Options: (1) star-calibrated blue δr0 on v3 (one complex coefficient per detector on the 400-624 nm
sin² basis; fit segment 1, hold out segment 2); (2) hybrid: their bundle + recipe at F062, v3 elsewhere.

## Option 1: star-calibrated blue term on v3 (SCA 1 only)

`notebooks/ice_public/v3_bluefit.py`: v3 r0 per 16 px superpixel x exp((a + iφ) B1(λ)), B1 = their
sin² bump 400-624 nm (zero at LED1), one (a, φ) per detector, fitted to our F062 aper_dumo
photometry (COG-corrected, EP3 exposure 1 dropped, one profiled constant per star x segment,
σ = flux err ⊕ 0.5 %, 5 MAD clip from the v3 residuals). Band weight and film = v3boszqe_noS0_p7
recipe; with a = φ = 0 it reproduces those factors exactly (ratio 1.000000, 67,286 detections).
Fits on segment 1, on segment 2 (each scored on the other: hold-out) and on both.

```mermaid
flowchart LR
  D[F062 detections SCA 1 + COG] --> O[v3 r0, film, d t, W per detection]
  O --> F[least squares a, phi; M per star x segment profiled]
  F --> X[factor_v3, factor_fit1, factor_fit2, factor_fitall] --> S[score per pass vs own segment reference]
```

Jobs: 43797 (`_runs/bluefit.sh bluefit_f062`, `--array=1 -p cpu-lg -c 2 --mem=40G -t 02:00:00`, 236 s);
scoring `_runs/bluefit_sca1.py` (`sbatch --wrap`, `-p mem-lg -c 1 --mem=60G -t 00:30:00`). The 18-SCA run
(43803) and its scoring (43804) were cancelled: SCA 1 did not work out.

SCA 1 coefficients: seg 1 a = −0.67 ± 0.02, φ = 0.27 ± 0.03; seg 2 a = −1.00 (bound), φ = 0.22 ± 0.03.

SCA 1, F062, max |median residual| over passes (%):

| | raw | v3 | v3 + blue (held out) | their model + recipe |
|---|---|---|---|---|
| segment 1 | 3.30 | 2.41 | 1.80 (fit on seg 2) | 0.15 |
| segment 2 | 3.49 | 1.39 | 1.02 (fit on seg 1) | 0.21 |

- The term generalises across segments (phase stable), but removes only ~25 % of v3's error.
- v3's F062 miss is time-dependent (−2.4 % at EP3 P5-P6, +1.1 % at EP4 P3); a constant change of the
  clean reflection can't follow it, and the amplitude runs into its bound: wrong functional form.
- Star scatter not improved (2.6-2.8 % vs theirs 2.2 %).
- So the v3 F062 error is in how the ice film acts below ~624 nm (d(t) and/or film-on-r0 there), not
  a static blue reflectance offset.

### Bases 1 + 2 (400-624 + 624-853 nm), SCA 1 (jobs 43832 fit, 43833 score)

`_runs/bluefit.sh bluefit_f062_b12 --bases 1 2` (`--array=1`, 142 s), `_runs/bluefit_sca1.py s3-nexus/01043/analysis/ice_public/bluefit_f062_b12`.
seg 1: a = (0.352, 0.214) ± (0.008, 0.005), φ = (−0.252, 0.675) ± (0.012, 0.007), χ²r 1.13;
seg 2: a = (0.376, 0.295), φ = (−0.350, 0.751), χ²r 1.08 (v3: 1.55).

| SCA 1 F062 max \|median\| % | v3 | basis 1, held out | bases 1+2, held out | theirs |
|---|---|---|---|---|
| segment 1 | 2.41 | 1.80 | 0.74 | 0.15 |
| segment 2 | 1.39 | 1.02 | 0.49 | 0.21 |

Star rstd seg 2: v3 2.46 → 2.15 % (theirs 1.84). Coefficients consistent across segments, inside bounds.
v3's F062 problem = its clean reflection on both sides of LED1. Caveat: basis 2 also reaches F087's blue
edge (~760-853 nm), so the next test is a joint F062 + F087 fit (check F087 is not degraded).

## Money plots for their model + recipe (job 43839) and the mismatch with their published plot

`_runs/c201_money.sh` (`-p mem-lg -c 4 --mem=100G -t 03:00:00`): `roman-ice-public score` (raw, v3,
Paterson our recipe, Paterson their recipe → `analysis/ice_public/score_car201/`), `roman-ice-public plots
--scorecard … --runs R0 R1_paterson_car201 --version-runs R1_v3 R1_paterson_ours R1_paterson_car201
--model-last-utc 2026-11-05T04:58`, `plot_sca_model.py`, `plot_sca_epoch_by_sedfit.py`,
`plot_sca_epoch_subset.py --list car201_modulation_fit_stars.csv --model CAR-201`. All in
`money/paterson_car201recipe_p7_aper_dumo_cog10/`. Ice correction default from now on (user, 2026-11-10).

Their published per-detector plot (Zane photometry, fit stars + NN-SED stars) keeps every detector
median within ~±0.5 % in all bands. Ours does not: F087 drifts to −0.5…−1.2 %, F158/F184/F213 overshoot
+0.5…+1.5 % at EP4 P1. **The bundle does not reproduce their plot on their own data either**
(stellar_modfit `bundle` run on Zane + their stars + their a, φ): field medians at EP3 P5 / P6 / EP4 P1
F087 −0.30 / −0.45 / −0.36, F158 +0.33 / +0.54 / +0.65, F184 +0.25 / +0.56 / +0.73, F213 +0.45 / +0.86 / +1.10 %.
So the gap is their fitter vs their exported bundle, not our photometry. Their README says so: bundle =
direct modulated TMM to < 0.005 mmag, but differs from the saved photometry-fit predictions by 1.6-9.8 mmag
RMS, and the fit residual plots "must not be presented as validation" of the bundle. The modulation and
the bundle use the same optical state (20261020 `sensitivity_hgcdte_n_sigma_0p25`), so not a provenance mix-up.

Ask the colleague: (1) effective-area file A_f; (2) saved predictions I_sft / Δm_ice per measurement
for one detector (WFI01) to compare row by row; (3) SED posterior spectra for those stars;
(4) post-roll offsets Z; (5) whether the published plot uses the fitter or the bundle.

### Does the 624-853 nm term hurt F087? (SCA 1, jobs 43849-43852)

`_runs/bluefit.sh bluefit_b12_joint --bases 1 2 --filters f062 f087` (joint) and
`_runs/bluefit.sh bluefit_b12_f062fit --bases 1 2 --filters f062 f087 --fit-filters f062` (fit F062,
evaluate both); `--array=1 -p cpu-lg -c 2 --mem=40G -t 02:00:00`; scored by `_runs/bluefit_sca1.py DIR`
(now per filter; `sbatch --wrap`, `-p mem-lg -c 1 --mem=60G -t 00:30:00`).

| SCA 1 max \|median\| %, held out | v3 | fit F062 only | joint F062+F087 | theirs |
|---|---|---|---|---|
| F062 seg 1 / seg 2 | 2.39 / 1.39 | 0.71 / 0.50 | 0.37 / 0.76 | 0.14 / 0.22 |
| F087 seg 1 / seg 2 | 0.26 / 0.18 | 1.06 / 1.32 | 0.61 / 0.91 | 0.13 / 0.33 |

Joint coefficients: seg 1 a = (0.140, 0.141), φ = (−0.143, 0.461); seg 2 a = (0.181, 0.198),
φ = (−0.272, 0.505). F062-only: a = (0.33-0.36, 0.20-0.28), φ = (−0.23…−0.34, 0.66-0.74).
Trade-off: the 624-853 nm bump fixes F062 but breaks F087 (error grows with the ice); their model gets
both. Their LED-anchored basis does not suit v3 as is. Next idea: second bump ending at F087's blue
edge (~760 nm), fitted on F062 only (cannot touch F087 by construction).

### Second bump ending at F087's blue edge: 624-750 nm (SCA 1, jobs 43872 fit, 43873 score)

F087's throughput (> 1e-4 of peak, the band-grid cut) starts at 750-756 nm over the 18 SCAs; F062
spans 473-770 nm. `v3_bluefit.py --bumps 400:624,624:750 --filters f062 f087 --fit-filters f062`
(`_runs/bluefit.sh bluefit_b624_750 …`, `--array=1`). F062's 750-770 nm tail stays uncorrected.
Coefficients: seg 1 a = (0.581, 0.895), φ = (−0.134, 0.772); seg 2 a = (0.577, 1.000 = bound),
φ = (−0.363, 0.689); χ²r 1.37 / 1.27.

| SCA 1 max \|median\| %, held out | v3 | 624-853 fit F062 | 624-750 fit F062 | theirs |
|---|---|---|---|---|
| F062 seg 1 / seg 2 | 2.39 / 1.39 | 0.71 / 0.50 | **0.56 / 0.40** | 0.14 / 0.22 |
| F087 seg 1 / seg 2 | 0.26 / 0.18 | 1.06 / 1.32 | **0.26 / 0.18** | 0.13 / 0.33 |

F087 identical to v3 (by construction); F062 75-80 % of v3's error removed on the held-out segment.
Star rstd F062 not improved (seg 1 2.61 → 2.66-2.81, seg 2 2.44 → 2.24-2.29). Amplitude of the
624-750 bump at the ±1 bound in the seg-2 fit: widen to ±1.5 for the 18-SCA run.

### All 18 SCAs, bumps 400-624 + 624-750 nm, fit on F062 (jobs 43875 fit, 43876 score)

`sbatch --array=1-18 _runs/bluefit.sh bluefit_b624_750_all --bumps 400:624,624:750 --filters f062 f087
--fit-filters f062 --amp-bound 1.5` (`-p cpu-lg -c 2 --mem=40G -t 02:00:00`); scoring
`_runs/bluefit_all_score.sh` (`score_recipes.py --filters f062 f087 --runs v3=…:factor_v3 fit_seg1=…:factor_fit1
fit_seg2=…:factor_fit2 fit_all=…:factor_fitall theirs=…`, `-p mem-lg -c 2 --mem=100G -t 01:00:00`).
Outputs `analysis/ice_public/bluefit_b624_750_all/`.

F062 (held out = scored on the segment not fitted), %:

| | v3 | blue term, held out | in-sample | theirs |
|---|---|---|---|---|
| seg 1 bias max / SCA rms | 0.98 / 0.78 | 1.68 / 0.42 | 1.00 / 0.36 | 0.17 / 0.16 |
| seg 2 bias max / SCA rms | 1.03 / 1.27 | 0.83 / 0.76 | 0.81 / 0.76 | 0.60 / 0.20 |
| star rstd seg 1 / seg 2 | 2.69 / 2.66 | 2.56 / 2.46 | | 2.24 / 1.93 |

F087 identical to v3 (0.31 / 0.22 bias, 0.13 SCA rms). Coefficients not stable in time on many SCAs
(624-750 amplitude: SCA 2 −0.18 → 0.30, 3 0.14 → 0.45, 9 0.19 → 0.87, 16 −0.69 → −0.18; φ1 0.1-0.4 rad
more negative in seg 2 on 16 of 18 SCAs). SCA 1 was a favourable case.

**Conclusion:** a static star-calibrated reflection term cuts the F062 SCA scatter by 40-45 % but does
not fix the field bias and stays 2-4x worse than their model. v3's F062 error is time-dependent and sits
below ~750 nm: the ice film description in the blue (ice n, κ at short λ, or d(t) where the film phase is
most sensitive), not a static detector reflectance. Recommendation: hybrid (their model at F062) for
production; report the finding to the car-190 team; optional test of a thickness-dependent blue term.

## Key plots

Images embed from the repo's `s3-nexus` folder (paths relative to this file).

### Money plots: their model + recipe on all 49k stars (job 43839)

![Per-SCA change, raw vs corrected](../s3-nexus/01043/analysis/ice_public/money/paterson_car201recipe_p7_aper_dumo_cog10/money_corrected.png)

![Model comparison: v3, our recipe, their recipe](../s3-nexus/01043/analysis/ice_public/money/paterson_car201recipe_p7_aper_dumo_cog10/money_versions.png)

![Tests A/B/C](../s3-nexus/01043/analysis/ice_public/money/paterson_car201recipe_p7_aper_dumo_cog10/money_tests.png)

### Recipe comparison, SCA 1 (job 43655)

![Predicted ice signal per star, three models](../s3-nexus/01043/analysis/ice_public/money/paterson_car201recipe_p7_aper_dumo_cog10/recipe_compare/recipe_compare_sca01_changes.png)

![Difference between the models' predicted change](../s3-nexus/01043/analysis/ice_public/money/paterson_car201recipe_p7_aper_dumo_cog10/recipe_compare/recipe_compare_sca01_diff.png)

![Star by star at EP3 P6](../s3-nexus/01043/analysis/ice_public/money/paterson_car201recipe_p7_aper_dumo_cog10/recipe_compare/recipe_compare_sca01_scatter.png)

### Direct residual scoring (job 43664)

![Bias per filter and pass](../s3-nexus/01043/analysis/ice_public/money/paterson_car201recipe_p7_aper_dumo_cog10/score_recipes/score_bias.png)

![SCA rms per filter and pass](../s3-nexus/01043/analysis/ice_public/money/paterson_car201recipe_p7_aper_dumo_cog10/score_recipes/score_sca_rms.png)

![Star scatter per filter and pass](../s3-nexus/01043/analysis/ice_public/money/paterson_car201recipe_p7_aper_dumo_cog10/score_recipes/score_star_rstd.png)

## v3 + star-calibrated blue term, full chain (job 43896)

`notebooks/ice_public/merge_bluefit_factors.py` (v3 everywhere, F062 from `factor_fitall` of
`bluefit_b624_750_all`), then apply → roman-trend (aper_dumo, cog10, segments auto, the 49k stars) →
`roman-ice-public score` (`score_v3blue/`) → money plots (`money/v3blue_p7_aper_dumo_cog10/`).
`_runs/v3blue_chain.sh`, `-p mem-lg -c 8 --mem=100G -t 05:00:00`.

| F062, full chain | v3 | v3 + blue term | their model + recipe |
|---|---|---|---|
| field bias max | 0.55 | 1.05 | 0.47 |
| scatter between detectors | 0.96 | 0.73 | 0.30 |

F087-F213 identical to v3. The held-out residual scores above do not predict the full chain: they used no
aperture correction and per-star references. The F062 money plot does not meet the ±0.5 % target.

![v3 + blue term, money plot](../s3-nexus/01043/analysis/ice_public/money/v3blue_p7_aper_dumo_cog10/money_corrected.png)

## Why the two recipes give different results with the same bundle (summary, added 2026-11-11)

**What is established (ablation above).** The recipes differ in many choices, but only one of them changes
the score: the **normalisation**.

| | factor applied to a star in tile t at time t (`paterson_factors.py`) |
|---|---|
| our recipe | Σ W · P_mod(d) / P_mod(0) / Σ W — the ice change only; equals 1 with no ice |
| their recipe | Σ W · P_mod(d) / P_unmod(0) / Σ W = Σ W · (C_mod/C_unmod) · e^{R_mod(d)} / Σ W |

W = star SED × throughput. C_mod/C_unmod = P_mod(0)/P_unmod(0) is how much the star-fitted modulation changes the
**clean** (no-ice) detector response, per tile and per wavelength. Adding only this ratio to our recipe takes F062 from
1.09 / 0.29 to 0.19 / 0.15 % (bias / SCA rms, segment 1, no COG). Removing it from theirs takes it back to 1.05 / 0.32.
QE, throughput curve, 5 nm grid and grey change less than 0.15 points. In the full chain (job 43634-43637) this
is the F062 gap (1.52 / 0.69 vs 0.47 / 0.30). F087-F213 hardly change, because the large modulation is the
400-624 nm bump.

**What their factor contains.** Their factor ≈ `factor_modclean` × `factor_ice_only` (both are saved by
`group_factors_car201`):

```mermaid
flowchart LR
  A[their factor] --> B["factor_modclean = Σ W C_mod/C_unmod / Σ W<br/>constant in time, per tile x star colour<br/>= a star-fitted colour-dependent flat"]
  A --> C["factor_ice_only = ice change since d = 0,<br/>with the band weight tilted by C_mod/C_unmod"]
```

**Does it make physical sense?** Each part has a different answer.

1. *The static part (`factor_modclean`) is not ice.* It says the real clean detector differs from the clean
   TMM model, tile by tile and depending on colour. That is a flat-field and colour-term statement. It belongs in the
   flat or the L-flat, not in an ice correction. In their framework it is required. Their signal model is
   SED × reference effective area × P/P_unmod: the reference area already contains the unmodulated detector, so
   the ratio replaces it with the fitted one. Our photometry is already flat-fielded and zeropointed. Applying it
   is right only if our flat misses exactly this pattern. At F062 it apparently does (blue of 624 nm, the
   bluest LED, where neither the ground flat nor v3's clean reflection is constrained). It only acts on stars that
   change tiles between epochs (dithers). This is the same subset that constrains it in their fit (289 of 574 stars on WFI01).
2. *The tilted weight (inside `factor_ice_only`) is physical.* The ice change in a band should be weighted by the
   detector's true clean throughput. If the modulation is real, the true throughput is the reference × C_mod/C_unmod.
   So the tilt is the more correct weighting, *provided* our band weight W does not already describe the true
   detector. Ours includes per-SCA stpsf × flight QE, so this risks counting the same thing twice.
3. *Why we did not copy it.* Our recipe is a pure time correction: factor = 1 at zero ice, so it cannot change
   the static calibration. That is the right separation of ice from flat. The cost is that we lose a
   star-calibrated F062 flat term that the modulation was tuned against (their a_j, φ_j were fitted with that
   term in place).

**What argues against a simple story.** v3 × C_mod/C_unmod is worse (1.8 / 0.8), and so is v3 with S0 (2.78 / 0.69).
So the term works only with their per-tile optics and their fitted modulation: a ratio fitted for one optical model
does not carry over to another. The full C_mod (0.74 / 0.18) also differs from the ratio, and we have not explained why.

**Status.** The ingredient is identified by ablation. The mechanism (static star-fitted flat plus weight tilt) is
plausible but not tested.
Decisive, cheap test (not done): score `factor_ice_only` and `factor_modclean` separately through the same chain.
If `factor_ice_only` alone behaves like our recipe and `factor_modclean` carries the F062 gain, the gain is a
flat correction. It should then live in `roman-lflat` / the zp table, not in the ice model.

**Caveat.** All "their recipe" numbers here used the **old Gaussian bundle**. The bundle was replaced on 2026-11-10 21:03 UTC
by the Amber Student-t fit, whose coefficients sometimes have the opposite sign
([paterson_code_vs_recipe_2026-11-11.md](paterson_code_vs_recipe_2026-11-11.md)). The runs need repeating on the current bundle.
