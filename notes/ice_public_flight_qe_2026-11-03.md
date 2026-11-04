# Flight QE in the ice band weight (2026-11-03)

Question (user): does weighting the band integral by the new flight QE,
∫ QE(λ, t=0) R(λ, t) F(λ) dλ, help the public ice-model correction of 1043, F062 especially?
Context: `notebooks/ice_public_model_framework.md` (v3, zero parameters: F062 is the one band
that misses the per-SCA target, 2.2-2.5 % field bias / 1.6 % per-SCA rms).

## The QE product

`/mnt/roman-science-internal/eswitzer/QE_reference/QE2a_flight_qe_sca256_v3.h5` (1.5 GB,
version 3.0, 2026-10-29) + `qe_reference_tools.py` (reader for the covariance / nuisance parts).
- `qe` (18, 223, 256, 256) float32 e/photon: absolute QE per 16x16 px superpixel, 480-2700 nm
  in 10 nm steps. Same 256x256 grid and frame as the v3 ice model (romancal L2 = calibrated
  products' orientation, x = column, y = row, superpixel = (y//16, x//16) on the 4096 grid).
- `qe_median` (18, 223) per SCA, `sigma_stat`, and a covariance model of the
  systematics (gray / chromatic / model components, wavelength-registration nuisance blocks).

## What the current weight already has

`roman_ice_public._factors_at`: W = T_stpsf,SCA(λ)/λ × F_ν(star) × S(0, superpixel), and the
factor is Σ W·S(d)/S(0) / Σ W. The stpsf per-SCA throughput has a pre-flight SCA-level QE in it
(no separate QE curve ships in `$STPSF_PATH`), so it has no structure inside an SCA. The
measured QE already contains the coating loss (1 − R0), so S(0) on top of it may count the
coating twice.

## What was added

`roman-ice-public factors --qe H5 --qe-mode shape|noS0` (`FlightQE` in roman_ice_public.py):
- `shape`: W × QE(λ, star's superpixel) / QE_median,SCA(λ): only the within-SCA chromatic QE.
- `noS0`: the same ratio replaces S(0) (∫ QE(λ,0) R(λ,t) F(λ) dλ with R = S(d)/S(0) literally).
QE NaN (unmeasured) → ratio 1 / interpolated from measured nodes. Nulls keep the star's own QE.

Runs: `notebooks/ice_public/submit_qe.sh` → `$R/v3qe_{shape,noS0}/factors`,
`s3-nexus/01043/icecorr_v3qe_*_factor`, trends `$R/trends/R1_v3qe_*_{aper_dumo,aper_dumo_ee}_{auto,none}`,
rescored into `$R/score/` (job 40480).

## How the scores are computed

Both come from roman-trend's trend table of the corrected photometry, scored by
`roman_ice_public.scorecard` and `run_score`.

**Step 1: roman-trend makes one number per filter × epoch × region.**
- For each star, take its mean magnitude in the epoch (a pass) and subtract its mean in the
  reference epoch (EP3 P1).
- The region's value (`pct`) is the median of those per-star changes over all the stars in the
  region, in %.
- Region = the whole field (`sca = 0`) or one SCA (`sca = 1…18`).
- With `--segments auto`, segment 2 (after the roll change at EP4 P2) is stitched on, so every
  epoch is relative to EP3 P1.

If the ice correction were perfect, every `pct` would be 0.

**Step 2: per filter × epoch** (`scorecard`, every epoch except the reference):
- **field bias** = the whole-field `pct`, i.e. the median change over all stars.
- **per-SCA rms** = √(mean over the 18 SCAs of `pct_SCA`²).
  - This is an rms about zero, not a standard deviation about the field value, so it includes
    the field bias. A field bias of 1 % with all SCAs identical gives a per-SCA rms of 1 %.
  - The scorecard also keeps `sca_std_pct` (spread about the mean) and `sca_excess_pct`
    (spread beyond the SCAs' statistical errors).
- Targets (set on 2026-11-02): |field bias| < 0.2 %, per-SCA rms < 0.5 %.

**Step 3: one number per filter** for the summary tables (`run_score`):
- **max |field bias|** = the largest |field bias| over all epochs.
- **median per-SCA rms** = the median over epochs of that epoch's per-SCA rms.

So "0.59 / 0.89" for F062 reads: no epoch's whole-field median star is off by more than
0.59 %, and in a typical epoch the 18 SCA medians scatter about zero by 0.89 % rms.

Two details:
- The colour-group table uses the same definitions, computed on each colour group's stars
  alone (from `*_trend_color.csv`).
- Epochs past the release's last epoch (e.g. EP4 P5 for v3, forecast) are included. v1 and v2
  never model decon 3, so their EP4 P3–P5 values are forecasts too, which matters when
  comparing releases on the full summary. Compare v1/v2/v3 on the epochs each one covers.

## Results

Scorecard (`$R/score/scorecard_summary.csv`), max |field bias| / median per-SCA rms, %, segments auto:

| run | F062 | F087 | F106 | F129 | F146 | F158 | F184 | F213 |
|---|---|---|---|---|---|---|---|---|
| v3, aper_dumo | 2.46 / 1.57 | 0.48 / 0.25 | 0.31 / 0.16 | 0.08 / 0.14 | 0.14 / 0.16 | 0.17 / 0.21 | 0.23 / 0.24 | 0.92 / 0.66 |
| v3 + QE shape | 2.47 / 1.58 | 0.47 / 0.25 | 0.31 / 0.16 | 0.08 / 0.14 | 0.14 / 0.16 | 0.17 / 0.21 | 0.23 / 0.24 | 0.92 / 0.66 |
| **v3 + QE noS0** | **0.59 / 0.89** | **0.32 / 0.17** | 0.33 / 0.17 | 0.09 / 0.15 | 0.17 / 0.17 | 0.18 / 0.22 | 0.22 / 0.24 | 0.92 / 0.66 |
| v3, + EE | 2.21 / 1.56 | 0.32 / 0.33 | 0.35 / 0.18 | 0.15 / 0.15 | 0.19 / 0.17 | 0.29 / 0.25 | 0.14 / 0.22 | 0.44 / 0.35 |
| v3 + QE shape, + EE | 2.21 / 1.57 | 0.32 / 0.33 | 0.35 / 0.18 | 0.15 / 0.15 | 0.19 / 0.17 | 0.29 / 0.25 | 0.14 / 0.22 | 0.43 / 0.35 |
| **v3 + QE noS0, + EE** | **0.48 / 0.89** | **0.19 / 0.25** | 0.38 / 0.19 | 0.17 / 0.15 | 0.22 / 0.19 | 0.31 / 0.25 | 0.13 / 0.22 | 0.43 / 0.36 |

- The within-SCA QE shape does nothing (factor changes <= 0.02 % in F062, 0.00 % elsewhere).
- Replacing S(0) by the flight QE ratio (no double-counted coating) fixes most of F062: field
  bias 2.5 -> 0.5-0.6 %, per-SCA rms 1.6 -> 0.9 %; F087 bias 0.48 -> 0.32 (0.19 with EE),
  per-SCA rms 0.25 -> 0.17. F106-F158 get 0.01-0.05 % worse; F184/F213 unchanged.
- So it is the S(0) weight, not QE structure: the stpsf T(lam) already contains a QE with the
  coating loss (plots `notes/work_qe/stpsf_throughput_sca{09,10}.png`: T follows the QE shape;
  F062 red edge in T peaks at 750 nm on SCA 9 where the flight QE is flat). The factor is
  the ratio of the ice-model S(d)/S(0) averaged over a weight; with S(0) in the weight twice,
  F062's 640-770 nm (where S(0) swings most) got the wrong weight.
- Caveat: noS0 still uses stpsf's QE (QE_flight/QE_median is ~1 at SCA level); the next
  step is T/QE_stpsf x QE_flight, which needs the QE stpsf used (not shipped).
- F062 per-SCA 0.89 % still > 0.5 % target.

## Reverse-engineering the stpsf throughput (`notes/work_qe/stpsf_vs_qe.py`, `build_tput.py`)

stpsf files: "cycle10" (SRC_DATE 2024-11-01, `Process_zern_and_filters_cycle10.ipynb`), i.e. the
2024 effective-area tables; no QE component. Model T_s,f(λ) = A_f(λ) × g_s,f × QE_old,s(λ).
- `stpsf_over_qe_all.png` (T / QE_flight, plateaus): ~0.75-0.82 flat in the NIR with
  per-SCA × filter gray steps (filter transmission varies with SCA; irrelevant to a ratio).
  Spikes at the filter edges = edges shifting with SCA, not QE.
- A common bump at 500-600 nm (+12 % at 540 nm, `stpsf_common_A.png`), only in F062. Gold
  optics fall toward the blue, they don't peak: most likely stpsf's QE is 10-15 % above the
  flight QE at 500-600 nm. That is in F062's band.
- `stpsf_vs_qe_relative.png`: SCA-relative QE (log T_s − median) vs flight. Shapes agree on
  many SCAs (1, 7, 10, 15, 16) up to a level; SCA 18 differs by ~10 % everywhere (flight QE
  lower), SCA 12 by ~4 % above 1 µm, SCA 1/8/17 differ in shape below 900 nm. Band-level
  correlation across SCAs (stpsf vs flight) only 0.16-0.6.
- Flight-QE throughputs T' = T × QE_flight,s / QE_old,s (QE_old,s = smoothed T / A_f;
  each SCA's own filter edges kept): `tput_flightqe_bump.npz` (bump = optics) and
  `tput_flightqe_flat.npz` (bump = old QE: A_F062 flat below 620 nm). Examples
  `tput_flightqe_examples.png`. Run with `factors --throughput-npz ... --qe ... --qe-mode noS0`
  (`QE_SPECS="noS0:flat noS0:bump" bash notebooks/ice_public/submit_qe.sh`, score job 40515).

Scorecard (max |field bias| / median per-SCA rms, %, segments auto):

| run | F062 | F087 | F106 | F129 | F146 | F158 | F184 | F213 |
|---|---|---|---|---|---|---|---|---|
| v3 noS0 (stpsf T) | 0.59 / 0.89 | 0.32 / 0.17 | 0.33 / 0.17 | 0.09 / 0.15 | 0.17 / 0.17 | 0.18 / 0.22 | 0.22 / 0.24 | 0.92 / 0.66 |
| v3 noS0, T' bump = optics | 0.45 / 0.87 | 0.31 / 0.16 | 0.34 / 0.18 | 0.08 / 0.15 | 0.17 / 0.17 | 0.18 / 0.22 | 0.21 / 0.24 | 0.92 / 0.66 |
| v3 noS0, T' bump = old QE | 0.66 / 0.87 | 0.31 / 0.16 | 0.34 / 0.18 | 0.08 / 0.15 | 0.17 / 0.17 | 0.18 / 0.22 | 0.21 / 0.24 | 0.92 / 0.66 |
| + EE: noS0 / bump / flat | 0.48 / 0.89, 0.48 / 0.89, 0.51 / 0.85 | 0.19 / 0.25, 0.18, 0.18 | | | | | | |

- Swapping stpsf's per-SCA QE for the flight QE changes little: F062 per-SCA rms 0.89 -> 0.85-0.87,
  field bias 0.45-0.66 depending on where the 540 nm bump goes; other bands <= 0.01.
- The remaining ~0.9 % F062 per-SCA scatter is not the band weight; back to the model's
  640-770 nm reflectance (framework "F062" findings).

## By stellar colour (`notes/work_qe/score_by_color.py` -> `score_by_color{,_epochs}.csv`)

roman-trend's 3 colour groups, F062 − F213 < 1.25 / 1.25-2.00 / >= 2.00 (~7-9k stars each),
max |field bias| / median per-SCA rms, %, aper_dumo, segments auto:

| run | blue | mid | red |
|---|---|---|---|
| F062 raw | 2.28 / 0.73 | 2.91 / 1.16 | 2.91 / 1.98 |
| F062 v3 | 2.31 / 1.36 | 2.42 / 1.52 | 3.53 / 2.06 |
| F062 v3 noS0 | 0.75 / 0.83 | 0.85 / 1.11 | 2.36 / 1.59 |
| F062 v3 noS0, T' bump | 0.88 / 0.83 | 0.69 / 1.07 | 2.22 / 1.53 |
| F062 v3 noS0, T' flat | 0.63 / 0.81 | 0.94 / 1.10 | 2.38 / 1.61 |
| F087 v3 | 0.59 / 0.28 | 0.46 / 0.26 | 0.31 / 0.15 |
| F087 v3 noS0 (bump/flat same) | 0.43 / 0.23 | 0.30 / 0.18 | 0.20 / 0.18 |

F062 field bias per epoch, v3 noS0 + T' bump (blue / mid / red): EP3 P5 −0.04 / +0.69 / +2.22,
EP4 P5 −0.88 / −0.27 / +0.84. Before (v3): 2.31 / 2.42 / 3.53 and 1.28 / 1.38 / 2.27.

- The fix works for blue and mid stars; red stars (F062 − F213 >= 2) keep a +2.2 % bias and
  1.5 % per-SCA rms. Red − blue grows with ice thickness (EP3 P5 +2.3 %, EP4 P5 +1.7 %):
  a chromatic error inside F062. Blue stars go slightly over-corrected in EP4 (−0.9 %).
- Red stars weight F062's red end (650-770 nm, the RCS LED gap) most: either the model's
  ice response there is off, or the red stars' SEDs are (M-dwarf molecular bands in F062).
  The bump/flat choice moves blue vs red stars in opposite directions by ~0.2 %, not enough.
- F087: v3 already better for red stars; noS0 helps all three groups.

## v2 vs v3 over their overlap (`notes/work_qe/v2_v3_overlay.py` -> `v2_v3_overlay.png`)

Overlap 2026-09-12 → 10-14 (v2's last epoch), SCA 1/10/18 centres, flat F_nu.
- Thickness: the same in v2 and v3 (≤ 2 nm).
- Response S(d)/S(0): same at λ > 1 µm; in F062 the fringes differ: v3's first minimum is
  ~10-20 nm redder or bluer depending on SCA, and its blue edge (480-520 nm) rises much faster.
- F062 band factor: v3 − v2 up to ~1.5 % (old weight: v3 −2 % vs v2 −1 % at 10-13; fix: v3
  +4 % vs v2 +2.6 % on SCA 1). The S(0) fix moves both releases by 2-4 %, so v2 also needs it.
- Caveat on `v2_v3_overlay.png`: one superpixel (the centre) is not typical; the F062 factor
  varies by +-2-3 % within 300 px. `v2_v3_factor_spread.py` -> `v2_v3_factor_spread.png`:
  median and 16-84 % over 8 x 8 positions per SCA. Effect of the fix (fixed − old), median:
  v3 1.5 % (SCA 1), 2.5 % (SCA 10), 4.5 % (SCA 18) at the 10-05 peak, smaller at the thickest
  ice (10-14: 1.1 / 1.3 / 2.8 %); 16-84 % spread of the effect ±1-2 %. v2 1.6-2 %.
- Why the score gain is "only" 2.5 -> 0.6 % bias: the trend is relative to EP3 P1, where the
  fix already adds ~0.3 %; the fix's median effect (1.5-2.5 % on most SCAs) is about the bias
  that went away. What's left is position-dependent (the fix itself varies ±1-2 % within an
  SCA, i.e. it depends on where the model puts the F062 fringes) and colour-dependent.

## v1 / v2 / v3 with the S(0) fix (`VERSION=v1|v2 QE_SPECS="noS0:" submit_qe.sh`; rescored, job 40600)

Segment 1 only (EP3 P2 → EP4 P1, the epochs all three releases model; v1/v2 don't know
decon 3), max |field bias| / median per-SCA rms, %, aper_dumo, segments auto:

| run | F062 | F087 | F106 | F129 | F146 | F158 | F184 | F213 |
|---|---|---|---|---|---|---|---|---|
| v1 old | 0.98 / 0.65 | 0.45 / 0.26 | 0.07 / 0.09 | 0.05 / 0.10 | 0.02 / 0.09 | 0.25 / 0.16 | 0.33 / 0.27 | 1.69 / 0.73 |
| v1 fix | 0.33 / 0.68 | 0.25 / 0.16 | 0.10 / 0.09 | 0.05 / 0.11 | 0.08 / 0.10 | 0.28 / 0.17 | 0.32 / 0.27 | 1.69 / 0.73 |
| v2 old | 0.77 / 0.44 | 0.44 / 0.25 | 0.07 / 0.09 | 0.05 / 0.10 | 0.03 / 0.09 | 0.26 / 0.17 | 0.28 / 0.24 | 1.59 / 0.71 |
| **v2 fix** | 0.48 / **0.48** | 0.24 / 0.16 | 0.10 / 0.09 | 0.05 / 0.11 | 0.09 / 0.10 | 0.29 / 0.17 | 0.27 / 0.24 | 1.59 / 0.71 |
| v3 old | 2.46 / 1.27 | 0.48 / 0.27 | 0.19 / 0.12 | 0.05 / 0.10 | 0.03 / 0.10 | 0.11 / 0.16 | 0.23 / 0.20 | 0.92 / 0.45 |
| v3 fix | 0.59 / 0.90 | 0.32 / 0.21 | 0.22 / 0.13 | 0.06 / 0.11 | 0.09 / 0.11 | 0.13 / 0.17 | 0.22 / 0.20 | 0.92 / 0.45 |

F062 per epoch, field bias / per-SCA rms, fixed weight: v2 EP3 P4 −0.40 / 0.50, P5 −0.33 / 0.47,
P6 −0.28 / 0.62, EP4 P1 −0.48 / 0.75; v3 +0.37 / 0.90, +0.59 / 1.58, +0.38 / 1.19, −0.44 / 0.89.
F062 segment-1 max |field bias| by colour (blue / mid / red): v1 fix 0.52 / 0.24 / 1.18,
v2 fix 0.59 / 0.58 / 0.84, v3 fix 0.39 / 0.85 / 2.36 (old: v2 0.72 / 0.63 / 1.58, v3 2.31 / 2.42 / 3.53).

- The fix helps the F062 / F087 field bias of every release (F087 0.45 → 0.25 in v1 and v2);
  F146 gets 0.06 % worse in all three.
- With the same (fixed) weight, v2 still beats v3 in F062 on segment 1: per-SCA rms 0.48 vs
  0.90 %, worst epoch 0.75 vs 1.58 %, red stars 0.84 vs 2.36 %. v2 slightly over-corrects
  (bias −0.3 to −0.5 %), v3 under-corrects (+0.4 to +0.6 %). So the remaining F062 problem is
  v3's F062-band reflectance (`v2_v3_overlay.png`: fringe positions, steeper 480-520 nm rise).
- v3 is better than v2 in F213 (0.92 vs 1.59) and F184, and of course after decon 3.

## Hybrid: v2 coating with v3 thickness (`--version v2+v3`, `HybridModel` in roman_ice_public.py)

v2 and v3 share the film code (`relative_response` identical) and optics (n(λ), κ = 0, n_ref,
Snell, cos θ identical; same 256x256 grid); they differ in the coating r0 (6 vs 10 modes) and
the thickness / gray fits. `load_release('A+B')`: A's coating + optics, B's thickness, validity
and gray (and last epoch). At 10-08 SCA 10 centre, v2 and v3 thickness 145.6 / 147.0 nm; the
hybrid response matches v2's to 0.7 %. Post-decon (10-23) it uses v3's d = 64 nm (v2
extrapolates to 298). Run: `VERSION=v2+v3 QE_SPECS="noS0:" submit_qe.sh` → `$R/v2xv3qe_noS0/`,
trends `R1_v2xv3qe_noS0_*`, score job 40608.

### v2+v3 hybrid run, first attempt failed (2026-11-03)

Factors array 40601 failed on all 18 tasks: `HybridModel` kept the v3 release in `self._b`,
which shadowed the v2 optics coefficient `m._b` that `_factors_at` passes to
`core.optics_at` (`'IceResponseModel' object has no attribute 'real'`). The dependent jobs
40602-40608 sat in the queue (merge: DependencyNeverSatisfied). Fix: internal attributes
renamed `_ma`/`_mb`; everything else forwards to v2, except `_t_epoch`/`_episode` (ice
episodes, from v3). Resubmitted with `VERSION=v2+v3 QE_SPECS="noS0:" notebooks/ice_public/submit_qe.sh`;
score job 40638 (after 40634-40637).

### v2+v3 hybrid results (score 40638, R1_*qe_noS0_aper_dumo_auto)

Max |field bias| / median per-SCA rms, %. Segment 1 (EP3 P2 - EP4 P1):

| filter | v2 | v3 | v2+v3 |
|---|---|---|---|
| F062 | 0.48 / 0.48 | 0.59 / 0.90 | 0.50 / 0.47 |
| F087 | 0.24 / 0.16 | 0.32 / 0.21 | 0.21 / 0.14 |
| F158 | 0.29 / 0.17 | 0.13 / 0.17 | 0.21 / 0.18 |
| F184 | 0.27 / 0.24 | 0.22 / 0.20 | 0.26 / 0.24 |
| F213 | 1.59 / 0.71 | 0.92 / 0.45 | 1.51 / 0.71 |

Post-decon (EP4 P3-P5): F062 0.81 / 0.78 (v3 0.27 / 0.88), F087-F158 like v3,
F184 0.16 / 0.28 (v3 0.10 / 0.24), F213 1.06 / 0.82 (v3 0.68 / 0.66).
F062 hybrid field bias post-decon −0.53, −0.70, −0.81 (over-correction growing; v3 ~0).
Reading: segment-1 F062/F213 behaviour follows the coating (v2's), not the thickness; v3's
thickness carries v2's coating through the decon (v2 alone fails, 2-5 %).

### Pickles SEDs, flight QE weighting (score 40695; runs R1_{v2,v3,v2xv3}picklesqe_noS0_*)

`SEDS=$R/seds_pickles/01043_seds.npz SEDTAG=pickles NO_SCORE=1 VERSION=... QE_SPECS="noS0:" submit_qe.sh`.
Segment 1, aper_dumo_auto, F062: v2 0.47 / 0.38, v3 0.89 / 0.95, v2+v3 0.50 / 0.37 (Roman-interpolated
SEDs: 0.48 / 0.48, 0.59 / 0.90, 0.50 / 0.47). F087 improves 0.02-0.07 everywhere; F213 unchanged.
Post-decon hybrid F062 0.71 / 0.64. Conclusions unchanged; v2's F062 lead grows.
