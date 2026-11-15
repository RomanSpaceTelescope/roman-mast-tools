# Public ice model v3 vs 1043: null tests, error budget, CAR-94 closure, test C (2026-11-02)

Item 5 of the review in `notebooks/ice_public_model_framework.md` ("Why the result can be
trusted" 1, 2, 5, 6 + test C). All results under `s3-nexus/01043/analysis/ice_public/`:
`nulls/` (factors, trends, score, budget, trends_testC, score_testC) and `car94/closure/`.
Curve-of-growth (roman-cog, `roman-trend --cog-correct`, 10 px) folded in where it matters.

## How

- `roman-ice-public factors --null NAME` (new): v3 evaluated somewhere else while each star
  keeps its own SED and throughput. `sca+K` (another SCA, same pixel), `rot180`,
  `shift:N` (N px in x and y, wrapped), `bin:N` (mean over up to 8 x 8 positions in the
  star's N-px block = v3 at N px resolution; bin:4096 = one value per SCA), `time:reverse`
  (the passes in reverse order). `--throughput-sca 1` = WFI01's throughput for every SCA.
  Checked (`notebooks/ice_public/null_check.py`): with no null, the stored factors are
  reproduced exactly.
- Each one goes through the same route as R1 (factors -> apply -> roman-trend aper_dumo,
  segments auto -> scorecard): `notebooks/ice_public/submit_nulls.sh`.
- Budget: `notebooks/ice_public/error_budget.py`, trend pairs (see its docstring).
- CAR-94: the release's own `car94_flat_transfer.py`, 18 SCAs x pass pairs 12->13, 13->14,
  14->16, 12->16, 16->17 (array 40178), summarised by `notebooks/ice_public/car94_closure.py`.
- Test C: `segment_overlap.py` now writes `stars_both_segments.csv` (22,523 stars with >= 7
  bands in both segments); roman-trend `--segments none --sources` that list.

## 1. Null tests (median per-SCA rms % / median 1024-px cell rms %)

| run | F062 | F087 | F106 | F129 | F146 | F158 | F184 | F213 |
|---|---|---|---|---|---|---|---|---|
| raw R0 | 0.89 / 1.00 | 1.35 / 1.40 | 0.50 / 0.55 | 1.73 / 1.73 | 0.17 / 0.22 | 0.36 / 0.39 | 1.27 / 1.28 | 0.82 / 0.85 |
| **v3** | 1.57 / 1.76 | **0.25 / 0.32** | **0.16 / 0.21** | **0.14 / 0.22** | 0.16 / 0.20 | 0.22 / 0.28 | 0.24 / 0.33 | 0.66 / 0.73 |
| time reversed | 1.94 / 2.04 | 3.14 / 3.21 | 0.88 / 0.92 | 3.29 / 3.30 | 0.51 / 0.53 | 0.95 / 0.96 | 2.21 / 2.23 | 1.85 / 1.87 |
| other SCA (+1) | 1.68 / 1.84 | 1.07 / 1.15 | 0.67 / 0.70 | 0.35 / 0.36 | 0.18 / 0.23 | 0.33 / 0.39 | 0.28 / 0.36 | 0.68 / 0.74 |
| other SCA (+9) | 1.65 / 1.77 | 1.21 / 1.36 | 0.58 / 0.64 | 0.26 / 0.33 | 0.17 / 0.22 | 0.41 / 0.47 | 0.28 / 0.37 | 0.69 / 0.77 |
| rotated 180° | 1.64 / 1.76 | 0.25 / **0.69** | 0.17 / **0.35** | 0.15 / 0.26 | 0.16 / 0.22 | 0.23 / 0.33 | 0.24 / 0.33 | 0.68 / 0.73 |
| shift 1024 px | 1.58 / 1.76 | 0.26 / **0.58** | 0.17 / **0.31** | 0.15 / 0.24 | 0.16 / 0.22 | 0.23 / 0.31 | 0.24 / 0.33 | 0.67 / 0.73 |
| shift 256 px | 1.59 / 1.74 | 0.24 / 0.32 | 0.16 / 0.22 | 0.14 / 0.22 | 0.16 / 0.20 | 0.22 / 0.28 | 0.24 / 0.33 | 0.67 / 0.73 |
| shift 64 px | 1.54 / 1.77 | 0.25 / 0.31 | 0.16 / 0.21 | 0.15 / 0.21 | 0.16 / 0.20 | 0.22 / 0.27 | 0.24 / 0.32 | 0.68 / 0.74 |
| v3 at 64 px | 1.62 / 1.74 | 0.25 / 0.31 | 0.16 / 0.21 | 0.14 / 0.22 | 0.16 / 0.20 | 0.21 / 0.27 | 0.24 / 0.32 | 0.67 / 0.72 |
| v3 at 256 px | 1.64 / 1.74 | 0.25 / 0.31 | 0.16 / 0.21 | 0.14 / 0.21 | 0.16 / 0.21 | 0.22 / 0.28 | 0.25 / 0.32 | 0.67 / 0.72 |
| v3, one value per SCA | 1.63 / 1.67 | 0.24 / **0.43** | 0.16 / **0.27** | 0.15 / 0.24 | 0.16 / 0.21 | 0.23 / 0.28 | 0.24 / 0.32 | 0.67 / 0.72 |
| WFI01 throughput | 1.52 / 1.73 | 0.29 / 0.36 | 0.19 / 0.23 | 0.15 / 0.22 | 0.15 / 0.20 | 0.22 / 0.28 | 0.24 / 0.33 | 0.66 / 0.72 |

- **Time** matters most: reversed passes are worse than no correction in every band.
  The model's time behaviour is what the stars confirm.
- **SCA-to-SCA level** is real information: on another SCA the per-SCA rms goes up 4-7x
  in F087/F106 and 2x in F129/F158.
- **Within-SCA pattern on large scales** is real: rotating or shifting by 1024 px doubles
  the 1024-px cell scatter in F087 and F106 (0.32 -> 0.58-0.69, 0.21 -> 0.31-0.35). Smaller
  but visible in F129/F158. F146/F184/F213 can't tell (little structure there).
- **Below ~256 px the stars see nothing.** Shifts of 64 or 256 px and v3 averaged to 64
  or 256 px score the same as the real model. One value per SCA loses the structure
  (cells: F087 0.32 -> 0.43, F106 0.21 -> 0.27). The 16-px grid gains nothing measurable for star
  photometry at this star density (it may for the RCS).
- **F062 fails every null equally.** A model shifted by 64 px scores *better* than the
  real one (1.54 vs 1.57). v3 carries no usable F062 information for the stars: the F062
  correction is dominated by its error (agrees with the 645-794 nm gap finding).
- Throughput per SCA vs WFI01: 0.03-0.05 % in F087/F106, otherwise nothing.

## 2. Error budget (per-SCA, rms over SCA x epoch, %)

| term | F062 | F087 | F106 | F129 | F146 | F158 | F184 | F213 |
|---|---|---|---|---|---|---|---|---|
| stars (bootstrap) | 0.11 | 0.04 | 0.03 | 0.03 | 0.02 | 0.03 | 0.04 | 0.05 |
| SED (pivot vs Pickles) | 0.09 | 0.04 | 0.01 | 0.01 | 0.03 | 0.02 | 0.00 | 0.01 |
| throughput (per SCA vs WFI01) | 0.11 | 0.09 | 0.05 | 0.03 | 0.02 | 0.05 | 0.03 | 0.02 |
| resolution (16 vs 64 px) | 0.10 | 0.01 | 0.01 | 0.01 | 0.01 | 0.01 | 0.01 | 0.02 |
| model (v2 vs v3, segment 1) | 1.25 | 0.08 | 0.09 | 0.02 | 0.03 | 0.07 | 0.11 | 0.50 |
| PSF/aperture, plain vs EE | 0.14 | 0.19 | 0.10 | 0.13 | 0.11 | 0.19 | 0.26 | 0.42 |
| PSF/aperture left after COG (cog10 vs cog15) | 0.06 | 0.07 | 0.08 | 0.08 | 0.05 | 0.09 | 0.10 | 0.12 |
| **sum, with COG** | 1.26 | 0.15 | 0.13 | 0.09 | 0.07 | 0.13 | 0.16 | 0.52 |
| **observed excess, v3 + COG 10** | 1.10 | 0.18 | 0.13 | 0.11 | 0.12 | 0.13 | 0.15 | 0.29 |
| observed rms, v3 + COG 10 | 1.55 | 0.23 | 0.21 | 0.14 | 0.15 | 0.20 | 0.17 | 0.34 |
| observed rms, v3 plain | 1.55 | 0.27 | 0.18 | 0.14 | 0.14 | 0.19 | 0.25 | 0.66 |

- Flat F_nu instead of star SEDs: 0.66 % in F062 and 0.38 % in F087. So the star SEDs are
  needed (pivot and Pickles agree to <= 0.04 %).
- `rate_param_cov` is left out: sigmas 0.6-7e-5 on rate multipliers of ~1, i.e. < 1e-4 of
  the thickness.
- With COG, the budget accounts for the observed excess in F087-F184 to within 0.03-0.05 %.
  The two biggest terms are the model (v2 vs v3, an upper bound: v2 is the older, worse
  model) and the PSF term that COG leaves.
  F213: the budget (0.52) is above the excess (0.29) because v2 - v3 overstates v3's
  error there. F062: model error dominates (as the nulls say).
- COG 10 halves F213 (0.66 -> 0.34) and brings F184 from 0.25 to 0.17. F106/F158 are
  slightly worse (0.18 -> 0.21, 0.19 -> 0.20): the per-exposure COG noise is comparable to
  the PSF term there.
- **Field level (rms over epochs, %) goes the other way in F106-F158.**
  F106 0.15 -> 0.19, F129 0.04 -> 0.10, F146 0.05 -> 0.11, F158 0.09 -> 0.18. Better in
  F087 (0.21 -> 0.19), F184 (0.14 -> 0.08), F213 (0.58 -> 0.25). F062 unchanged (1.24).
  The COG factor is relative to each filter/SCA's median over all exposures, so a change
  in the 3.75/10 px ratio that is common to the focal plane moves the field level.
  Either that change is real (light moving out to 3.75-10 px), so v3 + plain apertures
  was flat by luck in F129/F158. Or the per-exposure ratio carries a common bias (stars
  with ice-dependent colours, background in the 10-px annulus). Not resolved. Until it
  is, quote per-SCA numbers with COG and field numbers both ways.
  Budget at field level (with COG): F087 0.10, F106 0.09, F129 0.03, F146 0.04, F158 0.08,
  F184 0.06 % vs observed 0.08-0.19 %. The field excess in F106-F158 under COG is not in
  the budget (`nulls/budget/error_budget.csv`).

## 3. CAR-94 closure (median over 18 SCAs; within-SCA shape, %)

| pass pair | | F062 | F087 | F106 | F129 | F158 | F184 |
|---|---|---|---|---|---|---|---|
| 12->16 | flat change, 16 px | 2.82 | 0.66 | 0.21 | 0.40 | 0.40 | 0.51 |
| | after v3 transfer | 0.038 | 0.042 | 0.037 | 0.037 | 0.032 | 0.031 |
| | same, 1024-px cells | 0.022 | 0.027 | 0.022 | 0.025 | 0.018 | 0.017 |
| 16->17 (across decon 3) | flat change, 16 px | 4.12 | 0.35 | 0.24 | 0.40 | 0.30 | 0.38 |
| | after v3 transfer | 0.035 | 0.050 | 0.045 | 0.034 | 0.034 | 0.035 |
| | same, 1024-px cells | 0.016 | 0.032 | 0.020 | 0.011 | 0.008 | 0.009 |

Every pair (12->13, 13->14, 14->16 too) is 0.02-0.05 % after the transfer.
Measured-on-model slope 0.87-1.04, correlation 0.98-1.00 where the change is large.
`car94/closure/closure{,_summary}.csv`.

- On independent LED data (CAR-94 shares no exposures with the fit), v3 carries the
  within-SCA pattern to ~0.03 %, including F062 at LED1 and across decon 3.
- Stars, same scale (1024-px cells within an SCA, v3): 0.17 % scatter in F087, of which
  0.06 % is excess over the errors; F106-F184 excess 0-0.04 %. So the stars agree with the
  closure: no within-SCA model error is detected outside F062 (0.44 %) and F213 (0.12 %).
- F062 contrast: the LED1 closure is fine, but the F062 band is not. This fits a wrong
  r(λ) at 645-794 nm, which LED1 (599-645 nm) never sees.

## 4. Test C (overlap stars, one reference EP3 P1, across the PA change)

Max |field bias| % over EP4 P2-P5 (22,523 stars with >= 7 bands in both segments):

| run | F062 | F087 | F106 | F129 | F146 | F158 | F184 | F213 |
|---|---|---|---|---|---|---|---|---|
| raw | 2.15 | 4.98 | 0.78 | 3.96 | 1.22 | 2.73 | 2.09 | 3.01 |
| v3 | 1.86 | 0.34 | 0.29 | 0.10 | 0.23 | 0.18 | 0.25 | 0.87 |
| v3 + EE | 1.89 | 0.37 | 0.29 | 0.06 | 0.27 | 0.25 | 0.11 | 0.49 |
| v3 + COG 10 | 2.00 | 0.35 | 0.30 | 0.12 | 0.25 | 0.25 | 0.20 | 0.46 |

- Test C is the harshest one: the same stars on other pixels (often other SCAs) after the
  roll, no stitch. v3 brings F087-F184 within 0.1-0.35 % of the stars' EP3 P1 fluxes.
  F062 drifts to +1.9 % by EP4 P5. F213 reaches 0.9 % (0.5 % with EE or COG).
  None of F087-F184 meets the 0.2 % field target at every epoch. Worst: F087 -0.34 % at
  EP4 P2, F106/F146 -0.23..-0.29 % at EP4 P5 (2 days past v3's data).
- Per-SCA rms in test C is 2.2-3.4 % for raw *and* corrected: with no stitch, a star's
  per-SCA change compares two different pixels. Most of that is the ground-flat /
  Q_f/Q_j term (the L2 flat's error between the pixels), not ice. Not a model score.

## Verdict

- The correction is the model being right, not chance: the time and SCA nulls fail
  badly, and the within-SCA large-scale pattern is confirmed in F087/F106.
- Independent CAR-94 flats close to 0.03 % within SCAs, and the star budget closes to
  0.03-0.05 % in F087-F184 once the aperture term is handled by COG (per SCA; at field
  level COG adds an unexplained 0.1 % in F106-F158).
- F062 has no support: the nulls can't tell v3 from a shifted v3. F213 is limited by
  the model plus the PSF term.
- Finer than ~256 px the stars can't test the model.

## Where the money plots are

All under `s3-nexus/01043/analysis/ice_public/`.

| folder | what |
|---|---|
| `money/v3_aper_dumo/` | **main set**: v3 as published, aper_dumo, segments auto. `money_trend.png` (raw), `money_corrected.png` (v3-corrected), `money_tests.png` (tests A/B/C), `money_versions.png` (v1/v2/v3), `money_focalplane_<filter>_<epoch>.png` (per-SCA maps), `money_spectrum{,_resid}_EP4_P{1,3,5}.png` (change vs wavelength), `stars/` (per-star histograms per SCA) |
| `money/v3_aper_dumo_cog10/` | v3 + curve-of-growth correction (10 px): `money_trend.png`, `money_corrected.png` only |
| `v3/money/aper_dumo_ee/` | v3 + EE correction (first set) |
| `money/v3pickles_aper_dumo/` | v3 with Pickles-fit SEDs |
| `money/r2b_aper_dumo/` | route R2b (CAR-94 re-flat + v3 bridge) |
| `money/v3m10_aper_dumo/` | derived v3 + m10 mode shift (not adopted: unphysical R) |
| `car94/closure/SCA<NN>_<A>_<B>/` | CAR-94 closure per SCA and pass pair: `summary.png`, `<filter>.png` (flat_B/flat_A, model transfer, residual) |

This note's checks (nulls, budget, test C) have no plots yet, only tables:
`nulls/score/scorecard{,_summary}.csv`, `nulls/budget/error_budget.csv`,
`nulls/score_testC/scorecard.csv`, `car94/closure/closure{,_summary}.csv`.
