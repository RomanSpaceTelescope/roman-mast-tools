# Improving the public ice model with the 1043 stars (leave-one-out), first case: the LED1-LED2 gap

Started 2026-11-02. Status: **plan, for review; nothing run.** Parent:
`notebooks/ice_public_model_framework.md` (the zero-parameter assessment, still
running; this work must not change it).

## The general approach (user, 2026-11-02: "use the trending data to improve the model and reduce residuals, e.g. leave-one-out")

The public model is fixed where the RCS measures it and free where it doesn't.
The stars add information exactly where the RCS has none. So:

1. **A menu of corrections, each where the RCS is blind or where stars see what
   the LEDs can't.** All sit on top of the release (applied per detection, as R1):

   | term | where | parameters | why |
   |---|---|---|---|
   | δr(λ) in the RCS gaps | 645-794 nm (LED1-2), 871-986 (LED2-3), 1368-1428 (LED4-5), < 599 (blue of LED1), > 1745 nm (red of LED6) | complex splines that vanish across every LED band (so the RCS fit is untouched by construction) | F062, F087, F184, F213 band shapes |
   | growth scale k (first candidate, user 2026-11-02) | global, per decon cycle, per SCA, per cell | 1 / 3 / 18 / 288 | rate errors the stars see. v1 fits: k 0.98 +- 0.02 on F087-F158 (cells 0.91-1.05), 0.95 with F062, 0.92-0.96 with the zeropoint-fixed SEDs. Re-measure on v3: its rate blocks, cos theta / Snell physics and per-star factors differ. k scales the thickness grown within each decon cycle, d - d_off(episode), not the offset, so segment 2 (after decon 3) tests it honestly |
   | gray per SCA per decon | per SCA x episode | 18 x 3 | achromatic steps (and photometric zeropoints) |
   | PSF / aperture nuisance | per SCA x epoch, tied to the measured EE change | 1 slope per filter | the P4-P5 focus step is not ice; keep it out of the ice terms |

2. **Fit them to the stars' corrected residuals** (per SCA x epoch x filter; per
   cell where it matters). This is the R1 residual table, so a fit needs no
   re-streaming: Jacobians from the release's own core, as in P1 below.
3. **Decide with leave-one-out cross-validation, never with the training fit.**
   The cross-validated residual is the residual you would get on data the
   correction has never seen, so it is the number to quote.

   | fold type | leave out | tests |
   |---|---|---|
   | leave-one-epoch-out (10 folds) | one pass | time interpolation |
   | leave-one-segment-out (2 folds) | segment 1 or 2 | forecast across decon 3 + PA change (the hardest; the one to quote) |
   | leave-one-SCA-out (18 folds) | one detector | does a shared term transfer to an unseen detector? (decides global vs per SCA) |
   | leave-one-filter-out (8 folds) | one band | spectral transfer: predict F146 from the others, F213 from F184 + F158 |
   | leave-one-colour-group-out | one colour third | SED handling |

   - **Nested:** the knots, prior widths and per-SCA vs global choices are picked
     in an inner loop on the training folds only; the outer fold scores them.
   - **Keep a term only if it lowers the outer CV residual** by more than its
     bootstrap error, in the bands it targets, without raising any other band.
     Otherwise drop it. This is what stops "reduce residuals" from becoming
     "fit the noise".
   - **What to report per band:** v3 as is, best CV-selected correction, and the
     noise floor (back-to-back repeatability). Use the CV residual, never the
     training residual.

4. **Physics checks on every kept term:** LED band responses unchanged (< 0.02 %);
   |δφ|, |δ ln r| small and smooth; compare with the previous release's
   difference (v1 - v3) in the same window; CAR-94 flats unaffected (they are at the
   LED wavelengths).

5. **For each new release:** refit the same menu with the same folds. The size of the
   kept corrections says how much the release improved (ideally they shrink to 0),
   and the fitted δr(λ) per gap are the constraint the stars give the RCS model (for
   the user to pass on).

Lessons from the October fits (`ice_model_handoff.md`, `ice_fits/ep34_holdout`,
`cell7_ee`): free δr0 with loose priors gave tiny training residuals and poor
forecasts; the auto error floor shrinks with fewer points and over-weights short fits
(fix the floor from the full fit for every fold); forecasts from <= P3 were unstable.
So: few parameters, terms only in RCS gaps, floor fixed across folds.

Order of the first fits: (1) k alone (global, then per cycle / SCA), (2) the LED1-LED2
phase alone, (3) k + phase jointly. They are separable in time: k's error grows with time
and resets at each decon; a phase error is fixed in wavelength and follows the fringes as
the ice thickens. Leave-one-segment-out (fit before decon 3, predict after) is the test
that tells them apart. Keep whichever combination has the lowest outer CV residual.

The LED1-LED2 phase term below is the first spectral case of this approach.

## Why this first case

The F062 misfit of v3 comes from 640-770 nm (`checks/f062/f062_pieces.{png,csv}`):
- F062's band change is the small leftover of pieces that swing by 5-18 % and cancel.
- v3's fringes in 650-700 nm sit 10-20 nm bluer than v1's at EP3 P4-P5. Both agree
  at LED1. v1 follows the stars, v3 is off by up to 1.35 % (flat SED) / 2.2 % (pivot
  SEDs).
- The RCS has no data between LED1 and LED2. In the model's own band quadrature:
  LED1 599-645 nm, LED2 794-871 nm. So **645-794 nm is unconstrained** by the RCS
  and is filled by the spectral modes.
- That gap holds ~52 % of F062's light (640-760 nm) and the blue end of F087
  (760-794 nm).

The stars measure exactly this range. The question: **can a small, smooth
correction of the detector reflectance phase in 645-794 nm, fitted on some of the
1043 data, predict the rest of it?** If yes, it is a robust "public + stars"
F062 correction. If not, F062 stays a reported limit.

## Keeping it separate from the running assessment

| rule | how |
|---|---|
| no change to code the queued jobs import | new module `roman_ice_phase.py`; it imports `roman_ice_public` read-only and does not edit it; no `pip install -e` while ice jobs are queued (run as `python -I roman_ice_phase.py`) |
| separate outputs | everything in `s3-nexus/01043/analysis/ice_public/phase_led12/`; corrected tables in `s3-nexus/01043/icecorr_v3_phase_<name>/` |
| same frozen inputs | `catalog_ice`, `snapshot/stars.csv`, the same SEDs, v3 release (sha256 recorded), the R0 raw trends; read only |
| its own scorecard | the scorecard is re-run on the union of runs into `phase_led12/score/` (the main `score/` is left as is) |
| reproducible | every run writes its parameters, the fit/test split and input fingerprints to `phase_led12/<name>/phase.json` |

## The correction

Per superpixel, the public model's reflectance r(λ) becomes

    r'(λ) = r(λ) · exp(i δφ(λ)),    δφ(λ) = Σ_k a_k B_k(λ)

- B_k: 2-4 cubic B-splines with support strictly inside 650-790 nm, so δφ = 0
  and dδφ/dλ = 0 at both LED band edges.
- One set of a_k shared by the whole focal plane: the starting point. Per-SCA
  a_k only if the global version passes and the per-SCA one passes its own
  hold-out.
- Phase only at first. Then phase + |r| scale (the same splines on ln|r|) as a
  variant, to test whether amplitude is needed or degenerate with phase.
- Ice, thickness, rates, gray, cos θ, n(λ): untouched. The film response is
  computed with the release's own `ice_response_core` from r'(λ).

### Guard rails (checked for every fit; a fit that fails one is rejected)

1. **The LED bands don't move.** v3's own `led_band_response` (its LED1/LED2
   quadrature) with r' vs r, at every RCS epoch and every superpixel sample:
   |Δ| < 0.02 % (the RCS fit's own residual level). By construction it should be
   ~0; this checks it.
2. **Other bands don't move.** F106-F213 band factors change by < 0.01 %
   (outside the window). F087 does change (760-794 nm): it is fitted and scored.
3. **Small and smooth.** |δφ| < 0.5 rad. Report the max and the curve.
4. **Zero test.** With a_k = 0, the new code reproduces `roman_ice_public`'s v3
   factors to < 1e-9, on one SCA, per detection.

## Fit

- **Data:** the R1-v3 corrected trend residuals of F062 and F087, per SCA × epoch
  (`trends/R1_v3_aper_dumo_auto`, no EE: its residuals were lower), with their
  errors plus a floor (fitted, as `--ice-sys-pct auto`).
- **Model:** for each SCA and epoch, the change of the band factor with a_k,
  relative to EP3 P1. It is computed on the same 8x8 superpixel sample per SCA as
  `f062_diag.py`, weighted by the stars' SEDs. One composite SED per SCA
  (median of its trend stars), so the fit stays fast (a_k: 2-4 numbers).
- **Solver:** scipy least_squares, with a grid start over a_k (fringe aliases).
  Errors from the Jacobian × √χ²_r, plus a bootstrap over SCAs.
- **SEDs:** pivot (as the trends) and Pickles (from `seds_pickles/`, once
  validated). The fit is done for both; their difference is an error term.

## Tests (what makes it trustworthy)

| # | test | pass if |
|---|---|---|
| T1 | **Time hold-out:** fit on segment 1 (EP3 P1 - EP4 P1), predict segment 2 (EP4 P3-P5: after decon 3, other PA, other pixels, other thicknesses); and the reverse | held-out F062 field bias and per-SCA rms clearly better than v3 as is, and inside the targets (\|bias\| < 0.2 %, SCA rms < 0.5 %) |
| T2 | **Space hold-out:** fit on half the SCAs (checkerboard), predict the other half; swap | same, on the held-out SCAs |
| T3 | **Colour hold-out:** the colour-group trends (3 groups by F062 - F213) are not used in the fit | the F062 colour term predicted, not fitted, moves toward the data |
| T4 | **Cross-check with v1:** compare δφ(λ) with v1's phase minus v3's in 645-794 nm (v1 matched the stars better). Not used in the fit | same sign and shape (a check, not a requirement) |
| T5 | **F087 does not get worse:** F087 is in the fit; also check it on its own | F087 held-out rms not worse than v3 as is |
| T6 | **Nulls:** (a) fit to epoch-shuffled residuals; (b) window moved outside the gap (e.g. 500-560 nm, only F062's blue piece) | (a) gives no gain on held-out data; (b) fits worse than the 645-794 window, or the guard rails reject it (it would move LED1) |
| T7 | **Complexity:** 2 vs 3 vs 4 splines; phase vs phase + amplitude; global vs per SCA | keep the simplest that passes T1/T2. Report ΔBIC and held-out scores |
| T8 | **Full pipeline:** with the chosen a_k, per-detection factors for all 18 SCAs → corrected table → roman-trend (aper_dumo ± EE, segments auto/none) → scorecard + money plots M1-M3 | same pass criteria as T1, on every star, not the SCA-level fit |

The headline stays the zero-parameter v3 result. This term is reported apart, as
"public v3 + star-calibrated LED1-LED2 phase". It gets its own error: the spread of
a_k over T1/T2 folds and SED choices, propagated to the band factors.

## Steps

| step | what | output | cost |
|---|---|---|---|
| P0 | `roman_ice_phase.py`: perturbed reflectance, band factors from the release's core, the guard rails, the zero test | module + `phase_led12/checks/` | half a day |
| P1 | Jacobian table: band factor change per SCA × epoch × filter (all 8 filters) for each spline and for the growth scale k (per decon cycle), both SED choices | `phase_led12/jacobian.npz` | 1 SLURM job, ~15 min |
| P2 | Fits: segment 1 / segment 2 / all; checkerboard halves; 2-4 splines; phase / phase+amp; null fits | `phase_led12/fits/*.json`, `fits_summary.csv` | minutes each (array) |
| P3 | Hold-out scoring T1-T7, figures | `phase_led12/holdout/` | minutes |
| P4 | The chosen variant through the full per-detection pipeline (T8) | `icecorr_v3_phase_<name>/`, `phase_led12/trends/`, `phase_led12/score/`, money plots | ~1.5 h on SLURM |
| P5 | Write-up section in the framework doc | | |

P0-P3 need nothing from the running jobs. P4 waits for the Pickles-SED scorecard, so
it can use the better SED choice; it runs as its own job chain either way.

## Figures

- `phase_dphi.png`: δφ(λ) with its error band for each fit fold, v1 - v3 phase
  overlaid (T4), LED bands shaded.
- `phase_holdout.png`: F062 and F087 field residual vs time, v3 as is / fitted on
  segment 1 / held-out segment 2, and the reverse.
- `phase_checkerboard.png`: per-SCA residual rms, fitted vs held-out SCAs.
- `phase_guardrails.png`: LED1/LED2 band change and F106-F213 factor change (should
  be ~0).
- M1/M3 money plots from P4, side by side with the v3 ones.

## Questions

1. Fit with aper_dumo without EE (lower residuals so far), or keep aper_dumo + EE
   as in the headline?
2. Is a shared correction for the whole focal plane enough as the first goal, or do
   you expect per-SCA phase differences (each detector's own coating)?
