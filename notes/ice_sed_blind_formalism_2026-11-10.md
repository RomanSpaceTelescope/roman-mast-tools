# Ice correction in a single-exposure pipeline, no SED known: formalism and plan, v3 (2026-11-10)

Question: if a pipeline corrects each exposure for the ice with no knowledge of the sources' SEDs, how
good is the correction?

Decisions (user, 2026-11-10):
- Model: our best v3, **`v3boszqe_noS0_p7`** (car-190 v3 on 16 px superpixels; band weight = SED ×
  per-SCA stpsf throughput × flight QE shape, `--qe-mode noS0`; truth SEDs = BOSZ + MIST + Bayestar19
  fits, `model_seds/full/01043_seds.npz`; chain in `notes/work_1043_ep4p67/submit_bosz.sh`).
- The pipeline corrects **back to the ice state at the zeropoint calibration epoch t_cal**.
- The pipeline's reference SED is **flat F_ν**.
- **t_cal = 2026-10-27** (zeropoint epoch); used as 2026-10-27T05:40 UTC, the middle of that day's 1043 pass
  (05:13-06:02). v3 ice there (SCA 1 median): d ≈ 101 nm, vs ≈ 240 nm on 10-18 before the decon, 66 nm on
  10-23 after it, 195 nm on 11-06. So t_cal is not ice-free and d − d_cal changes sign over the program.

(Two earlier versions of this note, for the CAR-201 bundle and for the trend analysis with segment
references, were replaced.)

Status: plan. No jobs run yet.

## 1. What the pipeline would do

A single exposure gives one filter, so no colour. The pipeline can only apply a **per-pixel flux-scale map**
for each filter and time, like a time-dependent flat:

    C_f(p, t) = F_f^flat(p, t) / F_f^flat(p, t_cal)      (divide the image by C)

with the v3 factor for a source of SED S at pixel p (code: `roman_ice_public._factors_at`)

    F_f^S(p, t) = g(p, t) · ⟨R_p(λ, d_p(t))⟩_S,     ⟨x⟩_S = ∫ S W_f,p x dλ / ∫ S W_f,p dλ

- R_p = S_p(λ, d)/S_p(λ, 0): v3 film response (ice thickness d_p(t) on the clean detector reflection),
- W_f,p = stpsf throughput × QE(λ, p)/QE_median,
- g = v3 grey term (independent of the SED, so it cancels in everything below),
- F^flat = the same with S = flat F_ν. This is the existing column **`factor_flat_sed`**.

What the source actually needs is F_f^S(p, t)/F_f^S(p, t_cal). The pipeline error for one source is

    δm_f(p, t) = −2.5 log10 [ (⟨R(t)⟩_S / ⟨R(t_cal)⟩_S) / (⟨R(t)⟩_flat / ⟨R(t_cal)⟩_flat) ]

```mermaid
flowchart LR
  E[exposure, filter f, time t] --> M[map C f,p,t = F flat t / F flat t_cal]
  M --> I[image / C] --> P[photometry: zeropoint from t_cal]
  S[true SED of a source] -.unknown to the pipeline.-> X[error δm = true ratio vs flat ratio]
  M --> X
```

## 2. Why the error is a colour term, and how big

Expand ln R around the band's reference wavelength λ_f: ln R = c0 + c1(λ − λ_f) + ½c2(λ − λ_f)² + …
Averaging over the band (cumulant expansion) gives ln⟨R⟩_S ≈ c0 + c1 μ_S + O(σ_S²), with μ_S = ⟨λ⟩_S − λ_f
the source's effective-wavelength shift inside the band. So

    δm_f(p, t) ≈ −1.086 · [c1(p, t) − c1(p, t_cal)] · (μ_S − μ_flat)          (1)

- **Only the change of the chromatic tilt between t_cal and t matters.** A source whose SED is flat
  F_ν is corrected exactly, at any ice thickness.
- μ_S − μ_flat grows with how far the source's colour is from flat F_ν (AB colour 0). Field stars in
  1043 are red in AB terms (F062 − F158 of order +1 mag), so flat F_ν leaves a **bias**, not just
  scatter. The correction is too small or too large for all of them in the same direction.
- The tilt change grows with |d(t) − d(t_cal)|: the error grows as the ice evolves away from its
  calibration state, and is zero at t = t_cal.
- Largest where the band is wide and the film response varies fastest with λ: F062 (480-760 nm, below
  LED1), then F146. Smallest at F184/F213.
- This is something the pipeline can document as a known **colour term**, β_f(p, t) = −1.086 Δc1 k_f
  (mag per mag of colour). Users with a colour (catalog level) can remove it afterwards.

## 3. Plan

Truth = v3 full-SED factors per detection, ~49k stars, all 1043 detections through EP4 P7:
`s3-nexus/01043/analysis/ice_public/v3boszqe_noS0_p7/factors/factors.parquet` (columns `factor`,
`factor_flat_sed`, `factor_gray`, `d_nm`, `superpixel`, `t_mid`, `sed`, x, y, sca, filter).
These hold ⟨R(t)⟩ at each detection's own time. The t_cal half is missing: ⟨R(t_cal)⟩ at the same pixel,
for both the star's SED and flat F_ν.

```mermaid
flowchart LR
  T[v3 factors.parquet: F S t, F flat t] --> J[join]
  N[new: F S t_cal, F flat t_cal per detection<br>_factors_at with t = t_cal, same pixel and weights] --> J
  J --> D[δm per detection]
  D --> R[per filter × epoch: median bias, robust std,<br>slope vs colour, per-SCA spread, vs d t − d t_cal]
  R --> C[compare with v3's own error: SCA rms 0.15-0.34 %, F062 0.96 %]
```

1. **Script `notebooks/ice_public/sed_blind_pipeline.py --t-cal UTC`**, per SCA (SLURM array 1-18):
   reads that SCA's rows from the v3 factor table, groups by filter, recomputes with
   `roman_ice_public._factors_at` at the detections' pixels with t = t_cal (same `band_grid`, flight QE
   `QE2a_flight_qe_sca256_v3.h5` in `noS0` mode, SEDs from `01043_seds.npz`), and writes
   F^S(t_cal), F^flat(t_cal), δm. Check first: with t_cal = t_mid it must give δm = 0 exactly.
   SLURM: `--array=1-18 -p cpu-lg -c 1 --mem=30G -t 02:00:00` (same as the original factor jobs).
2. **Special case t_cal at d = 0 (calibrated before any ice), free:** ⟨R(t_cal)⟩ = 1 for every SED, so
   δm = −2.5 log10(factor / factor_flat_sed) from the existing table. It is an upper envelope for a t_cal
   with thin ice. Run first, with the same summary script (`--t-cal none`), one job
   `-p mem-lg -c 2 --mem=100G -t 01:00:00`.
3. **Summary per filter × epoch × SCA**: median δm (bias), robust std (star-to-star scatter at fixed time),
   slope vs the star's colour (measured colour term β, to check eq. 1), and δm vs d − d_cal. Plots: δm vs
   time per filter (median + 16-84 %), δm vs colour for the worst epoch, a per-SCA map at the last epoch.
   Show sample SEDs of the extreme-δm stars with their Roman mags (memory: SED sample plots).
4. **Verdict per filter:** is |bias| and scatter well below v3's own error with the full SED (all
   passes, COG10 + stitching: SCA rms F062 0.96, F087 0.16, F106 0.21, F129 0.15, F146 0.19, F158 0.18,
   F184 0.17, F213 0.34 %)? Where not, report the colour term β_f(t) the pipeline should publish.

All from the repo root after `source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"`,
with batch scripts in `_runs/` (`sbatch --wrap` runs `sh`, where `source` fails).

### Implementation and jobs

`notebooks/ice_public/sed_blind_pipeline.py` (`run` per SCA, `summary`), wrapper `_runs/sedblind.sh run|summary`
(sources `~/env.sh`, exports the MAST token and `STPSF_PATH`). It reads the SCA's part of the v3 factor
table, recomputes the factors at t_cal with `roman_ice_public.detection_factors` (same pixels, SEDs, QE `noS0`),
and stops unless the first exposure reproduces the table's `factor` and `factor_flat_sed` (|ratio − 1| < 1e-9).
Per detection it writes `dm_mmag` = +2.5 log10[(F_S(t)/F_S(t_cal)) / (F_flat(t)/F_flat(t_cal))] (> 0: after the
pipeline correction the source reads faint) and `dm_dcal0_mmag` (step 2, t_cal at d = 0). Colour for the plots:
synthetic AB F062 − F158 from the star's SED at the pivot wavelengths (0 = flat F_ν).
Output: `s3-nexus/01043/analysis/ice_public/sed_blind_v3_tcal20261027/` (`parts/`, `summary_filter_day.csv`,
`summary_worst_day.csv`, `dm_vs_time.png`, `dm_vs_colour_worst_day.png`).

| job | command | SLURM |
|---|---|---|
| 43853 | `sbatch _runs/sedblind.sh run` (SCA 1 test) | `-J sb-test --array=1 -p cpu-lg -c 1 --mem=30G -t 02:00:00` |
| 43854 | `sbatch _runs/sedblind.sh run` (SCA 2-18) | `-J sb-run --array=2-18 -p cpu-lg -c 1 --mem=30G -t 02:00:00` |
| 43855 | (summary, old plots; cancelled, superseded by 43874) | |
| 43874 | `sbatch _runs/sedblind.sh summary` (money plot + supports) | `-J sb-sum -p mem-lg -c 2 --mem=100G -t 01:00:00` |

SCA 1 test: reproduction exact (max \|ratio − 1\| = 0), 785,616 detections.

### Plots (summary step)

- **Money plot `money_dm_vs_time.png`**: per filter, pipeline − truth (mmag) vs date, one line per third of
  the stars by SED colour F062 − F158 (blue / middle / red; solid / dashed / dotted), bands 16-84 %; grey band =
  ± v3's own error with the full SED (SCA rms, scorecard); t_cal and the decon marked. Inside the grey band =
  going SED-blind costs nothing measurable; outside = the pipeline must publish a colour term.
- `dm_vs_dd.png`: error vs d − d_cal (30k detections per filter): eq. (1) predicts a line through 0 for each
  colour group, and the decon makes d − d_cal change sign.
- `colour_term_vs_dd.png` (+ `colour_term_filter_day_sca.csv`): β = slope of error vs colour per SCA × pass.

## 4. Results (job 43874; 13,677,057 detections, 18 SCAs, ~49k stars, 2026-09-28 to 11-06)

`s3-nexus/01043/analysis/ice_public/sed_blind_v3_tcal20261027/` (`dm_vs_time.png`, `dm_vs_colour_worst_day.png` are
leftovers of the cancelled 43855, old plot style). Error = pipeline (flat F_ν) − truth (full SED), mmag, > 0 = reads
faint. Worst pass per filter; v3's own error (full SED, SCA rms) for comparison:

| filter | worst \|median\| | robust std | 1-99 % | SCA-to-SCA rms | v3 own error | verdict |
|---|---|---|---|---|---|---|
| F062 | 11.9 (09-28) | up to 16.3 (10-18) | −39 … +61 | up to 11.2 | 10.4 | **fails**: comparable to / larger than the model error, tails ±40-60 |
| F087 | 3.5 (09-28) | up to 4.2 (10-18) | −13 … +15 | up to 3.8 | 1.7 | **fails** at large \|d − d_cal\| (2× the model error) |
| F106 | 1.1 (09-28) | ≤ 0.8 | −3.6 … +1.4 | ≤ 0.9 | 2.3 | OK |
| F129 | 0.9 (10-18) | ≤ 0.4 | −0.5 … +1.6 | ≤ 0.2 | 1.6 | OK |
| F146 | 1.3 (10-18) | ≤ 0.5 | −1.2 … +2.6 | ≤ 0.5 | 2.1 | OK (0.6× the model error at worst) |
| F158 | 0.6 (10-18) | ≤ 0.4 | −1.6 … +1.1 | ≤ 0.2 | 2.0 | OK |
| F184 | 0.9 (10-18) | ≤ 0.3 | −0.6 … +2.0 | ≤ 0.2 | 1.8 | OK |
| F213 | 0.05 | ≤ 0.1 | −0.2 … +0.3 | ≤ 0.02 | 3.7 | free |

- Exactly 0 at t_cal (check), and the error grows with \|d − d_cal\| in every band: the pre-decon passes
  (d − d_cal up to +122 nm on 10-18) and the first passes (−60 nm) are the worst; 11-06 (+86 nm) is heading there.
- **F106-F213: a flat-F_ν pipeline correction is good enough** (≤ 1.3 mmag median, ≤ 0.8 mmag scatter, inside v3's
  own error at every pass). The error is mostly a common offset (all colour thirds move together), not a colour term.
- **F087**: a clean colour term: the red third is off by 3-6 mmag, the blue third by ≤ 1.5. Slope vs F062 − F158
  up to ±1.7 mmag/mag. Correctable with one colour at the catalog level.
- **F062: not a colour term.** Slope vs F062 − F158 only −1.8 … +0.7 mmag/mag while the scatter is 13-16 mmag, and the
  error is not linear in d − d_cal (sign changes between +40 and +90 nm: the film's fringe moves through the band).
  The in-band shape that matters is set by the SED below ~624 nm, which one broad-band colour does not capture.
  Eq. (1) (first order in the tilt) breaks down there. F062 needs the SED, or a different colour (bluer than F062?).
- For comparison, zeropoints set with no ice (`bias_dcal0_mmag`): worst median F062 −11.1, F087 −6.9, F106 +2.1,
  F146 +1.7 mmag. Similar at F062, about twice as large at F087/F106/F146. Calibrating with ice on helps because
  most passes are closer to d_cal than to 0.
- Trap: 10 detections (SCA 1 superpixels 65214, 65470, `reportable` False) have v3 d = 0.4-29 µm: a pipeline must
  apply the v3 `reportable` mask.

## 5. CAR-201 stars and a tabulated colour correction (job 43894)

`sed_blind_pipeline.py colourterm` (`sbatch -J sb-col -p mem-lg -c 2 --mem=100G -t 01:30:00 _runs/sedblind.sh colourterm`).
- Scored sample: the CAR-201 modulation-fit stars (`car201_modulation_fit_stars.csv`, Gaia DR3 ids → `roman_source_id` via
  `catalog_ice/01043_catalog.csv`), each only on its listed detector: 5,850 star x SCA pairs, 1,079,377 detections.
  `reportable` mask applied.
- Table: per filter x pass x SCA, least squares dm = p0 + p1 (c − c_ref) (+ p2 (c − c_ref)²), fitted on the stars that are
  **not** in the CAR-201 list (12.3 M detections), applied to the CAR-201 stars (held out). c = synthetic AB colour of the two
  neighbouring bands from our SED fits (F062: F062 − F087, F087: F062 − F106, …, F213: F184 − F213). F062 also with the measured
  Gaia G − RP. Outputs `colourterm_table.csv` (the pipeline product), `car201_colourterm_summary.csv`, `car201_colourterm_worst.csv`,
  **`money_car201_colourterm.png`** (the money plot).

```mermaid
flowchart LR
  P[parts: dm per detection] --> TR[non-CAR-201 stars] --> FIT[fit a + b c + q c² per filter·pass·SCA] --> TAB[colourterm_table.csv]
  P --> CAR[CAR-201 star x SCA pairs] --> AP[dm − table c] --> SC[median, rstd, 1-99 %, SCA rms per pass]
  TAB --> AP
```

Worst pass, CAR-201 stars, mmag (|median| / robust std / 1-99 %):

| filter | flat F_ν | + colour, linear | + colour, quadratic | v3 own error |
|---|---|---|---|---|
| F062 | 11.5 / 11.3 / −29 … +48 | 2.6 / 8.2 / −32 … +31 | 1.2 / 7.8 / −34 … +31 (Gaia G−RP: 0.7 / 8.2) | 10.4 |
| F087 | 1.6 / 1.9 / −7.2 … +8.8 | 0.07 / 0.9 / −3.9 … +3.9 | 0.3 / 1.0 | 1.7 |
| F106 | 0.5 / 0.5 | 0.04 / 0.19 | 0.01 / 0.18 | 2.3 |
| F129 | 0.7 / 0.7 | 0.05 / 0.10 | 0.04 / 0.10 | 1.6 |
| F146 | 1.2 / 0.4 | 0.19 / 0.22 | 0.08 / 0.23 | 2.1 |
| F158 | 0.1 / 0.8 | 0.11 / 0.09 | 0.10 / 0.16 | 2.0 |
| F184 | 0.8 / 0.2 | 0.00 / 0.18 | 0.01 / 0.16 | 1.8 |
| F213 | 0.2 / 0.1 | 0.00 / 0.05 | 0.00 / 0.05 | 3.7 |

- CAR-201 stars are a cleaner, bluer-than-average sample: flat-F_ν errors are smaller than for all stars (F087 1.6 vs 3.5 mmag).
- With one colour, F087-F213 errors drop to ≤ 0.3 mmag median, ≤ 1 mmag scatter: negligible against the model error.
  Linear is enough except F146/F062.
- F062: the colour correction removes the bias (11.5 → 1.2 mmag; Gaia G − RP 0.7) and the SCA-to-SCA rms (7.3 → 2.2), but the
  star-to-star scatter only drops 11.3 → 7.8 mmag, tails ±30 mmag. Still comparable to v3's own 10 mmag error.
- Caveat: colours are noise-free synthetic colours from the SED fits; with measured colours (σ_c), add |p1| σ_c.
  Truth is v3 with our SEDs (model-to-model; no photometry).

## 6. Plots

All in `s3-nexus/01043/analysis/ice_public/sed_blind_v3_tcal20261027/` (the `s3-nexus` link points to the S3 mount). Files shown below are the current ones; `dm_vs_time.png`
and `dm_vs_colour_worst_day.png` are leftovers of the cancelled job and are not used.

**Money plot, CAR-201 stars, before and after the tabulated colour correction** (`money_car201_colourterm.png`):
flat-F_ν error (red dotted) vs. linear and quadratic colour corrections; grey band = v3's own error with the full SED.

![CAR-201 money plot](../s3-nexus/01043/analysis/ice_public/sed_blind_v3_tcal20261027/money_car201_colourterm.png)

**Money plot, all stars, flat F_ν, by colour third** (`money_dm_vs_time.png`): the same error split into blue / middle / red
thirds of F062 − F158.

![All-star money plot](../s3-nexus/01043/analysis/ice_public/sed_blind_v3_tcal20261027/money_dm_vs_time.png)

**Error vs change in ice thickness since t_cal** (`dm_vs_dd.png`): the first-order formula predicts a line through zero per
colour group; F062 and F087 depart from it.

![Error vs ice change](../s3-nexus/01043/analysis/ice_public/sed_blind_v3_tcal20261027/dm_vs_dd.png)

**Colour term vs ice change, one point per SCA and pass** (`colour_term_vs_dd.png`): the coefficient a pipeline would
publish; its SCA-to-SCA spread is the uncertainty.

![Colour term vs ice change](../s3-nexus/01043/analysis/ice_public/sed_blind_v3_tcal20261027/colour_term_vs_dd.png)

### Plot fix (job 43928, `sbatch -J sb-sum -p mem-lg -c 2 --mem=100G -t 01:00:00 _runs/sedblind.sh summary`)

`dm_vs_dd.png` redone: the summary step now drops non-`reportable` detections (10 of 13.7 M, which stretched the F106 x axis
to 9000 nm), the dots are drawn in random order so red no longer hides blue, the y range is the 0.5-99.5 % range per filter,
and the lines are the median per colour third in 10 nm bins. The tables and other plots were regenerated with the same mask
(the change in the numbers above is negligible). Last bin (140-150 nm) has few stars: ignore its upticks.

### One wide colour for every filter (job 43932)

The money plot now also has `+ F062 − F158 colour, quadratic` (orange): the same table, fitted per filter x pass x SCA on the non-CAR-201
stars, but with the single colour F062 − F158 (synthetic, from the SED fits) in every filter. `sbatch -J sb-col -p mem-lg -c 2 --mem=100G -t 01:30:00 _runs/sedblind.sh colourterm`.
Worst pass, CAR-201 stars (|median| / robust std, mmag), quadratic: neighbour colour → F062 − F158:
F062 1.2 / 7.8 → 0.75 / 7.6; F087 0.27 / 1.04 → 0.22 / 0.94; F106 0.01 / 0.18 → 0.06 / 0.24; F129 0.04 / 0.10 → 0.01 / 0.33;
F146 0.08 / 0.23 → 0.05 / 0.31; F158 0.10 / 0.16 → 0.01 / 0.32; F184 0.01 / 0.16 → 0.04 / 0.13; F213 0.00 / 0.05 → 0.01 / 0.06.
Table: `car201_colourterm_worst.csv`.

## 7. The other way around: table fitted on the CAR-201 stars, scored on all the other stars, S/N ≥ 10 (job 43942)

`sbatch -J sb-all -p mem-lg -c 2 --mem=100G -t 02:00:00 _runs/sedblind.sh colourterm --reverse --min-snr 10`
(`--reverse`: fit on the CAR-201 star x SCA pairs, score on every other star; `--min-snr 10`: keep detections with
`flux_aper_dumo / flux_aper_dumo_err ≥ 10`, from `01043_detections.csv`, for the fit and the scored sample).
The S/N cut keeps 13,149,880 of 13,413,092 reportable detections (98 %); 1,079,333 train the table, ~12.07 M are scored.
Outputs `*_allstars_snr10.*` in `sed_blind_v3_tcal20261027/`; money plot `money_car201_colourterm_allstars_snr10.png`.

![All other stars money plot](../s3-nexus/01043/analysis/ice_public/sed_blind_v3_tcal20261027/money_car201_colourterm_allstars_snr10.png)

Worst pass, all other stars (|median| / robust std, mmag), quadratic unless stated; flat F_ν for comparison:

| filter | flat F_ν | neighbour colour | F062 − F158 | v3 own error |
|---|---|---|---|---|
| F062 | 12.0 / 16.5 | 0.7 / 10.5 | 0.7 / 10.4 (Gaia G − RP: 1.2 / 7.4) | 10.4 |
| F087 | 3.7 / 4.4 | 0.1 / 2.1 | 0.1 / 2.0 | 1.7 |
| F106 | 1.1 / 0.9 | 0.01 / 0.45 | 0.07 / 0.48 | 2.3 |
| F129 | 0.95 / 0.35 | 0.05 / 0.12 | 0.01 / 0.30 | 1.6 |
| F146 | 1.4 / 0.5 | 0.08 / 0.26 | 0.09 / 0.30 | 2.1 |
| F158 | 0.6 / 0.35 | 0.08 / 0.24 | 0.01 / 0.22 | 2.0 |
| F184 | 1.0 / 0.3 | 0.06 / 0.22 | 0.01 / 0.15 | 1.8 |
| F213 | 0.04 / 0.10 | 0.01 / 0.03 | 0.02 / 0.04 | 3.7 |

- A table fitted on only the 3.8k CAR-201 stars carries over to the other stars: medians ≤ 0.1 mmag in every band except F062 (0.7).
- The star-to-star scatter is larger than for the CAR-201 stars (flat F_ν F062 16.5 vs 11.3, F087 4.4 vs 1.9): the full sample has more
  diverse SEDs. After the colour table, F087 (2.1) is still above v3's own error (1.7), F062 (10.5) at it.
- Trap: the F062 − F158 quadratic leaves 3-4.5 mmag tails at F129, F146, F158 (1-99 %: −3.6 … +2.6 at F158, up to +4.5 at F129)
  that the neighbour-colour table does not. The quadratic is fitted on the CAR-201 colour range and extrapolates for stars outside
  it. Use the neighbour colour (or the linear term), and clip the colour to the training range.
- Gaia G − RP (F062 only) gives the smallest scatter (7.4 vs 10.5 mmag), but it exists only for the stars with a Gaia match (brighter,
  a different subset), so it is not a like-for-like comparison. Not yet checked on a common subset.

### Stars per panel (jobs sb-col and sb-all rerun with counts in the panel titles)

Panel titles of `money_car201_colourterm.png` and `money_car201_colourterm_allstars_snr10.png` now read "FILTER  N stars (per pass a-b)":
N = distinct scored stars with a reportable detection in that filter, a-b = fewest and most stars in a single pass. Tables:
`car201_colourterm_nstars.csv`, `car201_colourterm_nstars_allstars_snr10.csv`.

| filter | CAR-201 stars (per pass) | all other stars, S/N ≥ 10 (per pass) |
|---|---|---|
| F062 | 3,829 (2,815-3,815) | 31,619 (21,653-29,502) |
| F087 | 3,826 (2,809-3,803) | 44,481 (31,865-43,505) |
| F106 | 3,819 (2,779-3,784) | 44,898 (32,447-44,054) |
| F129 | 3,821 (2,730-3,758) | 44,885 (32,224-43,864) |
| F146 | 3,192 (2,143-2,976) | 42,555 (30,139-41,119) |
| F158 | 3,813 (2,667-3,681) | 44,870 (32,127-43,769) |
| F184 | 3,818 (2,775-3,784) | 44,762 (32,310-43,917) |
| F213 | 3,821 (2,805-3,807) | 40,986 (28,532-38,961) |

At F062 the S/N ≥ 10 cut removes ~30 % of the stars (31.6k vs ~44.5k in F087-F184): the faint, red stars are not detected at S/N 10
in the bluest filter. The F062 numbers of section 7 are therefore for a brighter, bluer subset.

## 8. Colour term computed from the v3 model alone (no star fits, no fitted offset)

Why: in sections 5 and 7 the table had a free constant per filter x pass x SCA fitted on stars, which forces the training median to zero.
Here nothing comes from stars (`sed_blind_pipeline.py lib | model | modelapply`, wrapper `_runs/sedblind.sh`):

```mermaid
flowchart LR
  L[MIST+BOSZ grid: 80 SEDs, Teff 3500-8000 x dwarf/giant x A_V 0-2<br>model_colour_lib.npz] --> M[per SCA, per exposure: v3 error dm of the flat-F_nu map<br>at 16x16 positions x 80 SEDs]
  M --> F[fit dm = b1 c + b2 c² through the origin<br>per SCA, and per 1024 px cell]
  F --> T[model_colour_table.csv: 127,296 rows]
  T --> A[modelapply: each star's colour c, clipped to the library range]
  S[v3 dm per detection] --> A --> P[residual dm - b1 c - b2 c²]
```

Flat F_ν has colour 0 and error 0, so the fit goes through the origin: the offset is fixed by the model.
Colours are the synthetic AB colours at pivot wavelengths (library: F062 − F158 from −0.84 to 3.53).
Jobs: library 43950 (`-J sb-lib -p cpu-lg -c 1 --mem=20G -t 00:20:00`); SCA 1 test 43951; SCAs 2-18 43952
(`-J sb-mod --array=2-18 -p cpu-lg -c 1 --mem=20G -t 01:00:00`); scoring (`-J sb-mapp -p mem-lg -c 2 --mem=100G -t 02:00:00`).
The first scoring runs (43953, 43970, 43971) were wrong: the per-SCA table was joined on `exp_label` only, giving each detection 18 rows
(other SCAs' coefficients); fixed by joining on (`exp_label`, `sca`) with an assert that the row count is unchanged.

Outputs in `sed_blind_v3_tcal20261027/`: `money_modelcolour_{car201,allsnr10}.png`, `model_colour_summary_*.csv`,
`model_colour_worst_*.csv`, `model_colour_nstars_*.csv`, `model_colour_table.csv`.

![model colour term, all stars S/N≥10](../s3-nexus/01043/analysis/ice_public/sed_blind_v3_tcal20261027/money_modelcolour_allsnr10.png)

![model colour term, CAR-201 stars](../s3-nexus/01043/analysis/ice_public/sed_blind_v3_tcal20261027/money_modelcolour_car201.png)

All stars with S/N ≥ 10 (35k-49k stars per filter, 1.2-1.8 M detections), worst pass, |median| / star-to-star robust std, mmag:

| filter | flat F_ν | neighbour colour, per SCA | neighbour colour, per 1024 px cell | F062 − F158, per SCA | v3 own error |
|---|---|---|---|---|---|
| F062 | 11.9 / 15.7 | 1.0 / 9.9 | 1.0 / **6.4** | 1.1 / 11.2 | 10.4 |
| F087 | 3.5 / 4.2 | 0.3 / 1.8 | 0.3 / **1.0** | 0.2 / 1.8 | 1.7 |
| F106 | 1.1 / 0.8 | 0.04 / 0.41 | 0.04 / **0.16** | 0.25 / 0.45 | 2.3 |
| F129 | 0.94 / 0.37 | 0.05 / 0.12 | 0.04 / **0.07** | 0.5 / 0.5 | 1.6 |
| F146 | 1.3 / 0.5 | 0.95 / 0.42 | 0.95 / 0.42 | **0.52 / 0.47** | 2.1 |
| F158 | 0.61 / 0.37 | 0.75 / 0.36 | 0.75 / 0.36 | **0.14 / 0.20** | 2.0 |
| F184 | 0.94 / 0.33 | 0.28 / 0.32 | 0.29 / 0.33 | **0.22 / 0.20** | 1.8 |
| F213 | 0.05 / 0.11 | 0.06 / 0.06 | 0.06 / 0.06 | 0.11 / 0.14 | 3.7 |

CAR-201 stars give the same picture with smaller scatter (F062 per-cell 4.8 mmag, F087 0.45, F106 0.10, F129 0.04).

- The model-only table works where a colour tilt exists in the filter (F062-F129, F184): bias → ≤ 1 mmag, scatter down 2-5x.
- **Spatial dependence matters:** per 1024 px cell vs per SCA cuts the star-to-star scatter at F062 (9.9 → 6.4), F087 (1.8 → 1.0), F106 (0.41 → 0.16), F129 (0.12 → 0.07) and the SCA-to-SCA rms at F062 (2.5 → 0.7); no change from F146 up.
- **F146 and F158: the neighbour colour does nothing** (bias stays 0.95 / 0.75 mmag, the flat value). The wide F062 − F158 colour fixes them (0.5 / 0.14) but
  hurts F129 (0.5) and F106. A pipeline should choose the colour per filter: neighbour for F062-F129, F184, F213; F062 − F158 for F146, F158.
- Without the fitted offset the earlier ≤ 0.1 mmag biases are not reproduced at F146/F158: those were set by the fitted constant.
- F062 stays hard: ~6.4 mmag star-to-star after the spatial term (v3 own error 10.4, but the two statistics differ), tails ±40 mmag.
- Caveat: the library is a regular grid, not the field's population, and the colours are noise-free SED colours.

### Plot labels (job 43978)

`money_modelcolour_{car201,allsnr10}.png` were redrawn without rescoring: `_runs/sedblind.sh modelplot`
(`-J sb-plot -p cpu-lg -c 1 --mem=8G -t 00:15:00`, reads `model_colour_summary_*.csv` and `model_colour_nstars_*.csv`).
Plain-language legend names (`VARIANT_LABEL`), a two-line title with sample / zeropoint date / program, labelled reference lines
(zeropoint date, decontamination, grey reference band), axis labels with units and the sign convention, and a "How to read this" footer.
The embedded images above show the new versions. The per-detector curved (blue) line lies under the per-region (purple) one in most panels.
