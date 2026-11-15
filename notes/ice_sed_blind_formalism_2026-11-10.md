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
