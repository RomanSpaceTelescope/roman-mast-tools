# Workflow: ice on the detectors from the 1043 photometric trend

Water ice condensing on the cold detectors adds a thin, nearly transparent
layer on top of their anti-reflection (A/R) coating. That changes how much
light the detectors reflect, by a different amount at each wavelength. The
1043 external ice monitor returns to the same field, with the same pointing
and roll, in all eight filters every few days, so its stars can measure that
change. This page runs the whole chain, from the archive's L2 files to an
ice growth rate per SCA and per detector cell, on real data: 1043 EP3 passes
1, 3, 4, 5, 6 (2026-09-28 to 10-14, 16.6 days), all eight filters,
exposures 2 and 3 of every visit, SCAs 1 and 10 (160 exposure files, run
2026-10-18). Reference: [program-tools.md](../reference/program-tools.md#ice-model---ice-or-roman-ice-trendcsv).

```
roman-phot (every visit, data + dumo)  → exposures/<exp_label>/
roman-catalog                          → catalog/01043_detections.csv
roman-trend --flux aper_dumo           → analysis/trend/01043_aper_dumo_trend.csv
roman-trend ... --ice (or roman-ice)   → analysis/trend/01043_aper_dumo_ice_*
```

## 1. Photometry of every visit (aperture on data + dumo)

```bash
# one visit = one filter (observations 1-8 = F062 F106 F129 F158 F184 F146 F087 F213)
for p in 1 3 4 5 6; do for obs in 1 2 3 4 5 6 7 8; do
  roman-phot --program 1043 --execution-plan 3 --pass $p --observation $obs \
      --exposures 2,3 --scas 1,10 --no-zoo --no-zoo-html --no-depth
done; done
```

`roman-phot` measures every point source with an aperture and with the
ePSF, on the L2 image and again on data + dumo (on by default). dumo is the
L2 extension that turns romancal's optimal ramp fit into a uniform-weight
fit. Adding it back undoes the false jump flags on bright star cores, which
otherwise cost bright stars 25–30 mmag at random
([roman-phot.md](../reference/roman-phot.md)). One visit, 2 exposures × 2
SCAs: ~4 minutes, ~1.9 GB peak. Two such loops ran side by side here.

Exposure 1 is left out on purpose. The first F062 exposure after the slew is
often 50–90 mmag faint while the telescope settles
([trending.md](trending.md)). Dropping exposure 1 in every filter keeps the
epochs alike.

## 2. One catalog

```bash
roman-catalog /data/phot/01043 --execution-plan 3 --max-sources 0
```

18,440 sources (13,327 stars), 10 s.

## 3. The trend, on aperture + dumo fluxes

```bash
roman-trend /data/phot/01043 --flux aper_dumo --cell 1024
```

What dumo buys (passes 1, 4, 5, 6; scatter of one detection for bright
stars, and of the exposure zeropoints within a visit):

| filter | floor, data | floor, data + dumo | expected from errors | exposure zp rms, data → data + dumo |
|---|---|---|---|---|
| F062 | 21.6 mmag | 7.6 | 8.2 | 2.9 → 0.2 mmag |
| F087 | 21.3 | 8.3 | 9.0 | 1.4 → 0.3 |
| F106 | 17.5 | 8.1 | 8.8 | 1.4 → 0.2 |
| F129 | 13.4 | 8.1 | 8.3 | 0.7 → 0.2 |
| F146 | 11.2 | 7.0 | 6.8 | 1.0 → 0.05 |
| F158 | 11.0 | 7.6 | 7.7 | 0.5 → 0.2 |
| F184 | 12.4 | 8.2 | 8.3 | 0.2 → 0.3 |
| F213 | 9.2 | 8.1 | 8.2 | 0.2 → 0.2 |

With dumo the bright stars repeat as well as their errors say, and the
trend errors shrink 3–8× in the blue filters. The trend values themselves
agree with data-only apertures and with the ePSF fluxes (data or data +
dumo) within 0.3 %.

Median change of the stars vs pass 1, whole field (SCAs 1 + 10, about
1,500–3,300 stars per filter; errors 0.02–0.07 %):

| filter | P3 (+1.5 d) | P4 (+5.2 d) | P5 (+9.9 d) | P6 (+16.6 d) |
|---|---|---|---|---|
| F062 | +0.32 % | +0.65 % | −0.37 % | −2.68 % |
| F087 | +0.37 | +2.02 | +4.58 | +6.18 |
| F106 | −0.09 | −0.29 | −0.61 | −0.73 |
| F129 | +0.49 | +1.62 | +2.72 | +3.63 |
| F146 | −0.01 | +0.16 | +0.38 | +1.24 |
| F158 | −0.02 | +0.18 | +0.79 | +2.65 |
| F184 | −0.42 | −1.11 | −2.07 | −1.87 |
| F213 | −0.30 | −1.00 | −2.14 | −2.84 |

Neighbouring filters move in opposite directions (F087 up 6 %, F106 down
0.7 %, F129 up 3.6 %), and some filters turn around (F062, F184). Checks
before blaming the detectors:

- Same calibration: a P1 and a P5 F087 file use the same CRDS flat
  (0262), photom (0080), gain, linearity and dark, and the same MA table and
  exposure time. Only the CRDS context (0072 vs 0074), the CRDS and PRD
  versions and the processing date differ.
- Not the aperture: aperture and ePSF fluxes, on data and on data + dumo,
  give the same changes. (The ePSF fluxes are tied to the aperture fluxes
  per SCA and exposure by `psf_flux_scale`, so this is not an independent
  check of the PSF: see section 5. `roman-phot`'s aperture radius is fixed,
  2.5 × `--fwhm` = 3.75 px, and its aperture correction is a static STPSF
  model, so a PSF change between epochs does move the aperture fluxes.)
- The sky moves the same way: roman-phot's background level rose 5–7 % in
  F087 and fell ~1.7 % in F213 between P1 and P5. That points at
  throughput, not at the stars.
- Both SCAs show the same pattern, with different amplitudes (F087 at P5:
  +6.1 % on SCA 1, +3.4 % on SCA 10).

A layer a few hundred nm thick produces this pattern: interference fringes
in the spectrum, which move as the layer grows.

## 4. The ice model

```bash
roman-trend /data/phot/01043 --flux aper_dumo --cell 1024 --ice --ice-grey     # --ice-d0 fit-region is the default
# or, on the trend table that already exists (seconds):
roman-ice /data/phot/01043/analysis/trend/01043_aper_dumo_trend.csv --cell 1024 --ice-d0 fit-region --ice-grey
```

The stack, top to bottom: vacuum | ice (index 1.29, thickness d) | A/R
coating (one layer: index n_c, thickness t_c) | HgCdTe (index 3.5), at
normal incidence. The detector keeps 1 − R of the light; the films don't
absorb. Each filter's change is the band average of (1 − R) over the WFI
system throughput (stpsf), photon-weighted for a flat-F_ν star, relative to
pass 1:

    change_f(t) = <1 − R(λ, d(t))>_f / <1 − R(λ, d0)>_f − 1 (+ grey(epoch))
    d(t) = d0 + rate × (t − t_P1)

- **The coating** (n_c, t_c) is one complex reflectance r0(λ) for every
  SCA. It is fitted, with its mean reflectance over the eight bands held
  at ≤ 10 % (a detector with QE ~0.9 can't reflect more). Without that
  limit the fit trades a thick, strongly reflecting layer against the
  rate.
- **d0** is the ice already there at pass 1 (`--ice-d0 fit-region`: one
  per SCA, and per cell).
- **The rate** is per SCA in the joint fit, then per cell and for the whole
  field with the coating and grey offsets fixed.
- **Grey offsets** (`--ice-grey`): one per epoch, the same in every filter
  and SCA.

Every model fitted to the same 64 trend points (8 filters × 4 epochs × 2
SCAs):

| model | χ² / dof | coating | d0 (SCA 1 / 10) | rate (SCA 1 / 10) |
|---|---|---|---|---|
| no ice at P1 (d0 = 0) | 60972 / 60 | n 1.97, 196 nm | 0 | −2.1 / −1.2 nm/d |
| d0 = 0, grey offsets | 60873 / 56 | n 1.95, 196 nm | 0 | −2.0 / −1.1 |
| one d0 for both SCAs | 21744 / 59 | n 1.88, 146 nm | 474 nm | 5.0 / 4.2 |
| d0 per SCA | 21160 / 58 | n 1.86, 147 nm | 480 / 461 | 4.9 / 4.3 |
| **d0 per SCA + grey offsets** | **4242 / 54** | **n 1.87, 154 nm** | **452 / 410** | **5.15 ± 0.26 / 5.02 ± 0.26** |
| same, F062 left out | 2169 / 46 | n 1.87, 156 nm | 448 / 401 | 5.01 / 5.01 |
| same, two-layer coating | 3398 / 52 | 1.38 / 270 nm on 1.97 / 151 nm | 144 / 100 | 5.59 / 5.71 |

<p align="center"><img src="../img/ice_fit_1043.jpg" width="760" alt="1043 EP3 ice model fit: change per filter vs time, change vs wavelength, coating reflectance"></p>

- **Ice was already there at pass 1, and it is growing by ~5 nm per day.**
  Without ice at the start, no realistic one-layer coating gives the
  pattern: the fit runs to a negative rate and χ² is 3× worse than with d0
  free (14× with grey offsets). With d0 free, the 450 nm solution stands
  out: in a scan of fixed d0 from 0 to 2000 nm (linear rates, grey offsets)
  the next separate minimum, at ~1950 nm, has 2.4× its χ². The rate is the robust number: 4.2–5.7
  nm/day in every model with ice at the start. d0 is not: 400–480 nm with a
  one-layer coating, 100–145 nm with two layers. The fringe pattern pins
  the change in optical thickness better than the thickness itself.
- **Change per filter for one more day of ice** (field rate 4.86 nm/day):
  F062 −0.06, F087 +0.26, F106 −0.16, F129 +0.16, F146 −0.07, F158 −0.04,
  F184 −0.27, F213 −0.30 %.
- **Grey offsets are needed, and they grow steadily**: +0.13 ± 0.10, +0.56 ±
  0.09, +0.91 ± 0.12, +1.55 ± 0.13 % at P3, P4, P5, P6, about +0.09 % per
  day in every filter. They cut χ² by 5× and barely move the rate (4.9 → 5.1
  nm/day on SCA 1). With F062 left out they read +0.11 / +0.55 / +0.97 /
  +1.75 %, and +0.11 / +0.47 / +0.75 / +1.33 % with a two-layer coating. So
  the ice model separates a grey part from the chromatic part, but how big
  the grey part is depends on the coating model at the ±15 % level.
- **What it doesn't fit**: χ²r is still 79. The trend errors (0.02–0.07 %)
  count only star scatter and the exposure-zeropoint scatter. The worst
  points are F062 at P6 (model −0.9 %, measured −2.7 %), F087 at P6 (+7.5
  vs +6.2 %), F184 at P6 (the measured turnaround is sharper) and F158 at P4
  (+0.5 vs +0.2 %). A one-layer coating with a constant ice index is a crude
  r0(λ). The two-layer coating lowers χ² by 20 %, with the same rate.

### Where on the detector

`--cell 1024` fits every 1024-px cell (rate and d0 each; 57–85 stars per cell,
filter and epoch, median 73):

<p align="center"><img src="../img/ice_rate_cells_1043.jpg" width="600" alt="1043 ice growth rate per 1024-px cell, SCAs 1 and 10"></p>

- SCA 1: 4.5–6.3 nm/day across the detector, a gradient from the
  low-x / high-y corner (fastest) to the high-x / low-y corner (slowest),
  in detector pixels. The cell-to-cell
  scatter (0.55 nm/day) is twice the per-cell error (0.26). d0 varies
  less: 440–456 nm.
- SCA 10: 4.7–5.3 nm/day, scatter 0.17, within the per-cell errors (0.25):
  flat at this resolution. d0 389–423 nm.
- The per-cell errors use the coating and grey offsets of the joint fit as
  fixed. They are right for cell-to-cell differences, not for the absolute
  rate (in the joint fit the rates are up to 50 % correlated with the
  coating, d0 and grey offsets).

## 5. EP3 + EP4, all 18 SCAs, with the public RCS model as a prior

Run 2026-10-19/20 on the EP3 + EP4 catalog (`roman-catalog --select EP3
--select EP4 --exclude "EP4 O1"`), all SCAs, EP3 P1 → EP4 P1 (20.1 days).
EP4 P2 is at another roll, so it is its own segment with no ice information.

```bash
# the trend (no cells), F062 exposure 1 of EP3 left out
roman-trend 01043/catalog_ep3_ep4 --flux aper_dumo --drop-exposures F062:1:EP3 \
    --drop-exposures "EP4 O1" --out-dir 01043/analysis/trend_ep3_ep4_dumo
# the public RCS model as prior, star SEDs, automatic floor
T=01043/analysis/trend_ep3_ep4_dumo
roman-ice $T/01043_aper_dumo_trend.csv --ice-prior ice_response_model_v1.h5 \
    --ice-sed stars --ice-star-colors $T/01043_aper_dumo_star_colors.csv --ice-sys-pct auto
```

### Our own substrate models can't pin the rate

With r0 fitted to the stars alone (shared by every SCA), the field rate
depends on the substrate model: 5.8 nm/day (`free`), 6.2 (`spline` + QE
cap), 6.9 (`spline`, 15 % cap), with a 0.42–0.45 % error floor. The rate
trades against the phase of r0, which the QE (an amplitude bound) doesn't
fix. With r0 per SCA the floor halves (0.20 %), but five SCAs fall to a
second, slow branch (3.5–5 nm/day with higher |r0|). Flat F_ν vs the
stars' own SEDs matters too: fitted per colour group with flat SEDs the
rate drops to 3.7 nm/day; with the measured SEDs it is 7.4.

### The public RCS model

The public model, evaluated with no fitting (per-SCA throughput, star SEDs),
already matches the stars in 0.8–1.7 µm to 0.12–0.15 % rms (F106, F129,
F158; χ²r 1.12 at a 0.45 % floor). Its rate over EP3 P1 → EP4 P1 is
~9.2 nm/day (~10.8 at the start, slowing down). It is off where the RCS LEDs
don't reach: F213 1.0 % rms, F184 0.34 %, and F062 0.64 %.

Fitted with it as a prior (per SCA: k and δr0):

| run | floor | k median (range) | rate median, nm/day | rms per filter, F062 … F213 (%) |
|---|---|---|---|---|
| public as is | — | 1 | ~9.2 | 0.64 / 0.29 / 0.12 / 0.13 / 0.23 / 0.15 / 0.34 / 1.03 |
| public r0 fixed (k only) | 0.42 % | 0.88 (0.83–1.06) | 8.1 | 0.48 / 0.46 / 0.18 / 0.19 / 0.27 / 0.23 / 0.29 / 0.82 |
| **k + δr0** | **0.085 %** | **1.00 (0.97–1.03)** | **9.3** | 0.10 / 0.05 / 0.05 / 0.05 / 0.12 / 0.07 / 0.10 / 0.14 |
| + gray per epoch | 0.070 % | 0.99 | 9.2 | 0.07 / 0.05 / 0.05 / 0.05 / 0.12 / 0.06 / 0.06 / 0.09 |
| per 1024-px cell | 0.053 % | 0.995 (5–95 %: 0.955–1.041) | 9.2 (8.2–10.1) | |

- The stars agree with the public growth (k = 1.00 ± 0.02) once r0 may
  change a little. Per-SCA rates 8.5–10.2 nm/day, fastest on SCAs 1, 10,
  slowest on 6, 12, 15, as in the public map.
- The stars' r0 change is all outside the LED range: R0 at 2.4 µm 6.1 →
  1.5 %, F213 band 4.3 → 1.65 %. This is the red constraint the RCS lacks.
- What the prior fit still misses: half of the F062 colour term (reddest
  minus bluest third at P4: data 1.39 %, refit 0.65 %). A smooth r0 can't
  make it while fitting the field, so it is probably not (all) ice.

### A PSF step between P4 and P5, not ice

The gray offsets show a per-SCA step between P4 (10-02) and P5 (10-07),
flat after: +0.48 % on SCA 6, +0.29 % on 9, +0.28 % on 3, −0.38 % on 13,
−0.35 % on 16, −0.30 % on 10; ~0 over the field. At the same time the PSF
gets sharper in every filter (`fwhm_psf` −0.11 to −0.21 px, `epsf_ee50`
−0.04 to −0.11 px; P1–P4 change ≤ 0.05 px). Per SCA, the gray step follows
the PSF change: correlation −0.81 (FWHM), −0.87 (EE50), −0.90 (EE80). The
SCAs that sharpen most (3, 6, 9) read brighter. The F146 field excess
(+0.12–0.14 % from P5) tracks it at r = −0.98.

Cause: `roman-phot`'s aperture radius is fixed (2.5 × `--fwhm` = 3.75 px),
and its aperture correction is a static STPSF model per filter and SCA, so a
sharper PSF puts more light inside the aperture. The ePSF fluxes don't
escape it: `psf_flux_scale` ties them to the aperture fluxes per SCA and
exposure. `roman-trend --ee-correct` puts each exposure × SCA on the median
PSF using the exposure's own ePSF EE at 3.75 px.

### Clean stars and the EE correction

Clean stars = in ≥ 7 bands, a Gaia match, class star: 8,755 of 56,552
trend stars (`--sources`). Gaia G 17.7–21; 4,697 / 1,484 / 422 in the three
colour groups of the 6,603 with all 8 bands (Gaia favours blue stars).

```bash
roman-trend 01043/catalog_ep3_ep4 --flux aper_dumo --drop-exposures F062:1:EP3 \
    --drop-exposures "EP4 O1" --sources clean7_sources.csv --ee-correct \
    --out-dir 01043/analysis/trend_clean7/ee
```

| run (prior, star SEDs, auto floor) | floor | rate median | gray step SCA 3 / 6 / 9 / 16, spread over SCAs | public as is: F146 / F184 / F213 rms |
|---|---|---|---|---|
| all stars | 0.085 % | 9.29 | +0.28 / +0.48 / +0.29 / −0.35, 0.23 % | 0.21 / 0.34 / 1.10 % |
| clean stars | 0.076 % | 9.26 | +0.36 / +0.58 / +0.41 / −0.18, 0.20 % | 0.21 / 0.32 / 1.09 % |
| clean + `--ee-correct` | 0.057 % | 9.21 | +0.09 / +0.37 / +0.12 / −0.19, 0.13 % | 0.14 / 0.23 / 0.76 % |

- The EE correction takes out most of the step on SCAs 3 and 9, about a
  third on SCA 6, and none on SCA 16. EE factors: median 1.000, 98 % within
  −0.5 / +1.3 %; the largest (up to +10.5 %) are all exposure 1 of the EP3
  P6 F062 visit, which `F062:1:EP3` drops anyway. F129 and F158 public-as-is
  rms get slightly worse (0.13 → 0.16, 0.16 → 0.20 %).
- In F062 the clean stars fit worse than all stars (refit rms 0.49 %,
  0.37 % with the EE correction, vs 0.10 %): mostly blue stars, so the
  same colour-dependent F062 effect.

### Leave-one-out

`--ice-prior-holdout` leaves an epoch, a filter, or every epoch after a pass
out of the fit and predicts it. Runs: each of EP3 P2–P6 and EP4 P1, each
filter, and forecasts from P3, P4, P5 (`ice_fits/ep34_holdout/`, summary by
`ice_fits/holdout_summary.py`). rms over SCAs of data − prediction on the
held-out points only (%):

| held out | F062 | F087 | F106 | F129 | F146 | F158 | F184 | F213 | all |
|---|---|---|---|---|---|---|---|---|---|
| public as is (no fit) | 0.71 | 0.19 | 0.12 | 0.14 | 0.21 | 0.17 | 0.34 | 1.10 | 0.18 |
| one epoch, refit | 0.19 | 0.08 | 0.07 | 0.07 | 0.13 | 0.11 | 0.16 | 0.23 | 0.10 |
| one filter, refit | 0.63 | 0.22 | 0.24 | 0.14 | 0.15 | 0.16 | 0.25 | 0.29 | 0.19 |
| forecast from P3/P4/P5, refit | 0.64 | 0.28 | 0.20 | 0.24 | 0.35 | 0.51 | 0.76 | 1.01 | 0.34 |
| same epochs, public as is | 0.86 | 0.22 | 0.16 | 0.17 | 0.27 | 0.22 | 0.44 | 1.49 | 0.28 |

- Interpolating in time works: an epoch left out is predicted to 0.07–0.13 %
  in F087–F158, better than the public model in every band.
- A filter left out is predicted about as well as the public model does it
  (F213 0.29 vs 1.10 %: the stars' red correction carries from F184).
- Forecasting is worse than the public model alone. k stays at 1.00–1.05,
  but the loose red knots don't extrapolate: the predicted F213 field
  change at EP4 P1 is off by +1.21 (from P3), +0.60 (P4), −0.92 % (P5),
  public +1.69 %; F184 by up to −0.49 %. The forecasts also have to cross the
  P4 → P5 PSF step (or, from P5, fit one side of it).
- So far: for a correction at any time, the public d(t) and k ≈ 1 hold;
  the per-SCA δr0 needs either a tighter red prior or one δr0 shared by every
  SCA before it can be extrapolated.

### Is an r0 correction needed at all?

Inside the LED range the public r0 alone is already at 0.12–0.15 %
(F106, F129, F158). The k-only fit over all eight bands gave k = 0.88 only
because F062/F184/F213 pulled it. The test: k only (`--ice-prior-sigma 0`),
fitted on F087–F158, with F062, F184, F213 always held out (predicted from k
and the public r0), plus the same epoch / filter / forecast hold-outs:

```bash
roman-ice $T/01043_aper_dumo_trend.csv --ice-prior ice_response_model_v1.h5 --ice-prior-sigma 0 \
    --ice-sed stars --ice-sys-pct auto --ice-prior-holdout "F062,F184,F213,EP3 P6,EP4 P1"   # forecast from P5
```

Runs in `ice_fits/ep34_konly/` (1–2 min each). rms over SCAs of data −
prediction on the points each run held out (%):

| | k (median) | epoch held out | filter held out (F087–F158) | forecast from P3 / P4 / P5 | F062 / F184 / F213, always held out |
|---|---|---|---|---|---|
| k only, F087–F158 | 1.00 (0.98–1.03) | 0.15 | 0.20 | 0.29 / 0.25 / 0.21 | 0.73 / 0.35 / 1.12 |
| public as is (k = 1) | 1 | 0.16 | 0.17 | 0.20 / 0.22 / 0.22 | 0.71 / 0.34 / 1.10 |
| k + δr0 (all bands, earlier) | 1.00 | 0.10 | 0.16 | 0.33 / 0.29 / 0.39 | forecast 0.79 / 0.41 / 1.05 (from P3) … 0.50 / 1.22 / 1.26 (from P5) |

- **k = 1 without any r0 correction.** Fitted on the LED-range bands
  alone, the stars' growth scale is 1.001 for the whole set and 0.98–1.03
  whatever is held out. The public d(t) needs no tuning.
- **Fitting k adds nothing to prediction.** Inside F087–F158 the k-only
  predictions are the public model's own, to ~0.03 %. The public model as
  is predicts these bands to 0.15–0.22 %, at any time.
- **The red bands are off by a fixed per-band scale**, data ≈ s × public
  change, the same at every epoch:

| | F062 | F087 | F106 | F129 | F146 | F158 | F184 | F213 |
|---|---|---|---|---|---|---|---|---|
| s, all epochs, field | 0.73 | 1.02 | 1.07 | 0.97 | 1.23 | 0.92 | 0.84 | 0.60 |
| rms, public as is | 0.71 | 0.19 | 0.12 | 0.14 | 0.21 | 0.17 | 0.34 | 1.10 |
| rms, × s (field) | 0.51 | 0.18 | 0.11 | 0.12 | 0.18 | 0.13 | 0.20 | 0.33 |
| rms, × s per SCA | 0.41 | 0.14 | 0.07 | 0.06 | 0.13 | 0.10 | 0.10 | 0.15 |
| forecast × s from P3 / P4 / P5 | 0.79 / 0.81 / 0.61 | 0.54 / 0.41 / 0.41 | 0.13 / 0.15 / 0.16 | 0.14 / 0.20 / 0.19 | 0.61 / 0.66 / 0.22 | 0.23 / 0.24 / 0.20 | 0.27 / 0.29 / 0.23 | 0.53 / 0.55 / 0.42 |
| forecast, public as is | 0.84 / 0.85 / 0.92 | 0.22 / 0.23 / 0.20 | 0.14 / 0.16 / 0.17 | 0.16 / 0.18 / 0.16 | 0.25 / 0.28 / 0.28 | 0.20 / 0.24 / 0.24 | 0.41 / 0.47 / 0.46 | 1.34 / 1.53 / 1.69 |

  F213's scale is stable (0.71 / 0.68 / 0.59 fitted to P3 / P4 / P5) and
  forecasts 3× better than the public model; F184 (0.89 / 0.87 / 0.85)
  1.6× better. In F087 and F146 the change is small early on, so a scale
  fitted to the first days is wrong (F146 0.24 from P3) and makes things
  worse: leave them at 1. F062 doesn't follow a scale (forecast 0.6–0.8 %
  either way): not (only) ice.
- **The recipe so far, for a correction at any time:** the public model as
  is in F087–F158; × 0.84 in F184 and × 0.60 in F213 (1043 EP3+EP4, all
  stars, star SEDs); F062 unexplained at the 0.5–0.8 % level. That is
  2 numbers instead of 17 per SCA. `--ice-prior-band-scale F184,F213`
  fits them (k from the other bands only).
- **Use the star SEDs.** With flat F_ν (no `--ice-sed stars`) k reads
  ~12 % low (SCA 3: 0.93 vs 1.06).

### Per cell (running)

Is k = 1 cell by cell, i.e. is the public model's map of the rate right
inside each SCA? 1024-px cells, the 45,033 stars seen in ≥ 7 bands (class
star, no Gaia needed; ~70 per cell, filter and epoch), `--ee-correct`; k
only, F184/F213 scaled, F062 held out; full fit, each epoch held out and
forecasts from P3/P4/P5, and the same per SCA:

```bash
roman-trend 01043/catalog_ep3_ep4 --flux aper_dumo --drop-exposures F062:1:EP3 --drop-exposures "EP4 O1" \
    --sources seven_band_sources.csv --ee-correct --cell 1024 --out-dir 01043/analysis/trend_cell7_ee
roman-ice 01043/analysis/trend_cell7_ee/01043_aper_dumo_trend.csv --cell 1024 --ice-prior-sample 8 \
    --ice-prior ice_response_model_v1.h5 --ice-prior-sigma 0 --ice-sed stars --ice-sys-pct auto \
    --ice-prior-band-scale F184,F213 --ice-prior-holdout F062
```

Outputs in `ice_fits/cell7_ee/`. Results: pending.

## 6. Measured star SEDs and the RCS LEDs (issue #165)

The band averages need the stars' spectrum inside each band, and F062/F087
are where it matters. `roman-seds` builds one per star from public surveys
through the Gaia match (Gaia XP 0.40–0.95 µm, PS1, 2MASS, AllWISE; Roman
magnitudes where nothing else), and `--ice-sed measured` uses the trend
stars' own spectra (per colour group) instead of the median Roman-colour SED:

```bash
pip install -e .[seds]          # gaiaxpy: XP for every star with XP coefficients
roman-seds 01043 --stars 01043/analysis/trend_ep3_ep4_dumo/01043_aper_dumo_star_colors.csv
roman-ice 01043/analysis/trend_ep3_ep4_dumo/01043_aper_dumo_trend_color.csv \
    --ice-prior ice_response_model_v1.h5 --ice-sed measured \
    --ice-seds 01043/analysis/seds/01043_seds.npz --ice-sys-pct auto
# stars vs the RCS LED ratios (car-190 digests, on rrn-ops)
roman-ice-rcs 01043/analysis/trend_ep3_ep4_dumo/01043_aper_dumo_trend.csv \
    /mnt/smdc-rom-com-ops/rrn-ops/activities/car-190-rcs-spectro-trending/rcs_trend_v4/digests/digests_v4_10_17_26
```

Coverage is the limit: XP stops at G ≈ 17.65 and 2MASS at J ≈ 16–17. In
the SCA 1 + 10 test set (old catalog, 4 filters) 34 of 4,612 trend stars
have XP and 21 have 2MASS; 512 more get PS1 in the optical. Gaia XP comes
from the DataLink service at 50 stars per request and ~2–5 s per star
(cached), so the whole field takes tens of minutes.

`{prefix}_sed_sources.csv` also checks the Roman zeropoints independently
(catalog − synthetic magnitude from the SED, where the SED at that band
does not come from Roman): F146 against 2MASS J/H.

## Things to know

- Exposures 2 and 3 only, and SCAs 1 and 10. A whole run (8 filters × 4
  exposures × 18 SCAs × 5 passes = 2,880 SCA files) is ~2 days on this
  machine at one worker, or a SLURM array (`slurm/submit.sh`).
- Without `crds` the zeropoints are the 27.5 fallback. That doesn't matter
  for a trend, as long as every epoch uses the same.
- F062 is the least trustworthy filter. Its PSF changes most between passes
  (EE50 0.96 → 0.78 px from P1 to P6 on SCA 1), and it is the first visit
  after the slew.
- The ice index (1.29) is that of compact crystalline ice. Ice deposited
  slowly at ~100 K is porous and can have a lower index, which scales the
  thickness, not the pattern. `--ice-n` changes it.
- Interference only needs a thin film with a different index; nothing here
  proves the film is water or that it sits on the detectors rather than on
  another cold surface in the beam (the filter, for example). The RCS ice
  monitor ([telemetry.md](telemetry.md)) is the independent check.
