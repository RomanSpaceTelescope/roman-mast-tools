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
  give the same changes. (`roman-phot` sets the aperture at 2.5 × the
  measured FWHM and, without `stpsf`, does no aperture correction. The
  FWHM varies by a few % between passes, yet the ePSF fluxes agree.)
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
