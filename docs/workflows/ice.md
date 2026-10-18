# Workflow: ice on the detectors from the 1043 photometric trend

Water ice condensing on the cold detectors adds a thin, nearly transparent
layer on top of their anti-reflection (A/R) coating. That changes how much
light the detectors reflect, by a different amount at each wavelength. The
1043 external ice monitor returns to the same field, with the same pointing
and roll, in all eight filters every few days, so its stars can measure that
change. This page runs the whole chain, from the archive's L2 files to an
ice growth rate per SCA and per detector cell, on real data: 1043 EP3 passes
1, 3, 4, 5, 6 (2026-09-28 to 10-14, 16.6 days) and EP4 pass 1 (10-18,
20.1 days after EP3 P1), all eight filters, exposures 2 and 3 of every
visit, SCAs 1 and 10 (192 exposure files, run 2026-10-18). EP1 (09-20) and
EP2 (09-21) were tried as well; see section 4. Reference: [program-tools.md](../reference/program-tools.md#ice-model---ice-or-roman-ice-trendcsv).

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
# EP4 pass 1: observation 1 is an extra settling F062 visit, 2-9 are the eight filters
for obs in 2 3 4 5 6 7 8 9; do
  roman-phot --program 1043 --execution-plan 4 --pass 1 --observation $obs \
      --exposures 2,3 --scas 1,10 --no-zoo --no-zoo-html --no-depth
done
```

EP4 pass 2 was taken at a new roll angle; trending across that needs the
stitching of PR #161 and is left out here.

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
roman-catalog /data/phot/01043 --execution-plan 3,4 --max-sources 0
```

19,647 sources (14,169 stars), 10 s.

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

Median change of the stars vs EP3 pass 1, whole field (SCAs 1 + 10, about
1,500–3,300 stars per filter; errors 0.02–0.07 %, up to 0.3 % at EP4 P1):

| filter | P3 (+1.5 d) | P4 (+5.2 d) | P5 (+9.9 d) | P6 (+16.6 d) | EP4 P1 (+20.1 d) |
|---|---|---|---|---|---|
| F062 | +0.32 % | +0.65 % | −0.37 % | −2.68 % | −3.12 % |
| F087 | +0.37 | +2.02 | +4.58 | +6.18 | +5.64 |
| F106 | −0.09 | −0.29 | −0.61 | −0.73 | −0.72 |
| F129 | +0.49 | +1.62 | +2.72 | +3.63 | +3.55 |
| F146 | −0.01 | +0.16 | +0.38 | +1.24 | +1.53 |
| F158 | −0.02 | +0.18 | +0.79 | +2.65 | +3.51 |
| F184 | −0.42 | −1.11 | −2.07 | −1.87 | −1.66 |
| F213 | −0.30 | −1.00 | −2.14 | −2.84 | −3.32 |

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
# the ice was ~0 at EP1 (2026-09-20), just after the decontamination:
roman-trend /data/phot/01043 --flux aper_dumo --cell 1024 --ice --ice-t0 2026-09-20
# or, on the trend table that already exists (~1 minute with cells):
roman-ice /data/phot/01043/analysis/trend/01043_aper_dumo_trend.csv --cell 1024 --ice-t0 2026-09-20
```

The stack, top to bottom: vacuum | ice (amorphous, index 1.25, thickness d)
| A/R coating (two layers, each with an index and a thickness) | HgCdTe
(index 3.5), at normal incidence. The detector keeps 1 − R of the light;
the films don't absorb. Each filter's change is the band average of
(1 − R) over the WFI system throughput (stpsf), photon-weighted for a
flat-F_ν star, relative to the reference epoch (EP3 P1):

    change_f(t) = <1 − R(λ, d(t))>_f / <1 − R(λ, d(t_P1))>_f − 1 (+ grey(epoch))
    d(t) = d0 + rate × (t − t0),   t0 = EP1 (2026-09-20),   0 ≤ d0 ≤ 50 nm

- **The coating** is fitted separately for every SCA (and every cell), since
  no two detectors have quite the same coating. Each SCA's coating must also
  match its pre-launch QE curve (median QE vs wavelength from the GSFC
  Detector Characterization Lab, in roman_technical_information): with no
  ice, QE = η (1 − R0) with η ≤ 1, so the QE curve's wiggles (a peak at
  1.0 µm, a dip at 1.4 µm, a rise to 1.9 µm) are the coating's reflectance.
  A one-layer coating can't follow them (4–5 % rms); two layers do (0.6–1 %
  rms on the QE curve alone, 1.9–2.7 % in the joint fit).
- **d0** is the ice at EP1, held at 0–50 nm (`--ice-d0-max`). The ice at
  EP3 P1 is then d0 + rate × 7.8 days, so the fringe phase at the start of
  the trend is tied to the rate.
- **The rate** is per SCA in the joint fit, then per cell and for the whole
  field, each with its own coating and d0.
- **Grey offsets** (`--ice-grey`): one per epoch, the same in every filter
  and SCA. Off by default: with this model they come out at zero.

Every model fitted to the same 80 trend points (8 filters × 5 epochs after
EP3 P1 × 2 SCAs):

| model | χ² of the trend points | rate (SCA 1 / 10) | ice at EP1 (SCA 1 / 10) |
|---|---|---|---|
| before review: one 1-layer coating for both SCAs, d0 free at EP3 P1, grey offsets | 7469 | 5.5 / 5.1 nm/d | (476 / 436 nm at EP3 P1) |
| **2-layer coating per SCA + QE curves, ≤ 50 nm at EP1** (default) | **3330** (QE 350) | **6.04 ± 0.17 / 5.13 ± 0.16** | **41 / 50** |
| same + grey offsets | 3149 | 6.04 / 5.19 | 40 / 50 |
| same, no QE curves | 3321 | 6.00 / 5.07 | 41 / 50 |
| same, one coating for both SCAs | 7091 | 5.93 / 4.92 | 48 / 36 |
| same, ≤ 100 nm at EP1 | 3296 | 6.04 / 5.16 | 41 / 56 |
| same, no ice at EP1 (d0 = 0) | 6038 | 6.30 / 5.08 | 0 / 0 |
| same, ice index 1.29 | 3964 | 5.12 / 4.34 | 49 / 50 |
| same, ice index 1.20 | 2237 | 8.35 / 6.97 | 19 / 38 |
| same, F062 left out (70 points) | 1704 | 7.95 / 8.30 | 45 / 50 |

<p align="center"><img src="../img/ice_fit_1043.jpg" width="760" alt="1043 EP3-EP4 ice model fit: change per filter vs time, change vs wavelength, coating reflectance per SCA, QE curves vs coating model"></p>

- **Ice that starts near zero at EP1 fits better than the old 450 nm
  solution**, by 2.2× in χ², once each SCA has its own two-layer coating.
  The model follows the F062 turnaround, the F087 / F129 rise, the F106
  dip and the F184 / F213 losses. The ice is ~90 nm at EP3 P1 and ~200 nm
  at EP4 P1.
- **The coating has to differ between SCAs**: one coating for both doubles
  χ². The two SCAs' coatings come out at mean R0 8.5 and 8.9 % over the
  eight bands (η 0.91 and 0.95).
- **The QE curves cost little**: χ² of the trend points goes from 3321 to
  3330 when the coating must also match them. They pick one coating out of
  several the trend alone allows.
- **No grey offsets needed**: fitted, they are −0.03 to −0.23 % and lower χ²
  by 5 %. (With the old model they grew to +1.5 % at P6: that was the
  one-coating model failing, not a grey change.)
- **The data want a little ice at EP1**: d0 = 0 doubles χ², and SCA 10 sits
  at the 50 nm limit (56 nm with the limit at 100, for a 1 % lower χ²).
- **The rate depends on the ice index**: amorphous ice deposited at ~95 K
  has n ≈ 1.2–1.28. n = 1.20 fits best (χ² 2237) and gives ~8 / 7 nm/day;
  the optical thickness (n − 1) × d is what the fringes measure.
- **F062 pulls the rate**: without it χ² halves and the rate is ~8 nm/day
  on both SCAs. F062's PSF changes the most between passes (section "Things
  to know"), so treat 5–8 nm/day as the range.
- **What it doesn't fit**: χ²r is still ~28 per trend point (vs ~100
  before). The trend errors (0.02–0.07 %) count only star scatter and the
  exposure-zeropoint scatter; the worst points are F184 and F106 on SCA 1.

**EP1 and EP2 as the reference.** It would be better to measure the change
from EP1 itself. That doesn't work with these data:

- Their L2 WCS is wrong. The stars land on the same SCA pixels as in EP3,
  shifted by 163 px (the ~15″ pointing change), but their sky positions
  match nothing within 2′. For this test their positions were put on
  EP3's sky frame (a cubic pixel → sky fit to the matched EP3 P1 stars,
  13–34 mas rms).
- Their photometry is not stable at the % level: within one visit,
  exposures 2 and 3 differ by 50–250 mmag in most filters, and a star's
  scatter is 40–160 mmag (10 mmag at EP3), with aperture and ePSF fluxes
  alike. The ePSF of some EP1 exposures is irregular. A change vs EP1
  comes out with 1–20 % errors.

So EP1 enters only through `--ice-t0`: the date when the ice was near zero.

### Where on the detector

`--cell 1024` fits every 1024-px cell with its own coating, d0 and rate
(57–85 stars per cell, filter and epoch):

<p align="center"><img src="../img/ice_rate_cells_1043.jpg" width="600" alt="1043 ice growth rate per 1024-px cell, SCAs 1 and 10"></p>

- SCA 1: 5.4–8.0 nm/day (median 6.5), fastest at low x / high y (in
  detector pixels), slowest at high x / low y. The cell-to-cell scatter
  (0.77 nm/day) is 3.5× the per-cell error (0.22).
- SCA 10: 5.3–6.6 nm/day (median 5.8), fastest at low x; scatter 0.44 vs
  errors of 0.26.
- Ice at EP1: 22–50 nm per cell (14 of 32 cells at the 50 nm limit). The
  cells' coatings stay close to their SCA's (mean R0 6.4–8.6 %).
- Per cell, χ²r is ~6 (vs ~42 per SCA): a coating per cell absorbs much of
  what the SCA-wide model misses.
- The per-cell errors take the grey offsets (here none) as fixed, and the
  cells borrow their SCA's QE curve (only SCA-wide medians exist).

## Things to know

- Exposures 2 and 3 only, and SCAs 1 and 10. A whole run (8 filters × 4
  exposures × 18 SCAs × 5 passes = 2,880 SCA files) is ~2 days on this
  machine at one worker, or a SLURM array (`slurm/submit.sh`).
- Without `crds` the zeropoints are the 27.5 fallback. That doesn't matter
  for a trend, as long as every epoch uses the same.
- F062 is the least trustworthy filter. Its PSF changes most between passes
  (EE50 0.96 → 0.78 px from P1 to P6 on SCA 1), and it is the first visit
  after the slew.
- The ice index (1.25) is that of amorphous ice deposited at ~90–100 K;
  compact crystalline ice is 1.29–1.31. It scales the thickness and the
  rate (table above). `--ice-n` changes it.
- The QE curves are pre-launch, whole-SCA medians. Their wiggles are taken
  to be all coating; η is one number per SCA over 0.8–2.35 µm.
- Interference only needs a thin film with a different index; nothing here
  proves the film is water or that it sits on the detectors rather than on
  another cold surface in the beam (the filter, for example). The RCS ice
  monitor ([telemetry.md](telemetry.md)) is the independent check.
