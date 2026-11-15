# Issue #175 replicated: outer grating streaks, 1028 calibration → 1043

Working notes, written step by step. Plots and CSVs are next to this file; the scripts that made them are in `scripts/`.
Tool outputs: `$ROMAN_PHOT_OUTPUT_ROOT/01028/analysis/grating175/` and `.../01043/analysis/grating175/`.
Code: master with `issue-175` merged (f2e5ded). All data streamed from MAST.

## Where things are

- This folder: notes (this file), every plot and small CSV shown here, and `scripts/`:
  - `plot_traces.py TRACES.csv.gz OUT.png TITLE`: per-row image + mean/median of a trace table.
  - `calib_11umi.py RUN_DIR OUT`: k calibration on 11 UMi (robust box fit per exposure × arm).
  - `fixed_window.py RUN_DIR OUT TAG` (`NSATMIN=100` for bright stars): A/B in the 1028 windows.
  - `submit_grating.sh NAME WORKDIR OUTDIR ARGS...` + `grating_chunk.sbatch`: `--count` → SLURM
    arrays of ≤ 1000 files (the cluster caps arrays at 1001), 40 at once → `--merge`.
- Big tool outputs (npz profiles, trace tables, check pages) stay on the output root:
  `$ROMAN_PHOT_OUTPUT_ROOT/01028/analysis/grating175/` and `.../01043/analysis/grating175/`.

## What the PR did, in short

roman-psf-grating cuts a strip (±5 px here) along four arms from each saturated star:
A1/A2 at 60.7°/240.7°, B1/B2 at 0°/180°. It subtracts a background from side strips
8–12 px off the arm, divides by the star's halo level and averages over stars. A grating
puts the light of wavelength λ at r = k λ, so a filter band shows up as a box between
k × blue edge and k × red edge. The PR measured k on one bright star in 1028, then looked
for the same boxes in 1043.

## Step 0: 1028 calibration (EP14 P17 SCA 1, F129, 24 exposures)

Command = the PR's, but streaming from MAST (~8 min, 2 threads).

**Reproduced exactly.** A edges 421.742 / 542.902 px, B 664.395 / 856.075 px;
k_A = 374.41 (red edge) / 373.22 (blue), k_B = 590.40 / 587.96 px/µm. These are the
PR's numbers to the last digit. Blue and red edges agree to 0.3–0.4 %, so r = k λ goes
through zero.

![all filters](s0_1028_all_filters.png)

*Left: mean profile vs λ = r / k. The F129 box is clear for A (0.2–0.3 halo units) and
for B (~0.03). Middle/right: divided by the throughput, the box falls as λ^−1.9 (A) and
λ^−3.1 (B).*

![check page](s0_1028_check_11UMi.png)

*11 UMi in exposure 1. Middle column: the strip straightened (r along x, d across).
Both A arms show the box at r ≈ 420–545, B arms at 665–855. Note that **B sits at
d ≈ −3 px**, not on the centre line: the 0° angle is off by about −0.25° for B too (the PR
only discussed A's angle). Inside ±5 px it is still collected.*

**New finding: this is a one-star calibration.** The trace table (`--traces`) gives
every star × arm × radius:

![traces](s0_1028_traces_F129.png)

*Left: each row is one star × arm, brightest at the top; right: inverse-variance mean
(blue) vs plain median (orange) over rows.* The box is in the mean only, and the median
is ~0. **11 UMi (~38,000 saturated px) carries 99.7 % of the weight for A and 99.9 % for B**
over its 24 exposures. The other ~970 star × exposure rows add nothing visible. So
k is solid (24 independent exposures of one bright star), but it says nothing yet about
how faint a star can be and still show the outer streak. That matters for 1043, which has
no star that bright.

### Clean 11 UMi calibration (that star only)

`scripts/calib_11umi.py` on the 11 UMi trace table (24 exposures × 2 arms per feature), on the
**raw strip flux** (DN/s per radial px; no halo division: far from the core it only adds the halo
estimate's noise. The edges and k are unchanged to 0.01 px, and A's exposure-to-exposure level
scatter drops from 0.34 % to 0.22 %). Each
profile is fitted with a sloped box with Gaussian-blurred edges, with a robust (soft-L1) loss so
the narrow dips and spikes barely pull it. Edge = the box's half-level point. Errors = scatter of
the 24 exposures (arms averaged) / √24.

![11 UMi calibration](s0_11UMi_calibration.png)

| | blue edge r (px) | red edge r (px) | k from blue (px/µm) | k from red (px/µm) | level (DN/s per radial px) |
| --- | --- | --- | --- | --- | --- |
| A | 422.96 ± 0.03 | 543.92 ± 0.01 | 374.30 ± 0.03 | 375.12 ± 0.01 | 14.09 ± 0.01 |
| B | 665.82 ± 0.03 | 857.70 ± 0.07 | 589.22 ± 0.02 | 591.52 ± 0.05 | 1.510 ± 0.003 |

- **k_A = 374.7, k_B = 590.4 px/µm** (mean of the two edges), matching the tool (374.4 / 590.4).
  B/A = 1.576.
- **Blue and red edges differ by 0.2 % (A) and 0.4 % (B), the same way in all 24 exposures**
  (bottom right). It's systematic, not noise. The edges are compared to the throughput's
  half-max wavelengths (1.13 / 1.45 µm), but the real band is not a sharp box, and the
  falling spectrum (slope −0.49 for A, −0.89 for B over the band) moves the half-level points.
  Fitting the band × a power law instead of a box would remove this. At the 0.2–0.4 % level it
  doesn't matter for finding the streaks in 1043.
- **Edges are blurred by σ ≈ 2.5 px** (A and B alike): the PSF across the trace plus the
  filter's edge width.
- **K4 III template overlay (black).** 11 UMi has no ground spectrum covering 1.13–1.45 µm
  (not in IRTF or X-shooter XSL DR3; Gaia XP and NGSL stop at 1.05 µm, APOGEE starts at 1.51 µm),
  so the stand-in is IRTF HD 207991 (K4 III), modelled as `roman-grating-spec` does:
  F_λ × λ (photons) × λ^−2 (efficiency) × F129 throughput (SCA 1), blurred by the fitted edge σ,
  scaled to the median of both arms. Dashed = λ^−2 only; solid = × the power law fitted to
  data / model (grey band = SpeX water gap 1.345–1.42 µm, where the template is only interpolated;
  left out of the slope fit).
  - **A follows the K4 III × λ^−2 model** across the band: extra slope λ^+0.12 ± 0.29. The
    `roman-grating-spec` optimal extraction gives λ^−0.55 ± 0.05; my error is larger
    because the dips are not masked in this fit. Both say A is close to λ^−2.
  - B: extra λ^−1.68 ± 0.34 with this `side` extraction (grating-spec: λ^−1.45 ± 0.07).
    **Revised below:** with the cleaner extraction, B's extra slope is λ^−0.8 to −1.2, close to A's;
    the steep B came mostly from the side background (see "More robust background and optimal
    extraction").
  - Both edges are reproduced by the band × template with the fitted 2.5 px blur, with no
    shift: the k values above don't depend on the box model.
- **The dips are not in the star's spectrum.** They fall at different r on A1 and A2 (and on
  B1 and B2), so they come from the detector or neighbours along each arm. A stellar feature
  would sit at the same r on both arms. They repeat in all 24 exposures, which probably share
  the same pixels. The arm-to-arm difference in fitted edges (≤ 1 px) also allows a ~0.5 px
  offset of the star centre along the A axis.

### Background modes on 11 UMi (side / ring / box)

`scripts/run_11umi_bgmodes.sh ring box` reruns the 11 UMi extraction with the tool's other two
modes, everything else identical (outputs `g1028_p17_sca01_11UMi_{ring,box}/`);
`scripts/compare_bgmodes.py` draws the median of the 24 exposures per arm in raw DN/s.

| Mode | What is subtracted, per radius r |
| --- | --- |
| `side` (PR's choice) | median of the side strips 8–12 px either side of the arm |
| `ring` (tool default) | median of the full circle around the star |
| `box` | one constant per arm: mean of the strip's last 20 px (r ≈ 1,140–1,160) |

![background modes](s0_11UMi_bgmodes.png)

*Top of each pair: the profile per mode; bottom: mode − side, i.e. what each mode subtracts
differently.*

| Feature, arm | Level side / ring / box (DN/s) | Baseline before blue edge side / ring | Noise per exposure side / ring |
| --- | --- | --- | --- |
| A1 | 14.2 / 14.9 / 12.6 | −1.21 / +0.37 | 0.151 / 0.097 |
| A2 | 13.0 / 14.2 / 12.2 | −1.15 / +0.71 | 0.149 / 0.095 |
| B1 | 1.52 / 1.58 / 1.71 | +0.23 / +0.33 | 0.104 / 0.068 |
| B2 | 1.44 / 1.63 / 1.99 | +0.14 / +0.26 | 0.100 / 0.070 |

- **`box` can't be used this far out.** box − side falls from 17 to 5 DN/s across A, and from 3.4
  to 1 across B: that is the star's halo, left in because one constant can't follow it. It is as
  large as A itself and twice B.
- **`ring` is the cleanest here.** 1.5× less noise per exposure (median of ~2πr pixels against
  ~10 per side strip), a flat baseline on both sides of the band, and none of side's negative
  baseline before A's blue edge.
- **`side` takes some of the signal with it.** It reads ~1–2 DN/s below ring inside A (5–9 % of
  the level), the difference fading to 0 at the red edge, and goes to −1.2 DN/s just inside A.
  So there is extra light 8–12 px from the A arms, near and inside the band, that the full
  circle doesn't have: the streak's own wings, or a broader diffuse component along A.
  For B ring − side is a flat ~0.2 DN/s.
- **`side` also catches contaminants in its own strips:** the deep dip on B2 at r ≈ 770 px (to
  −0.5 DN/s, ring − side ≈ 6 there) is something bright in a side strip, not on the arm.
- **The edges don't depend on the mode** (same edges within the noise in all three; with box the
  sloping halo is added on top, but the steps are where they were).
- For 11 UMi, **`ring` is the better choice**. The PR used `side` for 1043; that is worth redoing
  with `ring`, and step 1 already showed side biases faint stars.

### More robust background and optimal extraction (11 UMi)

`scripts/bg_methods_11umi.py` reads the 24 images once (cached `.npy`, ~5 min from MAST) and runs
every method on the same strips (±18 px across, raw DN/s); `plot_bg_methods.py` (all methods) and
`plot_bg_summary.py` (the four that matter + template) draw them.

| Method | Background | Flux |
| --- | --- | --- |
| side | median of side strips 8–12 px per radius (the PR) | sum over \|d\| ≤ 5 |
| ring | median of the full circle per radius (tool default) | sum over \|d\| ≤ 5 |
| fourier | the circle fitted with harmonics m ≤ 4 per radius (arms masked, spikes/stars clipped at 3σ), read at each strip pixel's own angle | sum over \|d\| ≤ 5 |
| fourier+opt | the same | 1-D Gaussian optimal extraction (Horne), weights from the Fourier fit's pixel noise |
| …+clip | | + reject pixels > 5σ off F·P, 4 iterations (~0.1–0.3 px per radius) |
| joint(+clip) | straight line across the strip, fitted with the Gaussian per radius, then smoothed along r (15 px) | Gaussian amplitude |

Trace line and Gaussian σ are fitted per arm on the in-band median: σ = 1.44 / 1.42 px (A1/A2),
1.60 / 1.40 (B1/B2); offsets −0.65 … −1.84 px for A, +0.37 / −1.24 px for B.

![summary](s0_11UMi_methods_summary.png)

*Top: median over 2 arms × 24 exposures; grey = K4 III template × λ^−2 × F129. Middle: data /
template. Bottom: error of the median per radius.*

| Method | A SNR per trace | B SNR per trace | A level before blue edge (DN/s) | extra slope A | extra slope B |
| --- | --- | --- | --- | --- | --- |
| side | 26.0 | 8.8 | −1.16 | λ^−0.30 ± 0.29 | λ^−2.10 ± 0.46 |
| ring | 32.8 | 8.6 | +0.46 | λ^−0.67 ± 0.27 | λ^−0.74 ± 0.20 |
| fourier + Gaussian optimal + clip | **68.1** | 19.0 | +0.67 | λ^−0.83 ± 0.09 | λ^−0.77 ± 0.10 |
| joint + clip | 62.2 | **21.3** | −0.16 | λ^−0.87 ± 0.09 | λ^−1.15 ± 0.08 |

(SNR per trace = in-band level / per-trace scatter; all methods in `s0_11UMi_methods.csv`,
plot of all of them `s0_11UMi_methods.png`.)

- **The dips were masked pixels, and the old extraction bridged them.** All 37 in-band dips
  deeper than 20 % sit where the trace core (|d| ≤ 2) has masked pixels: e.g. A2 at r ≈ 466 is
  a 455 DN/s hot pixel on the trace with its 3×3 neighbourhood flagged. 11 UMi sits on the same
  pixels in all 24 exposures, so averaging can't fill them. My first version also resampled each
  strip onto the trace with an interpolation that drew a line under the peak across the hole,
  which made the dips; keeping holes as holes and letting the optimal extraction ignore them
  removes most of them.
- **Optimal extraction gains 2.6× (A) and 2.2–2.4× (B) in SNR over `side`**, 2× over `ring`.
- **The streak has broad wings.** The in-band cross-strip profile (right column of
  `s0_11UMi_methods.png`) is a σ ≈ 1.4 px Gaussian core on a plateau ~0.15–0.2 DN/s per px
  above the off-band level out to ±18 px: the PSF wings of the dispersed light. That is why
  `side` (8–12 px) subtracts 5–9 % of A. The Gaussian methods measure the core only; their
  level is a constant fraction of the total, which is fine for a spectral shape.
- **New artefact: a ~15 % ripple in A at r ≈ 430–460 px** (period ~3–4 px), only in the Gaussian
  methods. Most likely pixel sampling: σ ≈ 1.4 px is barely sampled, and bilinear resampling
  onto the strip blurs it by an amount that depends on where the trace crosses the pixels; a sum
  conserves flux whatever the blur, a fixed-width Gaussian fit does not. Fix (not done yet): fit
  on the native pixels with the Gaussian integrated over each pixel at its true distance from
  the trace, instead of resampling.
- **The spectral slope depends on the method.** With the two clean methods, A and B have nearly
  the same extra slope (λ^−0.8 to −1.2 beyond λ^−2), so my earlier "B falls faster than A"
  came from the side background. A drop of ~15 % across the band (data/template 1.0 → 0.85) is
  common to all methods, so it is in the light, not the extraction.
- **The remaining spikes in the error panel** (A at 425, 455–470, 515, 540 px) are the same in
  every method: those radii vary from exposure to exposure, not a background effect.
- Recommendation for 1043: Fourier-ring background + clipped optimal extraction (no strip
  fit needed, so it works for faint stars where the joint fit has too little signal), with the
  native-pixel profile once the ripple is fixed.

### Why the median trace is so noisy (question, 2026-10-22)

Split of the same trace table by star brightness. Step = in-band mean minus off-band
mean, per star × arm, then a clipped mean over star × arms (± its standard error):

| Stars (saturated px) | Star × arm rows | Error per row (halo units) | A in-band step | B in-band step |
| --- | --- | --- | --- | --- |
| 4–20 | 488 | 2.7 | −0.21 ± 0.14 | −0.52 ± 0.09 |
| 20–100 | 320 | 1.9 | −0.03 ± 0.05 | −0.06 ± 0.06 |
| 100–1,000 | 266 | 0.29 | −0.04 ± 0.016 | −0.04 ± 0.010 |
| 11 UMi (38,000) | 48 | 0.003 | +0.216 ± 0.001 | +0.022 ± 0.0003 |

1. **Mostly noise.** About 1,100 rows per radius, nearly all faint stars at 2–3 halo units per
   point, give a median scatter of ~1.25 × 2.5 / √1100 ≈ 0.1. The signal (0.2) is in 48 rows
   only, so the median doesn't see it.
2. **Some background bias.** Off band, the faint rows scatter 1.45–1.5× their quoted errors,
   and the faintest stars have a significantly *negative* B step (−0.52 ± 0.09). The side-strip
   background is biased at the 0.2–0.5 halo-unit level on faint stars (neighbours, hot pixels,
   leftover halo); on 11 UMi the residual is ~0.006.
3. **Halo units are not one scale.** 0.22 would be 14σ in the 100–1,000 px stars, and they show
   −0.04 ± 0.016. 11 UMi's halo annulus (26–39 px) is inside its 110-px saturated core, so its
   halo is read too low and its ratios are inflated. Fainter stars can't be compared or stacked
   with it in these units. A flux scale from Gaia/catalog (PR follow-up 4) is needed.

**Expectation for 1043:** no star there comes near 38,000 saturated px, so the outer streak
should appear only in stacks of many stars/exposures, and the halo normalisation is a
limitation of its own.

### 1028 with 11 UMi only (as requested)

Same command plus `--min-sat 20000`: the next brightest saturated star on the SCA has
< 1,000 px, so this keeps only 11 UMi (other saturated stars are still masked). Output:
`01028/analysis/grating175/g1028_p17_sca01_11UMi/`. **This is the 1028 reference from here on.**

- k_A = 374.38 ± 0.02 (red edge) / 373.25 (blue) px/µm; k_B = 590.40 ± 0.05 / 587.97.
  Same as with all stars (374.41 / 590.40): the other stars never mattered.
- 24 of 24 exposures detect A and B at SNR ≥ 3.

![11 UMi traces](s0_1028_11UMi_traces_F129.png)

*The median now follows the mean: every row is the same star and looks the same. The
narrow dips and the white (masked) columns fall at the same r in all 24 exposures. They are
either detector pixels (if the exposures are not dithered) or real features of the K4 III
spectrum. `roman-grating-spec` is the tool built to tell these apart.*

![11 UMi all filters](s0_1028_11UMi_all_filters.png)

## Step 1: 1043 EP3 pass 1, exposure 2 (the PR's run, reproduced)

144 files (8 filters × 18 SCAs), streamed from MAST as a SLURM array (one task per file,
~10 min wall in all). Output `01043/analysis/grating175/g1043_ep3p1e2/`.

**Reproduced:** 10,153 saturated stars (PR: 10,153); the tool's measured A edges are
F062 182–292, F087 291–381, F106 357–463, F129 431–525 px, matching the PR's table. For
F146–F213 the "edges" are noise (e.g. F146 A 676–701 px), and the overall k the tool
prints (A 357.7, B 529.1) is pulled by those noisy filters. Use the 1028 k instead.

![tool plot](s1_1043_tool_all_filters.png)

*The tool's own summary: narrow peaks dominate and it is hard to read. The plots below
use the windows fixed by 1028 instead (r = 374.4 × band for A, 590.4 × band for B).*

### What the per-star SNRs say

`grating_stars.csv` gives each star × arm a strength and SNR. With no signal, SNR should
have σ = 1. **It has a robust σ of 2.0–3.9**: the quoted errors are 2.5–3× too small.
So "A snr ≥ 3: 1,274 stars" is mostly chance; ~1,200 would pass by noise alone. Using the
real scatter, the mean A SNR over stars is 4.6σ (F062), 3.9σ (F087), 2.3σ (F106), 1.1σ
(F129), ≤ 2.4σ elsewhere. The faintest stars (< 20 saturated px) are biased negative
(down to −3.7σ in F129), as in 1028.

### Fixed 1028 windows (`scripts/fixed_window.py`)

Per star × arm: mean of profile/halo inside the 1028 window minus the mean of the flanks
(25 % of the width each side), error from the flank scatter. Per filter: plain mean (error
from the scatter of steps) and an inverse-variance mean (error × √χ²ᵣ).

![all stars, plain mean](s1_1043_ep3p1e2_fixed.png)

*All stars, plain mean: nothing visible in any filter; F146 sits below zero everywhere (a
background offset across its very wide window).*

- **Weighting is not safe for faint stars.** It gives 5–15σ "B detections" in F129, F146 and
  F158 from stars with < 100 saturated px, where nothing is expected. The weights (flank
  scatter) correlate with the step.
- **Bright stars (≥ 100 saturated px, ~50–200 per filter) are the usable subset:**

| Filter | A step (halo units) | A σ | B σ |
| --- | --- | --- | --- |
| F062 | 0.0049 ± 0.0008 | 6.3 | 0.6 |
| F087 | 0.011 ± 0.010 | 1.1 | 0.5 |
| F106 | 0.0078 ± 0.0022 | 3.6 | 1.8 |
| F129 | 0.0084 ± 0.0013 | 6.3* | 0.7 |
| F146 | 0.010 ± 0.004 | 2.4 | 2.9 |
| F158 | 0.005 ± 0.015 | 0.3 | 0.1 |
| F184 | 0.003 ± 0.004 | 1.0 | 0.6 |
| F213 | 0.007 ± 0.020 | 0.4 | 0.5 |

![bright stars, weighted profile](s1_1043_ep3p1e2_bright.png)

*Bright stars, inverse-variance profile. **F062 A and F087 A show a real low box**
(~0.005–0.008) that starts and stops at the 1028 edges. F106 A is faint (~0.003).
\*F129 A's 6.3σ comes mostly from **one narrow peak at r ≈ 455 px**: a contaminant on one
star (neighbour, another star's spike), not a box. Peaks like that are in every panel and
dominate any weighted mean.*

### Step 1 conclusions vs the PR

- Agree: A is there in the blue filters at the 1028 radii, B is not detected, and the red
  filters show nothing.
- Different: the significance is ~3–6σ in the bright stars, not "14–27σ". F129 A is not a
  clean detection: one contaminating peak carries it. F087 A is visible by eye but noisy.
- In halo units, 1043 A is ~0.005–0.008, 30–40× below 11 UMi's 0.22. That fits the
  halo-annulus problem on 11 UMi (step 0), so it is no physical comparison.
- **The contaminants are fixed on the sky.** Passes 1–4 of EP3 share a pointing, so stacking
  them (step 2) won't average them out. It needs per-radius clipping across stars, or masks.

## Step 2: 1028 from local L2, every SCA (submitted 2026-10-23)

The 31 F087 exposures of 1028 (375 `_cal.asdf` in `s3-nexus/01028/l2`) go through roman-psf-grating on SLURM
(`scripts/submit_grating.sh`, mem-med, array 34224 → merge 34225, work dir `~/grating175/work_l2`).
Output: `s3-nexus/01028/analysis/grating175_l2/f087_ring/`.
Settings as step 0 (angles 60.7/240.7/0/180 nominal, `--no-fit-angles`, width 5, `--traces`), except:
- `--l2-dir` instead of MAST, and **no `--scas`**: 11 UMi moves between detectors, so all 18 SCAs are read and
  `--min-sat 20000` keeps only that star, on whichever SCA it falls in each exposure.
- `--bg-mode ring` (the cleaner mode, see the background-mode section above).
- `--r-min 200`: F087 (0.76–0.98 µm) puts A at ~285–367 px and B at ~450–580 px for k = 375 / 590.
Goal: per-SCA k and blue/red edges over the field of view (`grating_sca_*.csv`).

- [l2_f087_sca_coverage.md](l2_f087_sca_coverage.md): local-L2 F087 run on all six 11 UMi SCAs with per-SCA arm angles (the per-file angle fit can't reach the outer streaks).
- [s2_1028_fov_F087.md](s2_1028_fov_F087.md): angles, edges and dispersion of A/B per SCA across the field (F087, 11 UMi): angles fixed in V2/V3, k_A ±3 % with V2.
- [s3_1028_wavecal_F087.md](s3_1028_wavecal_F087.md): absolute λ calibration from 11 UMi's Ca II triplet/CN (IRTF K4 III): r = kλ through 0, k per SCA = band-edge k within 0–3 px/µm (A); the FOV report's intercept came from the coarse WFI01 blue edge.
- [s4_1028_wavecal_joint_F087.md](s4_1028_wavecal_joint_F087.md): FINAL joint A+B λ calibration per SCA (common edges), with edges in px from the star and in µm, k_A, k_B.
