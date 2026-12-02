# LOLO pass 34 (program 1024, F106): what we are seeing — summary (2026-11-20)

Written for: the team discussing count-rate non-linearity (CRNL) from the lamp-on / lamp-off
("LOLO") data. It builds on [lolo_pass34_2026-11-18.md](lolo_pass34_2026-11-18.md) (4 SCAs, the
notebook `notebooks/lolo_pass34_exploration.ipynb`) and adds: (1) all **18 SCAs × 3 pointings**
from the cluster run (`s3-nexus/01024/lolo34/0102406034001002001_f106_p{1,2,3}`), (2) **stacked
residual PSFs** with a careful treatment of re-centring, (3) the **Abell cluster** on SCA 2,
pointing 1, (4) a **pedestal map from all three dithers**, (5) a **catalog-level LOLO** with
the roman-phot catalogs, (6) the L1 → L2 reprocessing **without the first two resultants** and
its control, (7) the **3-dither pedestal** fed back into roman-lolo, (8) **CRNL maps** per SCA and per
superpixel, (9) star plots that show the CRNL directly. **The reference run is now
`s3-nexus/01024/lolo34_pedref_no60/`** (3-dither pedestal, LED 300–3000). §12 lists every run folder,
code change and what is still pending.

## What roman-lolo does (start here)

**The question.** An HgCdTe detector can respond slightly non-linearly to *count rate*
(count-rate non-linearity, CRNL, also called reciprocity failure): the same star can come out a
bit brighter or fainter depending on how many photons per second hit the pixel, not just on
how many in total. Model: measured rate s = S_cal·(S/S_cal)^α, with S the true rate and
S_cal = 100 DN/s the rate where the calibration is pinned. α = 1 means linear.
**The metric used here is "% per 4.4 dex"**: how much the measured flux changes, relative to
truth, over 4.4 dex in rate (11 magnitudes, about the range of sources Roman measures):
CRNL = 100·(10^(4.4(α−1)) − 1) % (`crnl_pct_4p4dex` in fit.json). Near α = 1 this is
≈ 1013·(α − 1) %: α = 0.998 is −2.0 % per 4.4 dex, and an α error of 0.0003 is 0.30 %.

**The trick (lamp-on / lamp-off).** Look at the same field twice: once as is ("off"), and once
with the calibration lamp (RCS LED) adding a smooth, uniform pedestal of P DN/s to every pixel
("on"). A star of true rate S then sits at S + sky in the off image and at S + sky + P in the on
image. If the detector is linear, on − off = P exactly, and the star leaves no trace. If α ≠ 1,
the star's pixels are at a different rate in the two images, so on − off − P has a star-shaped
residual whose size depends on S and P:

```
Δ(S, P) = s(S + sky + P) − s(S + sky)      (s = measured-rate function)
```

Using several lamp levels (here P = 6.5 … 309 DN/s) and many stars of different S gives α.

```mermaid
flowchart LR
  OFF[lamp-off exposures O1, O2<br/>at this pointing] --> SEL[find isolated stars<br/>and source pixels on one of them]
  ON[lamp-on exposures<br/>per LED level] --> DEL[Δ = on − other lamp-off]
  OFF --> DEL
  DEL --> PED[pedestal map P x,y:<br/>32-px cell medians of Δ on<br/>source-free sky → degree-4 polynomial]
  PED --> RES[Δ − k·P]
  SEL --> FIT
  RES --> FIT[fit α, and one scale k per level<br/>star mode: 3-px aperture sums<br/>pixel mode: every source pixel]
  FIT --> OUT[fit.json, per-level α,<br/>stacks, cutouts, null tests]
```

**What the tool does, step by step** (`roman-lolo list | run | report`, module
`roman_lolo_fit.py`):

1. `list`: reads the lamp state of every L2 file (`meta.rcs`), groups exposures into **sets** (one
   lamp-off observation + the lamp-on observations after it, per pass, filter and **telescope
   pointing**: pass 34 gives `_p1`, `_p2`, `_p3`).
2. `run`, per (set, SCA) "unit":
   - **Pedestal**: Δ = on − off on source-free sky, median in 32-px cells, fitted with a
     degree-4 polynomial P(x, y). A scale k per level absorbs the lamp's overall brightness.
   - **Two lamp-off exposures, used crosswise**: stars/pixels are selected on one lamp-off and
     Δ uses the other, so the noise in the selection doesn't correlate with Δ. That correlation
     biased α by +0.0015, i.e. +1.5 % per 4.4 dex, before.
   - **Star mode**: Δ summed in a 3-px aperture around isolated stars and compared with the
     model. Insensitive to small shifts/PSF changes, because a shift keeps the aperture total.
   - **Pixel mode**: every source pixel with SNR > 10 is a data point. Many more points, but a
     pointing shift between on and off makes ± residuals at a star's core that it reads as CRNL.
   - Fits **one α for all levels** (joint) and **one α per level**, plus repeats with only one
     lamp-off as reference (`off_exposure_fits`), and null tests (lamp-off 2 − 1).
   - Diagnostics: residual stamps and stacks around stars (`star_cutouts_*`, `star_stacks_*`), a
     per-star decomposition into flux change / shift / size (`star_decomp.*`), star flux of every
     exposure vs lamp-off 1 (`exposure_flux.*`), the residual image Δ − k·P
     (`delta_minus_pedestal_counts<N>.fits`).
3. `report`: one table and plot over all units.

**What can fake a CRNL signal**, and what this note checks for each:

| effect | what it does to on − off − P | where it's checked here |
|---|---|---|
| pointing shift between exposures | dipole at each star; pixel-mode bias | §3 stacks |
| PSF width/flux change between exposures | symmetric peak-pixel residual, like CRNL | §3, focal-plane stack |
| the two lamp-off exposures disagree | sets the flux scale of every star | §2 |
| pedestal map wrong (shape, masked regions) | additive offset under sources | §4 cluster, §5 dithers |

## The short answer

CRNL is quoted throughout as **% per 4.4 dex** (see above; ≈ 1013·(α − 1) %).

**Current best (reference run: 3-dither pedestal, LED 300–3000; §8–§11):**

- **CRNL per SCA** (3 pointings combined, errors inflated by their disagreement): star mode median
  −0.45, from −2.3 (SCAs 2, 7) to +2.9 (SCA 17), rms 1.31; pixel mode median +0.67, rms 2.06. The SCAs
  differ at χ² ≈ 9 (star), so CRNL now looks like a property of each detector at the ~1–2 % level.
- **One α does not fit all lamp levels**: the per-level CRNL dips at LED 300 and turns positive at
  1200–3000 on almost every unit, and no pedestal map changes that. It comes from the exposure
  sequence.
- **Limits**: (a) the lamp-off pair (0.5 % flux mismatch moves star CRNL by ~3 %); (b) a flux scale
  per exposure **common to all SCAs** (0.16 % rms, real); (c) the tool's CRNL errors are **~3× too
  small**, since the 3 pointings of one SCA agree only at χ² ≈ 10.
- **Visible in the stars** (`stars_ratio.png`, §11): on SCA 17, stars brighter than ~300 DN/s gain
  +0.5–0.9 % of their aperture's pedestal, and the joint model follows them.

The numbered points below were found along the way. Points 1–2 were measured with the tool's
polynomial pedestal; §8 shows what changed with the 3-dither map.


1. **No CRNL is detected at the ~1 % per 4.4 dex level.** Joint fit over 54 units: star mode
   −0.57 % per 4.4 dex (rms 2.5 %), pixel mode +0.72 % (rms 2.6 %). The errors are 0.15–0.3 %,
   so the unit-to-unit scatter is **8× the statistical error**. The same SCA at three pointings
   differs as much as two different SCAs do, so CRNL is not (yet) a detector property here.
2. **What sets CRNL at the ~2 % level is the lamp-off reference.** The two lamp-off exposures
   differ in bright-star flux (−0.5 % on average at p1). The CRNL you get depends on which one
   you subtract: the star-mode difference (median 2.1 % per 4.4 dex) follows that flux
   difference (r = −0.78, −7.5 % per 4.4 dex for each % of lamp-off flux mismatch).
3. **The difference images of stars are dominated by pointing motion.** One shift per exposure
   (0.00–0.08 px), the same on all 18 SCAs to 0.004–0.009 px, explains most of the dipoles. With
   that **one global shift** removed, the bright-star stacks are at 0.9–1.4× the noise.
4. **Per-star re-centring is not needed and does harm** (your worry is right): per-star shift
   errors are 4–20× the global shift's error, it leaves a +0.3 % fake peak-pixel spike, and it
   is no closer to the noise than the global correction.
5. **What remains after the global shift** is a peak-pixel residual of ±0.2–0.5 %. It changes
   sign from exposure to exposure and pointing to pointing, and does not grow with lamp level. It
   behaves like PSF width/flux changes (jitter blur), not CRNL. The 3-px aperture flux change
   (the star-mode observable) is **not changed** by the shift correction. A shift moves flux
   between pixels but keeps the total.
6. **Abell cluster:** the extended light shows a −0.05 to −0.12 DN/s residual that sits on the
   masked intracluster-light region **at every lamp level, including LED 60** (pedestal 7 DN/s).
   CRNL would scale with the pedestal. This is the pedestal map being wrong where it had no sky
   pixels to fit, and it explains why galaxy pixels gave a more negative CRNL than stars.
7. **The other dithers fix the pedestal map** (§5): the lamp pattern is the same at the three
   pointings to 0.02–0.05 %, so a map from p1+p2+p3 has sky under the cluster. It removes the
   step across the cluster. What remains is a smooth residual ≈ +0.1 % of the pedestal on faint
   cluster light, still to be checked.
8. **Catalog-level LOLO from roman-phot** (§6): aperture fluxes give a flux-dependence of
   +2 to +4 % per 4.4 dex at LED 300–600, but the lamp-off nulls are themselves ±1.7 % per 4.4 dex
   and the slope doesn't grow with the pedestal. roman-phot **PSF** fluxes are 2–3.6 % too
   bright at LED 1200–3000: a PSF-fit problem at high background, not the detector.

## Flow of this analysis

```mermaid
flowchart TD
  F[54 fit.json<br/>roman-lolo run, 18 SCAs x 3 pointings] --> AG[scripts/lolo34/aggregate.py<br/>login node, JSON only]
  AG --> T1[alpha per unit, per level,<br/>alpha vs lamp-off reference]
  L2[archive L2 *_cal.asdf<br/>/mnt/.../01024/l2] --> ST[scripts/lolo34/stacks.py<br/>SLURM array 0-53, one unit per task]
  ST --> E[ePSF 4x oversampled<br/>from each lamp-off exposure]
  E --> C[centroids from the ePSF fit<br/>on lamp-off O_t]
  C --> RR[R/F = N_e - O_other - local annulus<br/>O_other is independent of the template]
  RR --> SH[per-star shift fit<br/>on E, dE/dx, dE/dy, 1]
  SH --> G[global shift = median of bright stars]
  G --> V[4 stacks: peak / global / per-star / 4x oversampled]
  V --> PL[scripts/lolo34/plot_stacks.py]
  D[delta_minus_pedestal_counts*.fits<br/>SCA 2 p1] --> CL[scripts/lolo34/cluster.py<br/>SLURM, one job]
  L2 --> CL
  CL --> CF[cluster maps + residual vs rate]
```

## Commands

From the repo root, always after `source ~/env.sh` and
`export MAST_API_TOKEN="$(cat mast_api_token.txt)"` (no MAST access is needed here, but that is
the rule for every sbatch).

```bash
# 1. aggregate the 54 fit.json (reads 54 small JSON files: login node)
python scripts/lolo34/aggregate.py s3-nexus/01024/lolo34 notes/figures/lolo34_summary

# 2. stacks: one task per (pointing, SCA); task = (pointing-1)*18 + (sca-1)
#    SBATCH: --partition=mem-sm --cpus-per-task=1 --mem=12G --time=01:00:00
sbatch --array=1     scripts/lolo34/stacks.sbatch   # test, job 51741: 41 s, 1.06 GB peak
sbatch --array=0-53  scripts/lolo34/stacks.sbatch   # job 51742 (p2/p3 tasks crashed, see below)
sbatch --array=18-53 scripts/lolo34/stacks.sbatch   # job 51798, after the fix
python scripts/lolo34/plot_stacks.py s3-nexus/01024/lolo34/stacks notes/figures/lolo34_summary

# 3. Abell cluster, SCA 2 p1 (same SBATCH settings, 1 job: 51796, then 51834)
sbatch scripts/lolo34/cluster.sbatch
```

`mem-sm` nodes have 1 CPU / 15.5 GB: `--cpus-per-task=2` is refused there. Outputs:
`s3-nexus/01024/lolo34/stacks/p<P>/sca_<NN>/{stacks.npz, stack_metrics.csv, star_shifts.csv.gz}`;
figures in `notes/figures/lolo34_summary/`.

Problem met: at pointings 2 and 3 the exposures are numbered 3–4 and 5–6, so the tag "60:1"
didn't exist and the null crashed. Exposures are now labelled 1, 2 by their order within a
pointing.

## 1. The data in one paragraph

Each LOLO observation is 2 exposures at each of 3 telescope pointings. Two lamp-off exposures
(obs 002) come first, then lamp-on exposures with LED 3 at 60 / 300 / 600 / 1200 / 3000 counts
(pedestals 6.5 / 32 / 63 / 124 / 309 DN/s), all 47.4 s. At p1 there is also a single
15000-count exposure (not used here) and a last lamp-off (obs 009, "off9"). The idea: a star
measured on top of a big lamp pedestal should have the same flux as without it, if the detector
is linear in count rate. α = 1 means linear. The tool fits α in two ways: **star mode** (3-px
aperture fluxes of isolated stars) and **pixel mode** (every source pixel).

## 2. α on all 54 units

![alpha all units](figures/lolo34_summary/alpha_all_units.png)

CRNL in % per 4.4 dex (α in parentheses):

| | star mode | pixel mode |
|---|---|---|
| median of 54 | −0.57 (0.99944) | +0.72 (1.00071) |
| rms of 54 | 2.5 | 2.6 |
| typical error | 0.29 | 0.15 |
| mean p1 / p2 / p3 | +0.81 / −0.40 / −1.41 | +1.22 / +1.12 / +1.43 |
| SCA-to-SCA rms (mean over pointings) | 1.4 | 2.0 |
| what's left (SCA × pointing) rms | 1.8 | 1.6 |

How to read the last two rows: write CRNL(SCA, p) = SCA term + pointing term + rest. If CRNL
were a detector property, the "rest" would be about as small as the errors (0.3 %). It is 1.8 %,
as big as the SCA term itself. **The same detector at another pointing gives a different CRNL.**

![star vs pixel](figures/lolo34_summary/star_vs_pixel.png)

The two estimators don't agree unit by unit either (pixel mode is higher on average by 1.3 % per 4.4 dex).

### Per lamp level

![per level](figures/lolo34_summary/per_level_all.png)

Median over the 54 units:

| LED counts | 60 | 300 | 600 | 1200 | 3000 |
|---|---|---|---|---|---|
| star mode, % per 4.4 dex | −2.0 | −2.6 | −1.0 | +0.1 | +0.5 |
| pixel mode, % per 4.4 dex | −2.9 | −3.8 | −1.1 | +2.5 | +2.9 |
| bright-star flux, on exp 1 vs off 1 (%) | −0.35 | −0.71 | −0.61 | −0.47 | −0.43 |
| width change (2nd moment) | −0.04 % | −0.3 % | −0.5 % | −0.6 % | −1.5 % |

- A power law would give the same CRNL at every level. Instead it is most negative at 300 and turns positive at 1200–3000 on almost every unit, so the cause is common to the exposure sequence.
- The bright stars are 0.35–0.7 % fainter in **every** lamp-on exposure than in lamp-off 1,
  even at LED 60 (7 DN/s pedestal). That can't come from the pedestal. It's an
  exposure-to-exposure flux scale (the lamp-off exposures disagree with each other at the same
  level, next section).
- The second-moment "width change" grows with pedestal. Take it with care: a moment over a box
  is very sensitive to a background error, and at 309 DN/s a 0.1 % pedestal error is 0.3 DN/s per
  pixel.

### The lamp-off reference drives α

![alpha vs off reference](figures/lolo34_summary/alpha_vs_offref.png)

The tool also fits α using only lamp-off exposure 1 or only exposure 2 as reference. The difference CRNL(off 2) − CRNL(off 1) is +2.1 % per 4.4 dex in star mode (median), and it follows the measured flux difference between the two lamp-off exposures: r = −0.78, slope −7.5 % per 4.4 dex per % of flux difference. At p1 off 2
is 0.49 % fainter than off 1 on average (range −0.1 to −1.0 % over the 18 SCAs), at p2 −0.06 %, at
p3 −0.13 %. A flux mismatch of 0.5 % between "references" is enough to move CRNL by ~4 % per 4.4 dex. **The
lamp-off exposures are the limit, not the detector.** In pixel mode the correlation is weak
(r = −0.14): it has other dominant systematics (motion, pedestal map).

## 3. Stacked residual PSFs, and how to centre them

### Why centring matters

For a star, R = on − off − pedestal. If the star sits at exactly the same place in both
exposures and the detector is linear, R is noise. If the image moved by δ, then
R ≈ −F δ·∇ψ: a **dipole** of amplitude ~F·δ/σ_PSF. Roman's PSF is undersampled
(FWHM ≈ 1.2 px in F106), so a 0.03 px shift changes the peak pixel by ~1 %. That is as big as
the CRNL signal we are after. CRNL itself would show up as a **symmetric** core excess or
deficit that grows with the pedestal.

### Four ways to stack (what `stacks.py` does)

**Notation.** For each star and each pixel of its stamp, **R = N_e − O_other − c**: lamp-on
exposure minus the lamp-off exposure *not* used to find and centre the star, minus c, the median
of that difference in an annulus 8–10 px from the star (it removes the pedestal and any sky
offset locally). **F** = the star's lamp-off flux above sky in a 3-px-radius aperture, measured
on the lamp-off exposure that found and centred it. **R/F** is the residual per pixel as a
fraction of the star's total flux, so stars of any brightness stack on one scale: +0.5 % in the
peak pixel means that pixel gained 0.5 % of the star's flux. A shift gives a dipole whose R/F
does not depend on brightness; CRNL gives a symmetric residual whose R/F depends on F and on the
lamp level. The 3-px aperture sum of R/F is the star's fractional flux change (the star-mode
observable). The tool's `star_stacks_*.png` use the same R/F, with the fitted k·P subtracted
instead of an annulus (and then a local offset).

For every lamp-on exposure *e* (and two nulls):

1. **ePSF.** A 4× oversampled empirical PSF from ~900–2000 isolated stars of each lamp-off
   exposure, with centroids refined by fitting that ePSF (3 iterations). Its derivatives are exact
   on the 4× grid, which fixes the notebook's problem: there, ∇T taken by finite differences on
   the undersampled image under-predicted the peak pixel.
2. **Independence.** Stars are found and centred on lamp-off exposure O_t, and R uses the
   *other* one: R = N_e − O_other − local annulus median. Then centroid noise and R noise are
   independent, so centring cannot create a dipole by itself. (For the off2 − off1 null the
   centroids come from the 60-count exposure, which is independent of both.)
3. **Per-star shift.** A weighted linear fit of R/F on [E, −∂E/∂x, −∂E/∂y, 1] over the 7×7 core
   gives δ_i for every star.
4. **Global shift.** δ_g = median δ_i of the brightest third: one number per (exposure, SCA).
5. Stacks (median over the stars of a flux third):
   - **peak**: R/F, stars on their integer peak pixel. This is what `star_stacks_*.png` and the
     notebook do now.
   - **global**: R/F − [E(u − δ_g) − E(u)]. The shift goes in exactly, through the ePSF.
   - **star**: the same with each star's own δ_i.
   - **4× oversampled**: R/F placed on (pixel − lamp-off centroid) at 4× sampling, raw and
     global-corrected. This is a residual ePSF. Its centring uses the lamp-off centroids, not the
     difference image, so it is not the noisy kind of re-centring.

### The money plot: one SCA, every exposure

![stacks SCA 2 p1](figures/lolo34_summary/stacks_sca02_p1.png)

Brightest third, ±1 %, time order. Top row: the dipoles follow δ (titles). Second row: one global
shift removes them, apart from the lamp-off null. Third row: per-star removal leaves a **+0.3 %
spike on the peak pixel** in 60:1, 60:2, off9 and others, an artefact of fitting each star's
shift on its own noisy R. Rows 4–5: the oversampled view shows the dipole as a smooth
∇ψ pattern that disappears with the global shift. It gets noisy at high pedestal, where the
residual photon noise of 300 DN/s is large.

Also made: `stacks_sca02_p2.png`, `stacks_sca10_p3.png`.

### Per-star centring is noise-dominated

![centring noise](figures/lolo34_summary/centring_noise.png)

Medians over the 54 units:

| exposure | global δ (x, y) px | error of δ_g | per-star error, bright third | per-star error, all stars | stack/noise: peak | global | per-star |
|---|---|---|---|---|---|---|---|
| off2 − off1 | −0.033, +0.069 | 0.003 | 0.008 | 0.018 | 3.9 | 1.36 | 1.43 |
| 60:1 | −0.001, −0.013 | 0.002 | 0.015 | 0.042 | 2.8 | 1.30 | 1.41 |
| 300:1 | −0.004, +0.006 | 0.003 | 0.020 | 0.069 | 1.4 | 1.07 | 1.40 |
| 1200:1 | +0.003, −0.005 | 0.004 | 0.032 | 0.123 | 1.1 | 0.92 | 1.05 |
| 3000:2 | +0.015, +0.020 | 0.005 | 0.047 | 0.191 | 1.5 | 0.95 | 1.00 |
| off9 | −0.014, +0.036 | 0.002 | 0.013 | 0.031 | 4.5 | 1.82 | 1.98 |

- The **signal** is 0.00–0.08 px. A **per-star** measurement has 0.015–0.05 px error for the bright
  third and 0.04–0.19 px for all stars. One global number per exposure is good to 0.002–0.005 px.
- Bright stars do scatter about δ_g by more than their errors (robust z-rms 1.7–4, more in y; middle
  panel). But the scatter falls as the noise grows, and removing it (per-star) makes the stack no
  better than the global correction. Most likely it's PSF mismatch across the SCA (one ePSF per SCA),
  not real star-by-star motion. The rigid fit in the earlier note found rotation ≤ 3″ and scale
  ≤ 6 ppm.
- The global shift is the same on all 18 SCAs to 0.004–0.009 px rms (`global_shift_all_scas.png`):
  it is the telescope pointing.

**Recommendation:** remove one global shift per exposure (per SCA, or even per focal plane), put in
through an oversampled ePSF, not finite differences. Don't re-centre star by star.

### Focal-plane view: what is left after the global shift

![focal plane global](figures/lolo34_summary/focalplane_stack_global.png)

Median over the 18 SCAs of the bright-third stack, ±0.6 %. Compare `focalplane_stack_peak.png`
(raw) and `focalplane_stack_star.png`. What is left is a **peak-pixel** term of ±0.2–0.5 %:

- negative and strong in the lamp-off null at p1 (off 2 is fainter and wider, Δσ² ≈ +0.013 px²);
- positive in off9 (later, sharper PSF);
- negative at p3 at most levels, positive at p2 60:2 and p1 1200:2.

Its sign follows the pointing and the exposure, not the lamp level. This is PSF width and flux
changing between exposures (jitter blur or focus), not CRNL. CRNL would make it grow steadily from
LED 60 to 3000.

### The star flux change is not a centring problem

![aperture flux change](figures/lolo34_summary/aperture_flux_change.png)

Σ_{r<3} R/F, the quantity star-mode α is built from, per flux third. The "peak" and "global" curves
are on top of each other (differences ≤ 0.1 %). Shifts move flux between pixels but keep the
aperture total, so **star-mode α is not biased by the pointing motion**. Pixel-mode α is, because a
dipole adds ± in single pixels whose weights depend on rate.

The faint and middle thirds lose 1–2 % at LED 300–1200, the bright third ≤ 0.4 %. That fractional
deficit growing toward faint stars is what star mode reads as −2 to −2.6 % per 4.4 dex at 300/600. But it is not
monotonic in pedestal (smaller at 3000 for p1/p2), and a −0.03 DN/s error in the local background
under a faint star does the same thing. Whether it is CRNL or a background/pedestal-model term is
the open question that matters most.

## 4. The Abell cluster on SCA 2, pointing 1

Cluster centre found at (x, y) = (1595, 1365) (peak of the 60-px-smoothed light), 800 × 800 px
cutout. Images: the tool's `delta_minus_pedestal_counts<N>.fits` = (mean lamp-on − mean
lamp-off) − k·P, in DN/s.

![cluster maps](figures/lolo34_summary/cluster_maps.png)

- **LED 60**: the area inside the intracluster light (the 0.3 DN/s contour) is **blue**:
  −0.05 DN/s. The pedestal map P is a smooth polynomial fitted to source-free sky; there is no
  sky in this ~600 px region, so P is interpolated across it and is off by a little.
- **LED 300–3000**: large red/blue regions of ±0.1–0.4 DN/s, with a boundary that cuts across the
  cluster. This is ~0.1 % of the pedestal: the degree-4 map doesn't follow the lamp pattern at
  that level here. The cluster sits on the blue side.
- Galaxy cores show no sharp ring or dipole: their light is spread out, so a 0.01–0.03 px shift is
  invisible (as for the isolated galaxies in the earlier note).

![cluster residual vs rate](figures/lolo34_summary/cluster_resid_vs_rate.png)

Left: (on − off − kP)/lamp-off rate for galaxy pixels. −2 to −4 % at 1–10 DN/s, about the
**same at LED 60 as at LED 1200**, while the CRNL model (thin lines, ∓2.0 % per 4.4 dex, i.e. α = 0.998 / 1.002) scales with
the pedestal and stays within ±1.4 %. Right: the same in DN/s. At LED 60 it is a flat
−0.05 DN/s, an additive offset. The fitted fractional slope is ≤ 0.3 % at all levels:

| LED | 60 | 300 | 600 | 1200 | 3000 |
|---|---|---|---|---|---|
| offset (DN/s) | −0.049 | −0.096 | −0.120 | −0.056 | −0.116 |
| slope (%) | −0.03 | −0.21 | +0.09 | −0.09 | −0.34 |

At LED ≥ 300 the brighter galaxy pixels (10–50 DN/s) go more negative. They are the cluster core,
inside the blue pedestal region, so rate and position are mixed and one cluster can't separate
them. **Conclusion:** extended sources in the cluster are dominated by the pedestal map error under
the masked region, not by CRNL. That is why galaxy pixels gave a more negative CRNL than stars.

## 5. Using the other dithers for the pedestal map

The lamp pattern is fixed **on the detector**, the sky is not: between pointings the field moves
by ~3700 and ~10000 px. Where p1 has the cluster (masked, so no pedestal information), p2 and p3
mostly have blank sky. So the pedestal can be measured from all three pointings together.

```mermaid
flowchart LR
  P1[p1: Δ = on − off<br/>mask p1 sources] --> C1[64-px cell medians<br/>÷ their median = lamp shape]
  P2[p2: same] --> C2[cells, shape]
  P3[p3: same] --> C3[cells, shape]
  C1 & C2 & C3 --> M[median of the 3 shapes<br/>× p1 level] --> U[bilinear to full res] --> R[Δ_p1 − k·P, k from sky]
```

Script `scripts/lolo34/dither_pedestal.py` (SCA 2, archive L2; job 51879,
`sbatch scripts/lolo34/dither_pedestal.sbatch`: `--partition=mem-med --cpus-per-task=1 --mem=24G
--time=01:00:00`). Three maps applied to p1: **A** degree-4 polynomial of p1's cells (like the
tool), **B** p1's 64-px cells, **C** median of p1–p3 cells.

- **The lamp shape is the same at all pointings**: rms of (p2/p1 − 1) and (p3/p1 − 1) over the
  64-px cells is 0.165 / 0.054 / 0.036 / 0.025 / 0.018 % at LED 60 / 300 / 600 / 1200 / 3000.
  It falls as the lamp gets brighter, so it is noise, not a change of pattern.
- On blank sky the cell maps beat the polynomial at high LED: cell rms of Δ − kP is 0.62 (A) vs
  0.36 (B, C) DN/s at LED 3000, 0.28 vs 0.21 at 1200. The polynomial can't follow the lamp
  pattern at the 0.1 % level.

![dither pedestal maps](figures/lolo34_summary/dither_pedestal_maps.png)

![dither pedestal residual](figures/lolo34_summary/dither_pedestal_resid_vs_rate.png)

- **C removes the step under the cluster**: with A and B there is a red/blue boundary across the
  cluster at LED 300–3000. In A and B, faint pixels (0.3–2 DN/s) and bright ones (3–50 DN/s) sit
  on opposite sides of zero, because they are in different places. With C the cluster looks like
  its surroundings, and the residual of source pixels becomes a smooth function of rate.
- What remains with C: +0.05 / +0.1 / +0.17 / +0.35 DN/s on faint cluster light at LED 300 / 600 /
  1200 / 3000, i.e. **≈ +0.1 % of the pedestal**, falling toward zero for brighter pixels. Two
  possible readings: (a) a pixel-level CRNL term (Δ depends on the pixel's own rate), or (b) k
  is set on the median of the whole SCA, and the lamp is locally 0.1 % different. Check next: a
  map from p2+p3 only (fully independent of p1), and the same test on a blank-sky region of p1.
- **So yes, the dithers help**: they fix the spatial (masked-hole) part. They can't fix a
  time-variable sky or flux scale between exposures; that is what the per-level k is for.

## 6. Catalog-level LOLO with the roman-phot catalogs

Inputs: `s3-nexus/01024/exposures/<exp_label>/*_point_sources.csv` of all 38 pass-34 exposures
(roman-phot already run, background including the lamp pedestal already subtracted). Script
`scripts/lolo34/catalog_lolo.py` (reads 38 CSVs, seconds: run on the login node):

```bash
python scripts/lolo34/catalog_lolo.py s3-nexus/01024/exposures s3-nexus/01024/lolo34 notes/figures/lolo34_summary
```

Method, per (pointing, SCA, lamp-on exposure):
1. Stars with `snr_psf > 20`, no `psf_fit_flag`, no bright-star flag, in both lamp-off
   exposures and the lamp-on exposure, matched by PSF position (< 1 px; same pointing, so the
   field moved < 0.1 px).
2. r = F_on / mean(F_off1, F_off2), 5σ clipped. Null: F_off2 / F_off1, and off9 / mean.
3. Fit r = k·(1 + g·log10(F/F_med)): k = overall flux scale of that exposure, g = flux dependence
   in %/dex, × 4.4 for % per 4.4 dex. A power-law CRNL makes faint stars (S ≪ P) shift by a
   constant factor (P/sky)^(α−1), which goes into k, and changes the ratio only for stars
   with S ~ P. So **g is a weak CRNL observable**, but it's what a catalog user actually sees.

![catalog lolo](figures/lolo34_summary/catalog_lolo.png)

Inverse-variance mean over the 48–54 units (18 for off9), aperture (3-px) fluxes:

| exposure | g (% per 4.4 dex) | k (median) |
|---|---|---|
| off2 / off1 (null) | −1.7 ± 0.4 | 1.0003 |
| 60:1 / 60:2 | −1.2 ± 0.4 / +0.6 ± 0.4 | 0.998 / 0.998 |
| 300:1 / 300:2 | +2.2 ± 0.6 / +3.8 ± 0.6 | 0.993 / 0.995 |
| 600:1 / 600:2 | +4.2 ± 0.7 / +3.2 ± 0.7 | 0.994 / 0.997 |
| 1200:1 / 1200:2 | −0.1 ± 1.0 / +3.2 ± 0.9 | 1.000 / 1.000 |
| 3000:1 / 3000:2 | +1.9 ± 1.5 / −1.7 ± 1.6 | 1.004 / 1.004 |
| off9 (null) | +1.8 ± 0.6 | 1.004 |

- **The nulls are not zero** (−1.7 and +1.8 % per 4.4 dex, 3–4σ): the catalog floor is about
  ±2 % per 4.4 dex, the same lamp-off-pair problem as in §2.
- LED 300–600 are +2 to +4 %, above the floor. Positive g means faint stars lose flux relative to
  bright ones on the pedestal. That is the same faint-star aperture deficit as in §3, at the
  same levels where star mode gives its most negative CRNL (−2 to −2.6 %). But 1200 and 3000 do not continue it, and their two exposures disagree. **It does not
  grow with the pedestal**, so it is not a power-law CRNL.
- The k of aperture fluxes (−0.3 to −0.7 % at 300/600) agrees with roman-lolo's model-free
  `exposure_flux` (§2 table).
- **roman-phot PSF fluxes are biased at high background**: k = 1.022 / 1.019 at LED 1200 and
  1.036 / 1.033 at 3000, with g = −6 to −11 % per 4.4 dex. Aperture fluxes of the same stars don't
  do this. It is the PSF fit (per-exposure ePSF from noisier stars, or the background inside the
  fit box), worth an issue for roman-phot: it would bias any high-background field.
- Catalog g vs roman-lolo per-level star CRNL, unit by unit: correlation −0.16 (right panel). The
  catalog has 60–300 matched stars per SCA (SNR > 20 at 309 DN/s pedestal leaves few), the tool
  uses ~2000 apertures with a pixel-level model.

## 7. Reprocessing pass 34 L1 → L2 without the first two resultants

Why: the first resultants of a ramp carry most of the reset/settling transients, and they weigh
more at high rate. If they cause part of the level-dependent CRNL, dropping them should change
the per-level pattern. The tool for this already exists: `roman-l1-batch calibrate
--skip-resultants N` (`roman_l1_batch.drop_first_resultants`). It runs dq_init by hand, sets
DO_NOT_USE on the first N resultants of `groupdq`, then runs romancal's ExposurePipeline with
dq_init skipped so the flag survives. The ramp fit then uses resultants 3–15.

`roman-l1-batch run` downloads each ramp from MAST, and MAST has no 1024 L1 (correction 2026-11-22: it has; pass 27 rows need `--product-type any`, see notes/lolo_dumo_moneyplots_2026-11-22.md). Your 684 local ramps
in `s3-nexus/01024/l1/` are run by a small wrapper around `calibrate` instead:

```bash
ls -1 $PWD/s3-nexus/01024/l1/*0102406034*_uncal.asdf > _runs/l1_skip2/files.txt   # 684 files
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
sbatch --array=1 _runs/l1_skip2/l1_skip2.sbatch          # test, job 51836: 4 min 7 s, 4.9 GB peak
sbatch --array=0-683%40 _runs/l1_skip2/l1_skip2.sbatch   # job 51837 (cancelled, see below)
sbatch --array=0-683%40 _runs/l1_skip2/l1_skip2.sbatch   # job 51924, current
# SBATCH: --partition=mem-med --cpus-per-task=2 --mem=30G --time=02:00:00 --requeue
```

Each task: one ramp → `roman-l1-batch calibrate <uncal> --skip-resultants 2` into `/tmp` →
products copied to `s3-nexus/01024/l2_skip2/<visit>_<exp>_f106/` (a **separate** folder: the
archive L2 in `01024/l2/` that all results above use is untouched), `_cal.asdf` last via
`.part` + rename (done marker; tasks with an existing `_cal` exit at once). The test file's info
JSON: 15 resultants, `IM_DIAGNOSTIC`, CRDS `roman_0078.pmap`, romancal 1.2.0, `skip_resultants: 2`.

Problem met: the first array wrote straight into the S3-mounted exposure folders. 18 SCAs of one
exposure writing there at once gave `OSError: [Errno 116] Stale file handle` on some tasks.
`roman-l1-batch run` avoids this with a temp folder; the wrapper now does the same. Cancelled
and resubmitted; the 19+ `_cal` files already written were checked (all open, 214 MB).

**Done (2026-11-20):** 684 / 684 `_cal.asdf` (663 from job 51924 + 21 from 51837, checked), no
`.part` left; every info JSON has `skip_resultants: 2` (666 ramps with 15 resultants, 18 with 9 = the
LED-15000 exposure). LED 3000 exp 1 SCA 2: median rate 308.36 vs 308.30 DN/s in the archive (+0.03 %).

**Control run (same pipeline, no resultants dropped).** The archive L2 is romancal **1.0.3**, ours is
**1.2.0**, so skip-2 vs archive mixes two changes. `_runs/l1_skip0/l1_skip0.sbatch` = the same wrapper
without `--skip-resultants` → `s3-nexus/01024/l2_skip0/` (job 53149, same SBATCH settings). The effect
of the first two resultants = skip-2 vs skip-0.

**LOLO on both** (same as the reference run: 3-dither pedestal rebuilt from that L2, LED 300–3000),
one dependency chain each. Variables set in the shell, passed with `--export=ALL`:

```bash
S=$R/lolo34_skip2      # or lolo34_skip0 (L2 from l2_skip0)
export LOLO_RUN=$S LOLO_PEDREF=$S/pedestal_ref LOLO_COUNTS=300,600,1200,3000 LOLO_REF_DIR=$S \
       LOLO_OUT=$S/superpixel INVENTORY=$S/lolo_files.csv RUN_DIR=$S STACK_OUT=$S/stacks_kP
J0=$(sbatch --parsable slurm/run_tool.sbatch roman-lolo list $R/l2_skip2 --out-dir $S)
J1=$(sbatch --parsable --dependency=afterok:$J0 --array=1-18 --export=ALL scripts/lolo34/export_pedestal.sbatch)
J2=$(sbatch --parsable --dependency=afterok:$J1 --array=0-53 slurm/run_tool.sbatch roman-lolo run \
     --inventory $S/lolo_files.csv --out-dir $S --sets $SETS --counts $LOLO_COUNTS --image data \
     --pedestal-shape-file "$S/pedestal_ref/lamp_shape_F106_LED3_sca{sca}.fits" --slurm-array)
sbatch --dependency=afterok:$J2 slurm/run_tool.sbatch roman-lolo report $S
sbatch --dependency=afterok:$J2 --array=0-53 --export=ALL scripts/lolo34/superpixel.sbatch
sbatch --dependency=afterok:$J2 --array=0-53 --export=ALL scripts/lolo34/stacks.sbatch
```

| | L1 → L2 | list | pedestal | run | report | superpixel | stacks |
|---|---|---|---|---|---|---|---|
| skip 2 (`lolo34_skip2`) | 51924 (done) | 53143 | 53144 | 53145 | 53146 | 53147 | 53148 |
| skip 0, control (`lolo34_skip0`) | 53149 | 53150 (afterany) | 53151 | 53152 | 53153 | 53154 | 53155 |

Checked on the new L2: same file count (684), rates agree with the archive to 0.03 % (LED 3000, SCA 2).

**Preliminary: skip-2 (romancal 1.2.0) vs archive L2 (1.0.3)**, LOLO with the same settings as the
reference run (median of 54 units, % per 4.4 dex). This mixes the two changes; skip-0 separates them.

| | archive L2 | skip-2 |
|---|---|---|
| star, joint | −0.59 | −0.07 |
| pixel, joint | +0.76 | +1.42 |
| star at LED 300 / 600 / 1200 / 3000 | −2.7 / −1.2 / +0.3 / +0.4 | −3.3 / −0.4 / +0.9 / +1.1 |
| pixel at LED 300 / 600 / 1200 / 3000 | −3.9 / −1.3 / +2.6 / +2.9 | −3.6 / −0.4 / +3.7 / +2.9 |
| rms over 54 units, star / pixel | 1.47 / 2.09 | 1.52 / 2.84 |

- **The per-level pattern stays** (dip at 300, positive at 1200–3000).
- Everything moves up by ~+0.5 (star) / +0.7 (pixel). The scatter does not improve; pixel mode gets
  worse.
- Unit by unit, the two track each other (correlation 0.77 star, 0.92 pixel).
- Outputs: `s3-nexus/01024/lolo34_skip2/` (product folders, `lolo_focal_plane.png`, `superpixel/`,
  `stacks_kP/`, `pedestal_ref/`). Maps, story figure and the skip-2 vs skip-0 comparison: pending
  (§12).

![focal plane skip-2](figures/lolo34_summary/writeup/lolo_focal_plane_skip2.png)

**Skip-0 control done (checked 2026-11-20).** Chain 53149–53155 finished (54 units, superpixel 54,
stacks_kP present). Median over 54 units (same pandas one-liner on `lolo_summary.csv`, `image==data`):

| % per 4.4 dex | archive (1.0.3) | skip-0 (1.2.0) | skip-2 (1.2.0) |
|---|---|---|---|
| star, joint (rms) | −0.59 (1.47) | −0.62 (1.46) | −0.07 (1.52) |
| pixel, joint (rms) | +0.76 (2.09) | +0.48 (1.98) | +1.42 (2.84) |
| star 300/600/1200/3000 | −2.7/−1.2/+0.3/+0.4 | −2.7/−1.1/+0.4/+0.4 | −3.3/−0.4/+0.9/+1.1 |
| pixel 300/600/1200/3000 | −3.9/−1.3/+2.6/+2.9 | −3.8/−1.1/+2.6/+2.0 | −3.6/−0.4/+3.7/+2.9 |

- romancal 1.0.3 → 1.2.0 changes almost nothing (skip-0 ≈ archive).
- So the +0.5 (star) / +0.9 (pixel) shift and the larger pixel scatter come from **dropping the first
  two resultants**. The 300-count dip stays either way: it is not a first-resultant transient.


## 8. Re-running roman-lolo with the 3-dither pedestal

Two passes: **(1)** `scripts/lolo34/export_pedestal.py`, one SLURM task per SCA (job 52024,
`sbatch --array=1-18 scripts/lolo34/export_pedestal.sbatch`: `mem-med`, 1 CPU, 24 GB, ≤ 1 h).
It builds the lamp shape from all 3 pointings × 5 levels: 64-px cells, sources masked per
pointing, median over pointings, and a per-level shape too. Output:
`s3-nexus/01024/lolo34/pedestal_ref/lamp_shape_F106_LED3_scaNN.fits` (SHAPE, SHAPE_CELLS,
ERR_CELLS, N_CELLS, LEVEL_SHAPES; PED<N> in the header). **(2)** roman-lolo with the new option
`--pedestal-shape-file` (added to `roman_lolo_fit.py`): each level = amplitude × shape (the
matching level's shape when the file has LEVEL_SHAPES), no polynomial.

```bash
R=$PWD/s3-nexus/01024; S=0102406034001002001_f106_p1,0102406034001002001_f106_p2,0102406034001002001_f106_p3
sbatch --array=0-53 slurm/run_tool.sbatch roman-lolo run --inventory $R/lolo34_pedref/lolo_files.csv \
   --out-dir $R/lolo34_pedref --sets $S --counts 60,300,600,1200,3000 --image data \
   --pedestal-shape-file "$R/lolo34/pedestal_ref/lamp_shape_F106_LED3_sca{sca}.fits" --slurm-array   # job 52180
python scripts/lolo34/compare_pedestal_runs.py $R/lolo34 $R/lolo34_pedref notes/figures/lolo34_summary
```

(`run_tool.sbatch` defaults: `cpun-2xlg`, 8 CPUs, 28 GB. **Trap:** the inventory also holds pass 27.
Without `--sets`, array tasks 0–53 are pass-27 units. The first try, job 52084, did exactly that,
fitting F087 etc. with the F106 shape. It was cancelled and its outputs deleted.)

**Lamp shape vs level:** each level's shape differs from the combined one by 0.01–0.3 % rms on 16
SCAs (falling with level, i.e. noise), but by **0.5–1.7 % on SCAs 9 and 18**. Their LED pattern
changes with intensity, so per-level shapes are needed there.

![pedestal rerun](figures/lolo34_summary/pedestal_rerun_compare.png)

| % per 4.4 dex | star, polynomial | star, 3-dither | pixel, polynomial | pixel, 3-dither |
|---|---|---|---|---|
| median of 54 | −0.56 | −0.66 | +0.72 | +0.53 |
| rms of 54 | 2.47 | **1.45** | 2.69 | **2.05** |
| SCA × pointing rest (rms) | 1.79 | **0.71** | 1.72 | **0.82** |
| median error | 0.30 | 0.26 | 0.15 | 0.15 |
| CRNL(off 2) − CRNL(off 1) | +2.12 | +1.34 | +0.79 | +0.44 |

Pedestal cell residual (median, % of P) falls from 0.24 / 0.13 / 0.11 / 0.11 / 0.105 to
0.19 / 0.07 / 0.05 / 0.04 / 0.03 at LED 60 … 3000. SCA 9 pixel mode goes from +4.4 / −1.5 / +11.6
(p1/p2/p3) to +1.0 / −0.3 / +0.1. SCA 18 stays high (+3.6 / +6.1 / +3.2).

- **It helps a lot**: the same SCA at the three pointings now agrees 2.5× better (0.7 % vs 1.8 %).
  Most of the "CRNL is not a detector property" result was the pedestal polynomial.
- **It does not change the per-level pattern**: star −2.0 / −2.7 / −1.2 / +0.3 / +0.4 and pixel
  −3.0 / −3.9 / −1.3 / +2.6 / +2.9 % per 4.4 dex at LED 60 … 3000, the same as before. That
  pattern is common to the exposure sequence (lamp-off reference, PSF/flux changes), not the
  pedestal.
- What is left is still 3× the error (0.71 vs 0.26). The lamp-off pair is the next limit.
- **CRNL starts to look like a detector property.** Two-way split, % per 4.4 dex (polynomial →
  3-dither): star SCA term 1.4 → 1.2, rest 1.8 → 0.7; pixel SCA term 2.0 → 1.9, rest 1.6 → 0.8.
  With the old map the rest was as big as the SCA term. Now an SCA's 3-pointing mean is good to
  ~0.4 %, so the 1.2–1.9 % rms between SCAs is real at 3–5×. Star pointing means: +0.0 / −0.5 /
  −1.2 (p1/p2/p3).
- The lamp-off reference still pulls on star mode: CRNL(off 2) − CRNL(off 1) vs the lamp-off flux
  mismatch, r = −0.80 (−6.7 % per 4.4 dex per %).
- Product folders: `s3-nexus/01024/lolo34_pedref/0102406034001002001_f106_p{1,2,3}/sca_NN/`, the
  same 29 files per unit as the polynomial run; `roman-lolo report` on it (job 52440). The §2
  figures redone on this run: `figures/lolo34_summary/pedref/` (`aggregate.py`). §3 (stacks) and §6
  (catalog) do not use the pedestal map, so they don't change.

## 9. Un-normalized pedestal and lamp illumination across the focal plane

Goal: per-SCA pedestal maps that join up in a mosaic, i.e. the real illumination, not a shape
normalized to 1 on each SCA. (For roman-lolo it makes no difference: it fits an amplitude per
level and SCA, so a constant factor per SCA cancels.)

In L2 (DN/s) the pedestal is illumination × SCA response (QE, gain, flat normalization). The
response ratio of two SCAs is measured by **stars that land on both** at different pointings
(the pointings are ~1 and ~2.5 SCA widths apart):

```mermaid
flowchart LR
  L[108 lamp-off L2 files<br/>3 pointings x 2 exp x 18 SCAs] --> S[isolated stars, 8-px aperture<br/>local annulus, DN/s]
  S --> W[gwcs → RA, Dec]
  W --> M[same star on 2 different SCAs<br/>< 0.15 arcsec]
  M --> F["solve ln F_a − ln F_b = r_a − r_b<br/>mean r = 0, 4σ clip"]
  F --> O["ILLUM = PED3000 × SHAPE / exp(r)"]
```

`scripts/lolo34/sca_response.py`, one job (52310, `sbatch scripts/lolo34/sca_response.sbatch`:
`mem-med`, 1 CPU, 24 GB, ≤ 2 h). Output in `s3-nexus/01024/lolo34/pedestal_abs/`:

| file / extension | content |
|---|---|
| `lamp_pedestal_F106_LED3_scaNN.fits` `PEDESTAL_DNS` | pedestal at LED 3000 in DN/s, as measured (= PED3000 × SHAPE) |
| `ILLUM` | PEDESTAL_DNS / RESP: DN/s of a median-response SCA; this is the one for a mosaic |
| `PEDESTAL_LEVELS_DNS` | 64-px cells, per level (LEVELS = 60,…,3000), DN/s |
| `ERR_CELLS`, `N_CELLS` | from the shape |
| header `RESP`, `RESP_ERR`, `RESPSYS`, `RESPALT`, `PAIRRMS` | response used, its formal and systematic errors, the photom/k alternative, pair residual rms |
| `sca_response.csv` | all of it per SCA; `star_fluxes_dns.csv.gz`: the star fluxes |

![sca response](figures/lolo34_summary/sca_response.png)

- **The overlap is enough**: one connected graph, 874–2279 cross-SCA star pairs per SCA, so all 18
  gains are fixed up to one constant, with no reference SCA needed. Formal errors: 0.46–0.62 %.
- **But the pair residual is 5.2 % rms**, well above the photon noise of these stars. The response
  varies *within* each SCA (flat errors, PSF changes across the SCA in the 8-px aperture), and
  different pairs sample different parts of an SCA. So the formal 0.5 % is too optimistic.
- **Independent check**: the archive photom (1/conversion) alone disagrees with the stars by
  7.9 % rms (SCAs 17, 18 by ~20 %). Archive photom ÷ the white-dwarf flux-scale k of
  `calib/wfi_zp_correction_2026-11-06.ecsv` agrees with the stars to **2.9 % rms** (max 5.5 %,
  correlation 0.81). Take ~3 % as the systematic error of each SCA's level (`RESPSYS`). Both are
  calibrated on star spectra; LED 3 has its own spectrum, so a colour term between SCAs is possible.
- **The lamp is not uniform across the focal plane**: the illumination medians run from 277 (SCA 6)
  to 327 DN/s (SCAs 1, 10), ±8 %, wider than the raw pedestal (275–317). Part of that may be the
  3 % response error. Inside each SCA the map is illumination ÷ (flat error).
- Next: fit the response as a smooth function of position within each SCA (low-order polynomial
  per SCA, solved jointly with the pairs) to bring the 5 % pair residual down. Then the SCA
  levels should come out at < 1 %.

### The same problem with roman-mosaic's overlap gain

This is the problem `roman-mosaic --sky overlap-gain` already solves: one gain and one offset per
input, from every pixel that two inputs share on the sky, in one least-squares solve.
`--sky-gain-per sca` gives one gain per detector shared by all exposures, i.e. the SCA response.
Run on the 6 lamp-off exposures (3 pointings), grouped together, without the default corrections
so the gains are relative to the raw L2:

```bash
roman-mosaic --l2-dir s3-nexus/01024/l2 --visit-id 0102406034001002001 --list --group-by filter   # 1 mosaic, 108 SCA files
sbatch slurm/run_tool.sbatch roman-mosaic --l2-dir s3-nexus/01024/l2 --visit-id 0102406034001002001 \
    --group-by filter --sky overlap-gain --sky-gain-per sca --no-flat-correction --no-zp-correction --tiles none
# job 52428 (run_tool.sbatch: cpun-2xlg, 8 CPUs, 28 GB)
```

Result: 430 overlapping pairs (≥ 50 common 8×8 blocks), all used. Pair differences went from σ 0.0062 to
0.0017 MJy/sr, offsets rms 0.0058 MJy/sr, **gains rms 8.8 %**. Mosaic:
`/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01024/mosaics/filter_F106_n06/`. Converting: the mosaic works in
MJy/sr = DN/s × photom conversion, so the DN/s response of an SCA ∝ 1/(gain × conversion). With
`--no-zp-correction`, the gains should reproduce the white-dwarf k. **Pending:** compare the three
estimates (overlap gain, cross-dither stars, photom/k) and rebuild `ILLUM` from the best one.


### Why pointing 3 looked different (`lolo34_pedref/lolo_focal_plane.png`)

In `roman-lolo report`'s focal-plane figure, p3 star mode looks bluer. Two reasons:
- **Display:** each panel autoscales its colour bar (p1 star ±0.8, p3 ±1.0; pixel ±1.1–1.5), and
  the bars say "%/dex" but show % per 4.4 dex.
- **Real, but from LED 60:** star CRNL per level and pointing (% per 4.4 dex, median of 18 SCAs):

| LED | p1 | p2 | p3 |
|---|---|---|---|
| 60 | −1.5 | −1.1 | **−5.4** |
| 300 | −2.6 | −2.6 | −3.6 |
| 600 | −1.4 | −0.5 | −1.4 |
| 1200 | +1.1 | −0.6 | −0.2 |
| 3000 | +0.9 | −0.2 | −0.3 |

Pedestal (to 0.01 DN/s), sky (0.246–0.248 DN/s), star count (~9150) and timing (each observation
cycles p1 → p2 → p3, 1.5 min apart) are the same at all pointings. At LED 60, p3's lamp-on
exposures differ in bright-star flux scale (−0.49 % vs −0.10 % at p2) and PSF width (+0.23 % vs
−0.25 % at p1). With a 6 DN/s pedestal, such an exposure-to-exposure change becomes the largest
CRNL error. **Without LED 60** (run `lolo34_pedref_no60`, job 52534, `--counts 300,600,1200,3000`), the
star-mode medians are −0.50 / −0.66 / −0.80 at p1 / p2 / p3 (with LED 60: −0.52 / −0.68 / −1.11). The
spread between pointings halves (0.59 → 0.30), about one SCA's error.

### Do the pointings agree? (no LED 60, 3-dither pedestal)

Per-SCA CRNL at the three pointings (% per 4.4 dex):

| | p1 vs p2 | p1 vs p3 | p2 vs p3 |
|---|---|---|---|
| star: correlation (18 SCAs) | 0.68 | 0.59 | 0.52 |
| star: rms difference | 1.18 | 1.30 | 1.42 |
| star: χ²/dof | 9.8 | 11.9 | 13.9 |
| pixel: correlation | 0.81 | 0.76 | 0.79 |
| pixel: rms difference | 1.41 | 1.46 | 1.50 |

p3 is **not** uniquely different: every pair disagrees beyond the errors. p3 holds the three biggest
outliers (star mode: SCA 2 −4.3 vs −1.8/−1.9, SCA 17 +0.3 vs +3.9/+3.0, SCA 9 +1.5 vs −0.5/−1.7), which is
what the eye picks up. p3 − mean(p1, p2) has a −0.6 offset, but no focal-plane trend (a plane removes
1.23 → 1.13).

**Why:** a unit's CRNL follows the model-free bright-star flux of its own lamp-on exposures, mostly
at LED 3000 (r = 0.77; e.g. SCA 17: +1.1/+1.3 % at p1 vs +0.4/0.0 % at p3). This is partly circular
(that flux *is* the star-mode observable), but it shows the disagreement is in the data, not the fit.
Splitting each (SCA, exposure) flux deviation (after removing that SCA's level mean) into a part
common to all 18 SCAs and a per-SCA rest:

| | rms | vs noise |
|---|---|---|
| deviation per (SCA, exposure) | 0.30 % | |
| common to all SCAs in an exposure | **0.16 %** (up to 0.32 %) | expected 0.07 %: **real, 2.3×** |
| per-SCA rest | 0.26 % | χ² = 0.62: noise |

- The common part is a **focal-plane-wide flux scale per exposure** (telescope or lamp: throughput,
  PSF, jitter). E.g. LED 3000: −0.29 / −0.23 % at p3, +0.18 / +0.18 % at p1. A per-exposure scale
  fitted over all SCAs can remove it; roman-lolo has only one k per level and SCA.
- The rest is the photon/sample noise of each SCA's ~200 bright stars. Since the pointings disagree at
  χ² ≈ 10, **the tool's CRNL errors are ~3× too small**. The combined maps inflate them by √χ².

## 10. Money plots: CRNL maps of the focal plane, and the story in six panels

Reference run: **3-dither pedestal, LED 300–3000** (`s3-nexus/01024/lolo34_pedref_no60/`, job 52534,
`--counts 300,600,1200,3000 --pedestal-shape-file ...`). The 5-level version is in
`figures/lolo34_summary/all_levels/`.

### Superpixel CRNL: the tool's own estimator, per region

`scripts/lolo34/superpixel.py` (SLURM array 0–53, `mem-med`, 2 CPUs, 24 GB; job 53069 for no-60,
52537 for all levels) builds roman-lolo's blocks with `level_blocks` (same selection, same 3-dither
pedestal per level) and fits `fit_lolo` on the stars, or pixels, inside each 4 × 4 superpixel (1022 px).
Pixel blocks now carry their positions (`sy`, `sx`, added to `roman_lolo_fit.level_blocks`; nothing
else reads them). **Check:** the whole-SCA fit reproduces fit.json exactly on all 54 units
(max |Δα| = 0). The per-star `alpha_m1` in `star_decomp.csv` was not used: its stamp fit has a free
flux term that soaks up the CRNL (SCA 2 p1: +0.0002 vs the joint −0.0019).

```bash
R=$PWD/s3-nexus/01024; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
export LOLO_COUNTS=300,600,1200,3000 LOLO_REF_DIR=$R/lolo34_pedref_no60 LOLO_OUT=$R/lolo34_pedref_no60/superpixel
sbatch --array=0-53 --export=ALL scripts/lolo34/superpixel.sbatch
python scripts/lolo34/maps_story.py $R/lolo34_pedref_no60 $R/lolo34_pedref_no60/superpixel $R/lolo34 \
    notes/figures/lolo34_summary/stacks_no60/stack_metrics_all.csv notes/figures/lolo34_summary/no60 300-3000
```

**Trap:** `sbatch --export=ALL,LOLO_COUNTS=300,600,1200,3000` splits on the commas, so the job got
`LOLO_COUNTS=300`. The first no-60 superpixel run (52536) fitted LED 300 alone (whole-SCA median −2.7 =
the LED-300 value). Set the variables in the shell and pass `--export=ALL`.

![CRNL maps](figures/lolo34_summary/no60/crnl_focal_plane_maps.png)

Per SCA = inverse-variance mean of the 3 pointings, error × √χ² of their agreement (the "χ²" in the
error panels). Tables: `figures/lolo34_summary/no60/crnl_per_sca_{star,pixel}.csv`,
`crnl_superpixel_{star,pixel}.csv`.

| LED 300–3000, % per 4.4 dex | star | pixel |
|---|---|---|
| median of 18 SCAs | −0.45 | +0.67 |
| rms of 18 SCAs | 1.31 | 2.06 |
| median error per SCA (inflated) | 0.44 | 0.49 |
| χ² of SCAs about their mean | 9.2 | 31 |
| superpixel median error | 1.49 | 1.31 |
| within-SCA superpixel rms / χ² | 2.36 / 3.2 | 2.36 / 6.6 |

- **SCAs differ**: star mode ranges from −2.3 (SCAs 2, 7) to +2.9 (SCA 17), at χ² = 9 even with errors
  inflated by the pointing scatter. SCAs 17 and 18 are high in both modes.
- **Superpixels are noise-limited in star mode** (χ² 3 inside an SCA, ~110 stars per superpixel), so read
  them as "no strong structure within an SCA", not as a map. Pixel mode shows structure inside SCAs
  (χ² 6.6). It's also the mode most sensitive to the left-over pedestal and PSF changes, so it is not
  yet CRNL structure.
- Pixel minus star is +1.1 on average and differs by SCA (e.g. SCA 12: +0.1 star vs +3.8 pixel): the two
  estimators still see different systematics.

### The story

![story](figures/lolo34_summary/no60/lolo34_story.png)

(a) One shift per exposure brings the bright-star stacks to the noise; per-star centring doesn't help.
(b) The 3-dither pedestal cuts the unit-to-unit scatter from 2.5 to 1.5 (star) and 2.7 to 2.1 (pixel).
(c) The same SCA at another pointing now follows the 1:1 line. (d) The per-level pattern (dip at 300,
positive at 1200–3000) doesn't change with the pedestal, so it is the exposure sequence. (e) Star mode
still depends on the lamp-off reference (r = −0.80). (f) Per-SCA star CRNL.

### Centring plots per run

`stacks.py --run-dir RUN` subtracts that run's own k·P (recovered exactly as (mean on − mean off) −
its `delta_minus_pedestal` FITS), with no local annulus, so a pedestal error stays in the stamps (the
annulus version is the same for every run). Jobs 52812 / 52813 / 52814, outputs
`<run>/stacks_kP/`, figures:

| run | figures |
|---|---|
| degree-4 polynomial, LED 60–3000 (`lolo34`) | `figures/lolo34_summary/stacks_poly/` |
| 3-dither, LED 60–3000 (`lolo34_pedref`) | `figures/lolo34_summary/stacks_pedref/` |
| 3-dither, LED 300–3000 (`lolo34_pedref_no60`) | `figures/lolo34_summary/stacks_no60/` |

![stacks no60](figures/lolo34_summary/stacks_no60/stacks_sca02_p1.png)

Same picture in all three: the dipoles follow the global shift, and per-star centring leaves the +0.3 %
peak spike. What changes with k·P instead of the annulus is the aperture sum: the bright third now shows
**+0.7 % (polynomial) / +0.8–0.9 % (3-dither)** flux change at LED 1200–3000, vs ~0 with the annulus. That
is the pedestal level right around the stars relative to the global map (a smooth local offset that the
annulus removes and the fit's k only removes on average).

## 11. Seeing the star CRNL: per-star ratio plots, cutouts and the median stacked star

### `stars_ratio.png`: data ÷ the no-CRNL prediction, with the joint fit

The tool's `stars.png` divides the data by the *fitted* model, so the model is 1.00 by construction
and you can't see how much CRNL it removes. `scripts/lolo34/stars_ratio.py` plots instead, per star
aperture and lamp level,

  **y = Δ_observed / (k·ΣP)**,

where Δ = on − off summed over the 3-px aperture, ΣP = the pedestal map summed over the same pixels,
and k = the joint fit's scale for that level. Then:

| line | meaning |
|---|---|
| y = 1 (solid) | α = 1, no CRNL, same k |
| dashed horizontal | α = 1 with k refitted (k′/k in each panel title) |
| thick red | **joint fit, the CRNL we report** (one α for all levels) |
| thin orange | the fit of that level alone (its α in the panel title) |
| black points | binned medians of the data |

The denominator is the pedestal under the star (~30 px × P), not the star's flux, so the scatter is
small. A star of flux S adds a CRNL change of roughly S·(α − 1)·ln(…) to Δ, so in this ratio the
signal *grows* with the star's flux.

![stars ratio SCA 17 p1](figures/lolo34_summary/writeup/stars_ratio_sca17_p1.png)

**SCA 17, p1** (joint +3.92 ± 0.17 % per 4.4 dex). Faint stars sit on 1. Stars brighter than ~300 DN/s
rise above 1 at every level, up to +0.5–0.9 % for the brightest. The joint model follows the rise. It
overshoots at LED 300 (that level alone: −0.1) and falls short at LED 3000 (+7.6 alone): the per-level
inconsistency, seen directly. For comparison, SCA 2 p1 (−1.82) and SCA 10 p1 (+0.96):

![stars ratio SCA 2 p1](figures/lolo34_summary/writeup/stars_ratio_sca02_p1.png)

![stars ratio SCA 10 p1](figures/lolo34_summary/writeup/stars_ratio_sca10_p1.png)

All 54 units: `s3-nexus/01024/lolo34_pedref_no60/<set>/sca_NN/stars_ratio.png`.

**The whole focal plane in one figure** (`scripts/lolo34/stars_ratio_focal_plane.py`). One panel per SCA,
placed at its WFI position (+X left, +Y up). In each, the stars of the 3 pointings are pooled (each
unit's own k), binned medians of Δ/(kΣP) − 1 in %, one colour per LED level, the joint-α model of
each unit in the same bins (lines, same colours), α = 1 at 0. Same axes everywhere. Panel title:
the SCA's combined CRNL (`no60/crnl_per_sca_star.csv`), red / blue when > 2σ above / below 0.

![stars ratio focal plane](figures/lolo34_summary/writeup/stars_ratio_focal_plane.png)

- The **sign of each SCA's CRNL is visible in the bright stars**: rising (SCAs 17, 18; a little 15, 8),
  falling (SCAs 2, 7, 1, 4, 13), flat (10, 12, 16).
- **LED 300 (green) sits below its model on most SCAs** at 100–1000 DN/s, while 1200–3000 sit on or
  above theirs. That is the per-level dip of §2/§8, now in the data on all 18 SCAs: one α does not
  fit every level.

```bash
python scripts/lolo34/stars_ratio_focal_plane.py s3-nexus/01024/lolo34_pedref_no60 \
    notes/figures/lolo34_summary/no60/crnl_per_sca_star.csv notes/figures/lolo34_summary/writeup/stars_ratio_focal_plane.png
```

**With the single stars.** All four clouds together (~25 000 apertures per panel) would hide everything, and
their ±1 % spread is larger than the signal. So the optional 4th argument draws **one level's** cloud
as a grey log-density (hexbin) behind the medians, with the y-axis kept on the signal:

```bash
python scripts/lolo34/stars_ratio_focal_plane.py s3-nexus/01024/lolo34_pedref_no60 \
    notes/figures/lolo34_summary/no60/crnl_per_sca_star.csv notes/figures/lolo34_summary/writeup/stars_ratio_focal_plane_cloud3000.png 3000
```

![stars ratio focal plane with LED 3000 cloud](figures/lolo34_summary/writeup/stars_ratio_focal_plane_cloud3000.png)

At LED 3000 single stars spread by ±0.2–0.3 % (the 300 DN/s pedestal is a big denominator). Most stars are
faint (10–100 DN/s). The bright end, where the CRNL shows, has only a few stars per bin, which is why
its medians have the largest errors.

```bash
python scripts/lolo34/stars_ratio.py s3-nexus/01024/lolo34_pedref_no60/0102406034001002001_f106_p*/sca_*   # login node, reads CSVs
```

To draw the joint model, `roman-lolo run` now also writes **`model_joint_sum`** (the joint fit's
per-star model, from the same `_block_model` the fit uses) and **`kept_joint`** to `stars.csv`. It
could not be rebuilt from the old columns, which have no per-pixel rates, and a linear rescaling of
the per-level model fails where a level's α ≈ 1. The reference run was redone to fill them (job 53386,
report 53387). The fits are seeded and came out identical (SCA 2 p1 joint α 0.9981891 before and
after).

An earlier version, `stars_absolute.png` (y = (Δ − kΣP)/F_off, the flux change in % of the star),
is also in each folder. Its scatter is too large to read: the 300 DN/s pedestal noise is divided by
the star's own flux.

### Individual cutouts and the median stacked star (pending)

What to expect: SCA 17's α − 1 ≈ +0.003 predicts a faint star on 300 DN/s to change by
((P + sky)/sky)^(α−1) − 1 ≈ +2 % of its flux. The lamp shot noise is ~2.5 DN/s per pixel at LED 3000,
so a single faint star's +2 % is buried. A bright star's cutout is clean, but its change is small.
Stacking is needed. `scripts/lolo34/star_cutouts_crnl.py` (one SCA, all 3 pointings, LED 300 and
3000; R = N − O_other − kP of the run, one global shift per exposure removed through the ePSF; model
from `delta_model` at that SCA's joint α) makes:

1. `star_cutouts_crnl_scaNN.png`: (1) 48 individual cutouts, R/σ, faint to bright, with their aperture
   ΣR/F and the model's value; (2) median stacks in 6 flux bins, data / model / data − model; (3)
   aperture flux change vs flux, every star, binned medians, model and α = 1, with the lamp-off null.
2. `median_stack_star_scaNN.png` + `.npz`: the median stacked star of the fainter half, big panels
   (data, model, data − model, lamp-off null), and radial profiles of data vs model, overall and by
   flux quartile.

```bash
sbatch --array=17,10,2 scripts/lolo34/star_cutouts_crnl.sbatch   # job 53189; mem-med, 2 CPUs, 24 GB, ≤ 1 h
# output: notes/figures/lolo34_summary/cutouts/
```

Not run yet: job 53189 is queued behind the skip-0 L1 array, which fills `mem-med`.

## 12. Index: run folders, code changes, pending

### LOLO runs (all `s3-nexus/01024/`, sets `0102406034001002001_f106_p{1,2,3}`)

| folder | L2 | pedestal | levels | extra outputs |
|---|---|---|---|---|
| `lolo34` | archive (romancal 1.0.3) | degree-4 polynomial (tool default) | 60–3000 | `stacks/`, `stacks_kP/`, `pedestal_ref/`, `pedestal_abs/` |
| `lolo34_pedref` | archive | 3-dither cells (`lolo34/pedestal_ref`) | 60–3000 | `superpixel/`, `stacks_kP/` |
| **`lolo34_pedref_no60`** (reference) | archive | 3-dither cells | 300–3000 | `superpixel/`, `stacks_kP/`, `stars_ratio.png` |
| `lolo34_skip2` | rerun, first 2 resultants dropped (1.2.0) | 3-dither, rebuilt from that L2 | 300–3000 | `pedestal_ref/`, `superpixel/`, `stacks_kP/` |
| `lolo34_skip0` | rerun, all resultants (1.2.0), control | 3-dither, rebuilt | 300–3000 | running |

### Changes to `roman_lolo_fit.py` (uncommitted)

- `--pedestal-shape-file PATH` (`{sca}` = 2-digit SCA; `Params.pedestal_shape_file`): each level's
  pedestal = amplitude × shape, no polynomial. It uses the file's `LEVEL_SHAPES` for the matching
  LED counts when present (needed on SCAs 9 and 18), else `SHAPE`. New helper `_cells_to_full`.
- `level_blocks`: pixel blocks also carry `sy`, `sx` (positions; for the superpixel fits).
- `stars.csv`: new columns `model_joint_sum`, `kept_joint` (joint fit per star).
- `tests/test_roman_lolo_sets.py` still passes (4 tests). The docs pages (`docs/reference/` and the
  module-notes section) are not updated yet.

### Scripts (`scripts/lolo34/`)

| script | what |
|---|---|
| `aggregate.py` | 54 fit.json → α tables and §2 figures |
| `stacks.py` (+ `.sbatch`), `plot_stacks.py` | the four centring methods; `--run-dir` = subtract that run's k·P |
| `cluster.py`, `dither_pedestal.py` | Abell cluster residuals; polynomial vs cell vs 3-dither pedestal |
| `catalog_lolo.py` | catalog-level LOLO from roman-phot `point_sources.csv` |
| `export_pedestal.py` | pass 1: 3-dither lamp shape per SCA → `pedestal_ref/` |
| `sca_response.py` | cross-dither star response, un-normalized pedestal / `ILLUM` → `pedestal_abs/` |
| `compare_pedestal_runs.py` | old vs new pedestal run |
| `superpixel.py` | tool's estimator per 4×4 superpixel |
| `maps_story.py` | focal-plane CRNL maps + 6-panel story figure |
| `stars_absolute.py`, `stars_ratio.py` | per-star plots without the model normalisation |
| `stars_ratio_focal_plane.py` | the ratio plot for all 18 SCAs × 3 pointings in one figure |
| `star_cutouts_crnl.py` | cutouts + median stacked star |

### Pending

1. **skip-0 control** (L1 job 53149, 98 / 684 done when written; LOLO chain 53150–53155), then
   skip-2 vs skip-0 per SCA, per level, per superpixel. That is the effect of the first two
   resultants alone. Plus maps and story figure for both.
2. **Star cutouts / median stacked star** (job 53189), SCAs 17, 10, 2.
3. **SCA response**: compare the overlap gain (job 52428) with the cross-dither stars and photom/k,
   and rebuild `ILLUM`.
4. Make the two-pass pedestal workflow a `roman-lolo pedestal` subcommand, and document
   `--pedestal-shape-file` and the new `stars.csv` columns in `docs/reference/` and module-notes.
5. Fit a per-exposure flux scale common to all SCAs; check the error underestimate (×3).

## Lessons / what to do next

- Stack difference stamps with **one global shift per exposure**, put in through an oversampled
  ePSF; centroids from a lamp-off exposure **independent** of the one subtracted. Don't re-centre
  per star.
- The limiting systematic for CRNL is the **lamp-off reference** (0.5 % flux mismatch). A lamp-off
  taken between every lamp level, or a flux-scale term per exposure fitted to the bright stars,
  is the obvious next step.
- The pedestal map (poly deg 4) fails under large masked regions and at ±0.1 % at high LED. A
  local pedestal (annulus) for extended sources, or a pedestal with a smoother/lower-order shape
  plus a large-scale lamp template, is needed before galaxy pixels can be used.
- Build the pedestal from all three dithers (64-px cells, per level), not a degree-4
  polynomial of one pointing (§5, §8): unit-to-unit CRNL scatter 2.5 → 1.45 % per 4.4 dex. This
  should become a two-pass roman-lolo workflow (`pedestal` subcommand → `run
  --pedestal-shape-file`).
- Use aperture, not PSF, fluxes for catalog LOLO; roman-phot PSF fluxes are biased by 2–4 % at
  309 DN/s background (§6).
- Fit a per-exposure flux scale shared by all SCAs (0.16 % rms, real); the per-SCA rest is noise,
  and roman-lolo's CRNL errors are ~3× too small (pointings agree only at χ² ≈ 10).
- To *see* the star CRNL, divide by the no-CRNL prediction (k·ΣP), not by the fitted model or the
  star's flux (§11).
- `sbatch --export=ALL,VAR=a,b,c` splits on the commas: set variables in the shell, then
  `--export=ALL` (§10).
- The inventory of `s3-nexus/01024/lolo34` also holds pass 27: always pass `--sets` with
  `--slurm-array` (§8).
- Open: the faint-star 1–2 % aperture deficit at LED 300–1200. Test by repeating star mode with a
  local-annulus pedestal instead of the global map.
