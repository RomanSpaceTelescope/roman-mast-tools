# Mosaics: calibrate the background and the sources apart (`--sky-separate`, issue #227, 2026-11-17)

**Problem (issue #227):** mosaics of fields with both bright extended light and faint sky (1060, NGC 1316 =
Fornax A) are not smooth, even with the L-flat and zero-point corrections in `calib/`. The ask: flatten the
dark areas without taking flux from the bright regions, possibly by treating background and sources apart.

**Starting point:** notes/lflat_mosaic_artifacts_2026-11-17.md. Two findings there drive this work:

1. The per-SCA flux-scale factor k[filter, SCA] (0.80–1.19) and the star L-flat 1/S are **point-source**
   corrections. The L2 sky is already flat to a few % without them: on 1006 F213 the SCA-to-SCA sky rms
   is 2.8 % as calibrated and 9.6 % after × k; corr(sky pattern, k) is between −0.22 and +0.14.
   If k were a real response error for all light, the raw sky would vary like 1/k (±10–20 %). It doesn't.
2. On top of that there are **additive** per-SCA sky pedestals (±0.01–0.07 MJy/sr). A multiplicative
   correction cannot remove them.

**The hypothesis tested here:** multiplying the whole image by k/S puts SCA-shaped steps into the sky. Where there is
bright smooth emission (the galaxy's halo), the step is (k − 1) × the emission, so it changes with
brightness. A constant offset per input (`--sky overlap`) cannot fix that. `--sky match` removes the
offsets but also removes the galaxy.

## What was built

A new `roman-mosaic` option, `--sky-separate [level|sca]` (off by default), with `--sky-mesh PX`
(default 64). `level` (the default when the flag is given) is described below. `sca` gives the
background its SCA's own k, so only the L-flat is kept off the background.
Each input SCA is split, on its own detector grid and before resampling, into:

- **B**, a smooth, source-masked background: light smoother than ~64 px (7″). This is sky and smooth
  galaxy light.
- **I − B**, everything else: stars, compact galaxies, globular clusters, knots, structure finer than the mesh.

Then

```
out = PHOTMJSR × [ k̄ × B  +  k[filter, SCA] × (1/S) × (I − B) ]
```

- k̄ is the filter's geometric-mean k: a throughput error that applies to all light. Using it keeps the
  absolute surface-brightness scale, and it is the same on every SCA, so it can't make steps.
- Star fluxes are unchanged, because every star is in I − B with its full correction.
- Additive pedestals are still there. `--sky overlap` (one offset per input, from the overlaps) removes
  them. Before, the offsets also had to absorb sky × (k − 1); now they only see real pedestals.

```mermaid
flowchart TD
  L2[L2 SCA, DN/s] --> P[edge trim, feather]
  P --> BG[smooth_background on detector grid]
  BG --> B[B: smooth, source-masked]
  BG --> R[I - B: stars, knots, fine structure]
  B --> KB["× PHOTMJSR × k̄ (filter mean)"]
  R --> KS["× PHOTMJSR × k[filter, SCA] × 1/S (L-flat)"]
  KB --> SUM[sum = corrected input]
  KS --> SUM
  SUM --> RS[register + resample onto the mosaic grid]
  RS --> OV{--sky overlap?}
  OV -- yes --> SOLVE[one offset per input from the overlaps<br/>= additive pedestal]
  OV -- no --> W[write products]
  SOLVE --> W
```

How the background is found (`smooth_background`, ~2 s and 0.5 GB per 4088² SCA):

```mermaid
flowchart LR
  A[box medians, 64x64 px] --> B0[B0: 3x3 median filter, bilinear]
  B0 --> D["detect: 3x3 mean of (I - B0) > 3σ<br/>σ measured on the filtered image per box"]
  D --> G[grow the mask 2 px]
  G --> X["blobs > 4 boxes = extended emission:<br/>not masked"]
  X --> M2[box medians of unmasked px<br/>mostly-masked boxes: pass-1 median]
  M2 --> F[3x3 median filter, bilinear,<br/>linear extrapolation to the edges] --> B[B]
```

Why each step:

| Step | Why |
|---|---|
| 3×3 mean before thresholding | Without it, single noisy pixels gave a speckled mask (30 % of pixels). |
| σ measured on the filtered image | L2 pixel noise is correlated, so the 3×3 mean's noise is not σ/3. Assuming σ/3 masked 47 % of pixels. |
| Big blobs not masked | A bright, smooth galaxy core rises above the first-pass B0 (the median filter sits low at a maximum). Masked, its boxes were filled from fainter neighbours, and B came out 0.27 too low on a synthetic halo of peak 2.0. |
| Linear extrapolation at the SCA edge | With clamping, B stayed flat over the last half box (32 px), which is wrong on a gradient. |

The flat (1/S) is no longer applied while streaming. `_prepare` applies it, cropped to the input's
detector origin, and only to I − B.

Outputs: the FITS header keyword `MOSSKSEP` holds the mesh size (0 = off). New `mosaic_inputs.csv` columns:
`bkg_median`, `bkg_k`, `src_frac`, `bkg_boxes_filled`, `src_flat`. A split-run merge refuses parts made
with a different `--sky-separate` setting.

## Tests

`tests/test_roman_mosaic_sky_separate.py` uses synthetic SCAs (512² px, 60 stars, noise 0.01). It checks:

- B follows a sky ramp to < 0.01 and ignores stars.
- A smooth halo of peak 2.0 and σ 180 px goes into B. The core is kept as "extended" and the median
  residual at the core is < 3 %.
- Two SCAs with k = 0.8 and 1.2 see the same sky. Without the split their sky differs by 1.5×. With it,
  both get 0.5 × k̄ to 1 %, and the star fluxes still carry each SCA's own k (to 1–2 %, same as without the split).
- An L-flat with +10 % on half the SCA changes star fluxes by 10 % but leaves the sky alone.
- Masked corners get filled, and the flat is cropped by the input's origin.

There is also a test for `--sky-separate sca`: the background keeps its SCA's k, and the L-flat goes on the sources only. All 60 repo tests pass with `.venv-scratch` (pytest added to that env).

## Real-data check: 1060 F158 on NGC 1316

**Bottom line: on 1060 the split does not help, and the premise behind it does not hold here.** Per-SCA k
and the L-flat correct the smooth light (sky and the NGC 1316 halo) as well as they correct stars. What
removes galaxy flux and draws SCA rectangles is `--sky match`, the default. `--sky overlap` (already in
the code) keeps the galaxy and leaves the dark sky as smooth as the noise allows. `--sky-separate` stays
in as an opt-in option for testing other fields and filters. See the PR questions.

![](figures/mosaic_sky_separate_summary_2026-11-17.jpg)

(a) With the split, the per-input offsets that the overlap solve needs track exactly the sky step k would
have removed (r = 0.83 F158, 0.97 F213). The data put k back. (b) Disagreement between overlapping SCAs
after the offset solve, for each way of calibrating; lower is smoother. (c) NGC 1316's radial profile
relative to `--sky keep`: `--sky match` loses 15–80 % beyond 1′; `--sky overlap` keeps it to ≤ 1.4 %; the
split makes the galaxy 3 % (F158) to 6–7 % (F213) brighter, because it gets k̄ instead of the k of the SCAs it lands on.

### What was run

No SLURM on this machine (7.8 GB RAM, 10 cores). Everything ran on the login shell, one job at a time,
from local copies of the L2 files. Env: `/workspace/roman_mast_tools/.venv-scratch` with
`PYTHONPATH=<worktree>` (pytest added to that env). Scripts are in `~/claude-issue-runs/issue-227/scripts/` (not committed).

```mermaid
flowchart LR
  L[roman-mosaic --list, program 1060] --> S["which_scas.py: SCAs of 9 F158 exposures<br/>(odd numbers = one per pointing)<br/>landing on a 14' box at NGC 1316"]
  S --> D[roman-asdf: 69 F158 + 69 F213 cal files, 15 GB each]
  D --> R["roman-mosaic --l2-dir, 8 configurations F158, 3 F213<br/>~5 min each"]
  R --> A[analyse.py / steps64.py / summary.py / money.py]
```

```bash
# 1. the files (once per filter; SCA lists from which_scas.py)
MAST_API_TOKEN=$(cat ~/.mast_token) roman-asdf --program 1060 --filter F158 --exposure 1 --scas 1,2,10,11,13,14 \
    --output-root l2cache --workers 4          # ... and so on for exposures 3, 5, ..., 17
# 2. the mosaics: common part
C="--l2-dir l2cache --program 1060 --filter F158 --exposures 1,3,5,7,9,11,13,15,17 --near 50.674 -37.208 --radius 7 \
   --no-clean --no-hips --tiles none --workers 2 --no-png"
roman-mosaic $C --out-dir runs/A_keep --sky keep                               # as the 1060 mosaics
roman-mosaic $C --out-dir runs/B_overlap_plane --sky overlap --sky-anchor plane  # note's recommendation
roman-mosaic $C --out-dir runs/C_sep_overlap --sky-separate --sky overlap        # NEW
roman-mosaic $C --out-dir runs/D_sep_overlap_plane --sky-separate --sky overlap --sky-anchor plane
roman-mosaic $C --out-dir runs/E_match --sky match                              # the default
roman-mosaic $C --out-dir runs/F_overlapgain_sca --sky overlap-gain --sky-gain-per sca
roman-mosaic $C --out-dir runs/G_sepsca_overlap --sky-separate sca --sky overlap   # only the L-flat kept off the sky
roman-mosaic $C --out-dir runs/H_noflat_overlap --no-flat-correction --sky overlap
# F213: same with --filter F213: --sky overlap; --sky-separate --sky overlap; --sky overlap-gain --sky-gain-per sca
```

The grid is 7639 × 7638 px (0.11″). 69 input SCAs and 615 overlapping pairs per run. Run A (`--sky keep`)
was killed by the OOM killer while drawing its 7639 × 9324 PNG, after its FITS was written. The other runs
used `--no-png`.

### Numbers

Overlap statistics come from the `sky overlap:` log line. The pair σ is the MAD of differences between
overlapping input SCAs, before and after the per-input offsets are solved. "After" is what an offset
can't fix: the smaller it is, the more consistent the inputs.

| Filter | Calibration of the smooth light | pair σ before → after (mMJy/sr) | offsets rms | notes |
|---|---|---|---|---|
| F158 | k[SCA] and L-flat on everything (current) | 6.8 → **1.6** | 3.7 | with `--sky-anchor plane` |
| F158 | + one sky gain per SCA (`overlap-gain --sky-gain-per sca`) | 5.0 → 1.7 | 5.0 | gains rms 1.8 %, corr with k 0.08 |
| F158 | **split**: k̄ and no L-flat on the background | 14.4 → 2.8 | 20.1 | offsets track (k/k̄ − 1)·B, r = 0.83, slope 1.35 |
| F158 | split `sca`: k[SCA] but no L-flat on the background | 7.0 → 1.8 | 10.7 | same as no L-flat at all |
| F158 | no L-flat at all | 7.0 → 1.8 | 10.8 | |
| F213 | k[SCA] and L-flat on everything (current) | 28.5 → 4.8 | 30.7 | |
| F213 | + one sky gain per SCA | 23.2 → 4.7 | 20.3 | gains rms 3.3 %, slope vs log k +0.17 (k wrong for sky would give −1) |
| F213 | **split** | 42.9 → **4.0** | 90.9 | offsets track (k/k̄ − 1)·B, r = 0.97 |

Mosaic-level checks (`analyse.py`, `steps64.py`). Dark = the faintest half of the box; high-pass = 64-px
block medians minus a 576-px median filter. Stars: 198 (F158) / 158 (F213) bright isolated stars,
5-px aperture minus an 8–12-px annulus, compared between runs.

| Run | high-pass rms, dark half (mMJy/sr) | galaxy / keep, r < 1′, 1–3′, 3–5′ | star flux ratio (median, rMAD) |
|---|---|---|---|
| F158 `--sky keep` | 2.05 | 1, 1, 1 | 1.0000 |
| F158 `--sky overlap --sky-anchor plane` | 1.99 | 1.000, 1.001, 1.014 | reference |
| F158 `--sky-separate --sky overlap` | 2.05 | 1.032, 1.031, 1.106 | 1.0000, 1e-4 |
| F158 `--sky-separate --sky overlap --sky-anchor plane` | 2.03 | 1.032, 1.031, 1.044 | 1.0000, 1e-4 |
| F158 `--sky match` (default) | **4.19** | 0.98, **0.86, 0.73** | 1.0000, 4e-4 |
| F213 `--sky overlap` | 2.29 | reference | reference |
| F213 `--sky-separate --sky overlap` | 2.30 | 1.059, 1.068, 1.096 | 1.0000, 2e-4 |
| F213 `--sky overlap-gain --sky-gain-per sca` | 2.29 | 1.007, 1.004, 0.983 | 1.0037, **0.017** |

![](figures/mosaic_sky_separate_f158_runs_2026-11-17.jpg)

F158 runs. Top: 16-px block medians. Middle: high-pass, ±0.027 MJy/sr. Bottom: galaxy profile relative
to `--sky keep`, and star fluxes. Only `--sky match` shows SCA rectangles and loses the halo.

![](figures/mosaic_sky_separate_f158_steps64_2026-11-17.jpg)

A tighter stretch, ±0.008 MJy/sr (2.7 % of the 0.29 MJy/sr sky), on 64-px blocks. `keep`, `overlap` and the
split look the same. With 9 overlapping pointings, per-input offsets of ~0.004 MJy/sr average down below
the noise.

![](figures/mosaic_sky_separate_f213_steps64_2026-11-17.jpg)

F213, same stretch: no difference between the three runs.

![](figures/mosaic_sky_separate_sca_split_2026-11-17.jpg)

One input SCA (exposure 1, SCA 1) as split by `smooth_background`. The NGC 1316 halo goes to B; stars,
globular clusters and background galaxies go to I − B. 22.6 % of the pixels are masked as sources. That
is high, but it is a deep field full of faint sources, and the mask only keeps them out of the box medians.

### What it means

1. **The premise of the split does not hold on 1060.** If k were a point-source-only correction, the
   overlaps would prefer the background without k. They prefer it with k: the offsets they need with the
   split are the k step (r = 0.83 / 0.97), and the per-SCA gains fitted after k are small and don't
   undo it (F213 slope +0.17, not −1). The 1006 note's per-SCA `bkg_level` test pointed the other way.
   Why they disagree is not known. That test compares roman-phot's background level per SCA within
   one exposure, which assumes the 18 SCAs see the same sky. The overlap test compares the same patch
   of sky seen by two SCAs, which needs no such assumption. Another field and filter could still
   behave differently.
2. **The L-flat helps the sky too, a little** (F158 after σ 1.6 with it vs 1.8 without, offsets 3.7 vs 10.8).
3. **F213 is the only case where the split looks better** after the solve (4.0 vs 4.8 mMJy/sr), but the
   images and dark-sky rms are the same (2.29 vs 2.30). The gain fit doesn't support it either.
4. **What does take flux from the bright regions:** `--sky match` (default), −14 % at 1–3′ and −27 % at
   3–5′, plus SCA rectangles (dark high-pass rms 2× the others). Notes/mosaic_background_patches.md
   shows that `--selfcal` can also carve extended light, when the dithers are smaller than the galaxy.
5. **What flattens the dark areas and keeps the galaxy:** `--sky overlap`. The anchor plane changed the
   galaxy by ≤ 1.4 % inside 5′. In this 9-pointing stack, `--sky keep` was nearly as smooth.
6. **`overlap-gain` moves star fluxes:** 1.7 % rMAD in F213, because the gains are applied to stars too.
   That is a "stars treated differently" problem worth fixing only if real per-SCA sky gains are ever
   found. Here they are within noise.

### Limits of this test

- One field and two filters. A 14′ box with one exposure per pointing, not the full 18-exposure, 18-SCA
  mosaics where the issue saw ±3 % steps. Their outer parts have less overlap, so offsets average down less.
- The original note's figures and scratch maps are not on this machine, so its steps could not be compared directly.
