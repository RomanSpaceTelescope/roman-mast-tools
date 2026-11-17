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

Multiplying the whole image by k/S therefore puts SCA-shaped steps into the sky. Where there is
bright smooth emission (the galaxy's halo), the step is (k − 1) × the emission, so it changes with
brightness. A constant offset per input (`--sky overlap`) cannot fix that. `--sky match` removes the
offsets but also removes the galaxy.

## What was built

A new `roman-mosaic` option, `--sky-separate` (off by default), with `--sky-mesh PX` (default 64).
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

All 59 repo tests pass with `.venv-scratch` (pytest added to that env).

## Real-data check: 1060 F158 on NGC 1316

RESULTS_PLACEHOLDER
