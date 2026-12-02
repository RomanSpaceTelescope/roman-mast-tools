# LOLO pixel mode: PSF width and the core/wing split (2026-11-22)

Written for: the CRNL / LOLO team. Follows [lolo_recenter_2026-11-21.md](lolo_recenter_2026-11-21.md),
which found that re-centring does not fix pixel mode and called for a *symmetric* explanation.

## The question

Pixel-mode CRNL disagrees with star mode (per level, and −10 … −12 % on SCA 4/12 at LED 1200 in pass 27).
Shifts are ruled out. Candidates: (a) a PSF **width** change between lamp-off and lamp-on, (b) something
that depends on where a pixel sits in a star (pedestal under sources, faint-pixel selection).

## 1. Synthetic calibration (login node, `_scratch/width/synth_width.py`)

Noiseless 768² image, 1200 pixel-integrated Gaussian stars (σ = 0.55 px, FWHM ≈ 1.3 px), sky 1, pedestal
60 DN/s, fitted with roman-lolo's own `fit_lolo` (pixel block = every pixel with S ≥ 1, SNR ≥ 10; star
block = r = 3 px apertures), exactly like `level_blocks`.

| injected (no true CRNL unless stated) | pixel CRNL (% / 4.4 dex) | star CRNL |
|---|---|---|
| width +1·10⁻³ | **+1.96** | −0.00 |
| width +3·10⁻³ / −3·10⁻³ | +5.97 / −5.69 | ±0.01 |
| width +1·10⁻² | +21.0 | −0.04 |
| shift 3 / 10 mpx | −0.01 / +0.08 | 0.00 |
| true CRNL +2 % | +2.00 | +2.00 |

- Pixel mode is a **sensitive width meter** (≈ 2 % per 10⁻³) and almost blind to shifts (confirms the
  re-centring null). Star mode is blind to both.
- The tool's width estimators are mis-scaled on this undersampled PSF: true s = 3·10⁻³ reads
  **5.9·10⁻⁴** in the per-star decomposition (`size_change`, gradients of a pixelated stamp, ×0.2) and
  4.7·10⁻³ in star moments (`width_change`, ×1.56). True CRNL ±2 % leaks only ±7·10⁻⁵ into them.
- Measured width vs (pixel − star) on real data (`scripts/lolo34/width_vs_pixel.py`,
  [figure](figures/lolo_width/pixel_minus_star_vs_width.png)): r = +0.58 in pass 34 but −0.34 in pass 27,
  and far below the predicted slope. So the measured "widths" don't explain pixel mode.

## 2. Core/wing split of the pixel fit (SLURM)

A count-rate non-linearity depends only on S, so it gives the same α whatever the pixel's place in the star.
A PSF change does not. Split the pixel block by distance to the nearest local maximum of the lamp-off
image (3×3 max, > 3 × median err): **peak** (0), **ring1** (< 1.5 px), **outer** (≥ 1.5 px), and fit
each class alone (own k). Synthetic signatures: width +10⁻³ → −10.4 / +2.2 / +4.5; CRNL +2 % → 2 / 2 / 2.

```mermaid
flowchart LR
  A[roman-lolo run, unchanged argv] --> B[level_blocks wrapped<br/>scripts/lolo34/core_wing_split.py]
  B --> C[pixel block S, D, P, sig, positions]
  C --> D[class = distance to nearest<br/>lamp-off local max]
  D --> E[fit_lolo per class:<br/>all / peak / ring1 / outer]
  E --> F[core_wing/&lt;set&gt;_sca&lt;NN&gt;.jsonl]
  F --> G[plot_core_wing.py<br/>vs star mode]
```

Commands (repo root, `source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"`, `R=s3-nexus/01024`).
`scripts/lolo34/core_wing_split.sbatch`: partition `cpun-2xlg`, 8 CPUs, 28 GB, 4 h. Inventories were copied
from `lolo27_hybrid` and `lolo34_pedref_no60`.

```bash
sbatch --array=0-17 scripts/lolo34/core_wing_split.sbatch --inventory $R/lolo27_corewing/lolo_files.csv \
  --out-dir $R/lolo27_corewing --sets 0102405027001012001_f106 --counts 300,600,1200 --image data \
  --pedestal-shape-file "$R/lolo27_hybrid/pedestal_ref/lamp_shape_F106_LED3_sca{sca}.fits" --no-plots --slurm-array  # 57014
sbatch --array=0-53 scripts/lolo34/core_wing_split.sbatch --inventory $R/lolo34_corewing/lolo_files.csv \
  --out-dir $R/lolo34_corewing --sets 0102406034001002001_f106_p1,0102406034001002001_f106_p2,0102406034001002001_f106_p3 \
  --counts 300,600,1200,3000 --image data \
  --pedestal-shape-file "$R/lolo34/pedestal_ref/lamp_shape_F106_LED3_sca{sca}.fits" --no-plots --slurm-array      # 57015
python scripts/lolo34/plot_core_wing.py notes/figures/lolo_width $R/lolo27_corewing:p27 $R/lolo34_corewing:p34  # login
```

All 72 units ran (the "ModuleNotFoundError: conda" in the logs is `~/env.sh` noise).
The "all" column reproduces the reference pixel CRNL exactly (e.g. p27 +1.59 / +3.11 / −0.37).

### Money plot

![core/wing split](figures/lolo_width/core_wing_split.png)

Medians over SCAs (% / 4.4 dex). Pixels per class (median per unit): p27 17k / 81k / 300k, p34 3k / 12k / 41k;
median S ≈ 2–4 DN/s in all three classes.

| run, LED counts | all | peak | ring1 | outer | star |
|---|---|---|---|---|---|
| p27 300 | +1.59 | +1.38 | +3.22 | +1.22 | +0.44 |
| p27 600 | +3.11 | −2.49 | +4.11 | +3.56 | +1.12 |
| p27 1200 | −0.37 | −3.44 | +0.53 | −0.35 | +0.16 |
| p34 300 | −3.89 | −1.23 | −1.46 | −4.58 | −2.70 |
| p34 600 | −1.32 | +0.74 | +0.87 | −1.68 | −1.16 |
| p34 1200 | +2.56 | −2.27 | +4.38 | +2.58 | +0.34 |
| p34 3000 | +2.86 | **−8.73** | +5.36 | +3.27 | +0.36 |
| p27 SCA 12 / 4, LED 1200 | −11.8 / −10.1 | −5.7 / −5.7 | −2.7 / +1.0 | **−14.9 / −15.4** | −1.1 / −0.7 |

## What it means

1. **Pixel mode is not a pure non-linearity.** The classes disagree by up to 14 %; a true CRNL would
   make them equal.
2. **There is a real PSF change** at the bright levels: peak pixels drop, ring1 rises (p34 3000:
   −8.7 vs +5.4), growing with lamp level in pass 34. That is the width signature, ≈ +0.5 … +1·10⁻³ in
   width. The decomposition (×0.2) and moments couldn't see it reliably.
3. **But the full pixel fit follows the outer pixels**, not the peaks: r(outer − star, all − star) =
   **0.98** (p27) and **0.97** (p34); for peak − star only 0.23 / −0.36. Outer pixels are ~75 % of the
   pixels. The SCA 4/12 outliers are entirely outer pixels (−15 %).
4. Outer pixels have S of a few DN/s, close to the sky. There, a small additive error in Δ near sources
   (a pedestal map that is not right under stars; the decomposition's `local_offset` ≈ −0.02 DN/s) acts on
   the low-S end of the fit and fakes α. A wing that changes shape (not a Gaussian scale change) is also
   possible. Ring1 > outer in the data, while the synthetic width gives outer > ring1, so the outer excess
   is not the same Gaussian width.
5. Removing a Gaussian width term (3 classes = s·W + c) helps pass 34 (r with star 0.70 → 0.74, rms 2.8 → 2.1)
   but not pass 27 (0.68 → 0.54) ([figure](figures/lolo_width/pixel_vs_star_width_removed.png)). Not a fix.

**Conclusion:** star mode stays the reference. Pixel mode mixes CRNL with (i) a small PSF width change at
high lamp levels (core pixels) and (ii) a larger, SCA-dependent bias in faint outer-wing pixels, which
drives the pixel − star differences and the SCA 4/12 outliers.

## Possible next steps

- Outer pixels: add a local-offset term per source (like the decomposition's `c`), or fit pixel mode only
  above S ≈ 10 × sky, and see if the outer bias goes away. Map outer-class residuals on SCA 4/12.
- Width: build the width template from the ePSF (oversampled, exact derivatives) instead of `np.gradient`
  of pixel stamps, so `size_change` reads the true width.
- Split classes by S bins as well, to separate "outer" from "faint".
