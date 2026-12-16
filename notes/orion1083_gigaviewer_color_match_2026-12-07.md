# 1083 Orion: matching our bin8 colour to the GigaViewer composite (2026-12-07)

**Question.** `s3-nexus/01083/mosaics_clean/orion_hips.zip` is a professional colour HiPS
(GigaViewer 0.18.0, "Orion Nebula – Final Composite", display values, order 0–12, 512-px PNG tiles).
Can a per-filter stretch + RGB mix on our five bin8 mosaics (`filter_{F062,F106,F146,F158,F213}_n24_bin8.fits`, 0.88″/px)
reproduce its colours?

**Answer.** Yes, to ≈ 5/255 per channel (median |Δ|). Our current snapshot colour files are 16/13/9
(`snapshot_mosaic_color.json`) and 17/9/19 (`snapshot_mosaic_color2.json`) off. A smooth sky term per filter would bring it
to 2.3/1.3/1.5, so most of what remains is background (large-scale) differences, not colour.
**Colour file:** `notes/figures/orion1083/orion1083_match_gigaviewer.json` (Pixel Clarity v2, inputs = the bin8 FITS).

## 1. The zip is truncated
`unzip` fails: there is no central directory (the 2.53 GB upload of 12-06 06:28 was cut off). The local file headers still
work, so `bsdtar` (streaming) can read it. Present: orders 0–6, 8, 9 (266 tiles, complete), 11 and 12 (partial). **Missing: order 7 and 10.**
Order 9 (0.81″/px) is close to bin8 (0.88″/px), so it is the one used.

```bash
D=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01083/mosaics_clean/orion_hips_pro; mkdir -p $D; cd $D
bsdtar -xf - --exclude 'orion_hips/orion_composite/Norder1[12]/*' < ~/roman-mast-tools/s3-nexus/01083/mosaics_clean/orion_hips.zip
```
Ask for a re-upload if orders 10–12 are needed (full-resolution comparison).

## 2. Method
```mermaid
flowchart LR
  Z[orion_hips.zip<br>truncated] -->|bsdtar stream| P[pro PNG tiles, order 9]
  B[our bin8 FITS x5<br>MJy/sr] --> Q
  P --> Q[pair_bin8.py<br>HEALPix cell centre -> nearest bin8 px<br>stride 2: 13.8 M pairs]
  Q --> S[score existing snapshot JSONs]
  Q --> F[fit2.py: log stretch + mix<br>+ saturation look, + sky diagnostic]
  F --> R[rescale_fit.py<br>hi -> p99.99, same curve]
  R --> J[to_pixclarity.py -> JSON]
  F --> M[render_bin8.py money plots]
```
Model (same as `roman-hips --color-json` / Pixel Clarity): per filter x = clip((v − lo)/(hi − lo), 0, 1),
y = log10(a x + 1)/log10(a); colour c = clip(Σ M_ck y_k); then the luminance-gated saturation "look" (s, floor).
Soft-L1 least squares on 300 000 random pairs (scripts from `scripts/hips_match/`, see
notes/hips_color_match_1060_1061_2026-12-05.md §2).

Commands (repo root, `source ~/env.sh`):
```bash
sbatch scripts/orion1083/run_pair_fit.sbatch          # job 80045, cpu-lg, 8 CPU, 48 GB: pair + 3 fits (~25 min)
ZOOM="2625 4625 2640 4640" sbatch --export=ALL scripts/orion1083/render.sbatch   # job 80061, cpu-lg, 4 CPU, 24 GB
python -I scripts/orion1083/rescale_fit.py notes/figures/orion1083/fitsat.json notes/figures/orion1083/pair_o9.npz notes/figures/orion1083/fitsat_r.json
python -I scripts/hips_match/to_pixclarity.py notes/figures/orion1083/fitsat_r.json notes/figures/orion1083/orion1083_match_gigaviewer.json
# then input file names set to filter_<F>_n24_bin8.fits (inline snippet in the session; see JSON)
```

## 3. Results (median |ours − pro|, 8-bit, R/G/B; 13.8 M pixels)
| transform | R | G | B |
|---|---|---|---|
| `snapshot_mosaic_color.json` (current) | 16 | 13 | 9 |
| `snapshot_mosaic_color2.json` (current) | 17 | 9 | 19 |
| log stretch + mix (`fit.json`) | 6.1 | 5.1 | 5.1 |
| + saturation look (`fitsat.json`, s = 5 at bound) | 5.2 | 5.3 | 4.6 |
| + quadratic sky per filter (diagnostic only) | 2.3 | 1.3 | 1.5 |
| final JSON (rendered by roman_pixclarity) | 5 | 5 | 5 |

Fitted transform (after rescaling, MJy/sr):

| filter | lo | hi | a | mix R | mix G | mix B |
|---|---|---|---|---|---|---|
| F062 | 0.184 | 3.46 | 611 | 0.13 | 0.17 | 0.31 |
| F106 | 0.236 | 2.75 | 960 | 0.05 | 0.09 | 0.00 |
| F146 | 0.320 | 274 | 627 | 0.00 | 0.42 | 0.51 |
| F158 | 0.313 | 1.92 | 26 | 0.21 | 0.12 | 0.10 |
| F213 | 0.861 | 242 | 330 | 0.54 | 0.12 | 0.00 |
look: saturation 5.0, floor 0.

What the fit says about GigaViewer's rendering:
- **Very strong compression of bright nebula.** F146/F213 want an almost unbounded log (the raw fit put `hi` at 4.5e4 and 2e3 MJy/sr),
  so the core is not clipped. That is why our snapshot JSONs blow out the Trapezium (pink-white) while the pro core keeps structure.
- **Blue = F062 + F146, red = F213 + F158, green = mostly F146.** Close to a chromatic order, but F146 feeds blue strongly
  (the blue cast of M42 in the pro image).
- **High saturation** (look s hits the bound 5): the pro image is much more saturated than our files.
- Sky terms up to 0.13 MJy/sr per 0.5° (F213) give the remaining factor 2–4: background gradients again, as for 1060/1061.

Trap: with `hi` ≫ data, Pixel Clarity's 1024-point curve can't resolve the sky (x ≈ 1e-6): the raw JSON gave 11/8/7.
The curve only depends on a/(hi − lo), so `rescale_fit.py` sets hi = 99.99th percentile, a' = a(hi' − lo)/(hi − lo), mix × log10(a')/log10(a):
exact below hi', and the JSON then reproduces the fit (5/5/5).

## 4. Money plots
![full field](figures/orion1083/render_full.png)
Pro | `snapshot_mosaic_color2.json` | fitted | difference (128 + 2Δ). The difference is flat except for smooth sky patches and stars.

![Trapezium zoom, bin8 native](figures/orion1083/render_zoom.png)
Core zoom (2000×2000 bin8 px): fit 4/3/3 vs snapshot 29/11/17. The residual still shows the pro image's **local (multi-scale) contrast**
in the ionisation front and dark lanes (and sharper, more coloured stars, ring-shaped residuals): a global curve can't do that.

## 5. Next
- Use `orion1083_match_gigaviewer.json` in `roman-color`/`roman-hips --color-json` or Pixel Clarity for 1083.
- If closer is wanted: a smooth sky subtraction per filter (display) and an unsharp-mask/HDR step for the core.
- Re-upload of the zip for orders 10–12.

## 6. Sharper features and contrast like the pro image (2026-12-07, second pass)

**Short answer.** GigaViewer roughly **doubles luminance contrast on every scale below ~1′** and leaves larger scales alone.
On our image that is one unsharp mask on the display luminance, **σ = 25 bin8 px (22″, ≈ 200 native px), amount 1.0**.
Before it, fill the one-pixel holes in our saturated star cores (they render as dark dots). With both, ours has the
pro image's fine-scale contrast (ratio 1.02, was 0.55) and the pixel residual goes down, not up (full zoom 4/3/3 → 3.9/2.6/2.7).

```mermaid
flowchart LR
  B[bin8 x5] --> H[core fill<br>grey reconstruction,<br>only f > 500 MJy/sr and f > 2v]
  H --> C[log stretch + mix + look<br>V0]
  C --> L[display luminance L]
  L --> U["L' = L + 1.0·(L − G_25 L)"]
  U --> R["RGB' = RGB + (L' − L)"]
```

### What was tried (scores on the Trapezium zoom, 2000×2000 bin8 px; HF = rms of L − G_2 L, ours / pro)
| variant | how it was fit | median \|Δ\| R/G/B | HF ratio |
|---|---|---|---|
| V0 global curve (mix + look refit) | pixels, soft-L1 | 4.0 / 3.0 / 3.3 (zoom) | 0.55 |
| V1 y′ = y + Σ_s β_s (y − G_s y), s = 1…256, shared β | pixels | 4.0 / 2.6 / 3.1 | 0.61 |
| V2 same, β per filter and scale (45 β) | pixels | 4.3 / 2.5 / 2.7 | 0.72 |
| V3 CLAHE on luminance (best: kernel 128, clip 0.01, mix 0.3) | grid search | 5.6 / 3.3 / 4.2 | 0.65 |
| core fill + Fourier filter T(k) (train south half, score north half) | power spectrum | 4.6 / 4.2 / 4.0 (north) | 1.00 |
| **core fill + unsharp σ = 25, amount 1** | power spectrum → 2 params | **3.2 / 3.1 / 3.3** (north) | **1.02** |
| core fill, no sharpening | | 3.3 / 3.1 / 3.6 (north) | 0.56 |

Unsharp-mask scan (north half, median \|Δ\| / HF): σ 25: 3.0–3.5 / 0.89–1.14 for amount 0.7–1.3; σ 50: 3.1–4.2;
σ 100: 3.4–5.8; σ 200: 4.8–9.1. Small σ wins: larger radii over-boost the 1′–4′ structure.

Lessons:
- **Pixel least squares cannot learn sharpening here.** The pro grid (order 9, 0.81″) and ours (0.88″) are matched by nearest pixel, so
  any sharpened edge is slightly misplaced and costs residual. V1/V2 β come out with alternating signs (overlapping layers), and the
  fine-scale contrast only reached 0.61–0.72. Fit the **power spectrum** instead (it ignores sub-pixel shifts).
- **The measured filter is simple** (`spectral_T.png`): T ≈ 2.0 flat from 2 to ~50 px, falling to 1.2 at 500 px and 1.07 at 2000 px.
  That is an unsharp mask with amount ≈ 1, which is easier to use (and gives fewer ringing artefacts) than the Fourier filter itself.
- **CLAHE is the wrong tool:** it equalises brightness locally and moves the colours (worst residual).
- **Star cores:** bin8 saturated stars are a ≈ 4000 MJy/sr plateau with a 126 MJy/sr dip in the middle (θ¹ Ori C at bin8 (3640, 3637)).
  The fill touches 1–26 px per filter in the zoom.
- **The fit wants more saturation:** with the mix free, saturation goes to the bound (8).

What is still different (by eye, `usm_moneyplot.png`):
- the pro core is white where ours stays pink (F146/F213 colour at the very top of the curve);
- the pro stars are bigger and more coloured (separate star treatment: star layer / halo);
- the sky gradients from §3.

Commands (repo root, `source ~/env.sh`):
```bash
sbatch scripts/orion1083/multiscale.sbatch      # job 80076, cpu-lg, 16 CPU, 60 GB, 10 min: V0-V3 + multiscale.json, multiscale_zoom.npz
python -I scripts/orion1083/multiscale_plots.py notes/figures/orion1083      # multiscale_crops.png, multiscale_spectrum_beta.png
sbatch scripts/orion1083/spectral.sbatch        # job 80090, cpu-lg, 4 CPU, 24 GB: core fill + T(k), spectral_*.png, spectral_zoom.npz
python -I scripts/orion1083/usm_plot.py notes/figures/orion1083 25 1.0       # usm_moneyplot.png (σ/amount scan was an inline snippet on spectral_zoom.npz)
```

### Money plots
![unsharp-mask money plot](figures/orion1083/usm_moneyplot.png)
Pro | ours (curve + core fill) | + unsharp mask σ = 25 px, amount 1. Lanes, fronts and stars now have the pro image's contrast.

![spectrum ratio and fitted betas](figures/orion1083/multiscale_spectrum_beta.png)
Left: after the pixel fits ours still carries only 0.4–0.8 of the pro amplitude between 3 and 300 px. Right: the per-scale β of V1/V2.

![measured filter](figures/orion1083/spectral_T.png)

### Next
- Put an `unsharp` step (σ, amount, on display luminance) and the core fill into `roman-color` / the snapshot figure script. Pixel Clarity
  JSON can't express a spatial filter.
- White core: try an F146/F213 shoulder (soft clip to white) at the top of the curve; bigger and more coloured stars: a separate star layer.
