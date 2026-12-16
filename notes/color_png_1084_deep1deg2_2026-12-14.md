# 1084 deep 1 deg² colour PNG from a Pixel Clarity colour JSON (2026-12-14)

**Goal:** a colour PNG of `s3-nexus/01084/mosaics_deep1deg2_satjump_20261211` with the colours saved from
Pixel Clarity in `p1084_1deg_mosaic_color.json`.

## What the JSON says
Four channels, each an asinh curve between fixed `lo`/`hi` values (MJy/sr), mixed into RGB:

| channel | filter | lo – hi (MJy/sr) | mix (R, G, B) |
|---|---|---|---|
| red | F184 | 0.138 – 12.36 | 0.6, 0, 0 |
| yellow | F158 | 0.116 – 14.71 | 0.4, 0.5, 0 |
| cyan | F129 | 0.117 – 9.90 | 0, 0.5, 0.4 |
| blue | F106 | 0.122 – 12.86 | 0, 0, 0.6 |

Then a "look": saturation ×2.5 above a luminance floor of 0.04. F087 is not used.

## Method
```mermaid
flowchart LR
  A[4 bin1 FITS, same 32730² grid, memmap] --> B[strip of rows, optional N×N nanmean bin]
  B --> C[roman_pixclarity.ColorScheme.render: clip → asinh curve → mix → look]
  C --> D[uint8 RGB strip] --> E[flip y, PIL PNG]
```
The script is `scripts/color1084deep/render_png.py`. It uses the same `ColorScheme` code as `roman-zoom/roman-hips --color-json`. Binned PNGs are rendered from block-mean *values*, not from shrunk full-res colours.

Command (login node):
```bash
source ~/env.sh
sbatch scripts/color1084deep/render_png.sbatch   # job 93381
# inside: partition mem-lg, 1 node, 1 task, 8 CPUs, 4 h
# python scripts/color1084deep/render_png.py $D $D/p1084_1deg_mosaic_color.json $D/p1084_1deg_mosaic_color 8 4 1
```

## Outputs (in the mosaic folder)
- `p1084_1deg_mosaic_color_bin8.png`: 4091², 27 MB
- `p1084_1deg_mosaic_color_bin4.png`: 8182², 108 MB
- `p1084_1deg_mosaic_color_bin1.png`: 32730², 1.8 GB, full resolution (job finished 16:02)

![preview](figures/color1084deep/preview.png)
![centre crop, bin 8](figures/color1084deep/center_crop_bin8.png)

## Caveats
- The JSON has `mosaic.sky = 'local'`: in Pixel Clarity, each HiPS tile's local sky was subtracted. That step is **not** reproduced here, so the PNG uses the mosaic's own values. The background may therefore differ slightly from what you saw on screen.
- The JSON was made on the HiPS. The bin1 FITS hold the same values at native resolution.
- The S3 read (~34 GB per pass) dominates the runtime. The job was requeued once by SLURM.

## What reproducing `sky = 'local'` would take (2026-12-14, not done)
- Pixel Clarity does not expose its definition (get_view shows only lo/hi/scale per filter), and the repo has none (`roman_pixclarity.py` only logs a warning).
- Option A, match the viewer exactly: get the definition from the Pixel Clarity author/docs, then add it to `ColorScheme.render`.
- Option B, our own equivalent: before the colour step, subtract from each band a source-masked background mesh (sigma-clipped median, box ≈ 256–512 px, median-filtered, bilinear). Check it against a Pixel Clarity snapshot of the same area. Cost: about one more job like 93381 (the ~34 GB S3 read per pass dominates), plus a bin8 pass to tune the box.
- Risk: a box under ~500 px eats galaxy halos and bright-star wings.
