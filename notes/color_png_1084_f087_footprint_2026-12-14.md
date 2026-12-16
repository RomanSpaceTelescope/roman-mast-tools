# 1084 five-filter colour PNG, bin 1, cut to the F087 footprint (2026-12-14)

**Product**: `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/mosaics_full_satjump_20261212/color_png/color5_F087footprint_bin1.png`
31488 × 21048 px RGBA (0.1006″/px, the HiPS order-12 plane), 0.97 GB. Colours = the Pixel Clarity view of the 5 HiPS
(F184 0°, F158 60°, F129 120°, F106 180°, F087 240° hue, asinh, Auto enhance, saturation 2.5, warmth −0.56).
Pixels outside F087 coverage are transparent (23 % of the box).

![preview](figures/color1084/preview_bin32.png)
![centre at bin 1](figures/color1084/preview_center_bin1.png)

```mermaid
flowchart LR
  A[Pixel Clarity view<br/>5 HiPS colour mosaic] -->|export_image area=view bin=1| B[color5_view_bin1_full.png<br/>32253×24545]
  S[find_stars: 51 bright stars<br/>plane x,y] --> R
  B --> R[register: star centroids<br/>linear fit per axis]
  E[exptime_filter_F087_n12_bin8.fits > 0] --> M[F087 mask on PNG grid]
  R --> M --> C[crop to mask bbox,<br/>alpha=0 outside] --> P[color5_F087footprint_bin1.png]
```

## Steps
1. View set to the F087 box (plane centre x=34284.5, y=34520.9), then `export_image(area='view', bin=1, annotations=false)`.
   The window/zoom changed during the export, so the PNG geometry was not the one requested: register it.
2. Registration: plane positions of 51 bright stars (Pixel Clarity `find_stars`), intensity-weighted centroids in the PNG
   (argmax is useless on saturated 255 plateaus: it picks the plateau's top-left corner and gave a fake (−7, −3) px shift).
   25 stars matched, fit offset ≈ −0.3 px, rms 0.4 / 0.2 px: PNG pixel = plane pixel.
3. Mask: F087 bin-8 integration-time map > 0 (closed 2 iterations), mapped onto the PNG grid, nearest-upsampled ×8
   (edges good to ~8 px = 0.8″).
```bash
source ~/env.sh
sbatch -p mem-big-st scripts/color1084/crop_to_f087.sbatch   # 1 task, 4 CPU, 60 GB, 1 h; job 93397, ~3 min
srun -p mem-big-st -c 4 --mem=40G -t 20 python scripts/color1084/preview.py IN.png preview_bin32.png preview_center_bin1.png
```
Jobs 93392/93393 (argmax registration) wrote misregistered versions, overwritten by 93397.

## Caveats
- The intermediate `color5_view_bin1_full.png` (1.6 GB) is kept; delete it if space matters.
- Mask edge is bin-8 blocky; F087-only edge pixels may carry little F087 signal in the colour (other filters dominate).
