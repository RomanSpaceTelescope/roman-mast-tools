# 18-SCA focal-plane figure of 1039 dark exposure (2026-12-03)

Paper figure: all 18 SCAs of `0103902001001001001_0001_dark` in the WFI layout (WFI09 on the right, +Y up, same as roman-color), with no labels. It sits next to `s3-nexus/01035/r0103501009001002001_0001_wfi02_f158_cal_figure.pdf` (242.28 pt wide = one column), so the pair fills two columns.

```mermaid
flowchart LR
  A[18 x *_cal.asdf, DN/s, 4088^2] --> B[4x4 median bin, flipud] --> C[place at roman_phot._WFI_SCA_LAYOUT via roman_color._focal_plane_canvas] --> D[gray LogNorm 0.15-1.2 DN/s, white gaps] --> E[PDF+PNG 242.28 x 151 pt]
```

Script: `scripts/fpa_figure/fpa_dark_figure.py`. Commands:
```
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
sbatch -p $PARTITION -c 4 --mem=16G -t 00:30:00 -J fpa1039 -o _runs/fpa1039_%j.out --wrap \
 "cd $PWD && python scripts/fpa_figure/fpa_dark_figure.py s3-nexus/01039/l2/0103902001001001001_0001_dark \
  /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01039/figures/fpa_0103902001001001001_0001_dark --lo 0.15 --hi 1.2"
```
Job 73294 used the reference's 0.2–5 DN/s range and came out almost flat, because the per-SCA medians are 0.21–0.62 DN/s. Job 73299 used 0.15–1.2 DN/s and is the final version. The median binning keeps hot pixels from blooming.

![fpa](figures/fpa1039/fpa_0103902001001001001_0001_dark.png)

## Labelled version with colorbar (jobs 73305, 73310–73312)

The script now has `--labels` and `--colorbar` options:
- `--labels`: WFInn above each SCA in rows 1–2 and below each SCA in row 3, in 4.5 pt serif.
- `--colorbar`: a horizontal DN/s bar with log ticks and arrows at both ends. It sits in the top gap between WFI16 and WFI07 and spans from the WFI13 centre to the WFI04 centre.

A vertical colorbar on the right (job 73311) shrank the image and the labels collided with the SCAs, so it was dropped.

The same sbatch as above, plus `--labels --colorbar` and the output stem `..._dark_labels_cbar`. The PDF is 242.28 × 161.9 pt.

![fpa labelled](figures/fpa1039/fpa_0103902001001001001_0001_dark_labels_cbar.png)

## Same figure for 1024 F106, exposure 0102405027001013001_0002 (jobs 73332, 73333)

New options: `--color-json` reads a Pixel Clarity JSON. It applies the JSON's per-detector gain/offset, then x = clip((v−lo)/(hi−lo)), then the 1024-point stretch curve, then the gray LUT. Here lo = 6.30 and hi = 151.1 DN/s, with a midtone stretch (mid = 0.0146). The colorbar uses the same curve through a matplotlib FuncNorm, so its ticks are in DN/s. `--binstat mean` keeps stars, which a median bin would remove. `--ticks` sets the colorbar ticks.

```
sbatch -p $PARTITION -c 4 --mem=16G -t 00:30:00 -J fpa1024 -o _runs/fpa1024_%j.out --wrap \
 "cd $PWD && python scripts/fpa_figure/fpa_dark_figure.py s3-nexus/01024/l2/0102405027001013001_0002_f106 \
  /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01024/figures/fpa_0102405027001013001_0002_f106_labels_cbar --color-json 's3-nexus/01024/l2/0102405027001013001_0002_f106/r0102405027001013001_0002_wfi##_f106_cal_mosaic_color.json' \
  --binstat mean --ticks 7,8,10,15,150 --labels --colorbar"
```
![fpa 1024](figures/fpa1024/fpa_0102405027001013001_0002_f106_labels_cbar.png)

## Two-column version (job 73338)

This version is drawn at its printed size, `--width-pt 504` (a 7 in text width), so font sizes are true point sizes. Labels and ticks are 6.5 pt. The colorbar thickness is now 0.7 × the font size. `--bin 2` gives about 600 dpi at this width. The PDF is 504 × 329.8 pt (5.2 MB).
