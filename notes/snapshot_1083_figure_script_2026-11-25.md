# 1083 Orion snapshot figure as a script (2026-11-25)

**Goal.** Rebuild `s3-nexus/01083/mosaics_clean/snapshot_figure.pdf` (exported from
Pixel Clarity) from a script, using the five `filter_*_n24_bin8.fits` mosaics
and the colour file `snapshot_mosaic_color.json`.

Script: `scripts/fig1083/snapshot_figure.py`

```mermaid
flowchart LR
  J[snapshot_mosaic_color.json<br/>lo/hi, log stretch, mix, look] --> S[roman_pixclarity.ColorScheme]
  F[5 x filter_*_bin8.fits<br/>6912x7228, 0.88''/px] --> R[reproject_interp bilinear<br/>onto N-right / E-up TAN frame]
  R --> S
  S --> RGB[uint8 RGB<br/>Pixel Clarity pipeline step for step]
  RGB --> P[WCSAxes figure: RA on y, Dec on x,<br/>compass, 10' bar, serif, black bg]
  P --> O[snapshot_figure_script.pdf/.png]
```

**How the colour is made** (`roman_pixclarity`, same code as `roman-zoom --color-json`):
per filter, `x = clip((v-lo)/(hi-lo))`, `y = log10(1000x+1)/3` (the tabulated curve),
RGB = Σ mix·y (F213 red, F158 orange, F146 green, F106 azure, F062 blue), then the
"look" saturation boost (2.5, floor 0.06).

**Frame.** The reference has Dec along +x (north right) and RA along +y (east up), not
mirrored. Built as a TAN WCS with `PC = [[0, s], [s, 0]]`, s = mosaic pixel (0.880").
Default centre RA 83.79, Dec −5.195, 60.5′ × 44.8′ (4125 × 3055 px, the reference's
embedded image is 4126 × 3058). Centre was tuned by eye once against the reference.

**Commands.**
```bash
cd ~/roman-mast-tools; source ~/env.sh
sbatch -p mem-med --mem=48G -c 4 -t 60 -o scripts/fig1083/snapshot-%j.out -J snap1083 \
  --wrap "cd $PWD && python scripts/fig1083/snapshot_figure.py --png"
```
Jobs 61372 (first crop) and 61374 (final crop); each takes a few minutes. Options:
`--center RA DEC`, `--size W H` (arcmin), `--scale`, `--bar`, `--out`, `--color-json`.

**Result** (money plot, left: Pixel Clarity export, right: this script):

![reference](figures/snapshot1083/reference_snapshot_figure.png)
![script](figures/snapshot1083/snapshot_figure_script.png)

**Caveat.** The JSON says `mosaic.sky = "local"` (a sky option in the Pixel Clarity
viewer). It is not reproduced; the script uses the mosaics' own values. The two figures
still look the same by eye.

## Update: white page + WFI footprint inset (job 61376)

- Page white, axis labels and tick labels black. Tick marks, compass and scale bar stay
  white because they are drawn on the dark image.
- WFI footprint: the 18 SCA corners of the first F062 exposure
  (`filter_F062_n24/mosaic_footprint.csv`), turned into frame pixels so the position
  angle is the real one. The footprint is ≈ 0.8° × 0.4°, bigger than the 60′ × 45′ frame,
  so it is shrunk to `--fp-width` (default 0.22 of the frame width, ×0.30 here) and put in
  the bottom-right corner. The label says how much it was shrunk. Fill opacity is `--fp-alpha` 0.25;
  `--no-footprint` turns it off.
  (A first try at true scale, job 61375, covered most of the image.)

The figure above (`figures/snapshot1083/snapshot_figure_script.png`) is the new version.

## Update 2: true-size footprints of WFI, ACS and NIRCam

Replaces the scaled-down WFI inset above.

```mermaid
flowchart LR
  C[mosaic_footprint.csv<br/>18 SCA corners, RA/Dec] --> P[frame pixels]
  S[pysiaf V2/V3 corners<br/>HST JWFC1FIX+JWFC2FIX<br/>NIRCam NRCA1-4, NRCB1-4 _FULL] -->|attitude at frame centre, PA_V3=0| P
  P --> A[rotate about the centre so the first detector edge is horizontal<br/>shape and parity kept]
  A --> L[place: WFI bottom-right corner; ACS, then NIRCam just left of it]
  L --> D[empty white outlines, alpha 0.45, clipped to the image]
```

- All three are drawn **at true size**; only the angle is chosen (squared with the picture).
  WFI (≈ 48′ along its long side) is slightly taller than the 45′ frame, so its top row is cut off by the frame.
- WFI sits in the bottom-right corner, over the dark sky at Dec ≈ −5°05′ … −4°45′.
- ACS/WFC (2 chips, ≈ 3.4′) and NIRCam (2 modules × 4 SW detectors, ≈ 2.2′ each)
  are stacked just left of the WFI's bottom row.
- The colour image is now cached in `snapshot_rgb_cache.npz` (key: centre, size, scale, colour-file time).
  Replotting from it takes seconds on the login node; `--redo` rebuilds it. Job 61377 built the cache
  (its plot step crashed on a footprint bug; the replots after the fix ran from the cache).
- Options: `--no-footprint`, `--fp-alpha` (0.45), `--fp-margin` (0.03), `--fp-csv`.

## Update 3: one WFI detector only (`--fp-scas`)

```bash
python scripts/fig1083/snapshot_figure.py --png --fp-scas 1 \
    --out s3-nexus/01083/mosaics_clean/snapshot_figure_script_1sca.pdf   # login node, from the RGB cache
```
`--fp-scas N [N ...]` keeps only those SCAs. They are squared with the picture and put in the
bottom-right corner, with ACS and NIRCam just to their left. With one SCA, the label goes inside the box.
SCA 1 (≈ 7.5′ square) next to ACS (3.4′) and NIRCam (2 × 2.2′ modules) gives a direct size comparison.

![1 SCA](figures/snapshot1083/snapshot_figure_script_1sca.png)

## Update 4: all 18 SCAs, horizontal and centred (`--fp-layout horizontal`)

```bash
python scripts/fig1083/snapshot_figure.py --png --fp-layout horizontal \
    --out s3-nexus/01083/mosaics_clean/snapshot_figure_script_wfih.pdf   # login node, from the RGB cache
```
The WFI is squared with the picture as before, turned 90° if needed so its long axis (≈ 48′) runs along x,
and centred on the frame (bounding-box centre = frame centre). The "Roman WFI" label goes below the middle
of the bottom row. ACS and NIRCam sit in a row in the bottom-right corner. `--fp-layout corner` (the default) is the earlier layout.

![horizontal](figures/snapshot1083/snapshot_figure_script_wfih.png)

## Update 5: larger view (bounds of larger_figure.pdf) + updated colour file (job 61379)

The bounds were read from the tick positions of `larger_figure.pdf`: centre RA 83.792, Dec −5.262, 74′ × 58.9′.
At the native 0.88″ this is 5045 × 4016 px. The run used the colour file as updated at 15:57 (the cache key includes the file's time,
so the old 60′ cache is stale and is rebuilt on its next use).
```bash
O=s3-nexus/01083/mosaics_clean
sbatch -p mem-med --mem=60G -c 4 -t 60 -o scripts/fig1083/snapshot-%j.out -J snap1083L --wrap \
 "cd $PWD && python scripts/fig1083/snapshot_figure.py --png --center 83.792 -5.262 --size 74 58.9 --bar 20 \
  --fp-layout horizontal --rgb-cache $O/snapshot_rgb_cache_large.npz --out $O/snapshot_figure_script_wfih_large.pdf"
```
In the larger frame the centred WFI clears both the N arrow and NIRCam, so `--fp-dy` (new: moves the
horizontal WFI up or down, in arcmin) is left at 0. The corner-row labels are right-aligned so "HST ACS/WFC" stays inside.

![large](figures/snapshot1083/snapshot_figure_script_wfih_large.png)

## Update 6: largest view, WFI at the bottom (jobs 61382, 61383)

`largest_figure.pdf` is drawn on the mosaic's own tilted grid (its N arrow points down-right), so its edge tick
labels are not usable as RA/Dec bounds. It was matched by size instead: from its 20′ bar the view is ≈ 85′ × 68′,
centred on the same part of the nebula, in the same N-right/E-up frame as the other figures. The first try (61382,
85′ × 68′ at RA 83.75) ran past the mosaic edge in both bottom corners. The final frame (61383) is RA 83.79,
Dec −5.37, 85′ × 64′ (99.4 % of the frame has data; small blank wedges remain in the bottom corners).
(A first submission with `--mem=64G` was rejected: more than a mem-med node offers. 60 GB works.)

```bash
O=s3-nexus/01083/mosaics_clean
sbatch -p mem-med --mem=60G -c 4 -t 60 -o scripts/fig1083/snapshot-%j.out -J snap1083XL --wrap \
 "cd $PWD && python scripts/fig1083/snapshot_figure.py --png --center 83.79 -5.37 --size 85 64 --bar 20 \
  --no-footprint --rgb-cache $O/snapshot_rgb_cache_largest.npz --out $O/snapshot_figure_script_largest_nofp.pdf"
# then, from the cache (login node, seconds):
python scripts/fig1083/snapshot_figure.py --png --center 83.79 -5.37 --size 85 64 --bar 20 \
  --fp-layout horizontal --fp-at 0.42 0.27 \
  --rgb-cache $O/snapshot_rgb_cache_largest.npz --out $O/snapshot_figure_script_largest_bot.pdf
```
New option `--fp-at FX FY`: centre of the horizontal WFI, as fractions of the frame. Two placements were tried:
- top right (0.66, 0.70): covers the Trapezium and the bright orange ridge to the north. Rejected.
- bottom (0.42, 0.27): over the fainter southern nebula, left of NIRCam/ACS, label inside the frame. Kept.
  A 48′ × 24′ footprint cannot avoid all nebulosity in an 85′ × 64′ view; this is the faintest region it fits.

![largest](figures/snapshot1083/snapshot_figure_script_largest_bot.png)

## Update 7: largest view turned 30° clockwise, as in largest_figure.pdf (job 61385)

**Frame rotation (`--rot θ`).** The frame turned θ clockwise from E-up/N-right. On screen, East points along
(sin θ, cos θ) and North along (cos θ, −sin θ), so the TAN `PC` matrix is
`s · [[sin θ, cos θ], [cos θ, −sin θ]]`. That matrix is its own inverse, and θ = 0 gives the old frame back.

**Bounds fitted from largest_figure.pdf.** With the frame tilted the same way, the reference tick labels can be used. Axes box from the
white frame line (pt): x 81.5–598, y 3.5–412. Tick label centres: RA 5h35m/34m/33m/32m on the left edge,
Dec −5°40′/−5°20′/−5°00′/−4°40′ on the bottom edge. A least-squares fit of (RA₀, Dec₀, scale) at θ = 30° gives
**RA 83.7623, Dec −5.3590, 9.714″/pt → 83.6′ × 66.1′**; all 8 ticks are matched to ≤ 0.01′.

```mermaid
flowchart LR
  T[tick label positions<br/>pdftotext -bbox] --> F[least squares:<br/>RA0, Dec0, scale at rot 30]
  B[axes box from the frame line<br/>pdftoppm 144 dpi] --> F
  F --> S[sbatch: reproject + colour<br/>cache _rot30.npz]
  S --> P[plot: WFI bottom-left, ACS/NIRCam top-right,<br/>20' bar bottom-right, ticks 1m / 20']
```

```bash
O=s3-nexus/01083/mosaics_clean
sbatch -p mem-med --mem=60G -c 4 -t 60 -o scripts/fig1083/snapshot-%j.out -J snap1083R --wrap \
 "cd $PWD && python scripts/fig1083/snapshot_figure.py --png --center 83.7623 -5.3590 --size 83.6 66.1 --rot 30 \
  --bar 20 --bar-corner br --fp-layout horizontal --fp-corner bl --small-corner tr \
  --rgb-cache $O/snapshot_rgb_cache_largest_rot30.npz --out $O/snapshot_figure_script_largest_rot30.pdf"
# final replot from the cache, ticks as in the reference:
python scripts/fig1083/snapshot_figure.py ... (same) ... --ra-tick 1 --dec-tick 20
```
New options: `--rot`, `--fp-corner bl|br|tl|tr` (WFI in a corner), `--small-corner br|tr` (ACS/NIRCam row),
`--bar-corner bl|br`, `--ra-tick` (minutes of time), `--dec-tick` (arcmin). The footprints are still squared with
the picture (so tilted 30° from their true roll).

![rot30](figures/snapshot1083/snapshot_figure_script_largest_rot30.png)
