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

## Update 8 (2026-12-06): full mosaic on its own grid + colour file v2 (job 78261)

The whole bin8 mosaic (6912 × 7228 px, 0.88″/px, ≈ 101′ × 106′) is shown on its own pixel grid: no
reprojection and no crop. On this grid N points up-right (≈ 30° from up), E up-left. This is the
orientation of the Pixel Clarity screenshot. Colour: `snapshot_mosaic_color2.json` (version 2, asinh curves,
look saturation 2.5, floor 0.11; read by `roman_pixclarity` as is).

```mermaid
flowchart LR
  F[5 x filter_*_bin8.fits<br/>same 6912x7228 grid] -->|--native: no reprojection| S[ColorScheme color2.json]
  S --> C[cache _native_c2.npz]
  C --> P[WCSAxes on the mosaic WCS:<br/>compass top-right; WFI bottom-right;<br/>20' bar just above WFI; ACS/NIRCam left of WFI]
```

```bash
O=s3-nexus/01083/mosaics_clean
sbatch -p mem-med --mem=60G -c 4 -t 60 -o scripts/fig1083/snapshot-%j.out -J snap1083N --wrap \
 "cd $PWD && python scripts/fig1083/snapshot_figure.py --png --native --color-json $O/snapshot_mosaic_color2.json \
  --bar 20 --bar-corner br --compass-corner tr --ra-tick 1 --dec-tick 20 \
  --rgb-cache $O/snapshot_rgb_cache_native_c2.npz --out $O/snapshot_figure_script_native.pdf"
# replots from the cache run on the login node in seconds (same command, no sbatch)
```
New options: `--native` (ignores `--center/--size/--rot`) and `--compass-corner tl|tr|bl|br`. In the corner
layout, the 20′ bar now sits just above the WFI, so the two don't overlap. The ACS/NIRCam gap is wider, and the
"Roman WFI" label sits above the left end of the WFI. 92.7 % of the frame has data; the stepped mosaic
edges are left black. The axes are tilted against the grid, so WCSAxes puts only a few labels on the edges.

![native](figures/snapshot1083/snapshot_figure_script_native.png)

### Update 8b: footprints top-left (`--fp-corner tl`, login node, from the cache)

`--fp-corner` now also works in the corner layout (default `br`). With `tl`, the WFI sits in the top-left corner,
ACS and then NIRCam are stacked downward to its right, and the "Roman WFI" label goes below the WFI. The 20′ bar
goes back to the bottom-right corner on its own.
```bash
python scripts/fig1083/snapshot_figure.py --png --native --color-json $O/snapshot_mosaic_color2.json --bar 20 \
  --bar-corner br --compass-corner tr --fp-corner tl --ra-tick 1 --dec-tick 20 \
  --rgb-cache $O/snapshot_rgb_cache_native_c2.npz --out $O/snapshot_figure_script_native_fptl.pdf
```
![top-left](figures/snapshot1083/snapshot_figure_script_native_fptl.png)

### Update 8c: the real top-left exposure, traced on the mosaic edge (`--fp-true tl`)

The WFI is now drawn where a real exposure fell, not as a shape placed in a corner. The mosaic's stepped
top-left edge *is* one WFI pointing, so the outline lies right on it.

```mermaid
flowchart LR
  R[mosaic_footprint.csv<br/>18 SCA corners, reference exposure, full-res px] --> S
  I[mosaic_inputs.csv<br/>x0,y0 of every exposure x SCA tile] -->|pick exposure with max mean -x0+y0| S[shift each SCA by its own Δx0,Δy0]
  S -->|full-res → bin8 px → RA/Dec → frame px| P[outline at true place and angle]
```
- Chosen exposure: visit 0108303005001002004, exposure 3 (all 18 SCAs). All five filters use the same
  pointing at this corner. The F062 tables are used.
- Check: the footprint table's RA/Dec, put through the bin8 WCS, agree with its full-res x/8 to 0.44 px
  (the bin-centre offset; corrected in the code).
- ACS and NIRCam are stacked to the right of the WFI. The "Roman WFI" label goes below the middle of its lowest row.
```bash
python scripts/fig1083/snapshot_figure.py --png --native --color-json $O/snapshot_mosaic_color2.json --bar 20 \
  --bar-corner br --compass-corner tr --fp-true tl --ra-tick 1 --dec-tick 20 \
  --rgb-cache $O/snapshot_rgb_cache_native_c2.npz --out $O/snapshot_figure_script_native_fptrue.pdf
```
![true](figures/snapshot1083/snapshot_figure_script_native_fptrue.png)

### Update 8d: ACS / NIRCam in the bottom-right corner (`--small-corner br`)

`--small-corner br|tr` now also works without the horizontal layout (default: none = next to the WFI). With `br` and the
bar in `br`, the ACS/NIRCam row sits 9 % of the height above the bottom edge, over the 20′ bar. The real WFI stays on the top-left mosaic edge.
```bash
python scripts/fig1083/snapshot_figure.py --png --native --color-json $O/snapshot_mosaic_color2.json --bar 20 \
  --bar-corner br --compass-corner tr --fp-true tl --small-corner br --ra-tick 1 --dec-tick 20 \
  --rgb-cache $O/snapshot_rgb_cache_native_c2.npz --out $O/snapshot_figure_script_native_fptrue.pdf
```
(The figure above, `snapshot_figure_script_native_fptrue.png`, is this version.)

### Update 8e: 9-pt text at print size, RA/Dec on the right axes, slanted tick marks

- **Font size.** All text (axis labels, tick labels, compass, bar, footprint labels) = `--font` (9 pt). The
  figure is drawn at `--figw 7` in (two-column page width), so at print size it really is 9 pt. If it is printed
  at a different width, set `--figw` to that width.
- **RA vs Dec.** The old code put RA on the left axis, which is right only for the rotated frames. On the
  native grid, N = (+20, +35) px and E = (−35, +20) px per 0.01°. So **Dec changes mostly along y (left axis)
  and RA mostly along x (bottom axis)**. `--native` now puts RA on the bottom and Dec on the left. Check with the mosaic
  corners: bottom-left 84.149, −6.603 (5h36m36s); bottom-right 82.677 (5h30m42s); top-left Dec −5.071. These match the
  labels (5h36m … 31m at the bottom, −6°30′ … −5°10′ on the left). The Trapezium (83.819, −5.390) falls at pixel
  (3640, 3636), the bright core.
- **Tick marks.** These are black, point outward and have 5 minor ticks per label. Each tick lies along its grid line, so it is slanted ≈ 30°
  and shows the angle of the RA/Dec grid. Note that a label gives the coordinate where the tilted grid line meets the edge,
  not the coordinate straight above or beside it.
- In the bottom-right row, the gap between NIRCam and ACS is 0.15 of the width when `--figw` < 8, so their labels no longer touch.
```bash
python scripts/fig1083/snapshot_figure.py --png --native --figw 7 --font 9 --color-json $O/snapshot_mosaic_color2.json \
  --bar 20 --bar-corner br --compass-corner tr --fp-true tl --small-corner br --ra-tick 1 --dec-tick 10 \
  --rgb-cache $O/snapshot_rgb_cache_native_c2.npz --out $O/snapshot_figure_script_native_fptrue.pdf
```

### Update 8f: 600 dpi export (`--dpi 600 --png-dpi 600`)

The old export was 150 dpi PNG (1030 px) and 300 dpi PDF (embedded image 1805 × 1888). Both are now 600 dpi, twice the usual
300 dpi print standard: the PNG is 4120 × 4108 px (19 MB) and the PDF embeds a 3611 × 3777 image (17 MB). That is about half the
6912 × 7228 mosaic pixels along each side. New option `--png-dpi` (default 150); add `--dpi 600 --png-dpi 600` to the 8e command.
The PNG in `notes/figures/` stays the small 150 dpi copy for viewing.
Reverted to 300 dpi for both (`--dpi 300 --png-dpi 300`) at the user's request.

### Update 9 (2026-12-07): GigaViewer-matched colour, star-core fill and unsharp mask

The colour file and two display steps come from the GigaViewer comparison (notes/orion1083_gigaviewer_color_match_2026-12-07.md §3, §6):

```mermaid
flowchart LR
  B[bin8 x5] -->|--core-fill| H[fill 1-px holes in<br>saturated cores]
  H --> C[orion1083_match_gigaviewer.json<br>log stretch + mix + saturation 5]
  C -->|cache| U["--unsharp 22 1.0<br>L += 1.0 (L − G_22″ L)"]
  U --> F[figure]
```

New options in `scripts/fig1083/snapshot_figure.py`:

| option | what it means |
|---|---|
| `--core-fill` | display only: fills holes inside bright plateaus (filled > 500 MJy/sr and > 2× original). Saturated stars in the bin8 mosaics have a 1-px dip in the middle that shows as a dark dot. Fills 1–39 px per filter in the full mosaic. Before the colour step; part of the cache key. |
| `--unsharp SIGMA_ARCSEC AMOUNT` | unsharp mask on the 8-bit display luminance, added to all three channels (the colour is kept). `22 1.0` (= 25 bin8 px) matches the pro image's contrast on all scales below ~1′. Applied after the cache, so it is cheap to change. |

Command (job 80350, `scripts/fig1083/snapshot_gv.sbatch`: cpu-lg, 4 CPU, 32 GB, ~3 min):
```bash
python scripts/fig1083/snapshot_figure.py --png --native --figw 7 --font 9 \
  --color-json notes/figures/orion1083/orion1083_match_gigaviewer.json --core-fill --unsharp 22 1.0 \
  --bar 20 --bar-corner br --compass-corner tr --fp-true tl --small-corner br --ra-tick 1 --dec-tick 10 \
  --dpi 300 --png-dpi 300 \
  --rgb-cache $O/snapshot_rgb_cache_native_gv.npz --out $O/snapshot_figure_script_native_gv.pdf
```
Outputs: `s3-nexus/01083/mosaics_clean/snapshot_figure_script_native_gv.{pdf,png}` (300 dpi; the old `_fptrue` version is untouched).

![GigaViewer-matched snapshot](figures/snapshot1083/snapshot_figure_script_native_gv.png)

Checked: the blotchy look south of the core is nebular structure, not banding. The cache has 160–190 levels per channel there,
and the row profiles are smooth (`notes/figures/orion1083/snapshot_band_check.png`).
Differences from GigaViewer that remain: our core is a little pink-white (theirs is white), and our stars are smaller and less coloured.

### Update 10 (2026-12-07): colour rendered at full resolution, then binned

Why the PNG looked coarse: (1) colour was computed on the bin8 mosaic, so the non-linear stretch saw 8×8 means (fine structure and star
cores were averaged *before* the stretch); (2) the 6912 px image was drawn into ~1800 figure pixels with `interpolation='nearest'`,
which drops pixels instead of averaging them (jagged edges, salt-and-pepper noise, square stars).

The bin1 mosaics were not kept, but every filter's HiPS has **order-12 float FITS tiles (0.101″/px)** made from them. So:

```mermaid
flowchart LR
  H[HiPS order 12 FITS<br>5 filters, ~13 890 tiles each] -->|nearest HEALPix cell<br>onto native 0.11″ grid = bin8 WCS ×8| N[55301 × 57824 px]
  N --> C[core fill<br>saturated cores = 15 px holes at native]
  C --> R[Pixel Clarity colour<br>per native pixel]
  R --> A[block mean 4×4<br>16 bands in parallel]
  A --> M[merge → bin8 grid<br>unsharp σ 22″, amount 1]
  M --> F[snapshot_figure.py<br>--interp antialiased, 300 + 600 dpi]
```

- Check (job 80366): 8×8 means of the native samples / bin8 FITS (F158, 400² bin8 px near the Trapezium): median 1.0000, 16–84 % 0.9996–1.0005,
  so the reconstructed grid matches the mosaic.
- Core fill at native: saturated stars are a ~15 px hole (~100 MJy/sr) inside a 4000–6000 MJy/sr ring (the bin8 "1-px dip" is its mean).
  22 200 px filled in total, all in the central bands.
- New option `--interp` in `snapshot_figure.py` (default `nearest` = old behaviour; `antialiased` averages when downsampling).

Commands (repo root, `source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"`):
```bash
sbatch scripts/fig1083/native_check.sbatch                    # job 80366: grid check (cpu-lg, 2 CPU, 16 GB)
J=$(sbatch --parsable scripts/fig1083/native_band.sbatch)     # job 80373: --array=0-15, cpu-lg, 4 CPU, 40 GB, 27-45 min per band
sbatch --dependency=afterok:$J scripts/fig1083/native_merge.sbatch   # job 80374: cpu-lg, 8 CPU, 60 GB, ~3 min
#  = python scripts/fig1083/native_rgb.py band --ntasks 16 --bin 4          (per array task; writes mosaics_clean/native_rgb/band_NN.npz)
#    python scripts/fig1083/native_rgb.py merge --ntasks 16 --bin 4 --fig-bin 8 --unsharp 22 1.0 --cache $O/snapshot_rgb_cache_native_full.npz
#    python scripts/fig1083/snapshot_figure.py <Update 9 options> --interp antialiased --dpi D --png-dpi D \
#        --rgb-cache $O/snapshot_rgb_cache_native_full.npz --out $O/snapshot_figure_script_native_full_${D}dpi.pdf   (D = 300, 600)
```
Outputs in `s3-nexus/01083/mosaics_clean/`: `snapshot_figure_script_native_full_{300,600}dpi.{pdf,png}` (PNG 2060² / 4120², PDF 4 / 15 MB).
The bin4 colour bands (`native_rgb/band_*.npz`, 13826 × 14456 px together) are kept for zoom figures.

![full-res snapshot](figures/snapshot1083/snapshot_figure_script_native_full.png)

![before / after](figures/snapshot1083/native_full_compare.png)
Same regions of the PNGs: stars are round instead of square pixels, the dark lanes lose their pixel noise, and the filaments are smooth.
At 600 dpi the M43 rim and the OMC-2 knots keep their finest structure.

Caveat: the stretch is now applied to noisier native pixels before averaging. The faint sky in this field is far above the noise,
so nothing visible changes, but in a faint field this would lift the sky slightly (mean of log ≠ log of mean).

### Update 11 (2026-12-07): roman-zoom version with the same colour and fixes

**Correction to Update 10:** the bin1 mosaics *do* exist: every `filter_*_n24/` folder has `tiles/` (204 FITS tiles of 4096², 30 GB per
filter; I missed them because my listing hid folders). Update 10 used the HiPS order-12 tiles instead, which matched the mosaic to
0.05 %, so the figure stands. The zoom below reads the real tiles.

`roman-zoom --color-json` applies only the colour file (no core fill, no unsharp mask), so `scripts/fig1083/zoom_native.py` renders
the picture itself and hands `roman_zoom.export` a small "source" object (`NativeRGBSource`: rows from the band files, the native
grid WCS, the F158 mosaic's SCA outlines). The page therefore keeps the RA/Dec readout, the go-to box, the SCA outlines and the Aladin panel.

```mermaid
flowchart LR
  B4[bin4 colour bands<br>Update 10] -->|native_rgb.py g4| G[G = luminance blurred σ 22″<br>bin4 grid, 14456×13826]
  T[mosaic tiles/<br>5 filters, native 0.11″] -->|native_rgb.py fullband<br>16 tasks| N[core fill → colour JSON<br>→ + 1.0·(L − G↑4)]
  G --> N
  N --> F[full_NN.npy<br>uint8, top-down rows]
  F -->|zoom_native.py| Z[roman_zoom.export<br>html, 256-px JPEG q90, zoom 0–8]
```

- Unsharp at native: the detail term L − G uses the native luminance, and G (22″ blur, smooth) is computed at bin4 and
  interpolated ×4 (`map_coordinates`, linear). Crop test (job 80519, `zoom_unsharp_test.png`): no visible noise gain; smoothing the
  detail by 1 px first made no visible difference, so it is not used.
- Blank pixels (no data in a filter) are drawn in roman-zoom's background grey.

Commands (repo root, `source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"`):
```bash
sbatch scripts/fig1083/zoom_g4_test.sbatch                     # job 80519 (cpu-lg, 4 CPU, 48 GB): G_bin4.npy + crop test
J=$(sbatch --parsable scripts/fig1083/zoom_band.sbatch)        # job 80557: --array=0-15, cpu-lg, 4 CPU, 40 GB, ~17 min per band
sbatch --dependency=afterok:$J scripts/fig1083/zoom_export.sbatch   # job 80558: cpu-lg, 16 CPU, 60 GB, 2.6 min
#  = python scripts/fig1083/native_rgb.py fullband --ntasks 16 --bin 4 --unsharp 22 1.0     (writes native_rgb/full_NN.npy, 9.6 GB total)
#    python scripts/fig1083/zoom_native.py --formats html --workers 14                     (scratch in /tmp, tar to mosaics_clean)
```

Result: `s3-nexus/01083/mosaics_clean/orion1083_gigaviewer_native_zoom.tar` (737 MB; 65 593 tiles, 55301 × 57824 px, zoom 0–8;
Aladin layer 3457 × 3614 px). The colour JSON is copied next to it (`orion1083_gigaviewer_native_pixel_clarity_color.json`).
To view: `tar -xf orion1083_gigaviewer_native_zoom.tar`, then open `orion1083_gigaviewer_native_zoom/index.html` (works from
file://; `python3 -m http.server` in that folder if the browser blocks local files). `--formats html,tiff` in `zoom_native.py` would add a
pyramidal BigTIFF for QuPath/GDAL.

![tile check](figures/snapshot1083/zoom_tiles_check.png)
Left: zoom level 3 (56 tiles). Right: four by four full-resolution tiles on the Trapezium.

Caveat: at 0.11″ the inner Trapezium is close to white: the brightest nebula is at the top of the colour curve. A highlight shoulder
(soft roll-off to white) for F146/F213 would keep colour there; not done.
