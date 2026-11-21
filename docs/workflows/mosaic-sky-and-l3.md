# Workflow: MAST's L3 coadd or your own mosaic? And which `--sky`?

MAST serves an L3 visit coadd for most imaging visits, made by romancal.
`roman-mosaic` makes its own mosaic from the same L2 files. This page puts
the two side by side on one small patch of sky. It also runs all four
`roman-mosaic --sky` modes on the same data, so you can see what each one
does. Program 1084, one F158 visit of 6 × 294 s exposures, on a
6′ × 6′ box where SCAs 1, 2, 4 and 5 meet; then the four modes again on a
dithered 1084 selection (§ 4b), where they behave differently. Run on 2026-11-21 in an
8 GB container (10 cores, no SLURM). Every command below was run as shown.
Reference: [stacks-and-mosaics.md](../reference/stacks-and-mosaics.md),
[data-access.md](../reference/data-access.md#l3-visit-coadds---coadd).

<p align="center"><img src="../img/mosaic_1084_sky_modes_panels.jpg" width="900" alt="L3 coadd vs roman-mosaic --sky keep/match/overlap/overlap-gain, 1084 F158"></p>

*The money plot. The same 6′ × 6′ box, five ways, north up, each with the
same tight stretch around its own sky. Left: MAST's L3 coadd. SCA 1 (top
left) is visibly brighter than its neighbours: its archive flux scale is
0.26 mag off, which `roman-mosaic`'s zero-point correction removes
(§ 4, § 5). The speckles are hot pixels and cosmic rays left in the
coadd. Right four: `roman-mosaic` from
the same 24 L2 files. The white cross is the gap between the SCAs. This
visit has no dithers, so nothing fills it.*

```mermaid
flowchart LR
    S["roman-mosaic --list<br/>roman-fits --coadd --list<br/>(what exists)"] --> L3["roman-fits --coadd<br/>L3 skycell tiles → one FITS"]
    S --> A["roman-asdf --scas 1,2,4,5<br/>L2 _cal.asdf to disk<br/>(once, ~5 GB)"]
    A --> M["roman-mosaic --l2-dir ...<br/>--near RA DEC --radius 3<br/>× 4 --sky modes"]
    S --> D["roman-mosaic from MAST<br/>4 dithered exposures<br/>× 4 --sky modes"]
    D --> P["sky maps,<br/>overlap pair differences"]
    M --> H["&lt;label&gt;_hips/<br/>open in Pixel Clarity"]
    L3 --> C["compare: sky per SCA,<br/>star fluxes"]
    M --> C
```

## 0. Setup

```bash
cd roman-mast-tools                       # repo root
export MAST_API_TOKEN=$(cat mast_api_token.txt)
OUT=~/runs/mosaic-sky                     # any folder with ~6 GB free
```

## 1. What exists for this field?

```bash
# L3 visit coadds of program 1084: one row per visit and filter
roman-fits --program 1084 --coadd --list
```

This took 21 s and listed 43 visit coadds (4597 skycell tiles). Row 42 is
visit `0108410003001001001`: F158, 1764 s, centred at RA 264.343,
Dec +73.186. The L2 exposures behind it:

```bash
roman-mosaic --visit-id 0108410003001001001 --list
```

```
  1  0108410003001001001   1084  10     3    1    1    1     1  F158       18   264.49688   +73.09441 ...
  ...
  6  0108410003001001001   1084  10     3    1    1    1     6  F158       18   264.49688   +73.09441 ...
roman-mosaic: 6 exposure(s) → 1 mosaic(s) by dither
  1. prog01084_filter_F158_dither01: 6 exposure(s), 1 pointing(s), 108 SCA files
     - 0108410003001001001 exp 0001 F158  dx=    +0.0" dy=    +0.0" dPA=+0.000°
     ...
```

All six exposures were taken at the same pointing (`dx = dy = 0`). That
matters for `--sky overlap` (section 4).

## 2. The L3 coadd around one position

```bash
roman-fits --visit-id 0108410003001001001 --coadd --groups 1 \
    --near 264.715 73.163 --radius 3 --to mosaic --out-dir $OUT/l3
```

This took 1 min 26 s. It streamed the 5 skycell tiles (of 93) that touch
the box, joined them, and wrote
`coadd/r01084_p_v10003001001001_f158/..._bin2.fits` (4900 × 7300 px at
0.11″/px, 143 MB) and a PNG. `--to mosaic` keeps the whole of each tile.
Only `--to png` crops to the `--near` box.

## 3. Your own mosaic, from local L2 files

Four mosaics of the same data, so download the L2 once. Only SCAs 1, 2, 4
and 5 reach the box (the corners of each SCA came from the first
exposure's WCS):

```bash
roman-asdf --visit-id 0108410003001001001 --scas 1,2,4,5 \
    --output-root $OUT/data --workers 6
# → $OUT/data/01084/l2/r0108410003001001001_000N_wfi0S_f158_cal.asdf
```

Each file is ~214 MB. The download ran at 33–37 MB/s (~104 s per 18 files).

Then one `roman-mosaic` per `--sky` mode:

```bash
for sky in keep match overlap overlap-gain; do
  roman-mosaic --l2-dir $OUT/data/01084/l2 \
      --visit-id 0108410003001001001 --filter F158 --scas 1,2,4,5 \
      --near 264.715 73.163 --radius 3 --north-up --sky $sky \
      --out-dir $OUT/mosaics/sky_$sky --scratch-dir $OUT/scratch --workers 4
done
```

| `--sky` | time | log line worth reading |
| --- | --- | --- |
| `keep` | 85 s | `3275x3274 px, 24 input SCAs (0 left out), covered 7 Mpx, ≥2 exposures on 100.0%` |
| `match` | 66 s | same |
| `overlap` | 62 s | `sky overlap: 24 input(s), 60 overlapping pair(s)` … `offsets rms 0.000207` |
| `overlap-gain` | 64 s | same 60 pairs |

Each run writes `<label>/` with the full-resolution tiles, a binned FITS
and PNG, the CSVs (`mosaic_inputs.csv`: per input SCA, its sky, weight,
zero-point correction `zp_k`) and a HiPS folder `<label>_hips/` (118 tiles,
134 MB). By default, `roman-mosaic` also applies the WFI flux-scale
correction (`zp_k`, 0.874 here) and the L-flat (`calib/lflat/lflat_F158.json`).
It also masks bad pixels the DQ array misses (`--clean`, the default). The
L3 coadd has none of these.

## 4. What the four `--sky` modes do

| `--sky` | what it means | use it for |
| --- | --- | --- |
| `keep` | Each L2 SCA as calibrated, no sky change | checking the calibration itself; this field |
| `match` (default) | Subtract each input SCA's sigma-clipped median, add back the median of all inputs | sparse fields with no dithers, quick looks |
| `overlap` | One offset per input SCA, fitted from its differences with every input it overlaps on the sky; mean level kept | dithered mosaics, nebulae (`match` would remove real emission) |
| `overlap-gain` | An offset and a gain per input (`--sky-gain-per sca` shares the gain across exposures) | dithered mosaics where SCAs differ in gain too |

<p align="center"><img src="../img/mosaic_1084_sky_modes_steps.jpg" width="560" alt="sky per SCA, L3 vs four sky modes"></p>

*Sky inside each SCA footprint (2.5σ-clipped median), minus the mean of the
four SCAs. The L3 coadd's SCA 1 is 16 kJy/sr above the mean. Multiplied
by each SCA's zero-point correction `zp_k` (light blue), the L3 sky is
within ±2.5 kJy/sr, like the `roman-mosaic` mosaics.*

| image | mean sky (MJy/sr) | SCA-to-SCA spread (max − min) |
| --- | --- | --- |
| L3 coadd (MAST) | 0.1510 | **0.0240** (16 % of the sky) |
| `--sky keep` | 0.1293 | 0.0023 |
| `--sky match` | 0.1292 | 0.0031 |
| `--sky overlap` | 0.1293 | 0.0023 |
| `--sky overlap-gain` | 0.1293 | 0.0023 |

What this shows:

- **The L3 coadd has a large step**: SCA 1 is ~0.02 MJy/sr brighter than
  SCAs 2, 4, 5.
- **The step is the archive's per-SCA flux scale, not the sky.** Before
  the zero-point correction, the L2 skies have the same step: `roman-color
  --mosaic --gray` on exposure 1 of this visit had to move the 18 SCA skies
  by −0.018 … +0.023 MJy/sr to match them. `roman-mosaic` multiplies each
  SCA by its `zp_k` (`mosaic_inputs.csv`, from `roman-zp-correct`), and
  L3 sky × `zp_k` lands on the `--sky keep` sky:

  | SCA | `zp_k` | L3 sky × `zp_k` | `--sky keep` sky |
  | --- | --- | --- | --- |
  | 1 | 0.785 | 0.1310 | 0.1301 |
  | 2 | 0.874 | 0.1266 | 0.1278 |
  | 4 | 0.900 | 0.1285 | 0.1294 |
  | 5 | 0.871 | 0.1300 | 0.1299 |

  The 24 kJy/sr spread drops to 4.5 kJy/sr. The sky is an independent
  check of the correction, which was derived from stars.
- **After that correction the skies agree.** `--sky keep` has only a
  2.3 kJy/sr spread (1.8 % of the sky), so there's not much left for the
  sky modes to fix on this field.
- **`match` is slightly worse than `keep` here** (3.1 vs 2.3 kJy/sr).
  It forces each SCA's median to one value, and a median still
  holds some light from stars and galaxies, which differs from SCA to SCA.
- **`overlap` and `overlap-gain` change nothing on an undithered visit.**
  The 60 pairs are all the same SCA in two exposures
  (4 SCAs × 15 exposure pairs). No pair links two different SCAs, so the
  fit can only make exposures of one SCA agree with each other. For these
  modes to remove SCA-to-SCA steps, use a dithered selection (next
  section).

### 4b. The same four modes on a dithered selection

Program 1084 plan 2 pass 2 (visit `0108402002001001001`, F158) has 4
pointings ~3′ apart, 3 exposures each. One exposure per pointing, 8′ × 8′
box between them, streamed straight from MAST (no L2 download):

```bash
for sky in keep match overlap overlap-gain; do
  roman-mosaic --visit-id 0108402002001001001 --filter F158 --exposures 1,4,7,10 \
      --near 264.286 73.050 --radius 4 --north-up --sky $sky \
      --out-dir $OUT/dither/sky_$sky --scratch-dir $OUT/scratch --workers 4
done
```

Each run took 2.0–2.4 min: 11 input SCAs, 4366 × 4366 px, ≥ 2 exposures on
93 % of the box. `--sky overlap` now finds 25 overlapping pairs, 16 of them
between *different* SCAs:

```
sky overlap: 11 input(s), 25 overlapping pair(s) (≥ 50 common 8x8 blocks)
sky overlap: 25/25 pair(s) used; pair differences σ 0.00181 → 0.000364 MJy/sr (MAD); offsets rms 0.00262
```

<p align="center"><img src="../img/mosaic_1084_sky_dither_maps.jpg" width="900" alt="four sky modes on a dithered 1084 selection, images and large-scale sky maps"></p>

*Top: the four mosaics. Bottom: their large-scale sky (sigma-clipped
median of each 64 × 64 px block, 7″) minus the median, ±4 kJy/sr. Red
blobs are bright stars and galaxies.*

<p align="center"><img src="../img/mosaic_1084_sky_dither_pairs.jpg" width="520" alt="pair differences before and after --sky overlap"></p>

| `--sky` | large-scale sky rms (kJy/sr) | 5–95 % range (kJy/sr) |
| --- | --- | --- |
| `keep` | 1.71 | 6.4 |
| `match` | **1.40** | 5.7 |
| `overlap` | 1.55 | 6.1 |
| `overlap-gain` | 1.54 | 6.1 |

- **`keep` shows SCA 10 as a brighter patch** (top right of the sky map).
  Its sky (clipped median, `mosaic_inputs.csv` of the `match` run) is
  0.1293–0.1297 MJy/sr in exposures 1 and 10, against 0.1233–0.1265 for
  the other 9 inputs, ~4 % higher. The other three modes remove it:
  `keep − match` differs by ~3 kJy/sr between that patch and the rest.
- **`overlap` makes the inputs agree where they overlap**: the rms
  difference between overlapping pairs drops from 2.53 to 0.45 kJy/sr
  (second figure). `overlap-gain` gives the same here (gains rms 1.3 %).
- **On this sparse field, `match` still gives the flattest picture.** The
  overlap fit keeps the mean level and can leave a gentle mosaic-wide tilt
  (blue at bottom right in the overlap maps). `--sky-anchor plane` is
  meant for that; it was not tried here. On nebulae and crowded fields
  `match` removes real emission, and `overlap` is the one to use (the 1083
  Orion and 1054 Galactic Centre mosaics in
  [mosaics.md § 5](mosaics.md#5-colour-mosaics-of-a-nebula-or-a-crowded-field-1083-1054)).
- The diagonal stripes are the same in all four sky maps, so they come
  from the inputs, not from the sky fit. They may be detector row
  striping, which `--destripe` removes (see
  [stacks-and-mosaics.md](../reference/stacks-and-mosaics.md#row-destriping---stack-destripe---destripe));
  not checked here.

## 5. Do the fluxes agree?

<p align="center"><img src="../img/mosaic_1084_sky_modes_flux.jpg" width="520" alt="star flux ratio roman-mosaic / L3"></p>

Sources detected at ≥ 30σ in both the L3 coadd and the `--sky match`
mosaic, matched within 0.22″, photometry in an r = 1.1″ aperture with a
local sky annulus (1.8–2.6″):

- **169 sources: roman-mosaic / L3 = 0.879 (median), 3.4 % MAD.** The
  same for all four `--sky` modes, because the local annulus removes the
  sky offset. So the plot shows `--sky match` only.
- **The ratio is `roman-mosaic`'s zero-point correction, SCA by SCA.**
  `roman-mosaic` scales each SCA by its own `zp_k` (in
  `mosaic_inputs.csv`; the WFI flux-scale correction of
  `roman-zp-correct`). L3 doesn't. Per SCA, the median ratio sits on that
  SCA's `zp_k` (dashed lines):

  | SCA | sources | median ratio | `zp_k` |
  | --- | --- | --- | --- |
  | 1 | 45 | 0.789 | 0.785 |
  | 2 | 34 | 0.892 | 0.874 |
  | 4 | 10 | 0.920 | 0.900 |
  | 5 | 70 | 0.876 | 0.871 |

  The remaining 0.4–2 % is about the size of the L-flat. Within SCAs 2 and
  5 the scatter is 1.1 % (MAD), so most of the 3.4 % overall comes from
  SCA 1's much larger correction (0.26 mag). `--no-zp-correction
  --no-flat-correction` would give L3's flux scale.
- **1207 sources ≥ 30σ in the L3 coadd, 885 in the mosaic; 773 of the L3
  detections have no mosaic counterpart.** Most are the single-pixel
  speckles you can see in the L3 panel (hot pixels, cosmic rays).
  `roman-mosaic` masks these with the DQ array and `--clean`.

## 6. Look at it in Pixel Clarity (and the browser)

Each mosaic folder has a HiPS made by `roman-mosaic`:
`$OUT/mosaics/sky_match/prog01084_filter_F158_dither01_n06/prog01084_filter_F158_dither01_n06_hips/`.
Open that folder in Pixel Clarity (VS Code) to pan, zoom and set the stretch
by eye. With more than one filter on one grid (`--write-grid`, then
`--grid-from`), Pixel Clarity puts them in one RGB view, and the colours you
pick can be exported and replayed at full resolution by `roman-zoom` /
`roman-hips --color-json`: see [pixel-clarity-colour.md](pixel-clarity-colour.md).
Without Pixel Clarity:

```bash
roman-zoom $OUT/mosaics/sky_match/prog01084_filter_F158_dither01_n06
# open .../prog01084_filter_F158_dither01_n06_zoom/index.html
```

## Which one should I use?

- **L3 coadd** (`roman-fits --coadd`): fastest way to get a stacked image
  of a whole visit, nothing to install beyond this repo, no L2
  download. It has no WFI flux-scale correction, which shows as SCA-to-SCA
  steps in both sky and star fluxes (0.26 mag on SCA 1 here). It also
  keeps hot pixels and cosmic rays that `roman-mosaic` masks.
- **`roman-mosaic`**: several visits or programs on one grid, gap filling
  from dithers, your choice of sky handling, the flux-scale correction and
  L-flat, HiPS for Pixel Clarity. Costs the L2 download (~214 MB per SCA
  file) and a few minutes per mosaic.

## Reproduce the plots

The figures above come from two short scripts (not part of the package).
[`scripts/docs/plot_sky_modes.py`](../../scripts/docs/plot_sky_modes.py)
reprojects the L3 FITS onto the `roman-mosaic` grid (`reproject_interp`),
measures the sky inside each SCA footprint (`mosaic_footprint.csv`), and
does aperture photometry with `photutils`.
[`scripts/docs/plot_sky_dither.py`](../../scripts/docs/plot_sky_dither.py)
makes the 64 × 64 px block-median sky maps and reads the pair differences
from `mosaic_overlaps.csv`.

```bash
python scripts/docs/plot_sky_modes.py $OUT $OUT/plots          # sections 2–5
python scripts/docs/plot_sky_dither.py $OUT/dither $OUT/plots  # section 4b
```
