# Workflow: a gap-filled mosaic, and a look at it in the browser

Several exposures of a dithered field on one sky grid, chip gaps filled,
then panned and zoomed in a web browser. Real program 1084 (F158), run on
2026-10-07 in an 8 GB container. Reference:
[stacks-and-mosaics.md](../reference/stacks-and-mosaics.md).

```bash
roman-mast --check-token     # optional: no token is needed for public data
```

```
roman-mosaic --list          which exposures form which group (nothing streamed)
roman-mosaic                 one mosaic per group: tiles, binned FITS, PNG, HiPS
roman-mosaic --from-tiles    a new look at a finished mosaic, no MAST
roman-zoom                   a tile pyramid you open in the browser
roman-hips                   HiPS tiles for Aladin / Pixel Clarity, filters on one sky grid
```

## Start here: a 5-filter colour mosaic of Carina (1059)

<p align="center"><img src="../img/mosaic_1059_carina_5filter.jpg" width="640" alt="Five-filter Roman colour mosaic of a 6 arcminute field in the Carina nebula"></p>
<p align="center"><em>6′ × 6′ of the Carina nebula around 10:36:53.7 −58:37:03, program 1059
(2026-10-23), 18 exposures per filter. F062 blue, F106 azure, F129 green, F158 orange,
F213 red. Made with the commands below (<code>roman-zoom --color-json</code>, binned ×3).</em></p>

Real program 1059, run on 2026-12-13 with no MAST token. Four commands:
a grid, the mosaics, colours chosen by eye, and the picture.

```bash
# 1. One 6' north-up grid that every filter will share (reads one exposure's WCS, ~1 min)
roman-mosaic --program 1059 --group-by filter --near 159.223629 -58.617608 --box 6 6 \
    --north-up --write-grid grid_1059_6arcmin.json

# 2. Which group number is which filter?
roman-mosaic --program 1059 --group-by filter --near 159.223629 -58.617608 --box 6 6 --list
#   1. filter_F062  2. F087  3. F106  4. F129  5. F158  6. F184  7. F213  8. F146  (18 exposures each)

# 3. The five mosaics, one per filter (each 4-7 min, 15 input SCAs, 3275 x 3274 px at 0.11")
for g in 1 3 4 5 7; do
  roman-mosaic --program 1059 --group-by filter --groups $g \
      --grid-from grid_1059_6arcmin.json --near 159.223629 -58.617608 --box 6 6 \
      --sky overlap --out-dir mosaics
done

# 4. The colour picture, with colours set in Pixel Clarity (12 s, 239 tiles + a TIFF)
roman-zoom --color-json examples/carina_1059_color.json mosaics --format html,tiff
```

- **`--sky overlap`, not the default `--sky match`.** `match` takes each
  SCA's own median as its sky, but in Carina that median is mostly nebula,
  different on every SCA, so it left faint SCA-shaped steps (section 5.3).
  `overlap` solves the offsets from where the SCAs overlap.
- **Step 4's colours** came from opening the five mosaics in Pixel Clarity
  as one colour mosaic (each filter its own hue, MTF stretch, saturation
  2.5) and exporting its colour settings:
  [examples/carina_1059_color.json](../../examples/carina_1059_color.json).
  Step by step: [pixel-clarity-colour.md](pixel-clarity-colour.md).
- **How close is it to Pixel Clarity?** Against Pixel Clarity's own
  export of the same view: median difference 5–6 counts of 255. The
  brightest areas come out up to ~13 counts less warm, because Pixel
  Clarity's warmth (0.28 here) is not in the exported settings.
- On SLURM, step 3 is one array task per filter
  (`#SBATCH --array=1,3,4,5,7`, `--groups $SLURM_ARRAY_TASK_ID`; 8 CPUs,
  32 GB was plenty).

The sections below go through each step in more detail, on 1084, 1083 and 1054.

## 1. Which exposures go together?

```bash
roman-mosaic --program 1084 --pass 2 --filter F158 --list
```

Exposures are grouped by `--group-by dither` (the default): same program and
filter, boresight within 10′ and roll within 1° of the group's first
exposure. Each group becomes one mosaic. A dithered tiling of the sky splits
into several groups; pass `--group-by none` to put everything selected on
one grid.

## 2. A small mosaic first

The whole pass is 12 exposures and takes ~11 min and ~9 GB of scratch for
one exposure per pointing (PR #58). For a first look, crop to a few
arcminutes around one position; only the SCAs that reach it are streamed:

```bash
roman-mosaic --program 1084 --pass 2 --filter F158 --exposures 1,4 \
    --near 264.35 73.184 --radius 4 --north-up --out-dir /data/mosaics
```

This took 3 min 31 s:

```
prog01084_filter_F158_dither01_n03: 4366x4366 px, 13 input SCAs (0 left out), covered 19 Mpx, ≥2 exposures on 80.3%, 2.3 min
prog01084_filter_F158_dither02_n01: 4365x4365 px, 4 input SCAs (0 left out), covered 15 Mpx, ≥2 exposures on 0.0%, 0.9 min
```

- By 2026-10-07 "pass 2" of 1084 matched two execution plans (02 and 05),
  so `--exposures 1,4` picked 4 exposures in two dither groups. Add
  `--execution-plan` to pin one.
- The log gives each member's offset from the first exposure (here
  −187″/+86″ and −388″/−259″) and, per input SCA, where it landed on the
  grid.
- `--sky match` (default) puts every input SCA's sky on the group median
  (0.1466 MJy/sr here), so SCA-shaped steps don't show.

What is in `prog01084_filter_F158_dither01_n03/`:

| File | What it is |
| --- | --- |
| `tiles/*_xNNyNN.fits` | full resolution (0.11″/px) in 4096-px tiles: SCI (MJy/sr), ERR, NEXP |
| `*_bin1.fits`, `*_bin1.png` | the whole mosaic at the chosen bin (auto: < 8192 px), PNG with title, compass, colorbar |
| `*_nexp_bin1.png` | how many exposures cover each pixel |
| `mosaic_members.csv`, `mosaic_inputs.csv` | members, and per input SCA: offsets, registration, sky offset |
| `mosaic_footprint.csv` | the first exposure's SCA outlines on the grid |

The PNG shows the mosaic north-up, with the empty corners outside every
footprint. A faint diagonal step across the middle is where one pointing's
edge falls; with only 3 exposures the overlap is thin there.

## 3. A different look, without MAST

```bash
roman-mosaic --from-tiles /data/mosaics/prog01084_filter_F158_dither01_n03 \
    --stretch sqrt --hi-pct 99.9 --bin 2
```

`--from-tiles` reads the finished tiles and re-draws only the PNG (seconds).
Use it to change the stretch, the bin, crop with `--near`, or keep only the
first exposure's SCA outlines with `--clip-to-scas`. `roman-color
--mosaic-dir` (grayscale) and `--blue/--green/--red-mosaic` (RGB from three
filters' mosaics) read the same folders; see
[roman-color.md](../reference/roman-color.md).

## 4. Pan and zoom in the browser

```bash
roman-zoom /data/mosaics/prog01084_filter_F158_dither01_n03
# then open prog01084_filter_F158_dither01_n03_zoom/index.html
```

This took 3 s for this 19 Mpx mosaic (444 JPEG tiles, 10 MB). The page
works from `file://`: scroll to zoom, RA/Dec under the cursor, a go-to box,
and the SCA outlines. Right-click a galaxy or star for "what is this?":
the nearest SIMBAD, Gaia DR3 and NED objects, links to Aladin Lite /
SIMBAD / Gaia / NED, and an Aladin Lite panel showing the same sky (DSS2,
2MASS, ...) at the same scale and orientation, with the Roman picture as a
layer you can fade or blink against the survey (the mosaic's HiPS at full
resolution when the folder is served over http). The full 12-exposure pass (28323 × 18070 px, 512 Mpx)
took 18 s and ~1 GB (PR #105). `--format mbtiles,tiff` writes the same
pyramid for map viewers or as one BigTIFF.

## 5. Colour mosaics of a nebula or a crowded field (1083, 1054)

Three filters of a whole execution plan, on one grid, with no detector
outlines, then one full-resolution RGB in the browser. Real programs 1083
plan 3 (Orion, 24 exposures per filter) and 1054 plan 3 (Galactic Centre,
84 exposures per filter), run 2026-10-08/09 on the `hpc-big-mem-st` SLURM
partition (1 TB RAM and a 14 TB local `/scratch` per node).

```
roman-mosaic --list          which group number is which filter
roman-mosaic --write-grid    one grid for all the filters (reads one exposure's WCS)
submit_groups.sh             one SLURM task per filter: roman-mosaic --grid-from ... --sky overlap
roman-zoom --rgb             the three mosaics as one RGB tile pyramid
```

### 5.1 Which group is which filter?

```bash
roman-mosaic --program 1083 --execution-plan 3 --group-by filter --list
```

```
  1. filter_F213: 24 exposure(s), 24 pointing(s), 432 SCA files
  2. filter_F062: 24 exposure(s), 24 pointing(s), 432 SCA files
  3. filter_F106: 24 exposure(s), 24 pointing(s), 432 SCA files
  ...
```

`--group-by filter` puts every exposure of one filter in one mosaic, even
across dither groups. The numbers are what `--groups` takes (`1-3`).
For 1054 plan 3: 1 = F062, 2 = F184, 3 = F213 (84 exposures each, 1453–1512
SCA files).

### 5.2 One grid for the three filters

`roman-zoom --rgb` puts pixel (x, y) of the three mosaics in one RGB
pixel, with no resampling, so the three must be on **exactly the same
grid**. By default each mosaic plans its own grid from its first exposure.
That is what gives

```
rgb: green (filter_F106_n24) is not on the blue mosaic's grid: make the three with
roman-mosaic --grid-from the same --write-grid file ...
```

so write the grid once and give it to every filter:

```bash
roman-mosaic --program 1083 --execution-plan 3 --group-by filter --groups 1-3 \
    --write-grid grids/1083_p3_grid.json
```

```
grid: 55301x57824 px (3198 Mpx) → grids/1083_p3_grid.json
  filter_F213_n24: inputs reach 3101 Mpx (56 GB of scratch at most)
  filter_F062_n24: inputs reach 3101 Mpx (56 GB of scratch at most)
  filter_F106_n24: inputs reach 3101 Mpx (56 GB of scratch at most)
```

- It took about a minute: only the first exposure's WCS is read.
- The grid covers every selected group, so list the filters you will
  combine (`--groups 1-3`), or leave `--groups` out for all of them.
- `--north-up`, `--pixel-scale` and `--near` apply here, not later:
  `--grid-from` ignores the first two. `--near` can still crop a shared
  grid later, and the crops still line up.
- 1054 plan 3: 111589 × 109679 px (12 240 Mpx, about 220 GB of scratch
  per filter).

### 5.3 Sky levels: why `--sky overlap`

Each detector is calibrated slightly differently, so with `--sky keep`
every SCA shows as a rectangle, a few hundredths of a MJy/sr brighter or
fainter than its neighbours. The default `--sky match` sets each SCA's
median to a common level. That works on a sparse field, but in Orion each
SCA's median is mostly nebula. `match` then removes real emission
differently on every SCA, and the steps come back.

`--sky overlap` measures each SCA only against the SCAs it overlaps, on
the same sky. One fit then gives an offset per SCA that makes the overlaps
agree. The nebula is not touched, and the average level stays as
calibrated. On an 8′ crop of 1083 F106 (first test it this way, 2 min):

```bash
roman-mosaic --program 1083 --execution-plan 3 --group-by filter --groups 3 \
    --grid-from grids/1083_p3_grid.json --near 83.148 -5.7588 --radius 8 \
    --sky overlap --out-dir /data/tests/ov
```

```
sky overlap: 23 input(s), 60 overlapping pair(s) (≥ 50 common 8x8 blocks)
sky overlap: 60/60 pair(s) used; pair differences rms 0.0222 → 0.00146 MJy/sr; offsets rms 0.021 [1 s]
filter_F106_n24: done in 2.1 min, 23 input SCA(s)
```

Compared side by side, with a high-pass filter of each mosaic (each pixel
minus the median of its surroundings) to show any edge: with `keep` every
SCA outline is there. With `overlap` they are gone, and the nebula looks the
same.

Check that the offsets are a detector property, not noise. One SCA should
get about the same offset in each of its exposures:

```python
import pandas as pd
d = pd.read_csv('/data/tests/ov/filter_F106_n24/mosaic_inputs.csv')
print(d.groupby('in_sca').sky_offset.agg(['mean', 'std', 'count']))
```

Here the scatter within an SCA was 0.003–0.008 MJy/sr, while SCAs differ by
about ±0.03 (SCA 1 +0.042, SCA 12 −0.026). `--sky overlap-gain` also fits a gain per SCA. On this faint crop it
gave gains that changed from one exposure to the next for the same SCA
(SCA 1: 0.94 ± 0.05): too little brightness range to measure one.

**Now the bright core.** The same test on a 10′ crop around the
Trapezium in F213 (`--near 83.8187 -5.3897 --radius 10`, 35 input SCAs,
4.5 min each):

```
--sky overlap                     pair differences σ 0.414 → 0.131 MJy/sr (MAD); offsets rms 0.36
--sky overlap-gain                pair differences σ 0.0602 → 0.0269 MJy/sr (MAD); offsets rms 0.0636, gains rms 0.0747
--sky overlap-gain --feather 100  pair differences σ 0.0494 → 0.0182 MJy/sr (MAD); offsets rms 0.0479, gains rms 0.0744
```

Here the gains repeat for one SCA to 0.007 while SCAs differ by 0.078,
and offsets alone change by 0.076 MJy/sr between exposures of one SCA. In
bright emission the detectors differ by a factor, not a constant. So:

| Field | Use |
| --- | --- |
| Faint sky, sparse or faint nebulosity | `--sky overlap` |
| Bright extended emission (1083 Orion, 1054 Galactic Centre) | `--sky overlap-gain --feather 100` |

`--feather 100` blends whatever is left over the outer 100 px of each SCA.

### 5.4 The three filters on SLURM

```bash
cd /path/to/roman-mast-tools
PARTITION=hpc-big-mem-st MEM=300G ROMAN_SCRATCH=/scratch/$USER \
  slurm/submit_groups.sh roman-mosaic --program 1083 --execution-plan 3 \
    --group-by filter --groups 1-3 --grid-from grids/1083_p3_grid.json \
    --max-mpix 3500 --sky overlap-gain --feather 100 --tiles sci --compress \
    --out-dir $ROMAN_PHOT_OUTPUT_ROOT/01083/mosaics
```

```
[group-batch] task 0: group 1 filter_F213 (24 exp, 432 SCA files)
[group-batch] task 1: group 2 filter_F062 (24 exp, 432 SCA files)
[group-batch] task 2: group 3 filter_F106 (24 exp, 432 SCA files)
submit_groups.sh: group 0-2 -> array 11810; report 11811, run dir .../_runs/groups-20261009T020247Z
```

| Setting | Why |
| --- | --- |
| `ROMAN_SCRATCH=/scratch/$USER` | The working arrays go there (`/scratch/$USER/roman-groups-<jobid>`, removed when the task ends). Without it they go to `/tmp`, and the first try failed after a minute: `scratch needs up to 55.8 GB, only 36.0 GB free in /tmp` |
| `MEM=300G` | Up to 3 tasks share a 1 TB node. The default 16G is meant for one WFI field |
| `--max-mpix 3500` | The shared grid is 3198 Mpx, above the default 1500. 1054 needs 13000 |
| `--sky overlap-gain --feather 100` | Section 5.3 (bright nebula). It needs one job per mosaic, so no `--split` |
| `--tiles sci --compress` | SCI-only RICE tiles are all `roman-zoom --rgb` reads (~2–3 bytes/px) |

Scratch per task = 18 bytes per covered grid pixel + ~134 MB per input SCA
for `--sky overlap`. That is ~56 + 58 GB for a 1083 filter and
~220 + 200 GB for a 1054 filter. Logs are in `<run dir>/logs/`. A failed or
killed task is rerun with the same settings by
`slurm/submit_groups.sh --retry <run dir>` (raise `MEM` / `TIME` in front of
it if it ran out). A task killed hard (time limit, node lost) can leave its
`/scratch/$USER/roman-groups-<jobid>` folder behind. Check with
`srun -p hpc-big-mem-st -w <node> ls /scratch/$USER`.

The output folders get the same name with any `--sky`, so a rerun replaces
the previous mosaic.

### 5.5 One RGB pyramid

```bash
O=$ROMAN_PHOT_OUTPUT_ROOT
# blue, green, red: shortest wavelength first
roman-zoom --rgb $O/01054/mosaics/filter_F062_n84 $O/01054/mosaics/filter_F184_n84 \
    $O/01054/mosaics/filter_F213_n84
# then open 01054/mosaics/_n84_f062-f184-f213_rgb_mosaic_zoom/index.html
```

```
_n84_f062-f184-f213_rgb_mosaic: 444 tiles, 13 MB, 0.1 min
  html: .../01054/mosaics/_n84_f062-f184-f213_rgb_mosaic_zoom/index.html
```

That was a 4′ crop (4365 × 4366 px), 24 s. The stretch is roman-color's
per-channel asinh (`--blue-limits`/`--green-limits`/`--red-limits LO HI` in
MJy/sr to set it by hand), and green and red are shifted by a whole-pixel
offset measured against blue (`--no-shift` to skip it).

### 5.6 HiPS for Aladin and Pixel Clarity

The three 1043 mosaics (F062, F129, F213, pass 1, 2 exposures each) are on
different grids. As HiPS they are on the same HEALPix pixels, so one command
makes the colour version too. (roman-mosaic now writes each filter's
`<label>_hips/` itself, unless `--no-hips`; `roman-hips --rgb` then reuses
them and only makes the colour tiles. The log below is from before that,
when it made the three first.)

```bash
roman-hips --rgb prog01043_filter_F062_dither01_n02 prog01043_filter_F129_dither01_n02 \
    prog01043_filter_F213_dither01_n02
cd prog01043_dither01_n02_f062-f129-f213_rgb_hips && python -m http.server
# then open http://localhost:8000/ (Aladin Lite)
```

```
prog01043_filter_F062_dither01_n02: 8692x13980 px at 0.1100"/px → HiPS order 12 (512-px tiles, 0.1006"/px), fits → .../prog01043_filter_F062_dither01_n02/prog01043_filter_F062_dither01_n02_hips
prog01043_filter_F062_dither01_n02: 676 candidate order-12 tiles from finite pixels of the bin-2 FITS
prog01043_filter_F062_dither01_n02: order 12: 550 tiles, 580 MB
prog01043_filter_F062_dither01_n02: orders 11-0: 155, 46, 17, 7, 3, 2, 2, 2, 2, 2, 1, 1 tiles
prog01043_filter_F062_dither01_n02: 790 tiles, 833 MB, 0.4 min → ...
... (F129, F213 the same)
[rgb] hips blue: bkg=0.1294  rms=0.01923  limits=[0.1102, 0.7065]  asinh
[rgb] hips green: bkg=0.1647  rms=0.02622  limits=[0.1384, 0.8201]  asinh
[rgb] hips red: bkg=1.309  rms=0.0554  limits=[1.254, 2.417]  asinh
rgb: 790 tiles, 417 MB, 0.2 min → .../prog01043_dither01_n02_f062-f129-f213_rgb_hips
```

73 s in all (~20 s per filter, 11 s for the colour tiles), 0.33 GB of RAM. Each filter's own HiPS
(`<mosaic>/<label>_hips/`, FITS tiles in MJy/sr) is what Pixel Clarity
reads; open the folder in Aladin Desktop, or serve it as above.

### 5.7 Colours set in Pixel Clarity

To choose the colours by eye (any number of filters, each with its own
colour), open the `<label>_hips` folders in Pixel Clarity, export its colour
settings as JSON, then run `roman-zoom --color-json mosaic_color.json
$O/01054/mosaics` (browser zoom) or `roman-hips --color-json ...` (colour
HiPS). Step by step: [pixel-clarity-colour.md](pixel-clarity-colour.md).

## 6. Other ways to combine exposures

| You have | Use |
| --- | --- |
| Repeats at one pointing, and want photometry on the sum | `roman-fits --stack`, then `roman-phot --stack-dir` |
| A small dither, and want the result on the first exposure's 18 SCA grids | `roman-fits --stack` (reprojected automatically when pointings differ by > 0.5 px) |
| Sub-pixel dithers, and want a finer grid | `roman-fits --stack --stack-oversample 2` (drizzle, 0.055″/px) |
| Many groups (a whole program) | `slurm/submit_groups.sh` on a SLURM cluster |

All are in [stacks-and-mosaics.md](../reference/stacks-and-mosaics.md),
with their results on 1031, 1055 (M13) and 1084.

## Things to know

- **Memory** stays flat with the number of exposures (scratch memmaps in
  `TMPDIR`, about 18 bytes per output pixel). Set `TMPDIR` (or
  `ROMAN_SCRATCH` on SLURM) to a disk with room: a full pass needs ~9 GB.
- **`--bin 1` on a full field** gives a PNG Pillow won't open (> 179 Mpx).
  Keep the default bin and use `roman-zoom` for full resolution.
- `roman-mosaic` writes its CSVs after the PNGs, so a PNG killed for memory
  loses them too; on a small machine, crop with `--near`.
- **SCA-shaped steps** on a nebula or crowded field: `--sky overlap`
  (section 5.3), not `--sky match`. They can't be fixed from the finished
  tiles: each mosaic pixel is already a sum of several SCAs.
- **`roman-zoom --rgb` needs one grid**: `--write-grid` once, `--grid-from`
  for every filter (section 5.2). For a binned colour PNG of mosaics on
  different grids, `roman-color --blue/--green/--red-mosaic` resamples.
