# Workflow: a gap-filled mosaic, and a look at it in the browser

Several exposures of a dithered field on one sky grid, chip gaps filled,
then panned and zoomed in a web browser. Real program 1084 (F158), run on
2026-10-07 in an 8 GB container. Reference:
[stacks-and-mosaics.md](../reference/stacks-and-mosaics.md).

```bash
export MAST_API_TOKEN=$(cat ~/.mast_token)
```

```
roman-mosaic --list          which exposures form which group (nothing streamed)
roman-mosaic                 one mosaic per group: tiles, binned FITS, PNG
roman-mosaic --from-tiles    a new look at a finished mosaic, no MAST
roman-zoom                   a tile pyramid you open in the browser
```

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

<p align="center"><img src="../img/mosaic_1084_f158.jpg" width="420" alt="1084 F158 mosaic, 3 exposures"></p>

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
and the SCA outlines. The full 12-exposure pass (28323 × 18070 px, 512 Mpx)
took 18 s and ~1 GB (PR #105). `--format mbtiles,tiff` writes the same
pyramid for map viewers or as one BigTIFF.

## 5. Other ways to combine exposures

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
