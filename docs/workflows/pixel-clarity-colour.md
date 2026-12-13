# Colour images styled in Pixel Clarity: mosaics → HiPS → Pixel Clarity → roman-zoom / roman-hips

Pick the colours by eye in Pixel Clarity, then make the full-resolution
products with exactly those colours. You can use any number of filters
(four in the example), each with its own limits, stretch, contrast, bias and
colour. The JSON that Pixel Clarity exports holds all of it, and
`roman-zoom --color-json` and `roman-hips --color-json` read it.

```mermaid
flowchart LR
    A["roman-mosaic<br/>--write-grid / --grid-from<br/>one folder per filter"] --> B["&lt;label&gt;/&lt;label&gt;_hips/<br/>FITS tiles, MJy/sr<br/>(written by roman-mosaic)"]
    B --> C["Pixel Clarity (VS Code)<br/>open the HiPS folders in RGB mode<br/>set colours by eye"]
    C --> D["Export colour settings<br/>mosaic_color.json"]
    D --> E["roman-zoom --color-json<br/>full-res browser pyramid<br/>(index.html, opens from disk)"]
    D --> F["roman-hips --color-json<br/>colour HiPS<br/>(Aladin, any HiPS viewer)"]
    A --> E
    B --> F
```

## 1. Make the mosaics and their HiPS

Put every filter on **one grid** if you can. roman-zoom then reads the
pixels as they are, with no resampling. HiPS are always on one grid
(HEALPix), so Pixel Clarity doesn't need this.

```bash
roman-mast --check-token     # optional: no token is needed for public data
# one grid for every filter of the selection
roman-mosaic --program 1054 --execution-plan 3 --group-by filter --write-grid grid.json
# each filter on it; roman-mosaic writes <label>/<label>_hips/ (FITS + PNG) too
roman-mosaic --program 1054 --execution-plan 3 --group-by filter --grid-from grid.json \
    --tiles sci --compress
```

For many filters or a big field, run this on SLURM (`slurm/submit_groups.sh`,
[mosaics.md](mosaics.md) section 5). Mosaic folders made before
roman-mosaic wrote HiPS: run `roman-hips <mosaic dirs> --format fits` first.

## 2. Set the colours in Pixel Clarity

Open the `<label>_hips` folders in Pixel Clarity in RGB mode. Give each
filter a colour, limits and a stretch. Use the colour-mix, contrast, bias
and saturation controls until it looks right.

## 3. Export the colour settings

Use Pixel Clarity's colour export. You get a JSON file like
[tests/data/pixel_clarity_mosaic_color.json](../../tests/data/pixel_clarity_mosaic_color.json)
(the file from issue #223):

| Field | What it means |
| --- | --- |
| `format`, `version` | `pixel-clarity-color`, 2. Other formats are refused |
| `channels[]` | One per filter: `color` (its name), `filter`, `lo` / `hi` (limits in the HiPS units, MJy/sr), `stretch` (name + formula), `contrast`, `bias`, `invert`, and `curve` (those steps tabulated, 1024 points) |
| `channels[].mix` | How much of this channel goes into red, green and blue, e.g. yellow = `[0.4, 0.5, 0]` |
| `channels[].inputs[]` | The folder it came from (`file`: `filter_F184_n84_hips`), and `gain` / `offset` applied to the pixels first |
| `look` | Saturation boost on the final 8-bit colours (`saturation`, `floor`: no boost on pixels darker than the floor) |
| `requireAll` | `true`: a pixel missing in any filter is left blank |
| `pipeline` | The recipe in words. roman-zoom/roman-hips follow it step by step |

## 4a. Full-resolution browser pyramid: `roman-zoom --color-json`

```bash
O=$ROMAN_PHOT_OUTPUT_ROOT     # or the output_root in your config.ini
# the folder holding the mosaics: each channel is found by its folder name
roman-zoom --color-json mosaic_color.json $O/01054/mosaics --format html,tiff
# or the mosaic folders (or their _hips folders) one by one, any number
roman-zoom --color-json mosaic_color.json $O/01054/mosaics/filter_F*_n*
# a 6' box only, built on local disk and copied to S3 as one tar
roman-zoom --color-json mosaic_color.json $O/01054/mosaics --near <RA> <DEC> --radius 3 \
    --work-dir --dest s3://bucket/prefix
```

Writes `<json name>_<filters>_zoom/index.html` (e.g.
`mosaic_color_f184-f158-f129-f087_zoom/`) next to the mosaic folders. Open
it in a browser from disk. The folder also holds a copy of the JSON
(`pixel_clarity_color.json`), so you can make it again. With `--format tiff`
the JSON goes into the TIFF's ImageDescription too.

## 4b. Colour HiPS: `roman-hips --color-json`

```bash
roman-hips --color-json mosaic_color.json $O/01054/mosaics
cd $O/01054/mosaics/mosaic_color_f184-f158-f129-f087_hips && python -m http.server
# then open http://localhost:8000/ (Aladin Lite)
```

PNG tiles (transparent where blank; `--format jpg` for smaller files, black
where blank) for every order, each coloured from that order's FITS tiles,
as Pixel Clarity draws them.

## How the inputs are found

Each channel's `inputs[].file` is the HiPS folder Pixel Clarity opened,
`<mosaic label>_hips`. Each PATH can be a mosaic folder, a `<label>_hips`
folder inside one, or a folder that holds mosaic folders. The channel goes
to the folder whose label matches. If no folder matches the name, it goes
to the only folder with the channel's filter. Folders not in the file are
listed and ignored. A channel with no folder, or with two, stops the run and
lists the folders it found.

## What roman-zoom does with the grids

- **Same grid (`--grid-from`)**: pixel (x, y) of every filter is used as is.
- **Different grids**: each filter is resampled onto the grid of the biggest
  mosaic through the two WCS (normalized bilinear, NaN where it has no data).
  On a synthetic field the colours match the one-grid run to a median of
  2 counts out of 255. 95 % of pixels are within 9 counts. The differences
  are interpolated noise and star peaks.
- No cross-correlation shift between filters (unlike `roman-zoom --rgb`):
  Pixel Clarity puts the HiPS on the sky by WCS alone, and this keeps the
  two the same.

## Does it match Pixel Clarity?

The recipe on real data is the Carina (1059) picture in
[mosaics.md](mosaics.md). The numbers below are a code check, not an
example: they compare two implementations of the recipe pixel by pixel on a
made-up 4-filter field (3000 × 2400 px, labels and levels as in the example
file), where every pixel value is known.

- A second version of the recipe, written separately in plain Python (one
  pixel at a time, from the file's `pipeline` text), gives the same 8-bit
  colours as `roman-zoom --color-json` on all 19,713 random pixels tested.
  0 differ. The 287 blank pixels (no F087 there) are background.
- The `curve` in the example file equals its `stretch`, `contrast` and
  `bias` to 5e-6 (the file's 5-digit rounding). So the file is read the way
  Pixel Clarity wrote it.
- The colour HiPS tiles equal the recipe applied to the channels' FITS tiles
  (unit test).
- Not yet checked against a screenshot from Pixel Clarity itself on real
  data.

## Things to know

- `--color-json` ignores `--stretch` and the other display flags: the file
  sets everything.
- Pixel Clarity's `mosaic.sky` (sky subtraction) and `fluxCalibrated` are
  not copied. If either is on in the file, a warning is printed and the
  mosaics' own MJy/sr values are used.
- The zoom is drawn at the mosaic's 0.11″ pixels, and Pixel Clarity at the
  HiPS's 0.1006″ pixels. Bilinear smoothing makes HiPS noise ~20 % lower, so
  the faintest sky can look a little smoother in Pixel Clarity than in the
  zoom.
- Speed: 48 Mpx (8000 × 6000, 4 filters, one grid) took 8 s and 0.94 GB of
  RAM on a 10-core, 7 GB dev container. A full 512 Mpx field should take ~1.5 min. Peak
  RAM grows with the mosaic width (4 filters × 1024 rows × width × 4 bytes),
  so expect ~1.5–2 GB.
- `--clip-to-scas` and `--rgb` don't combine with `--color-json`.
