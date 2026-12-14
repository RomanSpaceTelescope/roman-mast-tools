# roman-mast-tools

Tools for Roman Space Telescope WFI commissioning:

- find exposures on MAST and stream them straight into memory (no bulk download);
- look at them, as FITS, PNGs, colour composites, mosaics and browser zooms;
- run photometry on every SCA, then merge, vet and trend catalogs across a program;
- calibrate L1 ramps, fit detector non-linearity, and trend engineering telemetry.

The workflows below were run against production MAST on real commissioning
data (programs 1024, 1043, 1062, 1084 and the 1039/1063 ice monitor). Each
shows the commands, what came out and how long it took. The re-checks
are dated 2026-10-07; the full walk-throughs are in [docs/](docs/README.md).

---

## Install

```bash
git clone https://github.com/RomanSpaceTelescope/roman-mast-tools.git
cd roman-mast-tools
python -m venv .venv && source .venv/bin/activate
pip install -e .
```

Two things are easy to get wrong:

- `astroquery` **must** be the fork pinned in `pyproject.toml`; only that one
  has the `read_product` call used for streaming.
- Install `crds` for calibrated zeropoints. Without it every `zp_ab` is 27.5,
  and only a Python warning says so.

After pulling changes that add a module, run `pip install -e .` again.
Details, conda, Windows and checks: [INSTALL.md](INSTALL.md).

## MAST token

Every MAST search and every Engineering DB query needs a token, including
for public programs. Only local files (`--l2-dir`, `roman-view-sca` on a
folder or `s3://` path) work without one.

1. Sign in at <https://auth.mast.stsci.edu/token> and create a token with
   Roman access.
2. Keep it out of the repo, e.g. in `~/.mast_token` (`chmod 600`).
3. Give it to the tools through the environment:

```bash
export MAST_API_TOKEN=$(cat ~/.mast_token)
```

A file `mast_api_token.txt` in the current folder also works.

`roman-phot`, `roman-color` and the program tools write under an output
root from `config.ini` (`--config FILE`, else `~/config.ini`, else
`./config.ini`):

```bash
python -c "
import roman_datamodels, romancal, astroquery, fsspec, matplotlib
from astroquery.mast import MastMissions
print('roman_datamodels', roman_datamodels.__version__)
print('romancal        ', romancal.__version__)
print('astroquery      ', astroquery.__version__)
print('OK')
"
```

All commands below assume the `roman-mast-tools` environment is active.

This installs the following command-line tools:

| Command | Purpose |
| --- | --- |
| `roman-mast` | Query and list Roman observations from MAST |
| `roman-fits` | Stream WFI SCAs to FITS files or a DS9 mosaic |
| `roman-asdf` | Download the ASDF files themselves to `<root>/<program>/l2/` (or into a roman-phot exposure folder's `l2/`), names unchanged |
| `roman-mast-watch` | Watchdog: polls MAST for new Roman WFI data and keeps a weekly Markdown log of what ran, where it pointed (DSS picture with the SCAs) and a picture from MAST's L3 previews |
| `roman-diff`, `roman-ratio` | A − B or A / B of two selections (SCAs or whole exposures, MAST or local), as L2-shaped ASDF + statistics |
| `roman-metadata` | Export per-SCA ASDF metadata to CSV |
| `roman-view-sca` | Stream and visualize a single SCA (DS9 or matplotlib) |
| `roman-phot` | Batch aperture photometry across all SCAs of an exposure |
| `roman-color` | Build an RGB composite of one SCA or the full focal plane from three filters; display in DS9 and/or save a PNG |
| `roman-telem` | Query Roman telemetry mnemonics from the MAST Engineering DB |
| `roman-telem-plot` | Plot telemetry CSV/Parquet with optional grouping |

---

## Authentication

MAST authentication is only required for **private programs** and **all
telemetry queries**. Public observation data (including the tutorial
dataset) is accessed anonymously via S3.

### MAST observations (`roman-mast`, `roman-fits`, `roman-view-sca`, `roman-phot`, `roman-metadata`)

```bash
export MAST_API_TOKEN=your_token_here
```

### Telemetry (`roman-telem`)

The MAST Engineering Database requires a token:

```bash
export MAST_API_TOKEN=your_token_here
```

### Getting a token

1. Visit the [MAST Portal](https://auth.mast.stsci.edu/)
2. Sign in with your STScI account
3. Go to **Settings → API Tokens**
4. Generate a new token and save it securely

---

## Quick Start

```bash
# 1. List available exposures
roman-mast --program 1039

# 2. Stream exposure 1 to FITS files
# First you need to run "ds9&" in your terminal
roman-fits --program 1039 --execution-plan 2 --pass 4 --observation 7 \
    --exposures 1 --to ds9

# 3. View a single SCA using matplotlib
roman-view-sca --display mpl \
    --program 1039 --execution-plan 2 --pass 4 --observation 7 --exposure 1 --sca 11
```

---

## `roman-mast` — Query and Stream from MAST

`roman_mast.py` is the foundation of the stack. Every other tool builds on
its streaming primitives.

### Basic usage

```bash
# List all exposures for a program/pass
roman-mast --program 1039 --execution-plan 2 --pass 4 --observation 7

# List only the per-SCA L2 cal files for a specific detector
roman-mast --program 1039 --execution-plan 2 --pass 4 --observation 7 --detector wfi04 --sca-only --list

# See every supported product kind (cal, uncal, cat, cat_sca, coadd, gw, ...)
roman-mast --list-kinds

# Fetch a specific set of product kinds
roman-mast --program 1039 --execution-plan 2 --pass 4 --observation 7 --kinds cal,cat_sca --list
```

### Python API

```python
from roman_mast import list_data, print_summary

# All filters are optional
res = list_data(program=1039, execution_plan=2, pass_=4, observation=7, sca_only=True)
print_summary(res)

# Stream one exposure into memory — key is a 1-based index or (visit_id, exposure) tuple
af_dict = res.stream(1)                       # 1-based index from print_summary
# af_dict = res.stream(('0103900004001001007', 1))   # or tuple form

# One-liner: stream → FITS files on disk
res.to_fits(1, out_dir='output/')

# One-liner: stream → DS9 mosaic (DS9 must be running)
res.to_ds9(1)
```

`res.stream(...)` returns `{sca: AsdfFile}`. `res.to_fits(...)` and
`res.to_ds9(...)` accept the same key. See `roman_fits.py` for details.

### Filter reference

| Filter | Type | Description |
| --- | --- | --- |
| `program` | int | APT program ID (e.g. `114`) |
| `pass_` | int | Pass within the execution plan (kwarg is `pass_` because `pass` is a Python keyword; on the CLI it's `--pass`) |
| `execution_plan` | int | Execution plan within the program |
| `segment` | int | Segment within the pass |
| `observation` | int | Observation within the segment |
| `visit` | int | Visit within the observation |
| `detector` | str/int | `'WFI04'`, `'wfi04'`, or `4` |
| `visit_id` | str | Full 19-digit ID or wildcard, e.g. `'0103900004*'` |
| `exposure` | int | Matches last 4 digits of `observation_id` |
| `optical_element` | str | e.g. `'F062'`, `'F129'` |
| `exposure_type` | str | e.g. `'WFI_IMAGE'`, `'WFI_DARK'` |
| `product_type` | str | `'l2'` (per-SCA) or `'p_visit_coadd'` (mosaic tiles) |
| `sca_only` | bool | Shortcut for `product_type='l2'`; drops mosaic tiles |
| `data_level` | 1 / 2 / `'gw'` / `None` | 1 → `_uncal`, 2 → `_cal`, `'gw'` → `_gw`, `None` → all kinds |
| `kinds` | list or `'all'` | Explicit product-kind list (see `--list-kinds`). Overrides `data_level`. |

### Useful CLI options

- `--list` — print matching exposures and exit
- `--kinds cal,cat_sca` / `--kinds all` — request specific product kinds
- `--list-kinds` — show every supported product kind
- `--enumerate-products` — hit MAST for the authoritative product list (slow; usually unnecessary)
- `--server URL` — override MAST server URL
- `--quiet`, `--color {auto,always,never}`, `--no-color`

---

## `roman-fits` — Stream WFI SCAs to FITS Files or DS9

`roman_fits.py` builds on `roman_mast` to stream all 18 SCAs of an exposure
straight into either FITS files (with SIP-approximated WCS headers) or a
DS9 WCS mosaic — plus optional L4 catalog overlays.

### Command line

Selection is two-step: `--program` / `--pass` / `--visit-id` / etc. find
the matching **exposures**, then `--exposures` picks which of those to
output.

```bash
# See what's available (no output yet)
roman-fits --program 1039 --execution-plan 2 --pass 4 --observation 7 --sca-only --list

# Write one exposure to disk as 18 FITS files under /tmp/wfi/v..._exp01/
roman-fits --program 1039 --execution-plan 2 --pass 4 --observation 7 --sca-only \
    --exposures 1 --to fits --out-dir /tmp/wfi

# RICE compressed
roman-fits --program 1039 --execution-plan 2 --pass 4 --observation 7 --sca-only \
    --exposures 1 --to fits --compress

# Multiple exposures — one v..._expNN/ folder each under --out-dir
roman-fits --program 1039 --execution-plan 2 --pass 4 --observation 7 --sca-only \
    --exposures 1-4 --to fits --out-dir /tmp/wfi

# Stream to DS9 (DS9 + pyds9 required, `ds9 &` running). Catalog parquet
# files + a combined .reg land in <cwd>/v..._exp01/catalog/
roman-fits --program 1039 --execution-plan 2 --pass 4 --observation 7 --sca-only \
    --exposures 1 --to ds9

# Only a subset of SCAs
roman-fits --program 1039 --execution-plan 2 --pass 4 --observation 7 --sca-only \
    --exposures 1 --scas 1-6 --to fits

# L3 visit coadds instead of per-SCA exposures (see "L3 visit coadds" below)
roman-fits --program 1043 --pass 1 --coadd --list
roman-fits --program 1043 --pass 1 --coadd --groups 1 --to mosaic
```

### Output layout

Each run drops **one folder per exposure** under `--out-dir` (default cwd):

```
<out-dir>/v{visit_id}_exp{NN}/
    metadata_{visit_id}_exp{NN}.csv    # unless --no-metadata
    catalog/                            # ds9 mode, unless --no-catalog
        r..._wfi{NN}_..._cat.parquet    # one per SCA that has a catalog
        catalog_{visit_id}_exp{NN}.reg  # DS9 regions from all catalogs
    sca_{NN}.fits                       # fits mode
```

### Useful options

- `--to {fits,ds9}` — output mode (default `fits`)
- `--exposures 1` / `1,3,5` / `1-4` / `all` — which matching exposures to output
- `--scas 4` / `1-6` / `1,3,5` — restrict to a subset of SCAs
- `--compress` — write RICE-tiled `.fits.fz`
- `--sip-degree N` — SIP polynomial degree for gwcs → FITS WCS (default 4, accurate to ~0.1 pixel across a Roman SCA)
- `--no-metadata`, `--metadata-dir` — control the per-exposure metadata CSV
- `--no-catalog`, `--catalog-radius`, `--catalog-color`, `--catalog-extended-color`, `--catalog-label`, `--catalog-show-labels`, `--catalog-include-flagged`, `--catalog-dir`
- `--ds9-target NAME` — DS9 XPA target name
- `--no-dq-overlay` — skip the DQ bad-pixel overlay in DS9
- `--workers N` — concurrent SCA streams (default 8)
- `--coadd` — L3 visit coadds instead of per-SCA exposures (next section)

### L3 visit coadds (`--coadd`)

MAST serves each L3 visit coadd (one visit, one filter) as ~100 skycell
tiles: 5000x5000 px at 0.055"/px, in MJy/sr, ~33 MB each. Tiles of one
projection cell share a pixel grid and overlap by 200 px, so roman-fits
joins them exactly by integer offsets (tiles from a neighbouring projection
cell are reprojected onto the first one).

```bash
# One row per visit + filter ('#' is what --groups takes)
roman-fits --program 1043 --pass 1 --coadd --list

# Show the tiles a selection would use, with skycell names and centres
roman-fits --program 1043 --pass 1 --coadd --groups 1 --near 294.32 46.40 --radius 3 --list

# Whole visit coadd: stitched FITS + quick-look PNG (auto bin: 8x for a full visit)
roman-fits --program 1043 --pass 1 --coadd --groups 1 --to mosaic --out-dir /tmp/l3

# Full resolution around a position; PNG only
roman-fits --program 1043 --pass 1 --coadd --groups 1 --near 294.32 46.40 --radius 3 \
    --bin 1 --to png --out-dir /tmp/l3

# The tiles themselves, one FITS each (exact TAN WCS, BUNIT, SKYCELL, DATE-BEG/END)
roman-fits --program 1043 --pass 1 --coadd --groups 1 --skycells '292p46x59y6*' --to fits
```

- `--groups SPEC` — visit coadds by `#` from `--list` (`1`, `1,3`, `2-5`)
- `--skycells LIST` — skycell names or patterns (`292p46x55y68`, `292p46x5*`)
- `--near RA DEC` / `--radius ARCMIN` — tiles covering a position
- `--to mosaic|png|ds9` — stitched FITS + PNG, PNG only, or DS9; `--to fits` writes one FITS per tile
- `--bin N|auto` — block-average factor for the stitched image (auto: under 8192 px)
- `--max-tiles N` — refuse larger downloads (default 200)

Output goes to `<out-dir>/coadd/r{program}_p_v{visit}_{filter}/`. The PNG is
north up, east left, asinh from sky - 1 sigma to the 99.5th percentile
(at most sky + 50 sigma).
A stitched view is capped at ~2.5 GB of memory; roman-fits says which
`--bin` to use when a selection is bigger.

### Python API

```python
from roman_fits import to_fits_files, to_ds9, download_catalogs
from roman_mast import list_data

res = list_data(program=1039, execution_plan=2, pass_=4, observation=7, sca_only=True)
exposure = res.exposures[0]

# Stream materialized data models {sca: DataModel}
af_dict = res.stream(1)

# Write per-SCA FITS files
to_fits_files(af_dict, exposure, out_dir='output/', compress=False)

# Or pipe every SCA into DS9 as one WCS mosaic
to_ds9(af_dict, exposure, dq_overlay=True)

# Fetch L4 per-SCA catalog parquets for overlay
catalog_paths = download_catalogs(exposure, missions=res.missions)
to_ds9(af_dict, exposure, catalog_paths=catalog_paths)
```

### SIP WCS notes

Roman ships a `gwcs` object per SCA. DS9 / classic astropy consume FITS
headers only, so we approximate `gwcs → FITS SIP` via
`wcs.to_fits_sip(degree=sip_degree)`. The default `degree=4` is accurate
to ~0.1 pixel across a Roman SCA — plenty for DS9 mosaicking and typical
aperture photometry.

---

## `roman-mosaic` — Gap-Filled Sky Mosaics Straight from MAST

`roman-fits --stack` keeps products on detector footprints, so the chip gaps stay
empty. `roman-mosaic` resamples every selected exposure onto **one** sky grid per
group, so gap-filling dithers fill the gaps, and writes products for looking at
the sky. Groups use the same `--group-by` fields as roman-fits (default `dither`:
same program + filter, boresights within 10').

```bash
roman-mosaic --program 1084 --filter F158 --list           # groups + members, nothing streamed
roman-mosaic --program 1084 --filter F158                  # one mosaic per dither group
roman-mosaic --program 1084 --filter F158 --near 264.35 73.18 --radius 4 --north-up
```

Per group (`<out-dir>/<label>/`, default `<output_root>/<program>/mosaics/`):
`tiles/*.fits` (full resolution, SCI + ERR + NEXP, 4096 px), `<label>_binN.fits`
(whole mosaic, block-averaged), `<label>_binN.png` (quick look with N/E compass),
`<label>_nexp_binN.png` (exposures per pixel), `mosaic_members.csv`,
`mosaic_inputs.csv` (one row per input SCA: sky level, weight, registration)
and `mosaic_footprint.csv` (the first exposure's SCA outlines on the grid),
plus `<label>_hips/`, the mosaic as HiPS for Aladin and Pixel Clarity (see
[`roman-hips`](#roman-hips--mosaics-as-hips-aladin-pixel-clarity); `--no-hips`
skips it).

Re-render the PNG later from the tiles on disk, with other display settings,
without streaming anything (`--stretch asinh|sqrt|log|linear`, `--lo-sigma`,
`--hi-pct`, `--hi-sigma`, or `--lo` / `--hi` in MJy/sr; the same flags set the
PNG of a new mosaic). The new PNG goes next to the old one, named after the
settings (`<label>_bin8_sqrt_hi99.9p.png`):

```bash
roman-mosaic --from-tiles <out-dir>/<label> --stretch sqrt --hi-pct 99.9 --bin 8
roman-mosaic --from-tiles <out-dir>/<label> --near 264.35 73.18 --radius 2   # full-res crop
roman-mosaic --from-tiles <out-dir>/<label> --clip-to-scas   # first exposure's SCAs only
```

`roman-color` reads the same folders (`--mosaic-dir` for grayscale,
`--blue-mosaic/--green-mosaic/--red-mosaic` for RGB), see below.

To look at the whole mosaic at full resolution in a web browser, add `--zoom`
(to a new mosaic or to `--from-tiles`); see [`roman-zoom`](#roman-zoom--very-large-images-in-a-web-browser).

- The grid is native 0.11"/px, aligned with the first exposure's detectors
  (`--north-up` for north up; it costs up to 2x the resampling memory).
- Data are in MJy/sr (each SCA's PHOTMJSR). `--sky match` (default) sets every
  input SCA's sky to the group median so detector outlines don't show.
- Each input SCA is registered against what is already on the grid (affine
  fit in 1024-px tiles); inputs still > 0.5 px off are left out.
- `--destripe` (here) and `--stack-destripe` (`roman-fits --stack`) subtract
  each input SCA's row stripes before resampling: one offset per detector row,
  measured from the clipped sky of the 32 readout channels and high-passed
  along y over `--destripe-window` rows (default 513), so sky gradients and
  extended light stay. On 1084 F158 the stripes are ~0.0017 DN/s rms per
  exposure and ~80 % the same in every exposure (a fixed detector row
  pattern), so stacking alone does not remove them. Rows where the channels
  disagree (crowded fields: M13) are left mostly alone. Off by default;
  `stripe_rms` (DN/s) goes to `mosaic_inputs.csv` / `stack_alignment.csv`.
- Peak RAM (~1.5-2.5 GB) does not grow with the number of exposures: the sums
  live in memmaps in TMPDIR (18 bytes per grid pixel, ~9 GB for a full field
  with 3' dithers; `--scratch-dir` to move them). Streaming dominates the run
  time: about 10 s per SCA file with 3 workers.
- Many groups (a whole program)? `slurm/submit_groups.sh roman-mosaic <args>`
  runs one SLURM array task per group; the same works for
  `roman-fits --stack --group-by ...`. See
  [slurm/README.md](slurm/README.md#stacks-and-mosaics-one-task-per-group).

---

## `roman-zoom` — Very Large Images in a Web Browser

A full-field mosaic at native resolution is ~28000 x 18000 px. As one PNG
it is too big for browsers and most viewers (Pillow refuses > 179 Mpx).
`roman-zoom` cuts it into a pyramid of 256-px tiles, like an online map, so
a viewer only loads what is on screen. It reads a roman-mosaic folder, any
2-D FITS image (stacks, `--fits` cut-outs, L2 SCAs) or an image already
rendered (roman-color RGB PNGs, ...).

```bash
roman-zoom <out-dir>/<label>                         # mosaic → <label>/<label>_zoom/index.html
roman-zoom <out-dir>/<label> --format html,mbtiles,tiff --stretch sqrt
roman-zoom <out-dir>/<label> --near 264.35 73.18 --radius 6 --clip-to-scas
roman-zoom stack/sca_04.fits                         # FITS: same stretch flags, its WCS for RA/Dec
roman-zoom rgb_full.png                              # PNG/JPEG/TIFF: used as is
roman-mosaic --from-tiles <out-dir>/<label> --zoom   # same as the first line, plus the PNG
roman-zoom --color-json mosaic_color.json <out-dir>  # colours set in Pixel Clarity, any number of filters
```

| `--format` | what you get | opens in |
|---|---|---|
| `html` (default) | `<name>_zoom/index.html` + `tiles/{z}/{x}/{y}.jpg` | any web browser, straight from disk, or copy the folder to any web server |
| `mbtiles` | `<name>.mbtiles`: the same tiles in one SQLite file | tile servers (tileserver-gl, mbview), QGIS; one file to hand around |
| `tiff` | `<name>_pyramid.tif`: tiled pyramidal BigTIFF | QGIS/GDAL, vips, QuPath, Fiji (needs `pip install tifffile`) |

The browser viewer pans and zooms down to single pixels, shows RA/Dec under
the cursor (TAN + SIP, same as astropy), goes to a typed position, draws the
first exposure's SCA outlines, and has the colorbar and N/E compass. The
address bar keeps the view, so a link can point at one spot. Leaflet (the
viewer library) is loaded from unpkg.com, so the page needs internet access.
Mosaics and FITS use roman-mosaic's display flags (`--stretch`, `--lo-sigma`,
`--hi-pct`, `--hi-sigma`, `--lo/--hi`), with limits measured on
full-resolution pixels. JPEG tiles by default (`--tile-format png` for
lossless, ~2x bigger). A 512 Mpx mosaic takes ~20 s, ~1 GB of RAM and ~200 MB
of tiles (~10000 files).

---

## `roman-hips` — Mosaics as HiPS (Aladin, Pixel Clarity)

HiPS is the tiled all-sky format of Aladin (Desktop and Lite) and other sky
viewers, and what Pixel Clarity is to read. `roman-hips` resamples a
roman-mosaic folder onto HEALPix tiles: float32 FITS tiles in MJy/sr, PNG
previews, a coverage map, `properties` and an Aladin Lite page. All HiPS share
one sky grid, so filters line up pixel for pixel; `--rgb` makes a colour HiPS
from three mosaics on any grids. New `roman-mosaic` runs already write
`<label>/<label>_hips/` (FITS + PNG), so `roman-hips` is for older mosaic
folders, other formats or stretches, and colour.

```bash
roman-hips <out-dir>/<label>                          # → <label>/<label>_hips/
roman-hips <F062 dir> <F129 dir> <F213 dir> --format fits
roman-hips --rgb <F062 dir> <F129 dir> <F213 dir>     # colour HiPS (blue, green, red)
roman-hips --color-json mosaic_color.json <out-dir>   # colour HiPS with Pixel Clarity's colours
cd <out-dir>/<label>/<label>_hips && python -m http.server   # Aladin Lite at http://localhost:8000/
```

Colours picked by eye in Pixel Clarity (on these HiPS) and exported as JSON
are read by `roman-zoom --color-json` and `roman-hips --color-json`: see
[docs/workflows/pixel-clarity-colour.md](docs/workflows/pixel-clarity-colour.md).

A 512 Mpx mosaic takes ~80 s and 0.35 GB of RAM (~3000 tiles, 3.6 GB with FITS
and PNG). Details: [docs/reference/stacks-and-mosaics.md](docs/reference/stacks-and-mosaics.md#roman-hips-mosaics-as-hips-aladin-pixel-clarity).

---

## `roman-l1-batch` — L1 → L2 with romancal, on SLURM

For programs MAST has only as L1 ramps (e.g. 1024). Lists the L1 SCA files
(MAST `product_type` UNCAL) without an archive L2, downloads each, runs
romancal's full `ExposurePipeline` on it, and writes the files MAST would
have (`_cal`, `_wcs`, `_cat`, `_segm`) to
`$ROMAN_PHOT_OUTPUT_ROOT/<program>/l2/<exp_label>/`, plus `cal_files.txt`
lists that `roman-phot --uri-file` and `slurm/submit.sh --uri-list` read.

```bash
ROMAN_PHOT_ENV=/shared/roman/env.sh slurm/submit_l1.sh --program 1024 --limit 1   # one SCA file
ROMAN_PHOT_ENV=/shared/roman/env.sh slurm/submit_l1.sh --program 1024             # the rest
roman-l1-batch calibrate r..._uncal.asdf --out-dir out/                            # one local ramp
```

Details (sizing, CRDS, retries): [slurm/README.md](slurm/README.md#l1--l2-with-romancal-one-task-per-sca-file).

---

## `roman-catalog` + `roman-catalog-force` — Program Catalog on SLURM

After roman-phot has run on a program, rebuild its merged source catalog and
the forced photometry as three chained jobs: catalog → forced array → merge.
Example: 1043, execution plan 3, written to `catalog_ep3/` so the existing
`catalog/` is kept.

```bash
export ROMAN_PHOT_ENV=$HOME/env.sh
P=$ROMAN_PHOT_OUTPUT_ROOT/01043; OUT=$P/catalog_ep3; mkdir -p $OUT/logs

# Check the selection first (one line per exposure)
roman-catalog $P --execution-plan 3 --list

# 1. Catalog (run_tool.sbatch doesn't take roman-catalog, so --wrap); reuse the Gaia cache
J1=$(sbatch --parsable --job-name=catalog --partition=cpun-2xlg --cpus-per-task=8 --mem=28G \
  --time=04:00:00 -o $OUT/logs/catalog-%j.out \
  --wrap "source $ROMAN_PHOT_ENV; roman-catalog $P --execution-plan 3 --out-dir $OUT --gaia-cache-dir $P/catalog/gaia_cache")

# 2. Forced photometry: 32 tasks share the SCA files round robin (any array size works)
J2=$(sbatch --parsable --dependency=afterok:$J1 --array=0-31 -o $OUT/logs/forced-%A_%a.out \
  slurm/run_tool.sbatch roman-catalog-force $P --catalog-dir $OUT --slurm-array)

# 3. Merge the part files into $OUT/forced/ (runs even if some tasks failed)
sbatch --dependency=afterany:$J2 -o $OUT/logs/merge-%j.out \
  slurm/run_tool.sbatch roman-catalog-force $P --catalog-dir $OUT --merge
```

The other selections (`--pass`, `--filter`, `--after`, ...) work the same way.
If forced tasks fail, submit the array again: finished units are skipped
(`--redo` measures them again), then merge again.

---

## `roman-view-sca` — Stream and Visualize a Single SCA

Thin wrapper around `roman_mast` + `roman_fits` for interactive single-SCA
exploration, with optional 2D polynomial background subtraction and
aperture photometry.

### Input modes

1. **Direct S3 or local path** — pass positional `uri` + `filename`.
2. **MAST query** — pass `--program` / `--pass` / etc. plus `--sca N`.

### Display modes

- `--display ds9` — overlay in DS9 (DS9 + XPA must be running). Default.
- `--display mpl` — matplotlib figure (headless-friendly).

### Examples

```bash
# Stream WFI11 from the public tutorial dataset (anonymous S3)
roman-view-sca --display mpl \
    s3://stpubdata/roman/nexus/soc_simulations/tutorial_data/roman-2026.2/ \
    r0003201001001001004_0001_wfi11_f106_cal.asdf

# Local cache
roman-view-sca --display mpl \
    ./cache r0003201001001001004_0001_wfi11_f106_cal.asdf

# Same, with 2D polynomial background subtraction (model + residuals figure)
roman-view-sca --display mpl --bkg \
    s3://stpubdata/roman/nexus/soc_simulations/tutorial_data/roman-2026.2/ \
    r0003201001001001004_0001_wfi11_f106_cal.asdf

# Background + aperture photometry together (shares the same polynomial fit)
roman-view-sca --display mpl --bkg --phot \
    s3://stpubdata/roman/nexus/soc_simulations/tutorial_data/roman-2026.2/ \
    r0003201001001001004_0001_wfi11_f106_cal.asdf

# MAST query mode — pick SCA 4 of exposure 1
roman-view-sca --program 1039 --execution-plan 2 --pass 4 --observation 7 --exposure 1 --sca 4 --display ds9

# Connect to a specific DS9 by XPA target name
roman-view-sca --program 1039 --execution-plan 2 --pass 4 --observation 7 --exposure 1 --sca 1 --ds9 myds9

# Save a matplotlib PNG (headless)
roman-view-sca --display mpl --phot-out phot.csv \
    ./cache r0003201001001001004_0001_wfi11_f106_cal.asdf
```

### Photometry parameters (`--phot`)

| Flag | Default | Meaning |
| --- | --- | --- |
| `--fwhm N` | 1.5 | Source FWHM in pixels |
| `--det-sigma N` | 10.0 | DAOStarFinder detection threshold σ |
| `--aper N` | 2.5 | Aperture radius (× FWHM) |
| `--annulus-inner N` | 6.0 | Inner sky annulus radius (× FWHM) |
| `--annulus-outer N` | 8.0 | Outer sky annulus radius (× FWHM) |
| `--snr-threshold N` | 5.0 | Minimum SNR to keep a source |
| `--bkg-poly-degree N` | 3 | 2D polynomial degree for background fit |
| `--phot-out PATH` | — | Write photometry table to a CSV |

Display polish: `--channels` (H4RG 32-channel grid), `--grid` (8×8 section
grid + labels), `--scale zscale`, `--cmap viridis`, `--sip-degree 4`,
`--no-dq`.

---

## `roman-phot` — Batch Aperture Photometry Across All 18 SCAs

Streams every SCA of an exposure in parallel, runs source detection +
aperture photometry with `photutils`, and writes a combined per-source CSV
plus a per-SCA summary. Optional focal-plane mosaics (background + source
density + image thumbnails).

### Input modes

- **MAST query** — same filters as `roman-mast` (`--program`, `--pass`,
  `--exposures`, `--scas`, …). Forces `--sca-only`.
- **URI file** — plain text, one S3 (or local) URI per line, `#` comments OK.
- **`--remake-mosaics <mosaic_data.npz>`** — regenerate PNG mosaics from a
  previous run without re-doing photometry.

### Examples

```bash
# One line per S3 URI:
#   s3://stpubdata/roman/.../r0103900004001001007_0001_wfi01_f106_cal.asdf
#   s3://stpubdata/roman/.../r0103900004001001007_0001_wfi02_f106_cal.asdf
#   ...
roman-phot --uri-file my_exposure.txt

# Or query MAST directly (no URI file needed)
roman-phot --program 1039 --execution-plan 2 --pass 4 --observation 7 --exposures 1

# Photometry tuning
roman-phot --uri-file my_exposure.txt \
    --fwhm 1.5 --det-sigma 10 --snr-threshold 5

# Also emit per-SCA CSVs
roman-phot --uri-file my_exposure.txt --per-sca

# Background + source-density + image mosaics
roman-phot --uri-file my_exposure.txt --bkg-mosaic --image-mosaic

# Re-render mosaics from a saved .npz (no re-run of photometry)
roman-phot --remake-mosaics r0103900004001001007_0001/mosaic_data.npz
```

### Processing parameters

The defaults are Maxime Rizzo's notebook settings (`DEFAULT_PHOT_PARAMS` in
`roman_phot.py`). `roman-phot-batch` and the `slurm/` scripts use the same
parser, so batch runs get these unless you pass a flag.

| Flag | Default | Meaning |
| --- | --- | --- |
| `--fwhm N` | 1.5 | PSF FWHM in pixels |
| `--det-sigma N` | 10.0 | Detection threshold for point sources (σ) |
| `--det-sigma-extended N` | 3.0 | Detection threshold for extended sources (σ) |
| `--max-ellipticity N` | 0.30 | Max ellipticity to classify as a point source |
| `--aper N` | 2.5 | Aperture radius (× FWHM) |
| `--annulus-inner N` | 10.0 | Sky annulus inner radius (× FWHM) |
| `--annulus-outer N` | 15.0 | Sky annulus outer radius (× FWHM) |
| `--snr-threshold N` | 5.0 | Minimum SNR to keep a point source (0 = off) |
| `--no-psf-phot` | off | Use aperture fluxes for point sources and bright stars instead of the ePSF fit |

### Point-source and bright-star fluxes

Point sources and bright stars are measured the same way: the per-SCA
effective PSF (`roman_epsf`) is fitted to each star, flux and position,
in a 7x7 px box. Only DQ-saturated pixels (grown by 1 px) and bad pixels
are left out of the fit. When a star's core is saturated, the fit moves
to the 25x25 px ePSF stamp with a free local sky, so the unsaturated
wings measure the flux. One factor per SCA (`psf_flux_scale` in the
summary: median aperture-corrected / ePSF flux over clean stars with
SNR >= 50) keeps the existing flux scale and zeropoint.

Aperture photometry could not do this for bright stars. The 8 px
saturation mask covers the whole 3.75 px aperture, and the sky annulus
sits in the star's own halo, so bright-star magnitudes were NaN or too
faint, and the magnitude histogram broke where the bright-star table
took over.

Columns in `point_sources.csv` and `bright_stars.csv`:

- `flux_corrected`, `flux_corrected_err`, `mag_ab`, `mag_err`: the ePSF flux on the aperture-corrected scale.
- `flux_aper`, `flux_aper_err`, `mag_aper`, `mag_aper_err`: the aperture values these used to hold.
- `flux_psf`, `flux_psf_err`, `snr_psf`: the raw ePSF fit.
- `x_psf`, `y_psf`: the fitted position.
- `psf_chi2r`: reduced chi-squared of the fit.
- `psf_masked_frac`: fraction of the star's model flux that fell on masked pixels.
- `psf_box`: fit box size (7 or 25 px).
- `flux_method`: `psf`, or `aper` where the fit failed.
- `psf_fit_flag`: `extrapolated` when more than 90 % of the flux was masked (about 0.15 mag too faint on 1043 F158), `failed` when the fit failed.

Without an ePSF (`--no-epsf`, or too few stars), the aperture fluxes are
kept.

### ePSF library (`--epsf-lib`, `roman-epsf-lib`)

By default each SCA's ePSF is rebuilt from that exposure's own stars. An
ePSF library is built once from exposures you choose and then used for
every run: 9 ePSFs per filter and SCA (a 3x3 grid of zones), each from up
to 200 stars taken in turn from every exposure collected.

```bash
# 1. Collect clean stars from the exposures you trust (catalogs unchanged).
roman-phot --program 1043 --execution-plan 3 --epsf-lib-add ~/epsf_lib
# 2. Build (or rebuild) the library; --programs / --exclude / --since / --until pick the stars.
roman-epsf-lib build ~/epsf_lib
roman-epsf-lib status ~/epsf_lib
# 3. Detect and PSF-fit with it.
roman-phot --program 1062 --execution-plan 1 --epsf-lib ~/epsf_lib
```

To add data later, run step 1 on the new exposures and step 2 again: the
stars of every earlier run are kept in `LIB/stars/`. A run can use the
library and add to it at once (`--epsf-lib LIB --epsf-lib-add LIB`).

Step 1 also saves 81 px stamps of the brightest stars, saturated ones
included. Step 2 stacks them and joins that wing onto every zone's core,
so one ePSF out to 40 px fits faint and saturated stars alike, and
roman-phot fits a saturated star over a box that grows with its saturated
core (`--no-wings` builds the old 25 px ePSFs). The build report has EE,
ellipticity and central-pixel flux per zone (`FILTER_zones.csv`,
`FILTER_epsf_stats.png`).

To choose build options, `roman-epsf-lib build LIB --out DIR ...` writes a
build next to the library, `roman-epsf-lib compare` fits several builds (or
roman-phot's per-exposure ePSFs, or the CRDS model from `roman-epsf-lib
crds`) to the same held-out stars, and `roman-epsf-lib inspect` draws every
star with its residual and flags the ones with neighbours or hits
(docs/reference/epsf-library.md).

With `--epsf-lib`, each star is fitted with the library ePSF interpolated
to its position, and point sources are detected with the middle zone's
ePSF as the smoothing kernel (a matched filter; the pass-1 threshold is
scaled so noise crosses it as often as with the `--fwhm` Gaussian;
`--no-epsf-lib-detect` keeps the Gaussian). Star/galaxy classification
still measures the PSF width on the exposure. SCAs or filters missing
from the library fall back to the exposure ePSF (`epsf_source` in the
summary).

Fit quality is reported for every run, library or not, from point
sources with SNR >= 50 fitted in the 7x7 box:

- `{exp}_psf_fit.csv`: one row per SCA zone (zone -1 = whole SCA):
  `chi2r_med`, `resid_frac` (summed |mean normalised residual| over the
  7x7 box: the fraction of flux the model gets systematically wrong),
  `core_resid` (> 0: the model is broader than these stars, < 0:
  sharper), `dx_med`/`dy_med` (fit minus catalogue position), the
  library's own values, and `flag`: `resid_high` (above 5 % and twice the
  library's value), `chi2_high` (twice the library's chi2), `few_stars`.
- summary columns `epsf_source`, `psf_fit_chi2r`, `psf_fit_resid`,
  `psf_fit_n_flagged`.

`roman-epsf-lib build` writes `LIB/epsf/FILTER/scaNN.fits` (cube of 9
ePSFs + ZONES and EXPOSURES tables) and, in `LIB/report/`,
`FILTER_zones.csv`, `FILTER_exposures.csv` (each contributing exposure's
stars fitted with the library; `resid_high` marks exposures whose PSF
differs, e.g. after a focus change, to drop with `--exclude`),
`FILTER_epsf_grid.png` and `history.csv`.

### Outputs

All outputs land in `{visit_id}_{exposure_num}/`:

| File | When | Contents |
| --- | --- | --- |
| `sources.csv` | always (if any sources) | Combined per-source table (all SCAs) with `sca`, `detector`, and photutils columns |
| `summary.csv` | always | Per-SCA statistics: `bkg_level_mjysr` (MJy/sr, initial sky level from `build_masks_and_background`), `bkg_rms` (MJy/sr), `bkg_fit_median`/`bkg_fit_mean` (DN/s, median/mean of the source-masked fine background map from `background_map_one_sca`), `n_sources`, … |
| `histograms.png` | unless `--no-hist` | Histograms of point-source `flux_corrected` and `snr` |
| `magnitudes.png` | unless `--no-hist` | `mag_ab` histogram of all stars (point sources + bright stars), bright stars highlighted |
| `sca{NN}.csv` | with `--per-sca` | Per-SCA source table |
| `bkg_mosaic.png` | with `--bkg-mosaic` | Focal-plane background map |
| `bkg_mosaic_full.png` | with `--bkg-mosaic` | Fine-resolution fitted-background mosaic |
| `source_mosaic.png` | with `--bkg-mosaic` | Focal-plane source density |
| `mosaic_data.npz` | with `--bkg-mosaic` | Raw arrays for `--remake-mosaics` |
| `image_mosaic.png` | with `--image-mosaic` | Focal-plane image thumbnails |
| `sca{NN}.png` | with MAST mode + `--bkg`/`--phot` | Per-SCA image with sources overlaid |
| `zodi_mosaic.png` | with `--bkg-mosaic`, unless `--no-zodi` | Predicted zodiacal light (MJy/sr) across the focal plane |
| `bkg_over_zodi_mosaic.png` | with `--bkg-mosaic`, unless `--no-zodi` | Measured background ÷ predicted zodi |
| `rbt_mosaic.png` | with `--bkg-mosaic`, unless `--no-rbt` | Predicted total sky from the STScI Roman Background Tool (MJy/sr) |
| `bkg_over_rbt_mosaic.png` | with `--bkg-mosaic`, unless `--no-rbt` | Measured background ÷ rbt predicted sky |

### Predicted zodiacal light (`roman-zodi`)

`roman-phot` predicts the zodiacal light each exposure should see, using
[zodipy](https://github.com/Cosmoglobe/zodipy) (the COBE/DIRBE dust model of
Kelsall et al. 1998, observer at Sun–Earth L2). The prediction is made at the
centre of every background-map superpixel, from each SCA's WCS and the
exposure start time, and averaged over the filter band.

- `summary.csv` gains `zodi_mjysr` (predicted), `bkg_fit_mjysr` (measured,
  from the source-masked background map) and `bkg_over_zodi` per SCA.
- `metadata.csv` gains focal-plane medians `zodi_exp_mjysr` and
  `bkg_over_zodi_exp`, plus `zodi_filter`, `zodi_model`, `zodi_extrap_frac`.
- The fitted-background mosaics quote the prediction in MJy/sr and DN/s;
  `mosaic_data.npz` stores the maps as `zodi_NN`.

`bkg_over_zodi ≈ 1` means the sky is what the zodiacal light alone explains.
Above 1 means extra light: stray light, or telescope thermal emission (large
in F184/F213, which zodipy does not model).

The DIRBE model starts at 1.25 µm. For F062, F087, F106 and the blue parts of
F129/F146 the 1.25 µm value is scaled by the solar colour (zodiacal light
there is scattered sunlight); `zodi_extrap_frac` is the fraction of the band
this covers. Expect these filters to be less certain than F158–F213.

Stand-alone, for any pointing and time:

```bash
roman-zodi --ra 268.0 --dec 65.5 --time 2026-09-20T12:00:00          # every filter
roman-zodi --filter F158 --csv pointings.csv                           # columns ra, dec, time
```

### Predicted total sky (`roman-rbt`)

`roman-phot` also predicts the whole sky background with the STScI Roman
Background Tool
([rbt.py](https://github.com/spacetelescope/roman_notebooks/blob/main/notebooks/background_visualization_tool/rbt.py)),
on the same superpixel grid. rbt reads a precomputed cache hosted at STScI
(one file per 0.46° HEALPix pixel, every day of the year) and adds three parts:

| Part | What it means |
| --- | --- |
| zodi | zodiacal light on that calendar day (Jan 1 = day 0) |
| ism | in-field galactic light (diffuse starlight scattered by dust) |
| thermal | Roman's own thermal emission (fixed spectrum, R. Ryan 2020); dominates F213 |

A NIRCam-based correction scales the model down below 1.67 µm (0.66× at
0.7 µm), as rbt does. `roman_rbt.py` re-implements rbt's data path (no
healpy needed) and matches rbt's spectra to machine precision; it adds band
averaging (same bands and weights as `roman-zodi`) and linear interpolation
between HEALPix pixel centres.

- `summary.csv` gains `rbt_mjysr` (total), `rbt_zodi_mjysr`, `rbt_ism_mjysr`,
  `rbt_thermal_mjysr` and `bkg_over_rbt` per SCA.
- `metadata.csv` gains `rbt_exp_mjysr`, `rbt_{zodi,ism,thermal}_exp_mjysr`,
  `bkg_over_rbt_exp`, `rbt_model` and `rbt_day`.
- `mosaic_data.npz` stores the total maps as `rbt_NN`.

The first use of a sky pixel downloads ~0.6 MB (about 10–20 files per
exposure); files are kept in `$ROMAN_RBT_CACHE` (default
`~/.cache/roman-mast-tools/rbt`). `--no-rbt` skips it.

```bash
roman-rbt --ra 268.0 --dec 65.5 --time 2026-09-20T12:00:00           # every filter
roman-rbt --filter F158 --csv pointings.csv                            # columns ra, dec, time
```

`roman-background` (was `plot_wfi_background.py`) adds a row of measured / rbt vs pitch and roll under
the zodipy row; `plot_bkg_vs_zodi.py --model rbt` and `plot_filter_summary.py`
show it too.

### Photometry parameters

Same defaults as `roman-view-sca` — see the table above.

Background-mosaic tuning: `--bkg-superpixel N`, `--bkg-superpixel-full N`,
`--bkg-mask-sigma N`, `--bkg-dilate N`, `--bkg-poly N`.

Concurrency: `--workers N` (default 8).

### Sharing the outputs

Batch outputs synced to `s3://smdc-rom-com-ops/rrn-ops/` can be searched, previewed and
downloaded from the Roman Research Nexus with
[`notebooks/phot_products/explore_phot_products.ipynb`](notebooks/phot_products/README.md).

---

## `roman-catalog` — One Photometric Catalog per Program

`roman-phot` writes catalogs per exposure. In a dithered or tiled program a
source appears in only some exposures, and in several filters.
`roman-catalog` cross-matches every detection on the sky and writes one row
per source: a Roman source ID, star/galaxy class, Gaia DR3 name when there is
one, and its flux and error in every exposure and filter.

Run it on the program folder `roman-phot` wrote (`{output_root}/{program}`).
No MAST access is needed apart from the Gaia query.

```bash
# What would be merged (no output)
roman-catalog /data/phot/01062 --list

# Everything in the program -> /data/phot/01062/catalog/
roman-catalog /data/phot/01062

# A subset: visit_id fields and filters, same N / N-M / N,M syntax as roman-mast
roman-catalog /data/phot/01062 --execution-plan 1 --pass 1-2 --filter F106,F158

# FITS or parquet instead of CSV; no Gaia query
roman-catalog /data/phot/01062 --format parquet --no-gaia
```

**Only merge exposures with a good WCS.** A WCS error larger than the match
radius splits each source into several. Check `gaia_recovered_frac` in the
exposures table; the tool warns when it is low.

To look at the result, see [`roman-catalog-plots`](#roman-catalog-plots--diagnostic-plots-for-a-program-catalog).

### How it works

1. **Collect** the point-source, bright-star and extended-source catalogs of
   every finished exposure (artifacts are left out). A folder without
   `{exp_label}_summary.csv` is an unfinished run and is skipped.
2. **Calibrate** every flux to microjansky with the zeropoint `roman-phot`
   used for that SCA (`zp_ab` in the summary), so exposures and filters
   compare directly.
3. **Match** exposure by exposure, deepest first, against the running mean
   positions. Detections closer than `--match-radius` (0.25") are one source,
   with at most one detection per source per exposure.
4. **Classify**: `class` is the majority vote of the source's detections
   (point or bright star = `star`, extended = `galaxy`, a tie = `ambiguous`).
5. **Name** with Gaia DR3. Gaia is queried in ~0.3° cells over the footprint
   (cached in `catalog/gaia_cache/`), moved to the program's median epoch with
   proper motions, and matched within `--gaia-radius` (0.3"), or
   `--gaia-radius-bright` (1") for saturated stars.
6. **Combine** per filter: inverse-variance mean flux, its error, AB magnitude,
   number of detections and reduced χ² (a variability / outlier flag). Bright
   stars count only with an ePSF flux; their aperture flux is lost under the
   saturation mask.

### Outputs (in `catalog/`, prefix = 5-digit program or `--name`)

| File | One row per | Contents |
| --- | --- | --- |
| `{prefix}_catalog.csv` | source | `roman_source_id` (e.g. `ROMAN J035453.43-495300.1`), `ra`, `dec`, `pos_rms_arcsec`, `class`, `n_det`, `n_point` / `n_bright_star` / `n_extended`, `gaia_source_id`, `gaia_name`, `gaia_sep_arcsec`, `gaia_g_mag`; per filter `{filter}_flux`, `_flux_err`, `_mag`, `_mag_err`, `_nobs`, `_chi2nu`; per exposure `{filter}_{visit_id}_{exp}_flux` and `_flux_err` |
| `{prefix}_detections.csv` | detection | `roman_source_id`, exposure, SCA, kind, catalog id, x/y, ra/dec, separation from the mean, flux (µJy), mag, flux method |
| `{prefix}_exposures.csv` | exposure | detection counts, median offset vs merged positions and vs Gaia (mas), `gaia_recovered_frac` (share of Gaia stars 14 < G < 20 in its coverage that it detected; ~0.85 for a good WCS) |

Fluxes are in µJy; NaN means not detected **or** not covered by that
exposure. `--format fits` is limited to 999 columns (about 450 exposures);
use CSV or parquet beyond that.

## `roman-catalog-plots` — Diagnostic Plots for a Program Catalog

Summarizes a `roman-catalog` catalog in a few standard plots and one table.
It reads only the catalog files (no MAST, no Gaia query) and takes seconds.

```bash
roman-catalog-plots /data/phot/01062                 # -> 01062/analysis/catalog_plots/
roman-catalog-plots /data/phot/01062 --filter F087,F106,F158
roman-catalog-plots /data/phot/01062 --cmd F087-F158 --ccd F087-F106:F106-F158
roman-catalog-plots /data/phot/01062/catalog/01062_catalog.csv --out-dir plots --only cmd,ccd
```

| File | What it shows |
| --- | --- |
| `{prefix}_cmd.png` | Hess diagrams (log density of color vs magnitude), one column per filter pair (adjacent filters by default), stars on top, galaxies below |
| `{prefix}_ccd.png` | Color-color diagrams for consecutive filter triplets, stars over galaxies |
| `{prefix}_counts.png` | Number counts per filter (N / deg² / mag) for all sources, stars, galaxies; the peak bin marks where detection becomes incomplete |
| `{prefix}_depth.png` | Mag error vs magnitude with the star and galaxy medians and the SNR 5 / 10 magnitudes (`*` = extrapolated with the background-limited slope past the faintest bin) |
| `{prefix}_repeat.png` | Each star detection minus the star's mean, with the observed scatter and the scatter its errors predict (needs `{prefix}_detections.csv`) |
| `{prefix}_gaia.png` | Roman minus Gaia RP vs Gaia G−RP for matched stars, with a running median; the value at G−RP = 0.8 is a zeropoint check |
| `{prefix}_sky.png` | Source density and number of filters across the footprint |
| `{prefix}_summary.csv` | Per filter: sources, stars, galaxies, area, count peak, 5σ / 10σ magnitudes (also with errors rescaled to the observed repeat scatter), repeat floor (mmag, scatter of one detection about the mean), faint-star error scale, Gaia RP offset and scatter |
| `{prefix}_repeat_exposures.csv` | Per exposure: median offset and scatter of its bright stars from their means (exposure-to-exposure zeropoint check) |

Colors use every filter's mag error < `--max-mag-err` (0.2, SNR 5). Magnitudes
are only as good as the zeropoints `roman-phot` used; with its fallback
`zp_ab = 27.5` the Gaia offset shows how far off they are.

## `roman-trend` — Photometry Trends Over Epochs

For programs that revisit one field (the 1043 ice monitor: every pass has one
visit per filter, four exposures back to back, same pointing and roll). It
reads the `roman-catalog` detections table (no MAST) and answers two questions:
how well do back-to-back exposures repeat, and how does each filter's flux
change from epoch to epoch, for the whole field, per SCA and per detector region.
`notebooks/photometry_trending.ipynb` does the same interactively.

```bash
roman-catalog /data/phot/01043 --execution-plan 3      # input: {prefix}_detections.csv
roman-trend /data/phot/01043                            # -> 01043/analysis/trend/
roman-trend /data/phot/01043 --filter F158,F213 --cell 512      # + per-cell trends and maps
roman-trend /data/phot/01043 --region 10:1024:2048:1024:2048    # one box on SCA 10
roman-trend /data/phot/01043 --ref-epoch "EP3 P2"               # change vs another epoch
roman-trend /data/phot/01043 --max-zp-offset 20                 # trend without outlier exposures
roman-trend /data/phot/01043 --drop-exposures F062:1             # without exposure 1 of every F062 visit
roman-trend /data/phot/01043 --color gaia                        # colour groups by Gaia G - RP
roman-trend /data/phot/01043 --flux aper_dumo --ice --cell 1024  # ice growth rate per SCA and cell (roman_ice)
```

| File | What it shows |
| --- | --- |
| `{prefix}_repeat.png` | Each star detection minus the star's mean in that visit (scaled to one detection), observed and expected ±1σ vs magnitude, per filter |
| `{prefix}_repeat_filters.csv` | Per filter: floor (scatter of one detection, bright unsaturated stars) and its expected value, faint-star pull scatter (1 = errors right), scatter of the exposure zeropoints about their visit |
| `{prefix}_repeat_mag.csv` | The same scatter per filter and 0.5 mag bin |
| `{prefix}_repeat_visits.csv` | The same statistics per filter and visit (does repeatability change over time?) |
| `{prefix}_repeat_exposures.csv`, `{prefix}_repeat_exposures.png` | Each exposure's zeropoint vs its visit (median of its stars with error < 20 mmag), by exposure number, with roman-phot's PSF width (`epsf_ee50`, `epsf_ee80`), PSF flux scale and background for that exposure |
| `{prefix}_trend.csv`, `{prefix}_trend.png` | Median flux change of stars vs the reference epoch (default the first), per filter and epoch: whole field (`sca` 0), per SCA, per cell (`cell_x`, `cell_y` with `--cell`) |
| `{prefix}_population.png`, `{prefix}_color_groups.csv` | The trend stars by colour group (default bluest − reddest filter, 3 equal-size groups): colour histogram, colour-magnitude, colour-colour, vs Gaia G − RP, magnitudes and SCAs per group |
| `{prefix}_trend_color.csv`, `{prefix}_trend_color.png` | The trend per colour group |
| `{prefix}_trend_vs_color.png`, `{prefix}_color_slope.csv`, `{prefix}_color_slope.png` | Each star's change vs its colour, and the colour term (slope, % per mag of colour) per filter and epoch |
| `{prefix}_trend_color_mag.csv`, `{prefix}_trend_color_mag.png` | Change per colour group and magnitude bin: tells a colour effect from a magnitude effect |
| `{prefix}_trend_cells_{filter}.png` | Focal-plane map of each cell's change at the last epoch minus the whole field's (needs `--cell`) |

An exposure far off the rest of its visit moves its epoch's mean: on 1043 the
first exposure of the first visit after the slew reads 0.1–0.2 mag faint (more
for bright stars) with a broader PSF in 3 of 4 passes. `--max-zp-offset MMAG` drops, per visit, the
exposure furthest from the others while it is more than MMAG off;
`--drop-exposures` drops exposures outright: `1` = exposure 1 of every visit,
`F062:1` = exposure 1 of the F062 visits only, `F062:1:EP3 P2` = that epoch
only, or a visit_id / exp_label (`--drop-list FILE` reads more from a file).
Dropped exposures leave the repeatability tables and the trend; the exposure
zeropoint table and plot keep them, marked.

A filter's median change mixes stars of every colour. `--color` (default the
bluest minus the reddest filter; `gaia` = Gaia G − RP) splits the trend stars
into `--color-groups` groups of equal size and fits each star's change against
its colour: the slope (colour term) is free of grey changes and of the epoch's
zeropoint error, so a loss that depends on wavelength inside the band shows up
there.

An epoch is a pass of the execution plan by default (`--epoch-by visit|day`
for other programs). Changes are in % of flux, positive = brighter, so ice
shows up as a growing negative %. Trend errors combine the stars' scatter with
the epoch's zeropoint error from its exposure-to-exposure scatter (that part does
not average down with more stars). Only point sources are used by default
(`--kinds point,bright_star` adds the saturated stars' ePSF fluxes). Cells follow
the 4096-pixel detector grid, so 128 is one readout channel; small cells hold
few stars (`--min-stars`, 10). The trend is only as stable as the zeropoints
`roman-phot` used: keep them the same for all epochs (don't mix CRDS and the
27.5 fallback).

## `roman-sky` — Where Every Program Points on the Sky

Walks every program folder in a `roman-phot` output root and puts all of them on
one all-sky map, in equatorial, galactic and ecliptic coordinates. The galactic
plane (with |b| = 10° lines), the ecliptic and the edges of the Roman continuous
viewing zones (|ecliptic latitude| = 54°) are always drawn. A second plot puts
every exposure on a pitch/roll map. It reads what `roman-phot` already wrote,
normally one small `*_metadata.csv` per exposure, so nothing has to be re-run.
For outputs older than the footprint columns it asks MAST, one query per program
(see below).

```bash
roman-sky /data/phot                          # -> /data/phot/analysis/sky/
roman-sky /data/phot --programs 1043,1062     # only some programs
roman-sky /data/phot --bin-deg 5              # coarser fields
roman-sky /data/phot --positions sources      # old outputs: read source tables, no MAST
roman-sky /data/phot --positions v1           # V1 pointing only (no footprints)
roman-sky /data/phot --workers 32             # more parallel reads on S3 / network mounts
```

Each program's exposures are grouped into fields: an exposure joins the field
whose first exposure is within `--bin-deg` (2°). Each field is one marker. A
program is a color plus a marker shape (8 colors × 9 shapes), and marker area
grows with the number of exposures. Positions come from each exposure's
sources: field centre = median source position, RA/Dec range = min/max of the
sources. `roman-phot` writes that footprint into `*_metadata.csv` (`src_ra_deg`,
`src_dec_deg`, `src_ra_min_deg` … `src_radius_deg`, `src_n`, `src_table`), so
`roman-sky` does not open the source tables.

Older outputs without those columns are placed from MAST instead: one query per
program folder under the root (darks excluded, one SCA per exposure, like
`roman-mast --program P --no-dark --detector 1`). MAST's V1 pointing and PA_V3
place all 18 SCAs (fixed offsets from V1, measured from MAST's own per-SCA
RA/Dec: within 4″), anchored on the SCA centre MAST lists. Field centre = mean
of the SCA centres, range = min/max over the SCA corners. This is the whole WFI
field, also where `roman-phot` ran on only some SCAs. The answers are cached in
`sky_mast_cache.csv`, so later runs query MAST only for programs with new
exposures. 21 programs (4741 exposures) take ~35 s the first time, 2 s after.
MAST also gives these exposures PA_V3, so they get pitch/roll too. It needs a
MAST token (`MAST_API_TOKEN`).

Exposures MAST cannot place (not in MAST, or MAST's placeholder pointing
RA = Dec = PA_V3 = 1) fall back to their source tables, which can be tens of MB
per exposure in crowded fields (a 1055 M13 SCA: 76 MB; cached in
`sky_positions_cache.csv`). `--positions sources` does this for every old
output instead of asking MAST. Darks, failed MAST queries and exposures without
sources fall back to the V1 pointing in `*_metadata.csv`, which is about 0.6°
from the WFI centre. Placeholder pointings are left out.

Pitch and roll come from `pitch_deg` / `roll_deg` in `*_metadata.csv` (filled by
`roman-phot` when `roman_opup_tools` is installed). Where they are empty but
`pa_v3_deg` is there (`roman-phot` writes it from now on; MAST gives it for older
outputs), `roman-sky` computes
them with the same definitions — pitch = Sun angle − 90° (negative = towards
the Sun), roll = PA_V3 minus the PA that puts the Sun in the V1–V3 plane — using
astropy's geocentric Sun. Against `roman_opup_tools` with the JPL Sun seen from
Roman this is within 0.21° in pitch and 0.25° in roll (20 exposures, Sep–Oct
2026). Repeats at one attitude share a marker (one per program and 0.5° cell);
the box is Roman's |pitch| ≤ 36°, |roll| ≤ 15°.

| File | What it shows |
| --- | --- |
| `sky_equatorial.png`, `sky_galactic.png`, `sky_ecliptic.png` | Mollweide maps, east to the left, programs labelled at their biggest field |
| `sky_map.html` | Interactive map: switch frame and projection (Mollweide, Aitoff, globe), zoom, hover a field for its range, filters, passes and dates, click legend entries to hide programs, load a CSV of RA/Dec (e.g. a target list) as an overlay. Uses plotly.js from its CDN, so it needs internet access to open |
| `sky_pitch_roll.png` | Every exposure's pitch and off-nominal roll, program symbols as on the maps, inside Roman's limits; exposures off the ±45° / ±25° axes drawn hollow on the edge (MAST's placeholder pointing RA = Dec = PA_V3 = 1° gets no pitch/roll). Also a panel in `sky_map.html` (hover for filters, dates and an exposure label) |
| `sky_exposures.csv` | One row per exposure: centre, RA/Dec range, galactic and ecliptic coordinates, V1 pointing, PA_V3, pitch, roll (`pitch_roll_from` = metadata or astropy), filter, time, `pos_from` (source table name, `mast` or `v1`), `sca_shift_arcsec` (how far MAST's SCA centre is from where its V1 + PA_V3 put it: ~0, 205″ for 1020/1047 and early 1028/1035/1054) |
| `sky_fields.csv` | One row per field: centre, range, in-CVZ flag, exposures, visits, filters, passes, first/last time |
| `sky_programs.csv` | One row per program: fields, exposures, filters, dates, fraction in the CVZ, closest approach to the galactic plane |
| `sky_mast_cache.csv` | MAST pointings and footprints of outputs older than the `src_*` metadata columns, one row per exposure (`--no-cache` asks MAST again) |
| `sky_positions_cache.csv` | Footprints read from source tables (exposures MAST cannot place, or `--positions sources`), keyed by table size and time (`--no-cache` re-reads them) |

## `roman-ext-vet` — Flag Extended-Source Artifacts Across Exposures

`roman-phot` finds extended sources one exposure at a time, so detector
features, persistence and cosmic-ray debris can pass as galaxies. `roman-ext-vet`
checks every extended detection of a program against the program's other
exposures, using only the roman-phot catalogs on disk (no MAST streaming):

| Verdict | Meaning |
| --- | --- |
| `detector` | The same SCA pixel (≤ 0.3 px) has an extended source in ≥ 3 exposures at ≥ 2 different sky positions, equally bright (≤ 0.5 mag) wherever one filter saw it twice: it follows the detector |
| `persistence` | A star brighter than mag 19 sat on this pixel (≤ 2 px, +1 px per mag brighter than 17) in one of the previous 3 exposures (≤ 2 h), at a different sky position |
| `screened` | Nothing real nearby elsewhere, but roman-phot's own screen put it in the artifact table (bright-star spike/halo piece, or sharper than the PSF; within 1″) in another exposure: it escaped the screen here |
| `transient` | A same-filter exposure covers the position and has nothing within 1″, and the source is brighter than the magnitude where same-filter repeats recover ≥ 99 % of sources |
| `unseen_faint` | As `transient`, but fainter than that limit (a near-threshold miss) |
| `blend_split` | Nothing within 1″ elsewhere, but inside the segment bounding box of a larger extended detection there: the deblender split this blend in one exposure only (it does so even between identical repeats) |
| `confirmed` | Detected again at the same sky position on different pixels (dither / other pointing) |
| `same_pixel` | Detected again, but only on the same pixels: undithered repeats can't separate sky from detector |
| `single` | No other exposure covers the position |

Coverage comes from a cubic sky→pixel map fitted per exposure and SCA to its
point sources, so chip gaps, edges and failed SCAs count as not covered. The
log prints how many hotspots and persistence hits to expect by chance (the same
search with each pointing group's pixels shifted by 20–80 px; exposures that
share pixels move together, so real repeats stay together).

```bash
roman-ext-vet /data/phot/01062 --list
roman-ext-vet /data/phot/01062                 # -> 01062/analysis/ext_vet/
roman-ext-vet /data/phot/01062 --filter F106,F158
```

Outputs: `{program}_ext_vet.csv` (one row per extended detection, with the
verdict and the revisit counts behind it), `_ext_vet_hotspots.csv`,
`_ext_vet_exposures.csv` (verdict counts, transient magnitude limit, map
quality) and `_ext_vet_detector.png` (flagged detections on the 18 SCAs).

`roman-zoo-align` picks the CSV up from `analysis/ext_vet/` and marks flagged
tiles D / P / S / T; `--drop-artifacts` leaves them out of the reference anchors.

Only a dither separates sky from detector. Repeats at the same pointing (in
any filter) land on the same pixels to ~0.2 px, so what they share ends up
`same_pixel`, and the tool warns when no check could run.

## `roman-zoo-force` — Forced Cutouts in Every Exposure That Covers a Source

roman-phot cuts zoo stamps only where it detected a source, so a galaxy seen in
F062 but not in F158 has no F158 tile. `roman-zoo-force` picks targets from the
`roman-ext-vet` CSV (default: the brightest 100 whose detections are all
`confirmed`, `same_pixel`, `blend_split`, `single` or `unseen_faint`), finds every exposure +
SCA that covers each one, and re-streams **only those SCA files** from MAST. At
each target position, whether it was detected there or not, it cuts a stamp and
measures a forced 0.5″ aperture flux (a core flux for "is anything there", not a
total) and the fraction of the aperture the pipeline DQ flags as `JUMP_DET`
(cosmic ray), `PERSISTENCE`, `HOT`/`WARM`, saturated or unusable.

```bash
roman-zoo-force /data/phot/01062 --plan                     # SCA files it would stream
roman-zoo-force /data/phot/01062 --n-objects 100            # -> 01062/analysis/forced/
roman-zoo-force /data/phot/01062 --verdicts transient       # look at what ext-vet flagged
roman-zoo-force /data/phot/01062 --classification pair --execution-plan 1 --n-objects 0
                                                            # every roman-phot "pair" of plan 1
roman-zoo-align --program 1062 --forced                     # blink zoos from the forced stamps
```

`--classification LABELS` picks the targets by `roman-phot`'s own labels
instead (`pair`, `size_locus`, `star_fan`, `too_sharp`, `star_blend`, a class,
...; see [program-tools.md](docs/reference/program-tools.md#zoo-of-one-classification---classification)),
needs no ext-vet run, and adds a one-tile-per-object zoo page.

Outputs: `{program}_forced.csv` (target × exposure: status, forced flux/SNR/mag,
detected in the catalogs or not, DQ fractions), `_forced_targets.csv`,
`_forced_zoo_pNN.png` (rows = targets, columns = exposures by filter, one
stretch per row so a non-detection looks as empty as it is), and a
`{exp_label}_forced_stamps.fits` per exposure in the roman-zoo-stamps layout.

Cost follows the number of distinct SCA files, not targets: the brightest
targets are spread over the focal plane, so 30 targets in 8 exposures meant 84
files. With `--workers 4`, 36 files took about 3 minutes. A worker killed for
memory makes it rebuild the pool one worker smaller and retry what was left.

## `roman-zoo-label` — Mark Galaxies in the Zoo and Feed It Back

`roman-phot` also writes `zoo/{exp_label}_zoo.html`: every extended source of
the exposure as one web page (stamps inside), plus a tab of what the screens
took out and a tab of borderline point sources. Click stamps to mark them
artifact, star, galaxy or unsure; save with "Download labels" or run the page
under `roman-zoo-label serve`, which saves every click next to the page.
Right-click a stamp to see what SIMBAD knows at that position.

```bash
roman-zoo-label serve /data/phot                       # label in the browser, saved as you click
roman-zoo-label train /data/phot/01062 -o f158.json --threshold 0.3   # model + cross-validated report
roman-phot ... --zoo-labels /data/phot/01062           # labelled objects keep their label in every exposure
roman-phot ... --class-model f158.json                 # extended rows the model doubts: ext_flag model_doubt
```

The model learns only from labels on extended rows and reproduces them,
mistakes included: check what it flags on the next page's Screened tab before
using `--class-model-action remove`.
→ [program-tools.md](docs/reference/program-tools.md#roman-zoo-label-mark-galaxies-in-the-zoo-and-feed-it-back)

---

## `roman-zoo-trainer` — One Labelling App for Every Program

One app over every `*_zoo.html` page under an output root. It hands you
batches of candidate extended sources from the program you pick, or from a
random one. Every click goes to one repo-wide label file
(`calib/zoo/zoo_labels.csv`). The model is refitted every 25 labels, and
after that batches favour the objects it is least sure about. roman-phot
uses `calib/zoo/class_model.json` as its default `--class-model` (flag
only), once that model has ≥ 50 galaxies and ≥ 50 non-galaxies and keeps
≥ 90 % of galaxies. No model is committed yet.

```bash
roman-zoo-trainer serve /data/phot                  # open http://127.0.0.1:8235/, pick a program or stay random
roman-zoo-trainer train                             # refit from calib/zoo + learning curve, no app
roman-phot ... --no-class-model                     # skip the repo-wide model for one run
```
→ [program-tools.md](docs/reference/program-tools.md#roman-zoo-trainer-one-labelling-app-for-every-program)

---

## `roman-metadata` — Export ASDF Metadata to CSV

Streams the same exposures `roman-fits` operates on, flattens each SCA's
`meta` tree to dot-notation columns, and writes **one CSV row per (exposure,
SCA)**. It does *not* pretty-print a metadata tree — the output is a
spreadsheet-friendly CSV.

`roman-fits` also calls this automatically to drop
`metadata_{visit_id}_exp{NN}.csv` next to each exposure's FITS/DS9 output,
unless `--no-metadata` is passed.

### Examples

```bash
# List matching exposures without writing anything
roman-metadata --program 1039 --execution-plan 2 --pass 4 --observation 7 --list

# Export metadata for exposure 1 (default: --no-list needed to actually write)
roman-metadata --program 1039 --execution-plan 2 --pass 4 --observation 7 --exposures 1 --no-list

# Only some SCAs across a range of exposures
roman-metadata --program 1039 --execution-plan 2 --pass 4 --observation 7 \
    --exposures 1-3 --scas 1-6 --no-list

# Level-1 (uncal) metadata for one visit
roman-metadata --visit-id 0103900004001001007 \
    --data-level 1 --exposures all --no-list

# Custom output path
roman-metadata --program 1039 --execution-plan 2 --pass 4 --observation 7 --exposures 1 \
    --no-list --output /tmp/meta.csv
```

The CSV includes:

- Identifiers: `visit_id`, `exposure`, `sca`
- Data stats: `data_shape`, `data_dtype`, `data_min`, `data_max`,
  `data_mean`, `data_valid_pixels`, `data_nan_pixels`
- Every scalar field under `meta.*`, flattened as `meta.pointing.target_ra`,
  `meta.exposure.effective_exposure_time`, `meta.rcs.led`, …

Rows are sorted by `(visit_id, meta.exposure.start_time, exposure, sca)`
and a warning is emitted if fewer exposures are exported than
`meta.visit.nexposures` claims.

### Python API

```python
from roman_mast import list_data
from roman_metadata import export_csv, extract_rows, write_metadata_csv

res = list_data(program=1039, execution_plan=2, pass_=4, observation=7, sca_only=True)

# One-shot for a range of exposures
export_csv(res, indices=[1, 2, 3], scas=None, output='meta.csv')

# Or reuse an already-streamed exposure (no re-streaming)
af_dict = res.stream(1)
rows = extract_rows(af_dict, res.select(1))
```

---

## `roman-color` — RGB Composite of One SCA (or the Focal Plane) in DS9 / PNG

Builds an RGB composite from three exposures (one per filter) of the same
SCA, aligns them in pixel space, writes the aligned FITS files to disk,
and pushes the trio into DS9 as an RGB frame with auto-computed asinh
limits per channel. `--save-png` writes the same composite to a PNG with
matplotlib, whether or not DS9 is running; `--no-ds9` skips DS9 entirely.

Because Roman commissioning WCS isn't fully calibrated yet, alignment is
done in **raw pixel space** (not WCS reprojection): the three exposures
of the same SCA share a 4088×4088 pixel grid, and any small dither shows
up as an integer-ish (dy, dx) shift measured directly by FFT
cross-correlation.

### Command line

Each layer takes a `key=val,...` spec with any `roman_mast.list_data`
filter (`program`, `pass`, `execution_plan`, `observation`, `visit`,
`optical_element` / `filter` shortcut, `detector`, ...) plus a required
`exposure=N` selecting which exposure inside that query. `--program` and
`--pass` at the top level are inherited by all three layers unless a
layer's own spec overrides them.

```bash
# Select each channel by filter name — program/pass shared globally.
roman-color --sca 3 --program 1047 --pass 1 \
    --blue  filter=F087,exposure=2 \
    --green filter=F129,exposure=2 \
    --red   filter=F184,exposure=2

# Or by observation number, still inheriting the global program/pass.
# --save-png also writes a PNG named after what is in it, here
# p01047_ep01_pass001_seg001_obs012-005-009_v001_exp0002_f087-f129-f184_rgb_sca07.png
# (give it a path to choose the name). DS9 is optional: without it you
# still get the PNG.
roman-color --sca 7 --program 1047 --pass 1 --save-png \
    --blue  observation=12,exposure=2 \
    --green observation=5,exposure=2 \
    --red   observation=9,exposure=2

# PNG only, no DS9 at all (batch jobs, machines without pyds9).
roman-color --sca 7 --program 1047 --pass 1 --no-ds9 --save-png sca07.png \
    --blue  observation=12,exposure=2 \
    --green observation=5,exposure=2 \
    --red   observation=9,exposure=2

# Any layer can override the globals — mix programs/passes across layers.
roman-color --sca 3 --program 1047 --pass 1 \
    --blue  filter=F087,exposure=2 \
    --green filter=F129,exposure=2 \
    --red   program=1052,pass=3,filter=F184,exposure=1

# Reload from the cached aligned FITS in --out-dir without re-streaming
# (great for iterating on stretch / band ratios).
roman-color --sca 3 --program 1047 --pass 1 \
    --blue  filter=F087,exposure=2 \
    --green filter=F129,exposure=2 \
    --red   filter=F184,exposure=2 \
    --from-cache

# Full 18-SCA color mosaic. Streams every SCA in each filter in parallel
# (--workers per filter, default 8), aligns each SCA independently, writes
# 54 aligned FITS to --out-dir, and loads 18 RGB frames into DS9 locked by
# WCS with a shared per-channel asinh stretch.
roman-color --mosaic --program 1047 --pass 1 --workers 8 \
    --blue  filter=F087,exposure=2 \
    --green filter=F129,exposure=2 \
    --red   filter=F184,exposure=2

# --mosaic --from-cache re-uses the 54 aligned FITS without re-streaming.
# --save-png writes ..._f087-f129-f184_rgb_mosaic.png (focal-plane layout).
roman-color --mosaic --program 1047 --pass 1 --from-cache --save-png \
    --blue  filter=F087,exposure=2 \
    --green filter=F129,exposure=2 \
    --red   filter=F184,exposure=2

# Set the stretch limits per channel by hand, in MJy/sr (LO = black,
# HI = full colour; "auto" keeps the automatic value for that side).
# Works in every RGB mode; with --mosaic one set covers all 18 SCAs.
roman-color --sca 7 --program 1043 --execution-plan 3 --pass 1 --exposure 4 \
    --filters F062,F129,F213 --from-cache --save-png --no-ds9 \
    --blue-limits -0.05 0.6 --green-limits auto 0.7 --red-limits 1.25 2.5

# --sky match: one offset per SCA and channel puts every SCA's sky
# (sigma-clipped median) on the median of the SCA skies, as roman-mosaic
# --sky match, so the mosaic has no SCA-shaped steps or colour tints.
# Default for --gray focal planes; RGB defaults to --sky keep (as
# calibrated). The aligned per-SCA FITS stay as calibrated.
roman-color --mosaic --program 1047 --pass 1 --from-cache --save-png \
    --sky match \
    --blue  filter=F087,exposure=2 \
    --green filter=F129,exposure=2 \
    --red   filter=F184,exposure=2

# From roman-mosaic folders (no MAST, PNG only). Grayscale with the --gray
# stretch flags, or RGB with one mosaic per channel: green and red are
# resampled onto the blue mosaic's grid (WCS, then a cross-correlation
# shift). Whole mosaic binned to < 8192 px by default; --sca N = the blue
# mosaic's first-exposure SCA N at full resolution, gap-filled; with
# --clip-to-scas only the first exposure's SCA outlines are kept.
roman-color --mosaic-dir mosaics/prog01043_filter_F062_dither01_n12 --gray-stretch sqrt
roman-color --blue-mosaic  mosaics/prog01043_filter_F062_dither01_n12 \
            --green-mosaic mosaics/prog01043_filter_F129_dither01_n12 \
            --red-mosaic   mosaics/prog01043_filter_F213_dither01_n12 --sca 7
```

### What it does, step by step

1. **Parse the three channel specs.** Each of `--red/--green/--blue` is a
   `key=val,...` string; keys map to `roman_mast.list_data` filters, plus
   a required `exposure=N`.  `--program` and `--pass` at the top level
   inherit into every layer that doesn't already set them.
2. **Query MAST per channel.** For each, calls `list_data(**filters)`
   and picks the exposure whose `exposure` field matches. Warns if
   multiple observations match; add `observation=N` in the spec to
   disambiguate.
3. **Stream one SCA per channel.** Uses
   `roman_fits.stream_materialized(exposure, missions, scas=[sca])` to
   read the ASDF from S3 and materialize the `data` array into memory
   while the pre-signed URL is fresh, then closes the AsdfFile.
4. **Extract data + WCS header.** Pulls `dm.data` (float32) and a SIP
   FITS header from `dm.meta.wcs.to_fits_sip(degree=4)`. WCS goes into
   the FITS output but is **not** used for alignment.
5. **Blue is the alignment pivot.** Blue's raw data is used unchanged as
   the reference; green and red are aligned to it.
6. **Bounded FFT cross-correlation.** For green and red, subtracts the
   sigma-clipped median, zero-fills NaN pixels, computes a full 2D
   `fftconvolve`-based correlation, and picks the peak within a **±10
   px** search window around zero shift. Small window because real
   dither residuals should be sub-pixel to a few px; anything larger is
   spurious lock-on to cross-filter source-density differences.
7. **Apply the (dy, dx) shift.** Zero-fills NaN → `scipy.ndimage.shift`
   with `order=3` → re-NaNs the outside-frame footprint via a
   nearest-neighbour-shifted finite mask (avoids cubic-spline NaN
   smearing across the whole image).
8. **Write per-SCA aligned FITS.** Three files
   (`{channel}_obs{OO}_exp{NN}_{filter}_sca{SS}.fits`) in `--out-dir`
   (default `rgb_sca{NN}/`), all sharing blue's WCS header. These are
   the artifacts you keep for offline band-ratio experiments.
9. **Save a PNG (`--save-png [PATH]`).** Renders the three aligned
   layers with matplotlib using the auto-computed asinh stretch:
   `limits = [median − 1σ, median + gain·σ]` where
   `gain = {blue: 30, green: 25, red: 20}` — F184 gets pushed harder to
   compensate for its lower throughput and keep the composite from
   going blue-dominated. `--blue-limits`, `--green-limits` and
   `--red-limits LO HI` replace them by hand, in MJy/sr; either value can
   be `auto` to keep the automatic one. The log prints bkg, rms and the
   automatic limits, so a first run tells you where to start. With no
   PATH the name is built from the three channels (see "PNG file
   names" below), ending in `_rgb_sca{NN}.png`; a relative PATH goes
   under `--out-dir`.
10. **Push to DS9 via pyds9** (skipped with `--no-ds9`). `frame new rgb`,
    then for each channel pipes the in-memory FITS bytes to
    `rgb channel <c>` + `fits` and sets the same asinh limits. If DS9 is
    unavailable (no pyds9, not running, no display) and a PNG was
    requested, the run logs a warning and exits cleanly; the PNG was
    already written in step 9.

`--from-cache` skips steps 2–8 entirely: reads the three FITS from disk
(glob-matches by channel + SCA if the exact filename doesn't hit) and
jumps to the PNG / DS9 steps. The alignment was baked in at cache-write
time.

### `--mosaic` mode

`--mosaic` replaces `--sca N` and does the whole focal plane:

1. Calls `stream_materialized(exp, scas=1..18, max_workers=W)` **three
   times** (once per filter). Each call already fans out over `W`
   threads (default 8), so the peak concurrency is 8 streams per filter,
   running sequentially per filter.
2. Loops over SCAs 1..18. For each SCA, runs the same bounded-FFT
   pixel-space alignment used in single-SCA mode (blue as pivot,
   ±10 px search).
3. Writes 54 per-SCA aligned FITS to `--out-dir` (default `rgb_mosaic/`).
4. Computes **one** `(lo, hi)` stretch per channel by pooling
   sigma-clipped stats across all 18 SCAs — so every RGB frame in the
   mosaic gets the same asinh scale, and colors are consistent across
   the focal plane. `--{blue,green,red}-limits LO HI` override it.
5. Builds **three multi-extension FITS** (one per RGB channel, each
   holding all 18 SCAs as extensions with SIP WCS headers) and writes
   them to `out_dir/mosaic_{red,green,blue}.fits`.
6. Pushes the three MEFs into **a single DS9 RGB frame** via
   `fits mosaicimage wcs` on the matching rgb channel — DS9 stitches the
   18 SCAs per channel by WCS and combines the three channels into one
   focal-plane color view.

`--save-png [PATH]` renders the same three-channel stretch to a PNG with
matplotlib before the DS9 push, so it works with or without DS9 (default
name ending in `_rgb_mosaic.png`, see "PNG file names" below). By default the 18 SCAs are tiled
in the fixed WFI focal-plane layout (`roman_phot._WFI_SCA_LAYOUT`) with
no reprojection, so the frame is the physical detector footprint:
compact, and the same orientation every run. Add `--png-wcs` to instead
reproject every SCA onto a common north-up celestial grid (the grid
`--save-fits` writes). That holds three full-focal-plane arrays in RAM
and pads the frame with the blank corners that come from the roll angle.
`--no-ds9` skips step 6; if DS9 turns out to be unavailable after
`--save-png` / `--save-fits` were written, the run warns and exits
cleanly instead of failing.

`--save-fits` writes each stitched channel as `stitched_{red,green,blue}.fits`.
Add `--fits-layout mef` to write one `stitched_rgb.fits` instead, with
`RED`, `GREEN` and `BLUE` image extensions on the shared WCS (`both` writes
both). Pixel Clarity (the VS Code FITS viewer) opens that file as an RGB
composite with per-channel stretch and an RA/Dec readout, and streams it
over Remote-SSH without copying it. It is written front to back in one
pass, so it works on S3 mounts and holds one channel in memory at a time.

### PNG file names

`--save-png` with no PATH names the file after what went into it, so
runs on different exposures or filters no longer overwrite each other.
The name is built from the exposures actually used, after the MAST
query, in this order:

| part | what it means |
|------|---------------|
| `p01043` | program |
| `ep01` | execution plan |
| `pass001` | pass |
| `seg001` | segment |
| `obs001-003-008` | observation |
| `v001` | visit |
| `exp0004` | exposure number (`0001+0002` when a channel stacks several, `stack` for `--*-stack`) |
| `f062-f129-f213` | filters, always blue-green-red |
| `rgb_mosaic` / `rgb_sca07` | `--mosaic` / `--sca 7` |

A part is written once when all three channels share it, and as its
blue-green-red values joined by `-` when they differ (above: three
observations, one per filter). With `--from-cache` only observation,
exposure and filter are known (from the cached FITS names), so the name
is shorter. Without `--out-dir` the PNG goes in the program folder when
the three channels share a program, else next to the aligned FITS.

`--mosaic --from-cache` reloads the 54 FITS from `--out-dir` and jumps
straight to step 5 — fastest way to iterate on the stretch after the
initial run.

### Tuning the stretch

Per-channel σ-gains are module-level constants in `roman_color.py`, shared
by the DS9 pushes and the PNG renders in both modes:

```python
GAIN_SIGMA = {'blue': 30.0, 'green': 25.0, 'red': 20.0}
LOW_SIGMA = 1.0
```

Bump a channel's gain up if that color is too weak in the composite,
down if it's saturating. `LOW_SIGMA` controls the low cutoff (kills sky
background); raise for a darker sky, lower for more shot noise showing.

---

## `roman-telem` — Query Roman Telemetry from MAST Engineering DB

Query telemetry mnemonics with optional CSV/Parquet/HDF5/Pickle output
and optional trending plots via `roman_telem_plot`.

### Command line

```bash
# Query a few mnemonics directly
roman-telem --mnemonics WFI_MCE_SRCS_PD1_V WFI_MCE_SRCS_PD2_V \
    -s "2026-05-01" -e "2026-07-02" \
    --output data.csv

# Query mnemonics listed in a text file (whitespace, newlines, commas OK; # comments OK)
roman-telem --mnemonics-file mnemonics.txt \
    -s "2025-01-01" -e "2025-01-02" \
    --output data.parquet

# Discover available groups in a YAML plot-groups config
roman-telem --plot-groups tlm_groups.yaml --list-groups

# Query a subset of groups (much faster than "all")
roman-telem --plot-groups tlm_groups.yaml \
    --select-groups "rcs_pd" \
    -s "2026-05-01" -e "2026-07-02"

# Query, save data, AND produce a trending plot in one shot
roman-telem --plot-groups tlm_groups.yaml \
    --select-groups "rcs_pd" \
    -s "2026-05-01" -e "2026-07-02" \
    --output rcs_pd.csv \
    --plot-output rcs_pd_trend.png \
    --plot-layout vertical
```

### Options

**Mnemonic input** (pick any combination — results are de-duplicated):
- `--mnemonics NAME [NAME ...]` — one or more mnemonics
- `--mnemonics-file PATH` — text file, one mnemonic per line (whitespace / comma separated, `#` comments OK)
- `--plot-groups FILE.yaml` — load mnemonics from a plot-groups YAML

**Time range** (required unless `--list-groups`):
- `-s`, `--start` — ISO datetime, e.g. `"2026-05-01T00:00:00"`
- `-e`, `--end`

**Filtering / discovery**:
- `--select-groups "g1,g2"` — restrict to these groups from `--plot-groups`
- `--list-groups` — print groups (name / label / mnemonic count) and exit; requires `--plot-groups`

**Output**:
- `--output FILE` — save to CSV / Parquet / HDF5 / Pickle (format inferred from extension)
- `--output-format {csv,parquet,hdf5,pickle}` — override the inferred format
- `--no-combine` — write one file per mnemonic (`base_MNEMONIC.ext`) instead of a combined DataFrame

**Server**:
- `--api-token TOKEN` — override the env-var token

**Retry / verbosity**:
- `--max-retries N` (default 3), `--retry-delay S` (default 1.0)
- `--quiet`

**Plotting** (also triggers a matplotlib plot):
- `--plot-output PATH` — save the trending plot to PNG/PDF
- `--plot-layout {vertical,horizontal,grid}` (default `vertical`)
- `--show` — display interactively

### Plot groups

Plot groups are defined in a YAML config. Example (from the shipped
`tlm_groups.yaml`):

```yaml
groups:
  rcs_pd:
    label: "RCS photodiodes"
    y_label: "Voltage (V)"
    mnemonics:
      - WFI_MCE_SRCS_PD1_V
      - WFI_MCE_SRCS_PD2_V
```

Structure:

```yaml
groups:
  <group_name>:
    label: <string, shown on subplot title>
    y_label: <string, shown on y-axis>       # optional
    mnemonics:
      - <MNEMONIC_NAME>
      - <MNEMONIC_NAME>
      ...
```

### Python API

```python
from roman_telem import MASTEngDBQuery, query_telemetry

# Low-level: use the query class directly
query = MASTEngDBQuery(api_token="your_token", server="mast")

df = query.query_mnemonic(
    "WFI_MCE_SRCS_PD1_V",
    start_time="2026-05-01",
    end_time="2026-05-02",
)

dfs = query.query_multiple_mnemonics(
    ["WFI_MCE_SRCS_PD1_V", "WFI_MCE_SRCS_PD2_V"],
    start_time="2026-05-01",
    end_time="2026-05-02",
    combine=True,  # → single wide DataFrame indexed by ObsTime
)

# High-level: same convenience the CLI uses
df = query_telemetry(
    groups_config="tlm_groups.yaml",
    selected_groups=["rcs_pd"],
    start_time="2026-05-01",
    end_time="2026-05-02",

    combine=True,
)
```

---

## `roman-telem-plot` — Plot Telemetry Data

Standalone plotting for telemetry data written by `roman-telem`. Same
underlying `plot_telemetry()` function that `roman-telem --plot-output`
uses.

### Command line

```bash
# Plot every mnemonic present in the file
python -m roman_telem_plot data.csv --show

# Only selected groups, with a suptitle
python -m roman_telem_plot data.csv \
    --plot-groups tlm_groups.yaml \
    --select-groups "rcs_pd" \
    --suptitle "RCS photodiodes trending" \
    --layout vertical \
    --output trending.png --dpi 300
```

> The tool is exposed as `roman-telem-plot` if the entry point is
> installed; equivalently `python -m roman_telem_plot` always works.

### Options

**Input** — a positional `INPUT` file: CSV, Parquet, HDF5, or Pickle
produced by `roman-telem`.

**Grouping / filtering**:
- `--plot-groups FILE.yaml` — load groups from a YAML file (subplot per group)
- `--select-groups "g1,g2"` — restrict to these groups
- `--mnemonics "M1,M2"` — restrict to these mnemonics (no grouping)

**Display**:
- `--layout {vertical,horizontal,grid}` (default `vertical`)
- `--suptitle "Title"` — figure-level title
- `--output FILE` — save to PNG/PDF (default: show interactively)
- `--dpi N` (default 120)
- `--time-col NAME`, `--value-col NAME` — override auto-detected columns

### Python API

```python
import pandas as pd
from roman_telem_plot import plot_telemetry, plot_grouped, plot_mnemonics

df = pd.read_csv("data.csv")   # or read_parquet / read_hdf / read_pickle

# Grouped subplots
plot_telemetry(
    df,
    groups_config="tlm_groups.yaml",
    selected_groups=["rcs_pd"],
    layout="horizontal",
    output="trending.png",
    show=False,
)

# All mnemonics on a single Axes
plot_mnemonics(df, output="all.png")
```

The input DataFrame is expected in **long format** (mnemonic column +
time column + value column). Column names are auto-detected from common
choices (`mnemonic`, `ObsTime` / `time` / `datetime`, `EUValue` / `value`
/ `eng_value`, …) — override with `--time-col` / `--value-col` if needed.

---

## CAR (Commissioning Activity Report) Overlays on Telemetry Plots

Telemetry plots can be annotated with **CAR activity spans** — colored vertical shaded regions labeled with CAR numbers and activity names. This helps correlate operations (thruster burns, slews, deployments, etc.) with telemetry anomalies or trending changes.

CAR data comes from the **Roman commissioning operations CAST (Commissioning Activity Spreadsheet Template)**, which is publicly archived at STScI.

### Workflow: Download CAST and Extract CAR Summary

#### Step 1: Download the CAST from STScI

1. Visit the **[Roman Mission Operations Archive](https://www.stsci.edu/roman/mission-operations/)** (or search for "Roman CAST as-run")
2. Download the **RST_Commissioning_CAST_AS_RUN.xlsx** file (or current version; filename may vary by revision)
3. Save it locally, e.g. to your working directory

#### Step 2: Extract CAR information using `extract_car_info.py`

The `extract_car_info.py` script parses the CAST Excel file and extracts commissioning activities:

```bash
python extract_car_info.py RST_Commissioning_CAST_AS_RUN.xlsx
```

**Output:**
- A `RST_Commissioning_CAST_AS_RUN_CAR_Summary.csv` file with columns:
  - `CAR_Number` (e.g., `CAR-173.5`)
  - `CAR_Name` (e.g., `Count-rate Dependent Nonlinearity (Direct)`)
  - `APT_Program` (e.g., `1025`)
  - `MET` (Mission Elapsed Time, e.g., `L + 018:11:12:00`)
  - `Start_Time` (wall-clock time, UTC)
  - `Duration` (e.g., `03:10:00`)

**Example:**
```
CAR_Number,CAR_Name,APT_Program,MET,Start_Time,Duration
CAR-173.5,Count-rate Dependent Nonlinearity (Direct),1025,L + 018:11:12:00,19:56:00,03:10:00
CAR-190.20,RCS Daily Monitor,1039,L + 016:21:18:00,09:18:00,00:32:00
CAR-086.4,ST-FGS Alignment - Confirmation Image & WIM Closed-loop Checkout,1028,L + 017:19:56:00,03:06:00,02:10:00
...
```

**Features:**
- Automatically skips CARs marked as "Crossed Out" (strikethrough formatting in the Excel file)
- Extracts APT program IDs from both CAR headers and step descriptions
- Handles malformed or missing time fields gracefully

#### Step 3: Place `car_summary.csv` in the tools directory

Rename or symlink the extracted CSV to `car_summary.csv` in the `roman-mast-tools` directory:

```bash
cp RST_Commissioning_CAST_AS_RUN_CAR_Summary.csv roman-mast-tools/car_summary.csv
```

Once present, `roman-telem` will automatically detect and use it for plot annotations.

### Using CAR Overlays with `roman-telem`

#### Basic usage: Plot telemetry with CAR activity bands

```bash
# Query temperature data for a subsystem during a CAR-heavy period
roman-telem --plot-groups tlm_groups.yaml \
    --select-groups "temp_fps" \
    -s "2026-09-16" -e "2026-09-20" \
    --show
```

**What you'll see:**
1. **Three subplots** (one per temperature sensor group in `temp_fps`):
   - Each subplot shows temperature trending over time
   - Colored vertical shaded bands indicate CAR activity windows
   - Color is consistent within a program (e.g., all Program 1025 activities are blue)

2. **Leader-line callouts** below the bottom axis:
   - Vertical stubs drop from each CAR's midpoint
   - Text labels (e.g., `CAR-173.5/1025: Count-rate Dependent Nonlinearity…`) tilt at 45° pointing upward into the stub
   - Multiple tiers of labels automatically deconflict overlapping CARs
   - Labels are truncated to 50 characters with an ellipsis

3. **Date/time labels** on the x-axis:
   - Format: `259|09-16 12` (day-of-year | month-day hour)
   - Tilted 45° to match the visual language of the callouts

#### Example: Correlate FPS temperatures with CAR activities

During commission, FPS (Focal Plane Subsystem) temperatures fluctuate due to operational activities. The CAR overlay helps identify which activity caused each spike:

```bash
# Plot FPS temperature groups for the entire first week of operation
roman-telem --plot-groups tlm_groups.yaml \
    --select-groups "temp_fps" \
    -s "2026-09-10" -e "2026-09-17" \
    --output fps_temps_with_cars.png \
    --plot-layout vertical
```

**What this reveals:**
- `CAR-078.1: PAM ReCalibration` (P1104) on 2026-09-10 shows a sustained temperature rise
- `CAR-190.x: RCS Daily Monitor` (P1039) series on 2026-09-12–09-16 produce brief spikes
- Temperature returns to nominal after `CAR-086.4: ST-FGS Alignment` completes on 2026-09-18

This makes it easy to debug thermal issues or validate that temperatures are responding as expected to each activity.

#### Command-line options for CAR overlays

- `--program-spans` — (legacy) query MAST for Roman exposure windows instead of loading CAR CSV. CARs take precedence if `car_summary.csv` is found.
- `--car-csv PATH` — specify a custom CAR CSV path (default: looks for `car_summary.csv` in the package directory)

### Python API: Plot with CAR Overlays

```python
import pandas as pd
from roman_telem_plot import plot_telemetry
from roman_telem_cars import load_car_spans, ROMAN_LAUNCH

# Load telemetry data
df = pd.read_csv("temp_fps.csv")

# Load CAR spans from the extracted CSV
car_spans = load_car_spans(
    "car_summary.csv",
    launch_time=ROMAN_LAUNCH,
    start_window=pd.Timestamp("2026-09-16"),
    end_window=pd.Timestamp("2026-09-20"),
)

# Plot with CAR overlay
plot_telemetry(
    df,
    groups_config="tlm_groups.yaml",
    selected_groups=["temp_fps"],
    layout="vertical",
    program_spans=car_spans,
    output="fps_temps_with_cars.png",
    show=False,
)
```

### Interpreting the CAR Label Format

Each callout label follows the pattern:

```
CAR-173.5/1025: Count-rate Dependent Nonlinearity…
├──────┬─────┼────┬──────────────────────────────┘
  CAR    subID APT  Activity name (truncated at 50 chars)
```

- **CAR number** (e.g., `CAR-173.5`): unique activity identifier from the CAST
- **APT program** (e.g., `1025`): science program that scheduled this activity
- **Activity name**: human-readable description (used for visual correlation with telemetry trends)

The label color matches the program's shaded bands — follow color → shaded region → telemetry effect visually.

### Troubleshooting

| Issue | Solution |
|-------|----------|
| CAR bands not showing on plot | Verify `car_summary.csv` exists in the package directory; check that date range overlaps CAR times |
| Labels too crowded or missing | Increase `--days` range or reduce subplot count; very dense days may exceed 20 tiers (hard safety cap) |
| Callouts overlapping with date labels | This is rare with constrained layout; if it happens, the auto-sizing should resolve it on next run |
| MET times don't match wall-clock times | Check ROMAN_LAUNCH constant in `roman_telem_cars.py`; it should match the mission epoch used in your CAST |

---

## `roman-cmdlog` — What Was Run, and What It Wrote

Every `roman-*` command (and the `plot_*.py` scripts) logs itself, with no
flags needed:

- **Central log** `~/.roman-mast-tools/commands.jsonl` (folder:
  `$ROMAN_CMDLOG_DIR`): one line when a command starts (full command line,
  working folder, time, user, host, code version = git commit/branch and how
  many files had uncommitted changes, SLURM job/task) and one when it ends
  (ok / error / interrupted, run time, error message, and the files written:
  each file when there are at most 20, otherwise the folders with file
  counts). A run killed by SLURM or the OOM killer has no end line and shows
  as `unfinished`, with the files it got to.
- **`roman_commands.log` in each output folder**: a readable entry per
  command that wrote there, starting with a `cd ... && roman-... ` line you can
  paste to re-run it.

Written files are found by watching the Python process (and its workers and
roman-* subprocesses) open files for writing, so every tool is covered. Files
that are deleted before the end (scratch, memmaps in `TMPDIR`) and caches
(`~/.cache`, `~/.astropy`, `$CRDS_PATH`, ...) are left out.

```bash
roman-cmdlog                                   # last 20 commands
roman-cmdlog --tool roman-phot -n 50           # last 50 roman-phot runs
roman-cmdlog --find out/01043/exposures/EXP    # which commands wrote this file or folder?
roman-cmdlog --failed --since 2026-10-01       # errors and unfinished runs
roman-cmdlog --shell --grep 1043               # just the re-runnable command lines
roman-cmdlog --full                            # every output, code version, host, SLURM ids
```

| Variable | What it means |
|---|---|
| `ROMAN_CMDLOG=0` | turn logging off |
| `ROMAN_CMDLOG_DIR` | where `commands.jsonl` lives (default `~/.roman-mast-tools`) |
| `ROMAN_CMDLOG_FOLDER_LOGS=0` | no `roman_commands.log` in output folders |
| `ROMAN_CMDLOG_MAX_FILES` | list each file up to this many (default 20), else folders only |
| `ROMAN_CMDLOG_IGNORE` | extra folders whose files never count as outputs (`:`-separated) |

---

## Architecture

### Module hierarchy

**Science data pipeline**
```
roman_mast.py       ← foundation: MAST auth, product search, S3 streaming
roman_fits.py       ← output layer: ASDF → FITS/DS9, SIP WCS, catalog overlays
roman_metadata.py   ← metadata CSV export
roman_view_sca.py   ← interactive single-SCA viewer + background/photometry
roman_phot.py       ← batch photometry across all 18 SCAs + focal-plane mosaics
roman_catalog.py    ← per-program catalog: cross-match roman_phot outputs + Gaia names
roman_catalog_plots.py ← diagnostic plots of that catalog (Hess, color-color, depth, ...)
roman_trend.py      ← repeatability and epoch-to-epoch trends from the catalog's detections
```

**Telemetry pipeline**
```
roman_telem.py      ← MAST EDB queries: mnemonic search, retry logic, I/O
roman_telem_plot.py ← trending plots with grouping + layout control
```

Every science tool builds on `roman_mast` primitives. Every telemetry tool
builds on `roman_telem`'s query and I/O logic.

### Streaming pipeline

1. **Query** — MAST search returns a `DataResults` with grouped `Exposure`
   objects (per `(visit_id, exposure)`).
2. **Stream** — anonymous S3 access via s3fs, or authenticated MAST API
   via astroquery's `MastMissions.read_product`.
3. **Load** — `roman_datamodels` + ASDF parsing into memory.
4. **WCS** — SIP approximation computed by `roman_fits` for FITS
   compatibility (`gwcs → wcs.to_fits_sip(degree=sip_degree)`).
5. **Dispatch** — FITS files, DS9 mosaic, Imviz, in-memory analysis, or
   metadata CSV.

### Focal-plane layout

The 18 WFI SCAs are arranged in a 3×6 grid. Rotations (per
`roman_view_sca._SCA_ROTATION`):

- **No rotation:** SCAs 3, 6, 9, 12, 15, 18 (every third SCA — the `r=0` row)
- **180° rotation:** all others

Background mosaics, DS9 displays, and matplotlib plots respect this layout.

---

## Dependencies

**Core**
- `numpy`, `astropy` — array math, WCS, FITS I/O, tables
- `roman_datamodels`, `romancal`, `rad` — Roman-specific ASDF schemas and datamodels
- `asdf` — ASDF file parsing
- `gwcs` — generalized WCS (Roman ships gwcs per SCA; approximated to SIP)
- `photutils` — source detection, aperture photometry, background estimation
- `matplotlib` — visualization
- `s3fs`, `fsspec` — anonymous S3 streaming
- `astroquery` — MAST authenticated queries (`MastMissions`)
- `pandas`, `pyarrow` — telemetry DataFrames, Parquet I/O
- `pyyaml` — plot-group config parsing
- `requests` — MAST Engineering DB REST client
- `keyring`, `python-dotenv` — credential handling

**Optional**
- **DS9 + XPA** — required for `--display ds9` and `roman-fits --ds9`
  (local installation, DS9 must be running before the tool is invoked)
- `h5py` / `tables` — HDF5 output for `roman-telem`
- `tqdm` — progress bars where available

See [Installation](#installation) above.

---

## Configuration

### Output directory

`roman-phot` (and any tool that writes per-exposure folders) reads an
optional `config.ini` to set the output root:

```ini
[paths]
output_root = /data/phot
```

---

## Workflows

Each workflow below lists the commands in order, with a comment each, and
the key result. Follow the link under it for every step's real output.

| # | You want to... | Tools |
| --- | --- | --- |
| 1 | [Find an exposure and look at it](#1-find-an-exposure-and-look-at-it) | `roman-mast`, `roman-fits`, `roman-color`, `roman-metadata`, `roman-view-sca` |
| 2 | [Photometry of an exposure](#2-photometry-of-an-exposure) | `roman-phot`, `roman-zodi`, `roman-rbt`, `roman-epsf-lib` |
| 3 | [One catalog for a whole program](#3-one-catalog-for-a-whole-program) | `roman-catalog`, `roman-catalog-plots`, `roman-sky` |
| 4 | [Are these extended sources real?](#4-are-these-extended-sources-real) | `roman-ext-vet`, `roman-zoo-force`, `roman-zoo-align` |
| 5 | [Photometric trends in a revisited field](#5-photometric-trends-in-a-revisited-field) | `roman-catalog`, `roman-trend` |
| 6 | [A gap-filled mosaic, viewed in the browser](#6-a-gap-filled-mosaic-viewed-in-the-browser) | `roman-mosaic`, `roman-zoom`, `roman-fits --stack` |
| 7 | [L1 ramps → L2, then detector non-linearity](#7-l1-ramps--l2-then-detector-non-linearity) | `roman-l1-batch`, `--l2-dir`, `roman-lolo` |
| 8 | [Telemetry and the RCS ice monitor](#8-telemetry-and-the-rcs-ice-monitor) | `roman-telem` |
| 9 | [Many exposures on a SLURM cluster](#9-many-exposures-on-a-slurm-cluster) | `slurm/submit*.sh`, `roman-cmdlog` |

### 1. Find an exposure and look at it

```bash
# What did pass 1 of program 1062 take?  (24 exposures in 6 filters, 11 s)
roman-mast --visit-id '01062010010010*'

# Two SCAs of the first F158 exposure as FITS  (30 s, 67 MB each, + a metadata CSV)
roman-fits --visit-id 0106201001001005001 --exposures 1 --scas 1,10 --out-dir /data/wfi

# A full-resolution picture of SCA 10, no DS9 needed  (30 s, 4088 x 4990 px PNG)
roman-color --sca 10 --program 1062 --pass 1 --gray observation=5,visit=1,exposure=1 \
    --no-ds9 --out-dir /data/color

# Every header keyword of 4 SCAs as one CSV  (166 columns)
roman-metadata --visit-id 0106201001001005001 --exposures 1 --scas 1-4 -o meta_f158.csv

# All 18 SCAs as one WCS mosaic in DS9, with the MAST catalog and DQ layers
roman-fits --visit-id 0106201001001005001 --exposures 1 --to ds9 --dq-flags default
```

<p align="center"><img src="docs/img/gray_1062_sca10.jpg" width="360" alt="1062 F158 SCA 10, roman-color --gray"></p>

The 19-digit visit ID is program / execution plan / pass / segment /
observation / visit. MAST rejects more than four search filters. It also
ignores `--visit-id` when `--detector` is given, so use `--scas` instead.
→ [workflows/look-at-an-exposure.md](docs/workflows/look-at-an-exposure.md)

### 2. Photometry of an exposure

```bash
roman-phot --visit-id 0106201001001005001 --list                          # what would run
roman-phot --visit-id 0106201001001005001 --exposures 1 --scas 10 --workers 1   # 1 SCA, 1.5 min
roman-phot --visit-id 0106201001001005001 --exposures 1                   # all 18 SCAs
roman-zodi --ra 58.6 --dec -49.4 --time 2026-09-29T04:13:00 --filter F158 # predicted zodi only
```

On 2026-10-07, SCA 10 gave 339 point sources, 2329 extended sources and 83
bright stars (ePSF-fitted). The measured sky was 1.7 × the zodipy zodi
prediction and 1.33 × the STScI background model (zodi + galactic +
thermal). Outputs go to `<output_root>/01062/exposures/<exp_label>/`:
catalogs, a per-SCA summary, overlays, zoo pages, background, zodi and ePSF
mosaics. On machines with ≤ 8 GB, run few SCAs per call: the PNG step
can be killed for memory while the catalogs are fine.

For many exposures of one filter, build an ePSF library once and fit with
it: `roman-phot --epsf-lib-add LIB` → `roman-epsf-lib build LIB` →
`roman-phot --epsf-lib LIB`.
→ [workflows/photometry.md](docs/workflows/photometry.md),
[reference/epsf-library.md](docs/reference/epsf-library.md)

### 3. One catalog for a whole program

```bash
roman-catalog /data/phot/01062 --list                 # which exposures would be merged
roman-catalog /data/phot/01062 --max-sources 0        # merge, Gaia DR3 names, every source kept
roman-catalog-force /data/phot/01062                  # forced photometry of every source in every covering exposure
roman-catalog-plots /data/phot/01062                  # Hess, colour-colour, counts, depth, repeatability, vs Gaia
roman-sky /data/phot                                  # every program in the output root on one sky map
```

Four 1062 F158 exposures gave 7055 sources (905 stars, 5795 galaxies, 138
with a Gaia name) in 9 s, with ~80 % of Gaia stars recovered and offsets of
a few mas. **Use `--max-sources 0`.** The default keeps only the 10,000
brightest sources: on 12 exposures of 1062 that was 10,000 of 116,912. Merge
only exposures whose WCS is good (`gaia_recovered_frac` ≈ 0.8 in
`catalog/*_exposures.csv`).
→ [workflows/program-catalog.md](docs/workflows/program-catalog.md)

### 4. Are these extended sources real?

```bash
roman-ext-vet /data/phot/01062                                      # verdicts from the catalogs alone (2 s)
roman-zoo-force /data/phot/01062 --n-objects 20 --workers 4         # same positions in every exposure (49 s)
roman-zoo-force /data/phot/01062 --verdicts transient --n-objects 6 # look at what was flagged
roman-zoo-align --program 1062 --nexus-dir /data/phot --n-objects 60   # aligned + difference zoos
roman-zoo-label serve /data/phot                                    # click stamps: galaxy / star / artifact
roman-zoo-trainer serve /data/phot                                  # the same over every program, one label file, model refits
roman-phot ... --zoo-labels /data/phot/01062                        # use those labels in later runs
```

On 1062 F158, 80 % of the extended detections were seen again on other
pixels. The six "transients" were all halo pieces cut differently by the
deblender. Only a dither separates sky from detector: repeats at one
pointing land on the same pixels. `roman-zoo-align` needs
`roman-phot --zoo-stamps-fits`.
→ [workflows/zoo-artifacts.md](docs/workflows/zoo-artifacts.md)

### 5. Photometric trends in a revisited field

```bash
roman-phot --program 1043 --execution-plan 3 --pass 1 --observation 8 --no-zoo   # each visit
roman-catalog /data/phot/01043 --execution-plan 3 --max-sources 0
roman-trend /data/phot/01043 --max-zp-offset 20 --cell 512    # repeatability + trend per filter/SCA/cell
```

<p align="center"><img src="docs/img/trend_1043.jpg" width="520" alt="1043 EP3 trend per filter"></p>

1043 EP3, passes 1–4: back-to-back exposures repeat to ~12 mmag per star
and < 1 mmag per exposure (F158–F213). F184 and F213 lose ~0.35 % in 1.5
days. The first F062 exposure after the slew is 54–86 mmag faint, with a
broader PSF; `--max-zp-offset` keeps such exposures out of the trend.
→ [workflows/trending.md](docs/workflows/trending.md)

`roman-trend --flux aper_dumo --ice` fits a thin-film ice model to all eight
filters at once. On 1043 EP3 (passes 1–6, SCAs 1 and 10) neighbouring
filters change in opposite directions (F087 +6 %, F106 −0.7 %, F129 +3.6 %
in 16.6 days): interference in ~450 nm of ice already there, growing
~5 nm/day. → [workflows/ice.md](docs/workflows/ice.md)

### 6. A gap-filled mosaic, viewed in the browser

```bash
roman-mosaic --program 1084 --pass 2 --filter F158 --list            # groups, nothing streamed
roman-mosaic --program 1084 --pass 2 --filter F158 --exposures 1,4 \
    --near 264.35 73.184 --radius 4 --north-up --out-dir /data/mosaics   # a crop: 3.5 min
roman-mosaic --from-tiles /data/mosaics/<label> --stretch sqrt       # new look, no MAST
roman-zoom /data/mosaics/<label>                                     # open <label>_zoom/index.html
```

<p align="center"><img src="docs/img/mosaic_1084_f158.jpg" width="360" alt="1084 F158 mosaic of 3 exposures"></p>

Three exposures on one north-up grid (4366 × 4366 px at 0.11″/px): 80 % of
it covered twice or more, every SCA's sky matched, and 3 s to make the
browser zoom. For photometry on summed repeats, use `roman-fits --stack`
then `roman-phot --stack-dir`. For a finer grid from sub-pixel dithers, add
`--stack-oversample 2`.
→ [workflows/mosaics.md](docs/workflows/mosaics.md),
[reference/stacks-and-mosaics.md](docs/reference/stacks-and-mosaics.md)

### 7. L1 ramps → L2, then detector non-linearity

```bash
roman-l1-batch plan --manifest /tmp/l1/manifest.jsonl --output-root /tmp/l1 --program 1024  # MAST only
slurm/submit_l1.sh --program 1024 --limit 1          # one SCA file first, to size the jobs
roman-mast --l2-dir $ROMAN_PHOT_OUTPUT_ROOT/01024/l2 # local L2 behaves like MAST, no token
roman-lolo run $ROMAN_PHOT_OUTPUT_ROOT/01024/l2 --out-dir lolo --scas 1 --filter F106
```

Program 1024 has only L1 on MAST: 828 SCA files in 46 exposures to
calibrate. `--l2-dir` works with `roman-mast`, `roman-fits`, `roman-phot`,
`roman-mosaic`, `roman-color` and `roman-metadata`. `roman-lolo` fits
count-rate non-linearity from lamp-on/lamp-off sets: 32 s per set and SCA.
The full romancal pipeline has not yet been run end to end on a 1024 ramp,
because it ran out of memory on the 7 GB development machine.
→ [workflows/ramps-to-l2.md](docs/workflows/ramps-to-l2.md)

### 8. Telemetry and the RCS ice monitor

```bash
roman-telem --plot-groups tlm_groups.yaml --list-groups                       # what groups exist
roman-telem -m WFI_MCE_SRCS_PD1_V WFI_MCE_SRCS_PD2_V -s 2026-09-29 -e 2026-09-30 \
    -o pd.csv --plot-output pd.png                                            # two mnemonics, one day
roman-telem --ice-monitor --ice-cache-dir ~/ice_cache -o ice.csv --plot-output ice.png
```

<p align="center"><img src="docs/img/ice_monitor.jpg" width="520" alt="RCS photodiode trend, 1039 + 1063"></p>

The ice monitor trend covers 185 passes of programs 1039 and 1063 (2026-09-12
to 10-07; 50 s with a cache). Up to 10-01 the dark and bands 1–3 were flat to
±0.2 %, and the red LEDs (bands 4–6) rose by up to 1.6 %. On 2026-10-06
every state jumps by several per cent, and PD1 and PD2 now disagree; this is
not a known reset (`--ice-reset-after 11 57` splits it off). Use `-m`, not
`--mnemonics`, which argparse reads as `--mnemonics-file`.
→ [workflows/telemetry.md](docs/workflows/telemetry.md)

### 9. Many exposures on a SLURM cluster

```bash
slurm/submit.sh --program 1043 --execution-plan 3      # roman-phot, one array task per exposure
slurm/submit_groups.sh roman-mosaic --program 1084 --filter F158   # one task per mosaic (or stack) group
slurm/submit_epsf_lib.sh LIB                           # ePSF library, one task per (filter, SCA)
slurm/submit_l1.sh --program 1024                      # romancal L1 → L2, one task per SCA file
roman-cmdlog --failed                                  # what failed, where, with SLURM job ids
roman-phot-digest                                      # programs/exposures done since you last looked
```

Every `roman-*` command logs what it ran and what it wrote to
`~/.roman-mast-tools/commands.jsonl`. `roman-cmdlog --find PATH` tells you
which command made a folder. Setup, sizing and retries:
[slurm/README.md](slurm/README.md),
[reference/calibration-and-ops.md](docs/reference/calibration-and-ops.md).

---

## All the tools

| Command | What it does | Reference |
| --- | --- | --- |
| `roman-mast` | List exposures and products on MAST (program, visit ID, filter, date, ...) or in local L2 folders | [data-access](docs/reference/data-access.md) |
| `roman-fits` | Stream SCAs to FITS files or a DS9 mosaic; L3 visit coadds (`--coadd`) | [data-access](docs/reference/data-access.md) |
| `roman-fits --stack` | Stack repeats or dithers on the SCA grids; drizzle (`--stack-oversample`); destripe | [stacks-and-mosaics](docs/reference/stacks-and-mosaics.md) |
| `roman-metadata` | Every header keyword of every SCA, as a CSV | [data-access](docs/reference/data-access.md) |
| `roman-view-sca` | One SCA in DS9 or matplotlib, with a quick photometry option | [data-access](docs/reference/data-access.md) |
| `roman-color` | RGB composite of three filters, or a full-resolution grayscale PNG: one SCA, the focal plane, stacks or mosaics | [roman-color](docs/reference/roman-color.md) |
| `roman-mosaic` | Gap-filled sky mosaics straight from MAST, one per dither group; `--from-tiles` re-renders | [stacks-and-mosaics](docs/reference/stacks-and-mosaics.md) |
| `roman-zoom` | Tile pyramid of a mosaic or big image for the browser (HTML), map viewers (MBTiles) or BigTIFF | [stacks-and-mosaics](docs/reference/stacks-and-mosaics.md) |
| `roman-group-batch` | `roman-fits --stack` or `roman-mosaic` as a SLURM array, one task per group | [stacks-and-mosaics](docs/reference/stacks-and-mosaics.md) |
| `roman-phot` | Photometry of every SCA: point / extended / bright-star / artifact catalogs, ePSF fluxes, background, zodi and sky-model maps, zoo pages | [roman-phot](docs/reference/roman-phot.md) |
| `roman-phot-rezp` | Fix the magnitudes of roman-phot outputs made before 2026-10-21 (DN/s zeropoint on MJy/sr data) in place, no re-streaming | [roman-phot](docs/reference/roman-phot.md#fixing-older-outputs-roman-phot-rezp) |
| `roman-zp-correct` | Bring finished roman-phot / roman-l4 outputs to the WFI flux-scale correction table (per filter × SCA) in place, and rebuild their catalogs; re-run when the table improves | [roman-phot](docs/reference/roman-phot.md#wfi-zp-correction-on-finished-outputs-roman-zp-correct) |
| `roman-nea` | Guiding noise-equivalent angle (FAC telemetry) for roman-phot outputs made before it had it (`fill`), and NEA vs pitch and roll over all exposures, also per category: imaging/grism/prism, before/after a date, filter, program (`map`) | [telemetry](docs/reference/telemetry.md#guiding-noise-equivalent-angle-nea-roman-phot-and-roman-nea) |
| `roman-phot --crowdphot` | Crowded SCAs (globular clusters, galactic plane) measured by CrowdPhot.jl (Julia) | [crowdphot](docs/reference/crowdphot.md) |
| `roman-crowd-check` | Is the photometry right in a crowded field? Model and residual images, neighbour-subtracted refit, an ePSF rebuilt from neighbour-subtracted stars, artificial stars, back-to-back repeatability per method | [crowded-photometry](docs/reference/crowded-photometry.md) |
| `roman-zodi` | Predicted zodiacal light (zodipy) for any pointing, time and filter | [roman-phot](docs/reference/roman-phot.md#predicted-zodiacal-light-roman-zodi) |
| `roman-rbt` | Predicted total sky (STScI Roman Background Tool: zodi + galactic + thermal) | [roman-phot](docs/reference/roman-phot.md#predicted-total-sky-roman-rbt) |
| `roman-epsf-lib` | Build and check a 9-zone ePSF library per filter and SCA | [epsf-library](docs/reference/epsf-library.md) |
| `roman-epsf-lib-batch` | The library build as a SLURM array | [epsf-library](docs/reference/epsf-library.md) |
| `roman-psf-grating` | Faint grating spectra (60°/240° and 0°/180° streaks) in the wings of saturated stars: per-star and per-SCA spectra, radius scale per filter | [psf-grating](docs/reference/psf-grating.md) |
| `roman-halo` | Remove saturated stars' halos, spikes and streaks from L2 SCAs down to the background (cosmetic mosaics, faint sources near bright stars) | [halo](docs/reference/halo.md) |
| `roman-clean` | Mask bad pixels the DQ array misses and fill saturated star cores from a PSF, for display; `--clean` does the same inside roman-mosaic, roman-fits --stack and roman-color | [clean](docs/reference/clean.md) |
| `roman-grating-spec` | Clean spectrum of both grating features for one bright star of a roman-psf-grating run (trace fit + optimal extraction, every exposure + robust median), compared with a stellar template × λ^−2 efficiency | [grating-spec](docs/reference/grating-spec.md) |
| `roman-lflat` | Large-scale flat (L-flat) and SCA-to-SCA steps from dithered star photometry (1059), merged with new per-pixel flats into per-SCA corrections that `roman-mosaic --flat-correction` applies | [lflat](docs/reference/lflat.md) |
| `roman-phot-batch` | `roman-phot` over many exposures as a SLURM array | [program-tools](docs/reference/program-tools.md), [slurm/README.md](slurm/README.md) |
| `roman-catalog` | Merge a program's catalogs into one source list with Roman IDs and Gaia names | [program-tools](docs/reference/program-tools.md) |
| `roman-catalog-force` | Forced aperture + ePSF photometry of every catalog source in every covering exposure (re-streams once), filling the gaps | [program-tools](docs/reference/program-tools.md) |
| `roman-catalog-plots` | Diagnostic plots of that catalog: Hess, colour-colour, counts, depth, repeatability, Gaia | [program-tools](docs/reference/program-tools.md) |
| `roman-trend` | Repeatability and epoch-to-epoch photometric trends for revisited fields | [program-tools](docs/reference/program-tools.md) |
| `roman-sky` | All programs in an output root on one all-sky map (PNG + interactive HTML) | [program-tools](docs/reference/program-tools.md) |
| `roman-stars` | Every good star in all programs of an output root: one star catalog, Gaia/2MASS/PS1 matches, CMDs, colour terms, zeropoint checks per program and SCA | [program-tools](docs/reference/program-tools.md#roman-stars-every-good-star-in-the-whole-output-tree) |
| `roman-ext-vet` | Flag extended sources that are detector features, persistence or deblending artifacts | [program-tools](docs/reference/program-tools.md) |
| `roman-zoo-force` | Cutouts and forced fluxes at chosen positions in every exposure that covers them | [program-tools](docs/reference/program-tools.md) |
| `roman-zoo-align` | The same objects in the same grid in every exposure, plus difference zoos | [program-tools](docs/reference/program-tools.md) |
| `roman-l1-batch` | romancal L1 → L2 for programs with no archive L2, as a SLURM array | [calibration-and-ops](docs/reference/calibration-and-ops.md) |
| `roman-lolo` | Count-rate non-linearity from lamp-on / lamp-off L2 | [calibration-and-ops](docs/reference/calibration-and-ops.md) |
| `roman-flat` | RCS flat and dark levels per SCA in DN/s and e/s (CRDS gain), masked pixels, one CSV row per exposure | [calibration-and-ops](docs/reference/calibration-and-ops.md) |
| `roman-cmdlog` | What was run, where, and what it wrote | [calibration-and-ops](docs/reference/calibration-and-ops.md) |
| `roman-phot-digest` | Which programs and exposures roman-phot processed since you last looked; CSV / PostgreSQL export | [calibration-and-ops](docs/reference/calibration-and-ops.md#roman-phot-digest-what-roman-phot-processed) |
| `roman-s3-check` | Where this machine's S3 traffic goes and what it costs | [calibration-and-ops](docs/reference/calibration-and-ops.md) |
| `roman-telem` | Engineering DB telemetry: query, save, plot, CAR bands, RCS ice monitor | [telemetry](docs/reference/telemetry.md) |
| `python -m roman_telem_plot` | Re-plot a saved telemetry CSV | [telemetry](docs/reference/telemetry.md) |

Modules, settings, environment variables, notebooks and the other scripts:
[reference/internals.md](docs/reference/internals.md).

## Known problems

The bugs found while checking these pages are listed, with how to work
around them, in [docs/README.md](docs/README.md#known-problems-checked-2026-10-07).

## Notes

- Production MAST (`mast.stsci.edu`) is the default and holds the
  commissioning data. The pre-launch I&T server `mastint` is internal to
  STScI; see [MAST_INT_WORKAROUND.md](MAST_INT_WORKAROUND.md) for history.
- MAST sometimes fails searches for a while (`401 Only authorized users…`
  with the token accepted). Wait and retry.
- Development notes: [DEVELOPMENT.md](DEVELOPMENT.md). Licence:
  [LICENSE.md](LICENSE.md), [NOTICE.md](NOTICE.md).
- Questions about Roman data products or MAST access: the Roman Help Desk
  at STScI.
