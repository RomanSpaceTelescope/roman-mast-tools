# roman-mast-tools

Tools for Roman Space Telescope WFI commissioning: find exposures on MAST,
stream them straight into memory (no bulk download), look at them, run
photometry on every SCA, merge and vet catalogs across a program, and trend
engineering telemetry.

Everything below was checked against production MAST on 2026-10-01 with
program **1062** (2026-09-29: six filters, two pointings per pass, two
passes, good WCS). Each example says what it printed and how long it took.

---

## The tools

| Command | What it does | Docs |
| --- | --- | --- |
| `roman-mast` | List exposures on MAST (by program, visit ID, filter, date, ...) | [data access](docs/reference/data-access.md) |
| `roman-fits` | Stream SCAs to FITS files or a DS9 mosaic; co-add repeats | [data access](docs/reference/data-access.md) |
| `roman-metadata` | Every header keyword of every SCA, as a CSV | [data access](docs/reference/data-access.md) |
| `roman-view-sca` | Look at one SCA in DS9 or matplotlib, with a quick photometry option | [data access](docs/reference/data-access.md) |
| `roman-color` | RGB composite of three filters, or a full-resolution grayscale PNG, for one SCA or the focal plane | [roman-color](docs/reference/roman-color.md) |
| `roman-phot` | Photometry of every SCA of an exposure: point / extended / bright-star / artifact catalogs, ePSF fluxes, background and zodi maps, zoo pages | [roman-phot](docs/reference/roman-phot.md) |
| `roman-zodi` | Predicted zodiacal light for any pointing and time | [roman-phot](docs/reference/roman-phot.md#predicted-zodiacal-light-roman-zodi) |
| `roman-phot-batch` | `roman-phot` over many exposures as a SLURM job array | [slurm/README.md](slurm/README.md) |
| `roman-catalog` | Merge a program's catalogs into one source list with Roman IDs and Gaia names | [program tools](docs/reference/program-tools.md#roman-catalog-one-catalog-per-program) |
| `roman-ext-vet` | Flag extended sources that are detector features, persistence or deblending artifacts, using the other exposures | [program tools](docs/reference/program-tools.md#roman-ext-vet-flag-extended-source-artifacts-across-exposures) |
| `roman-zoo-force` | Cutouts and forced fluxes at chosen positions in every exposure that covers them | [program tools](docs/reference/program-tools.md#roman-zoo-force-forced-cutouts-wherever-a-source-is-covered) |
| `roman-zoo-align` | The same objects in the same grid in every exposure, plus difference zoos | [program tools](docs/reference/program-tools.md#roman-zoo-align-the-same-objects-in-the-same-tiles-every-exposure) |
| `roman-telem` | Telemetry from the MAST Engineering DB: query, save, plot, CAR bands, RCS ice monitor | [telemetry](docs/reference/telemetry.md) |
Create and activate the conda environment:

```bash
mamba env create -f environment.yml
mamba activate roman-mast-tools
```

If the environment already exists and you need to update it:

```bash
mamba env update -f environment.yml --prune
```

Verify the install:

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

# Coadd tiles (product_type=p_visit_coadd) instead of per-SCA exposures
roman-fits --program 1039 --execution-plan 2 --pass 4 --observation 7 --coadd --exposures 1 --to fits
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
- `--coadd` — stream coadd mosaic tiles instead of per-SCA exposures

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
roman-zoo-align --program 1062 --forced                     # blink zoos from the forced stamps
```

Outputs: `{program}_forced.csv` (target × exposure: status, forced flux/SNR/mag,
detected in the catalogs or not, DQ fractions), `_forced_targets.csv`,
`_forced_zoo_pNN.png` (rows = targets, columns = exposures by filter, one
stretch per row so a non-detection looks as empty as it is), and a
`{exp_label}_forced_stamps.fits` per exposure in the roman-zoo-stamps layout.

Cost follows the number of distinct SCA files, not targets: the brightest
targets are spread over the focal plane, so 30 targets in 8 exposures meant 84
files. With `--workers 4`, 36 files took about 3 minutes. A worker killed for
memory makes it rebuild the pool one worker smaller and retry what was left.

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
# --save-png also writes rgb_sca07.png into --out-dir (give it a path to
# choose the name). DS9 is optional: without it you still get the PNG.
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
# --save-png writes rgb_mosaic.png (focal-plane layout) next to them.
roman-color --mosaic --program 1047 --pass 1 --from-cache --save-png \
    --blue  filter=F087,exposure=2 \
    --green filter=F129,exposure=2 \
    --red   filter=F184,exposure=2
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
   going blue-dominated. With no PATH the file is `rgb_sca{NN}.png` in
   `--out-dir`; a relative PATH goes under `--out-dir`.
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
   the focal plane.
5. Builds **three multi-extension FITS** (one per RGB channel, each
   holding all 18 SCAs as extensions with SIP WCS headers) and writes
   them to `out_dir/mosaic_{red,green,blue}.fits`.
6. Pushes the three MEFs into **a single DS9 RGB frame** via
   `fits mosaicimage wcs` on the matching rgb channel — DS9 stitches the
   18 SCAs per channel by WCS and combines the three channels into one
   focal-plane color view.

`--save-png [PATH]` renders the same three-channel stretch to a PNG with
matplotlib before the DS9 push, so it works with or without DS9 (default
name `rgb_mosaic.png` in `--out-dir`). By default the 18 SCAs are tiled
in the fixed WFI focal-plane layout (`roman_phot._WFI_SCA_LAYOUT`) with
no reprojection, so the frame is the physical detector footprint:
compact, and the same orientation every run. Add `--png-wcs` to instead
reproject every SCA onto a common north-up celestial grid (the grid
`--save-fits` writes). That holds three full-focal-plane arrays in RAM
and pads the frame with the blank corners that come from the roll angle.
`--no-ds9` skips step 6; if DS9 turns out to be unavailable after
`--save-png` / `--save-fits` were written, the run warns and exits
cleanly instead of failing.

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

Plus `python -m roman_telem_plot` (re-plot saved telemetry) and a few
analysis scripts and notebooks ([internals](docs/reference/internals.md)).

## Workflows

Step-by-step, with the real output of each step:

1. [Find an exposure and look at it](docs/workflows/look-at-an-exposure.md):
   `roman-mast` → `roman-fits` / DS9 → `roman-color` → `roman-metadata`
2. [Photometry of an exposure](docs/workflows/photometry.md): `roman-phot`,
   what it writes, what to check
3. [One catalog for a whole program](docs/workflows/program-catalog.md):
   many exposures → `roman-catalog`
4. [Are these extended sources real?](docs/workflows/zoo-artifacts.md):
   `roman-ext-vet` → `roman-zoo-force` → `roman-zoo-align`
5. [Telemetry trends and the RCS ice monitor](docs/workflows/telemetry.md)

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
- `crds` is needed for calibrated zeropoints.

Details, conda, Windows and checks: [INSTALL.md](INSTALL.md).

## MAST token

Every MAST search, and the Engineering DB, needs a token, including for
public programs.

1. Sign in at <https://auth.mast.stsci.edu/token> and create a token with
   Roman access.
2. Keep it out of the repo, e.g. in `~/.mast_token` (`chmod 600`).
3. Give it to the tools through the environment:

```bash
export MAST_API_TOKEN=$(cat ~/.mast_token)
```

A file `mast_api_token.txt` in the current folder also works.

## Five minutes on real data

```bash
# 1. What did pass 1 of program 1062 take?  (24 exposures, 9 s)
roman-mast --visit-id '01062010010010*'

# 2. Two SCAs of the first F158 exposure as FITS  (23 s, 67 MB each)
roman-fits --visit-id 0106201001001005001 --exposures 1 --scas 1,10 --out-dir /data/wfi

# 3. A full-resolution picture of SCA 10  (23 s)
roman-color --sca 10 --program 1062 --pass 1 --gray observation=5,visit=1,exposure=1 \
    --no-ds9 --out-dir /data/color

# 4. Photometry of that SCA  (about 1.5 min; catalogs, overlays, zoo, background maps)
echo -e "[paths]\noutput_root = /data/phot" > config.ini
roman-phot --visit-id 0106201001001005001 --exposures 1 --scas 10 --workers 1
```
roman_mast.py       ← foundation: MAST auth, product search, S3 streaming
roman_fits.py       ← output layer: ASDF → FITS/DS9, SIP WCS, catalog overlays
roman_metadata.py   ← metadata CSV export
roman_view_sca.py   ← interactive single-SCA viewer + background/photometry
roman_phot.py       ← batch photometry across all 18 SCAs + focal-plane mosaics
roman_catalog.py    ← per-program catalog: cross-match roman_phot outputs + Gaia names
roman_catalog_plots.py ← diagnostic plots of that catalog (Hess, color-color, depth, ...)
```

**Telemetry pipeline**
```
roman_telem.py      ← MAST EDB queries: mnemonic search, retry logic, I/O
roman_telem_plot.py ← trending plots with grouping + layout control
```

Every science tool builds on `roman_mast` primitives. Every telemetry tool
builds on `roman_telem`'s query and I/O logic.

### Streaming pipeline

Step 4 found 339 point sources, 2330 extended sources and 83 bright stars on
SCA 10, with a sky 1.7 × the predicted zodiacal light. Outputs are in
`/data/phot/01062/exposures/0106201001001005001_0001_f158/`.

---

## Configuration

`roman-phot` and `roman-color` take their output root from a `config.ini`
(`--config FILE`, else `~/config.ini`, else `./config.ini`, else the
current folder):

```ini
[paths]
output_root = /data/phot
```

| Environment variable | Used for |
| --- | --- |
| `MAST_API_TOKEN` | MAST and the Engineering DB |
| `MAST_API_TOKEN_INT` | `roman-telem --server int` (internal test server) |
| `ROMAN_TELEM_GROUPS` | Default groups file for `roman-telem GROUP ...` |
| `CRDS_PATH`, `CRDS_SERVER_URL` | CRDS reference files for `roman-phot` zeropoints |
| `STPSF_PATH` | STPSF data for aperture corrections |

## Notes

- Production MAST (`mast.stsci.edu`) is the default and holds the
  commissioning data. The pre-launch I&T server `mastint` is internal to
  STScI; see [MAST_INT_WORKAROUND.md](MAST_INT_WORKAROUND.md) for history.
- MAST occasionally rejects some filter combinations or fails searches
  for a while. Use `--visit-id` and retry; see
  [data access](docs/reference/data-access.md#search-flags-shared-by-all-tools).
- Development notes: [DEVELOPMENT.md](DEVELOPMENT.md). Licence:
  [LICENSE.md](LICENSE.md), [NOTICE.md](NOTICE.md).
- Questions about Roman data products or MAST access: the Roman Help Desk
  at STScI.
