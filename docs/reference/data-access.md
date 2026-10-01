# Finding and streaming data: `roman-mast`, `roman-fits`, `roman-metadata`, `roman-view-sca`

These four tools find Roman WFI exposures on MAST and stream them into
memory, FITS files, DS9 or a metadata CSV. Every other science tool
(`roman-phot`, `roman-color`, `roman-zoo-force`) uses the same search and
streaming code, so the selection flags below work there too.

Examples use program 1062 (2026-09-29: 6 filters, 2 pointings per pass,
2 passes, good WCS). All of them were run against production MAST on
2026-10-01. For a guided walk-through see
[workflows/look-at-an-exposure.md](../workflows/look-at-an-exposure.md).

---

## Selecting data

### The visit ID

Every exposure belongs to a 19-digit visit ID, `PPPPPCCAAASSSOOOVVV`:

| Digits | Field | `0106201001001005001` |
| --- | --- | --- |
| `PPPPP` | program | 1062 |
| `CC` | execution plan | 1 |
| `AAA` | pass | 1 |
| `SSS` | segment | 1 |
| `OOO` | observation | 5 |
| `VVV` | visit | 1 |

A visit holds one or more exposures, numbered 1, 2, … (the 4-digit `_NNNN_`
in the file names). One exposure has up to 18 SCA files:
`r0106201001001005001_0001_wfi10_f158_cal.asdf` is visit
`0106201001001005001`, exposure 1, SCA 10, F158, level 2 (`cal`).

### Search flags (shared by all tools)

| Flag | What it means |
| --- | --- |
| `--visit-id ID` | Full 19-digit visit ID, or a wildcard such as `01062010010010*` (pass 1 of 1062). The most reliable way to pin a visit. |
| `--program N` | APT program |
| `--execution-plan`, `--pass`, `--segment`, `--observation`, `--visit` | The visit-ID fields one at a time |
| `--exposure N` | Exposure number inside the visit (server-side) |
| `--filter F158` | Optical element (alias of `--optical-element`); `--no-dark` drops darks |
| `--detector 4` | One SCA (`WFI04`, `wfi04` or `4`). Not together with `--visit-id` (see below) |
| `--days N`, `--start-date DATE` | Only exposures taken in the last N days, or on/after DATE (UTC) |
| `--data-level 1\|2\|gw\|none` | `uncal`, `cal` (default), guide window, or every kind |
| `--kinds cal,cat_sca` / `--list-kinds` | Exact product kinds; `--list-kinds` prints the menu |
| `--sca-only` | Per-SCA files only (drops the `p_visit_coadd` mosaic tiles) |
| `--server URL` | Another MAST host. The default, production `mast.stsci.edu`, holds the commissioning data. |

> **MAST quirks (measured 2026-10-01).**
> - **At most four filters per search.** The tools add `product_type`
>   themselves, and MAST answers `InvalidQueryError` when a search has more
>   than five criteria. `--program 1062 --pass 1 --observation 5 --detector 4`
>   works; adding `--visit 1` fails.
> - **`--visit-id` with `--detector` is ignored.** MAST then returns every
>   file of that detector in the archive (3000+ rows). Use `--program`,
>   `--pass`, `--observation` with `--detector`, or `--visit-id` without it
>   (and `--scas` in `roman-fits`/`roman-phot`, which filters on our side).
> - **Outages.** That morning MAST rejected every `pass`/`segment`/`visit`
>   filter for a while, and later answered every search with
>   `401 Only authorized users can make search API calls` although the login
>   worked. Both cleared within hours.
>
> If a search fails, use `--visit-id` (exact or wildcard) and fewer fields,
> and try again a little later before suspecting your token.

### Exposure numbers: two different meanings

- `--exposure N` and `--exposures SPEC` (in `roman-fits`, `roman-metadata`,
  `roman-phot`) match the **file name** number, the exposure inside its
  visit. With a wildcard that matches several visits, `--exposures 1`
  selects exposure 1 of **every** visit.
- In Python, `res.select(1)`, `res.stream(1)`, `res.to_fits(1)` take the
  **row number** of the printed list (1-based). Use the tuple form
  `res.select(('0106201001001005001', 1))` to say exactly what you mean.

---

## `roman-mast`: list what is on MAST

Listing is the default; there is no `--list` flag.

```bash
# Pass 1 of program 1062: 24 exposures, 18 SCAs each
roman-mast --visit-id '01062010010010*'

# Every F158 exposure of observation 5 (both passes)
roman-mast --program 1062 --observation 5 --filter F158

# Last two days, darks excluded, saved as CSV (one row per exposure)
roman-mast --days 2 --no-dark --csv recent.csv

# Which product kinds exist (cal, uncal, cat_sca, coadd, segm, gw, ...)
roman-mast --list-kinds
roman-mast --visit-id 0106201001001005001 --data-level none
```

Output of the first command, trimmed:

```
  Criteria      : {'visit_id': '01062010010010*', 'product_type': 'l2'}
  Kinds         : cal
  Result rows   : 432  (files inferred — add --enumerate-products to verify)
  Exposures     : 24

  #  Visit ID              Prog  EP  Pass  Seg  Obs  Vis   Exp  Filter   SCAs  RA        Dec        ...  PA(V3)   Start (UTC)
  1  0106201001001001001   1062   1     1    1    1    1     1  F062       18  58.62018  -49.36295  ...  115.170  2026-09-29T02:31:31
  2  0106201001001001001   1062   1     1    1    1    1     2  F062       18  58.62018  -49.36296  ...  115.170  2026-09-29T02:36:54
  3  0106201001001001002   1062   1     1    1    1    2     1  F062       18  59.14956  -49.12430  ...  114.773  2026-09-29T02:42:57
 ...
 13  0106201001001005001   1062   1     1    1    5    1     1  F158       18  58.62018  -49.36296  ...  115.170  2026-09-29T04:13:10
```

Took 9 s. Visits 1 and 2 of each observation sit at two pointings about
0.4° apart; the PI, program title and V1 columns are cut here.

Other options: `--max-rows`, `--show-files` (print the file names too),
`--no-proposal` (hide PI/title), `--enumerate-products` (ask MAST for the
real file list instead of building names from `fileSetName`; slow),
`--pitch-roll` (sun pitch and roll per exposure; needs `roman_opup_tools`,
which is not installed by default), `--quiet`, `--no-color`.

`program_title` is `WFI_IMAGING` for every commissioning program, and no MAST
column carries the CAR number. Map a CAR to its APT program and pass from the
CAR itself.

---

## `roman-fits`: stream SCAs to FITS files or DS9

The search flags find exposures; `--exposures` then picks which to write
(by file-name number, default all) and `--scas` which detectors.

```bash
# Two SCAs of one exposure as FITS (23 s, 67 MB per SCA)
roman-fits --visit-id 0106201001001005001 --exposures 1 --scas 1,10 \
    --to fits --out-dir /data/wfi

# The whole exposure, RICE-compressed .fits.fz
roman-fits --visit-id 0106201001001005001 --exposures 1 --compress --out-dir /data/wfi

# Both exposures of the visit: one folder each
roman-fits --visit-id 0106201001001005001 --exposures 1-2 --out-dir /data/wfi

# Into a running DS9 (`ds9 &` first; needs pyds9) as a WCS mosaic, with the
# MAST L4 catalog drawn as regions and DQ bits as coloured layers
roman-fits --visit-id 0106201001001005001 --exposures 1 --to ds9 --dq-flags default

# Co-add the two repeats per SCA (same pointing, no reprojection)
roman-fits --visit-id 0106201001001005001 --exposures 1-2 --stack --out-dir /data/wfi

# Check the selection without streaming
roman-fits --visit-id '0106201001001005*' --exposures 1 --list
```

What the first command prints at the end:

```
[roman_mast]   SCA 01: wrote /data/wfi/v0106201001001005001_exp01/sca_01.fits  (4088x4088, 67 MB)
[roman_mast]   SCA 10: wrote /data/wfi/v0106201001001005001_exp01/sca_10.fits  (4088x4088, 67 MB)
[roman_mast]   Open in DS9:  ds9 -mosaic /data/wfi/v0106201001001005001_exp01/sca_*.fits
✓ Wrote /data/wfi/v0106201001001005001_exp01/metadata_0106201001001005001_exp01.csv
   2 row(s), 166 column(s)
```

### Output layout

```
<out-dir>/v{visit_id}_exp{NN}/              one folder per exposure
    sca_{NN}.fits                            fits mode (.fits.fz with --compress)
    metadata_{visit_id}_exp{NN}.csv          unless --no-metadata
    catalog/                                 ds9 mode, unless --no-catalog
        r..._wfi{NN}_..._cat.parquet         one per SCA that has an L4 catalog
        catalog_{visit_id}_exp{NN}.reg       all of them as DS9 regions
<out-dir>/v{visit_id}_stack{NN}/             with --stack
<out-dir>/coadd/                             with --coadd (MAST mosaic tiles)
```

Each FITS file is one image (primary HDU): the `cal` science array in
**DN/s**, with the Roman gwcs approximated as a SIP header (`--sip-degree`,
default 4, good to about 0.1 px across an SCA). DQ and error arrays are not
written; DS9 mode shows DQ as overlays. To get MJy/sr, multiply by
`meta.photometry.conversion_megajanskys` from the metadata CSV (the
photometry tools do this themselves). For exact astrometry use the gwcs in
the ASDF file.

### Options

| Option | What it means |
| --- | --- |
| `--to fits\|ds9` | Output (default `fits`) |
| `--exposures 1`, `1-4`, `1,3`, `all` | Which exposures, by file-name number |
| `--scas 4`, `1-6`, `1,3,5` | Which SCAs (default all) |
| `--out-dir DIR` | Root for the per-exposure folders (default: current folder) |
| `--compress` | RICE-compressed `.fits.fz` |
| `--workers N` | SCAs streamed at once (default 8) |
| `--stack`, `--stack-weight ivar\|uniform`, `--no-stack-interpolate` | Co-add the selected exposures SCA by SCA. Needs the same pointing (repeats in one visit). Streams one exposure at a time, so memory does not grow with the number of exposures. Pixels bad in every exposure are interpolated unless `--no-stack-interpolate`. |
| `--coadd` | Stream the MAST mosaic tiles (`p_visit_coadd`) instead |
| `--dq-flags SPEC` | DS9: one coloured layer per DQ bit, e.g. `default` or `DO_NOT_USE:red,HOT:magenta`. `--no-dq-overlay` turns the default overlay off. |
| `--ds9-target NAME`, `--ds9-frame N` | Which DS9; load into frame N without clearing others (build a blink sequence) |
| `--no-catalog`, `--catalog-*` | DS9 catalog overlay: radius, colours, labels, include flagged sources, folder |
| `--no-metadata`, `--metadata-dir` | The metadata CSV |
| `--list`, `--max-rows` | Show the selection and stop |

---

## `roman-metadata`: every header keyword in one CSV

Streams the same exposures as `roman-fits`, flattens each SCA's `meta` tree
into dot-separated columns and writes one row per (exposure, SCA). It runs
by itself: add `--list` only to preview.

```bash
# Preview, then export exposure 1 of the visit, all SCAs
roman-metadata --visit-id 0106201001001005001 --list
roman-metadata --visit-id 0106201001001005001 --exposures 1 -o meta_1062_f158.csv

# Level 1 (uncal) metadata, a few SCAs, both exposures
roman-metadata --visit-id 0106201001001005001 --data-level 1 --exposures 1-2 --scas 1-6
```

Without `--exposures` every exposure the search finds is exported. Columns:
`visit_id`, `exposure`, `sca`; data statistics (`data_shape`, `data_min`,
`data_max`, `data_mean`, `data_valid_pixels`, `data_nan_pixels`); and every
scalar under `meta.*`, e.g. `meta.exposure.start_time`,
`meta.pointing.target_ra`, `meta.rcs.led`,
`meta.photometry.conversion_megajanskys`; 166 columns for a 1062 `cal`
file. Rows are sorted by visit, start time, exposure and SCA. `--workers`
(default 8) sets the parallel SCA reads. Four SCAs took 29 s.

Read it with `pd.read_csv(path, dtype={'visit_id': str})`, otherwise pandas
turns the visit ID into a number and drops its leading zero.

---

## `roman-view-sca`: one SCA in DS9 or matplotlib

An interactive viewer for one SCA, with the H4RG channel grid, DQ overlay
and an optional quick background fit and aperture photometry.

```bash
# MAST mode: SCA 10 of exposure 1, F158 observation 5, pass 1, visit 1
roman-view-sca --program 1062 --pass 1 --observation 5 --visit 1 \
    --exposure 1 --sca 10 --display ds9

# Same in matplotlib, with the 32-channel and 8-section grids
roman-view-sca --program 1062 --pass 1 --observation 5 --visit 1 \
    --exposure 1 --sca 10 --display mpl --channels --grid

# Quick photometry table (DAOStarFinder + polynomial sky); keep the
# streamed arrays so the next run is instant
roman-view-sca --program 1062 --pass 1 --observation 5 --visit 1 \
    --exposure 1 --sca 10 --display mpl --phot --phot-out sca10_phot.csv \
    --cache-dir ./cache

# A local ASDF file (directory + file name)
roman-view-sca --display mpl ./data r0106201001001005001_0001_wfi10_f158_cal.asdf
```

- There is no `--visit-id` here; pin the visit with the separate fields.
- `--display mpl` opens a window (`plt.show()`); there is no option to save
  a PNG, so on a headless machine use `roman-fits` or `roman-color --gray`.
- `--cache-dir` stores the streamed `data`/`dq`/WCS as `.npz` and reads them
  back on the next run.
- DS9-only options: `--scale`, `--cmap`, `--sip-degree`, `--ds9 TARGET`.
- `--bkg` is meant to subtract a smooth background and show the model and
  residuals (`--bkg-scale` sets the stretch). As of 2026-10-01 it crashes:
  `TypeError: fit_background() got an unexpected keyword argument
  'poly_degree'`. The background code moved to a `Background2D` mesh in
  `photometry.py`, so `--bkg-poly-degree` no longer applies. `--phot`
  works.
- `--phot` options and defaults: `--fwhm 1.5` px, `--det-sigma 10`,
  `--aper 2.5` × FWHM, `--annulus-inner 6` / `--annulus-outer 8` × FWHM,
  `--snr-threshold 5`. These are **not** the `roman-phot` defaults; use
  `roman-phot` for science photometry.

---

## Python API

```python
import os
from roman_mast import list_data, print_summary
from roman_fits import stream_materialized, to_fits_files

res = list_data(visit_id='0106201001001005001', sca_only=True)
print_summary(res)                         # the table roman-mast prints

exp = res.select(('0106201001001005001', 1))   # visit, exposure number
print(exp.optical_element, exp.scas[:3], exp.exposure_start_time)

# Stream two SCAs into memory with the arrays already read
# ({sca: datamodel}; safe to use after the 60 s signed URLs expire)
dms = stream_materialized(exp, res.missions, scas=[1, 10])
data = dms[10].data                        # 4088 x 4088 float32, DN/s
mjysr = data * dms[10].meta.photometry.conversion_megajanskys
ra, dec = dms[10].meta.wcs(2044, 2044)     # gwcs: pixel -> sky (deg)

# Write them as FITS: wfi/sca_01.fits, wfi/sca_10.fits (straight into
# out_dir; the CLI adds the v{visit}_exp{NN}/ folder)
os.makedirs('wfi', exist_ok=True)
to_fits_files(dms, exp, out_dir='wfi')

# One-liners (stream + write / stream + DS9)
res.to_fits(exp, out_dir='wfi', scas=[1])
res.to_ds9(exp)                            # DS9 must be running
```

`res.stream(key)` returns lazily-opened `AsdfFile`s instead. Their arrays are
read through MAST pre-signed URLs that expire after about 60 s, so read what
you need right away or use `stream_materialized`.

### Search arguments

`list_data` takes the CLI flags as keyword arguments: `program`,
`execution_plan`, `pass_` (Python keyword), `segment`, `observation`,
`visit`, `visit_id`, `exposure`, `detector`, `optical_element`,
`exposure_type` (`WFI_IMAGE`, `WFI_DARK`, …), `product_type` (`l2` or
`p_visit_coadd`), `sca_only`, `data_level` (1, 2, `'gw'`, `None`), `kinds`
(list or `'all'`), `days`, `start_date`, `token`, `server`.

### Authentication

`roman_mast.connect()` reads `MAST_API_TOKEN`, then a file
`mast_api_token.txt` in the current folder. Every MAST search needs a
token, including for public programs.
