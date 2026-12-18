# Finding and streaming data: `roman-mast`, `roman-fits`, `roman-asdf`, `roman-diff`/`roman-ratio`, `roman-metadata`, `roman-view-sca`

These tools find Roman WFI exposures on MAST and stream them into
memory, FITS files, DS9 or a metadata CSV. No bulk download: each SCA file
is read straight from MAST's storage while the tool runs. The exception is
`roman-asdf`, which saves the ASDF files themselves to disk. Every other
science tool (`roman-phot`, `roman-color`, `roman-mosaic`,
`roman-zoo-force`) uses the same search and streaming code, so the
selection flags below work there too. `roman-fits` also reads MAST's L3
visit coadds, and the same tools can read L2 files you already have on
disk (`--l2-dir`).

Examples use program 1062 (2026-09-29: 6 filters, 2 pointings per pass,
2 passes, good WCS). They were run against production MAST on
2026-10-01. For a guided walk-through see
[workflows/look-at-an-exposure.md](../workflows/look-at-an-exposure.md).

Co-adding exposures (`roman-fits --stack`, reprojection, drizzle,
destriping) and gap-filled mosaics are in
[stacks-and-mosaics.md](stacks-and-mosaics.md).

---

## Before you start: a MAST token

Every MAST search needs a token, public programs included. The tools read
`MAST_API_TOKEN` first, then a file `mast_api_token.txt` in the current
folder.

```bash
export MAST_API_TOKEN=your_token_here
```

To get one: sign in at [auth.mast.stsci.edu](https://auth.mast.stsci.edu/token)
with your STScI account and generate an API token. The same token works for
the Engineering DB (`roman-telem`, see [telemetry.md](telemetry.md)).

No token is needed for local files (`--l2-dir`, below) or for
`roman-view-sca` given a local folder or a public `s3://` path.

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

`roman-mast`, `roman-fits`, `roman-metadata`, `roman-phot`, `roman-mosaic`
and `roman-color` take these. `roman-view-sca` has its own, shorter set
([below](#roman-view-sca-one-sca-in-ds9-or-matplotlib)).

| Flag | What it means |
| --- | --- |
| `--visit-id ID` | Full 19-digit visit ID, or a wildcard such as `01062010010010*` (pass 1 of 1062). The most reliable way to pin a visit. |
| `--exclude-visit-id PATTERNS` | Drop exposures whose visit ID matches any of these comma-separated wildcards, e.g. `'0105501001001003*'` (observation 3 of 1055). Applied after the MAST query, so it works with `--detector`, and with `--l2-dir`. |
| `--program N` | APT program |
| `--execution-plan`, `--pass`, `--segment`, `--observation`, `--visit` | The visit-ID fields one at a time. `--execution-plan` also takes several plans, e.g. `3,5`: the program is queried once and the other plans are dropped afterwards (costs more rows, so check the 5000-row cap on big programs) |
| `--exposure N` | Exposure number inside the visit (MAST filters on it) |
| `--filter F158` | Optical element (alias of `--optical-element`) |
| `--no-dark` | Drop darks. Ignored when `--filter` is set. |
| `--exposure-type TYPE` | e.g. `WFI_IMAGE`, `WFI_DARK` |
| `--detector 4` | One SCA (`WFI04`, `wfi04` or `4`). Not together with `--visit-id` (see below) |
| `--days N`, `--start-date DATE` | Only exposures taken in the last N days (fractions allowed), or on/after DATE (UTC, e.g. `2026-09-29` or `2026-09-29T12:00:00`). Not both. |
| `--data-level 1\|2\|gw\|none` | `uncal`, `cal` (default), guide window, or every kind |
| `--kinds cal,cat_sca` / `--kinds all` | Exact product kinds (table below); overrides `--data-level` |
| `--list-kinds` | Print the kinds table and stop. Only `roman-mast` acts on it (see [Things to know](#things-to-know)). |
| `--sca-only` | Per-SCA files only (drops the `p_visit_coadd` mosaic tiles); same as `--product-type l2` |
| `--product-type l2\|p_visit_coadd\|any` | Which row family MAST returns. `any` = no product_type filter, not even the one `--kinds` implies (needed for 1024 pass 27 L1: those rows have no product_type, so `--kinds uncal` alone finds nothing; add `--enumerate-products`) |
| `--enumerate-products` | Ask MAST for the real file list instead of building file names from `fileSetName`. Slow on wide searches; rarely needed. |
| `--l2-dir PATH` | Read local L2 `_cal.asdf` files instead of MAST ([below](#local-l2-files---l2-dir)) |
| `--server URL` | Another MAST host. The default, production `mast.stsci.edu`, holds the commissioning data. |
| `--quiet`, `--color auto\|always\|never`, `--no-color` | Less progress output; terminal colours |

Product kinds (`roman-mast --list-kinds`):

| Kind | Row family | File | What it is |
| --- | --- | --- | --- |
| `uncal` | `l2` | `_uncal.asdf` | L1 uncalibrated ramp |
| `cal` | `l2` | `_cal.asdf` | L2 calibrated rate image (the default) |
| `wcs` | `l2` | `_wcs.asdf` | L2 WCS solution |
| `gw` | `l2` | `_gw.asdf` | Guide-window data |
| `segm_sca` | `l2` | `_segm.asdf` | L4 segmentation map, per SCA |
| `cat_sca` | `l2` | `_cat.parquet` | L4 source catalog, per SCA |
| `coadd` | `p_visit_coadd` | `_coadd.asdf` | L3 visit-coadd skycell tile |
| `segm` | `p_visit_coadd` | `_segm.asdf` | L4 segmentation map of a coadd tile |
| `cat` | `p_visit_coadd` | `_cat.parquet` | L4 source catalog of a coadd tile |

Kinds only expand rows of their own family: `cal` never invents a file name
for a coadd row.

> **MAST quirks (measured 2026-10-01).**
> - **At most four filters per search.** The tools add `product_type`
>   themselves, and MAST answers `InvalidQueryError` when a search has more
>   than five criteria. Every flag MAST filters on counts: the visit-ID
>   fields, `--visit-id`, `--exposure`, `--filter` / `--no-dark`,
>   `--detector`, `--exposure-type`, `--days` / `--start-date`.
>   `--program 1062 --pass 1 --observation 5 --detector 4` works; adding
>   `--visit 1` fails.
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

MAST returns at most 5000 rows per search. When a search hits that cap the
tools split it by pass, then segment, observation and visit, and join the
pieces. Each split adds a filter, so a very wide search with several
filters already set can run into the four-filter limit; narrow it instead.

### Exposure numbers: two different meanings

- `--exposure N` and `--exposures SPEC` (in `roman-fits`, `roman-metadata`,
  `roman-phot`) match the **file name** number, the exposure inside its
  visit. With a wildcard that matches several visits, `--exposures 1`
  selects exposure 1 of **every** visit.
- In Python, `res.select(1)`, `res.stream(1)`, `res.to_fits(1)` take the
  **row number** of the printed list (1-based). Use the tuple form
  `res.select(('0106201001001005001', 1))` to say exactly what you mean.

---

## Local L2 files (`--l2-dir`)

`roman-mast`, `roman-fits`, `roman-metadata`, `roman-phot`, `roman-mosaic`,
`roman-color` and `roman-phot-batch` (`slurm/submit.sh`) take
`--l2-dir PATH` in place of MAST. Typical use: the L2 files that
`roman-l1-batch` made from L1 ramps (`<root>/<program>/l2`), or a folder of
`_cal.asdf` files you downloaded. Nothing is fetched from MAST and no token
is needed. Outputs land where a MAST run would put them.

| `PATH` is | What it means |
| --- | --- |
| a folder | Searched recursively for `*_cal.asdf`; `roman-l1-batch`'s unfinished `.tmp-*` folders are skipped |
| a text file | One path per line (`roman-l1-batch`'s `cal_files.txt`); relative paths are relative to the list; `#` lines are skipped |
| a `_cal.asdf` file | Just that file |

Repeat the flag to combine several. The usual search flags then pick among
the local files:

| Flag | Taken from |
| --- | --- |
| `--program` … `--visit`, `--visit-id` (wildcards OK), `--exposure`, `--detector`, `--filter`, `--no-dark` | the file name |
| `--exposure-type`, `--days`, `--start-date` | the file's metadata |

Files are grouped into exposures as MAST groups them. Start/end time,
exposure time, V1 pointing, PA_V3 and PI come from one file per exposure
(only the ASDF tree is read, ~0.1–0.3 s per exposure, 8 at a time).

```bash
L2=$ROMAN_PHOT_OUTPUT_ROOT/01024/l2
roman-mast   --l2-dir $L2                                   # list the local exposures
roman-fits   --l2-dir $L2 --pass 27 --observation 8 --to fits
roman-metadata --l2-dir $L2 --filter F158 --exposures 1     # header CSV
roman-phot   --l2-dir $L2 --filter F158 --exposure 1        # photometry
roman-mosaic --l2-dir $L2 --filter F158                     # one mosaic per dither group
roman-color  --l2-dir $L2 --program 1024 --gray F158 --exposure 1 --sca 1
slurm/submit.sh --l2-dir $L2                                # photometry of all, on SLURM
```

`roman-mast --l2-dir` on six 1043 files (EP 3 pass 1, the test set of
2026-10-06), trimmed:

```
  #  Visit ID              Prog  EP  Pass  Seg  Obs  Vis   Exp  Filter   SCAs   RA   Dec       V1 RA      V1 Dec   PA(V3)  ...
  1  0104303001001001001   1043   3     1    1    1    1     1  F062        2    —     —   293.83563   +45.95659  276.649  ...
  2  0104303001001001001   1043   3     1    1    1    1     2  F062        2    —     —   293.83566   +45.95660  276.649  ...
  3  0104303001001003001   1043   3     1    1    3    1     1  F129        1    —     —   293.83563   +45.95658  276.649  ...
  4  0104303001001008001   1043   3     1    1    8    1     1  F213        1    —     —   293.83563   +45.95658  276.649  ...
```

On the same files `roman-fits --to fits` gave identical pixels and the same
166-column metadata CSV as a MAST run, in 2.8 s instead of 28 s (two SCAs).

Things to know:

- `_cal` files only. `--coadd`, `--kinds` and `--data-level` other than 2
  are refused. `roman-fits` says so in one line for `--coadd`/`--kinds`;
  the other cases stop with a Python `ValueError` traceback that says the
  same (`local L2 files (l2_dir) are _cal only`).
- RA/Dec are left empty ("—"): MAST's exposure RA/Dec is the reference
  point of whichever SCA comes first, so it changes with the SCA. Pointing
  offsets between exposures use the V1 axis instead, which every file
  shares.
- Sibling files next to a `_cal.asdf` (e.g. `roman-l1-batch`'s
  `_cat.parquet`) are found when a tool asks for a catalog.
- A file name seen twice keeps the first, with a warning.
- Reading ASDF needs `asdf` and `roman_datamodels` in the environment.
- `roman-view-sca` has no `--l2-dir`; give it the folder and file name
  instead.
- Running romancal on L1 ramps: `roman-l1-batch`, see
  [slurm/README.md](../../slurm/README.md#l1--l2-with-romancal-one-task-per-sca-file).

---

## `roman-mast`: list what is on MAST

Listing is the default; there is no `--list` flag (and typing `--list`
prints the kinds table, see [Things to know](#things-to-know)).

```bash
# Pass 1 of program 1062: 24 exposures, 18 SCAs each
roman-mast --visit-id '01062010010010*'

# Every F158 exposure of observation 5 (both passes)
roman-mast --program 1062 --observation 5 --filter F158

# One detector: separate fields, not --visit-id (MAST ignores it with --detector)
roman-mast --program 1062 --pass 1 --observation 5 --detector WFI04

# Last two days, darks excluded, saved as CSV (one row per exposure)
roman-mast --days 2 --no-dark --csv recent.csv

# Only which programs / plans / passes ran (one line per pass, no exposure list)
roman-mast --days 2 --top

# Level 1 (uncal) files of one visit
roman-mast --visit-id 0106201001001005001 --data-level 1

# Which product kinds exist (cal, uncal, cat_sca, coadd, segm, gw, ...)
roman-mast --list-kinds
roman-mast --visit-id 0106201001001005001 --data-level none

# L3 visit coadds: one row per visit + filter (see roman-fits --coadd)
roman-mast --program 1043 --pass 1 --kinds coadd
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
0.4° apart; the PI, program title and V1 columns are cut here. Rows are
sorted by start time.

| Option | What it means |
| --- | --- |
| `--max-rows N` | Rows to print (default 100) |
| `--csv PATH` | Also write one row per exposure: visit fields, filter, start/end, exposure time, RA/Dec, V1 RA/Dec, PA_V3, number of SCAs, PI, title, file names |
| `--show-files` | Also print the flat file list |
| `--no-proposal`, `--pi-width N`, `--title-width N` | Hide the PI and program-title columns, or set their width (22 / 40) |
| `--pitch-roll` | Sun pitch, roll and yaw per exposure (also in `--csv`), from `roman_attitude` ([attitude.md](attitude.md)); no extra package |

`program_title` is `WFI_IMAGING` for every commissioning program, and no MAST
column carries the CAR number. Map a CAR to its APT program and pass from the
CAR itself.

---

## `roman-fits`: stream SCAs to FITS files or DS9

Selection is two steps: the search flags find exposures; `--exposures`
then picks which to write (by file-name number, default all) and `--scas`
which detectors.

```bash
# Check the selection without streaming
roman-fits --visit-id '0106201001001005*' --exposures 1 --list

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

# Load another exposure into DS9 frame 2 without clearing frame 1 (blink)
roman-fits --visit-id 0106201001001005001 --exposures 2 --to ds9 --ds9-frame 2

# Co-add the two repeats per SCA (details: stacks-and-mosaics.md)
roman-fits --visit-id 0106201001001005001 --exposures 1-2 --stack --out-dir /data/wfi
```

What the second command prints at the end:

```
[roman_mast]   SCA 01: wrote /data/wfi/v0106201001001005001_exp01/sca_01.fits  (4088x4088, 67 MB)
[roman_mast]   SCA 10: wrote /data/wfi/v0106201001001005001_exp01/sca_10.fits  (4088x4088, 67 MB)
[roman_mast]   Open in DS9:  ds9 -mosaic /data/wfi/v0106201001001005001_exp01/sca_*.fits
✓ Wrote /data/wfi/v0106201001001005001_exp01/metadata_0106201001001005001_exp01.csv
   2 row(s), 166 column(s)
```

### Output layout

```
<out-dir>/v{visit_id}_exp{NN}/              one folder per exposure (default <out-dir>: current folder)
    sca_{NN}.fits                            fits mode (.fits.fz with --compress)
    metadata_{visit_id}_exp{NN}.csv          unless --no-metadata (--metadata-dir moves it)
    catalog/                                 ds9 mode, unless --no-catalog (--catalog-dir moves it)
        r..._wfi{NN}_..._cat.parquet         one per SCA that has an L4 catalog
        catalog_{visit_id}_exp{NN}.reg       all of them as DS9 regions
<out-dir>/coadd/r{program}_p_v{visit14}_{filter}/   with --coadd (below)
```

`--stack` writes `v{visit_id}_stack{NN}/` folders instead (NN = number of
exposures); without `--out-dir` they go under `roman-phot`'s output root,
`<root>/<program>/exposures/`. See
[stacks-and-mosaics.md](stacks-and-mosaics.md).

### What is in each FITS file

- The `cal` science array in **DN/s**, float32. Without `--compress` it is
  the primary HDU; with `--compress` the primary HDU is empty and the image
  is extension 1 (RICE, 256 × 256 tiles).
- The Roman gwcs approximated as a SIP header (`--sip-degree`, default 4;
  see [SIP WCS notes](#sip-wcs-notes)).
- Header keywords: `VISITID`, `EXPNUM`, `SCANUM`, `DETECTOR`, `FILTER`,
  `DATE-BEG`, `DATE-END`, `EXPTIME` (effective exposure time),
  `PHOTMJSR` (DN/s → MJy/sr) and `PIXAR_SR` (nominal pixel area), plus
  `RA_V1`, `DEC_V1`, `PA_V3` (telescope pointing from MAST) when known.
- No DQ or error arrays (DS9 mode shows DQ as overlays; `--stack` output
  has ERR/DQ extensions). For DQ, errors or exact astrometry use the ASDF
  file itself, e.g. through the [Python API](#python-api).

To get MJy/sr, multiply by `PHOTMJSR` (the photometry tools do this
themselves).

### Options

| Option | What it means |
| --- | --- |
| `--to fits\|ds9` | Output (default `fits`). `mosaic` and `png` are for `--coadd` only. |
| `--exposures 1`, `1-4`, `1,3`, `all` | Which exposures, by file-name number. Default: every exposure the search found. A number that isn't there is an error. |
| `--scas 4`, `1-6`, `1,3,5` | Which SCAs (default all) |
| `--out-dir DIR` | Root for the per-exposure folders (default: current folder) |
| `--compress` | RICE-compressed `.fits.fz` |
| `--sip-degree N` | SIP polynomial degree for the FITS WCS (default 4) |
| `--workers N` | SCAs streamed at once (default 8; 1 = one after the other) |
| `--no-metadata`, `--metadata-dir DIR` | Skip the metadata CSV, or write it into DIR (no per-exposure subfolder) |
| `--list`, `--max-rows N` | Show the selection (N rows, default 50) and stop |
| `--coadd` and its options | L3 visit coadds ([below](#l3-visit-coadds---coadd)) |
| `--stack` and `--stack-*`, `--group-by`, `--groups`, `--dither-*` | Co-add exposures; see [stacks-and-mosaics.md](stacks-and-mosaics.md) |

DS9 mode (`--to ds9`):

| Option | What it means |
| --- | --- |
| `--ds9-target NAME` | XPA name of the DS9 to use (default: the first one found) |
| `--ds9-frame N` | Load into frame N, leaving other frames alone; run once per frame to build a blink sequence. Default: delete all frames and make a new one. |
| `--no-dq-overlay` | No DQ overlay (by default every pixel with any DQ bit set is drawn in red) |
| `--dq-flags SPEC` | One coloured layer per DQ bit instead. `default` = DO_NOT_USE red, SATURATED orange, JUMP_DET green, GW_AFFECTED_DATA cyan, HOT magenta. Or a list: `DO_NOT_USE,SATURATED` (default colours), `DO_NOT_USE:red,HOT:magenta`. Names are those of `roman_datamodels` (`--help` lists all 28); a wrong name stops the run before anything is streamed. |
| `--no-catalog` | Don't fetch the MAST L4 per-SCA catalog. **Crashes as of 2026-10-07**, see [Things to know](#things-to-know). |
| `--catalog-radius ARCSEC` | Region radius (default 0.4") |
| `--catalog-color`, `--catalog-extended-color` | Colours for point-like (`is_extended` false, default green) and extended sources (default yellow; `same` = one colour) |
| `--catalog-label none\|id\|mag\|full` | Region text: nothing, `SCA{NN}.{label}`, Kron AB mag, or both with error (default `full`) |
| `--catalog-show-labels` | Always show the text (default: only when a region is selected) |
| `--catalog-include-flagged` | Keep sources with non-zero `warning_flags` (dropped by default) |
| `--catalog-dir DIR` | Where the parquet files and `.reg` go (default `<exposure folder>/catalog/`) |

Not every SCA has an L4 catalog on MAST; the missing ones are skipped
(`L4 catalogs: N/18 SCAs have a cat_sca on MAST`).

### Checking stack groups before streaming

`--list` together with `--stack` prints how the selected exposures would
be grouped and whether each group is stacked SCA by SCA or reprojected,
with each member's pointing offset from the first:

```bash
# One group per dither pattern (same program + filter, boresight within 600")
roman-fits --program 1084 --filter F158 --stack --group-by dither --list

# The same, written to JSON for roman-group-batch (SLURM)
roman-fits --program 1084 --filter F158 --stack --group-by dither --list \
    --groups-json groups.json
```

| Option | What it means |
| --- | --- |
| `--group-by FIELDS` | Split into groups by `program`, `execution_plan`, `pass`, `segment`, `observation`, `visit`, `visit_id`, `exposure`, `filter`, `detector`, and/or `dither` (comma-separated, e.g. `observation,dither`) |
| `--groups SPEC` | Which groups to use, by the number in the preview (`1`, `1,3`, `2-5`) |
| `--groups-json PATH` | Write the groups and their members as JSON; only with `--stack --list` |
| `--dither-radius ARCSEC`, `--dither-max-roll DEG` | What counts as the same dither group (defaults 600" and 1°) |

What the stacks do: [stacks-and-mosaics.md](stacks-and-mosaics.md).

### L3 visit coadds (`--coadd`)

MAST serves each L3 visit coadd (one visit, one filter) as ~100 skycell
tiles: 5000 × 5000 px at 0.055"/px, in MJy/sr, ~33 MB each. Tiles of one
projection cell share a pixel grid and overlap by 200 px, so `roman-fits`
joins them exactly by whole-pixel shifts, with no resampling. Tiles from a
neighbouring projection cell are reprojected onto the first one.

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

# The tiles themselves, one FITS each, as on MAST
roman-fits --program 1043 --pass 1 --coadd --groups 1 --skycells '292p46x59y6*' --to fits
```

The `--list` table (program 1043, 2026-10-01; production MAST lists 3867
L3 tiles in 39 visit coadds for 1043):

```
  #  Visit ID              Prog  EP  Pass  Seg  Obs  Vis  Filter   Tiles          RA         Dec   ExpTime  Start (UTC)
  1  0104301001001001001   1043   1     1    1    1    1  F062        99   294.31824   +46.39535     207.7  2026-09-20T09:52:48
```

| Option | What it means |
| --- | --- |
| `--groups SPEC` | Visit coadds by `#` from `--list` (`1`, `1,3`, `2-5`); default all |
| `--skycells LIST` | Skycell names or patterns (`292p46x55y68`, `292p46x5*`) |
| `--near RA DEC`, `--radius ARCMIN` | Tiles covering a position (degrees); radius 0 (default) = just the tile(s) containing it |
| `--to mosaic` | Stitched FITS + quick-look PNG per visit coadd |
| `--to png` | The PNG only |
| `--to ds9` | The stitched image in DS9 (one visit coadd per run: the first selected) |
| `--to fits` | One FITS per tile, as on MAST |
| `--bin N\|auto` | Block-average factor for the stitched image (1 = native 0.055"/px). `auto` (default) keeps it under 8192 px: 8× (0.44"/px) for a whole visit. |
| `--max-tiles N` | Refuse to stream more tiles than this in one run (default 200) |
| `--compress` | RICE-compress the FITS output |

Output in `<out-dir>/coadd/r{program}_p_v{visit14}_{filter}/`
(`visit14` = the visit ID without the program):

- `r..._{skycell}_{filter}_coadd.fits` (`--to fits`): the tile's pixels,
  its exact TAN WCS, `BUNIT`, `SKYCELL`, `FILTER`, `DATE-BEG`/`DATE-END`,
  `MAXEXPT`, `NINPUTS`.
- `r..._p_v..._{filter}_bin{N}.fits` (`--to mosaic`): the stitched image
  with exact TAN WCS, `BUNIT`, `FILTER`, `NTILES`, `BINNING`, `NINPUTS`,
  `DATE-BEG`/`DATE-END`, `MAXEXPT`.
- `..._bin{N}.png` (`--to mosaic` or `png`): north up, east left, asinh
  from sky − 1σ to the 99.5th percentile (at most sky + 50σ), with title
  and colorbar, at most 8192 px on a side.

Results on 1043 (2026-10-01/02):

- Whole visit, F062 (EP 1, obs 1): 99 tiles → 7497 × 7191 px at bin 8, all
  18 SCAs in place, no seams; 72 L2 inputs; peak memory 1.7 GB.
- Whole visit, F158 (EP 3, obs 4): 100 tiles in 5 min 14 s; peak 1.8 GB.
- 3' around a position at `--bin 1`: 10 tiles → 16106 × 10255 px (661 MB
  FITS), 45 s download, peak 2.8 GB.
- The visit crosses two projection cells (46 of 99 tiles). Where they
  overlap, star positions agree to 0.03 px.
- Per-tile FITS have the same pixels as the MAST file; the header WCS
  matches the tile's gwcs to better than 1e-6 mas.

Things to know:

- A stitched view is limited to ~2.5 GB of memory. Past that,
  `roman-fits` stops before downloading and says which `--bin` to use.
  Coadd tiles stream at most 4 at a time.
- Coadd tiles have no DQ array, so `--dq-flags` and the DQ overlay don't
  apply. Stitched outputs carry the science array only (no err, weight or
  context).
- Overlapping tile margins hold the same values; across projection cells
  the stitched image is the mean of the two.
- `--near` is a box test that assumes tiles are close to north-up, so it
  can include a neighbouring tile that just misses the point.
- `--to ds9` for coadds has not been tried with a real DS9.
- Pick coadds with `--program`/`--pass`/`--observation` rather than
  `--visit-id`. MAST ignores `visit_id` for coadd rows, so the tool splits
  a visit ID into all six fields, which is more than the four filters MAST
  accepts (not tried since the limit appeared).

### SIP WCS notes

Roman ships a gwcs object per SCA. DS9 and classic astropy read FITS
headers only, so `roman-fits` fits a SIP polynomial to the gwcs
(`--sip-degree`, default 4). Degree 4 is good to about 0.1 px across an SCA:
plenty for DS9 mosaics and aperture photometry. For exact astrometry use
the gwcs in the ASDF file (`dm.meta.wcs`, see the
[Python API](#python-api)). L3 coadd tiles don't need this: their grid is an
exact TAN projection.

---

## `roman-asdf`: download the ASDF files as they are

Same selection as `roman-fits` (the search flags, then `--exposures` and
`--scas`), but no FITS conversion: each file is saved byte for byte under
its MAST name. Use it for an ASDF viewer (Pixel Clarity), for romancal or
`roman_datamodels` work, or to run the other tools offline with
`--l2-dir`.

```bash
# What would be downloaded (nothing is fetched)
roman-asdf --visit-id 0106201001001005001 --list

# Two SCAs of exposure 1 into /data/roman/01062/l2/
roman-asdf --visit-id 0106201001001005001 --exposures 1 --scas 1,10 \
    --output-root /data/roman

# Every F158 L2 file of program 1062, plus the per-SCA catalogs
roman-asdf --program 1062 --filter F158 --kinds cal,cat_sca

# Read them back without MAST
roman-fits --l2-dir /data/roman/01062/l2 --list
```

Files go to `<output-root>/<program>/<level>/<MAST file name>`, with the
5-digit program folder that `roman-phot` and `roman-l1-batch` use:

| `--kinds` | Folder |
| --- | --- |
| `cal` (default), `wcs`, `gw`, `segm_sca`, `cat_sca` | `<program>/l2/` |
| `uncal` (L1 ramps) | `<program>/l1/` |
| `coadd`, `segm`, `cat` (L3 skycell tiles) | `<program>/l3/` |

`--output-root` (alias `--out-dir`) defaults to `$ROMAN_PHOT_OUTPUT_ROOT`,
else the current folder. `roman-l1-batch` writes its own L2 into the same
`<program>/l2/`, one subfolder per exposure; it only makes files MAST has
no L2 for, so the two don't collide, and `--l2-dir` searches the folder
recursively.

| Option | What it means |
| --- | --- |
| `EXPOSURE_DIR ...` | roman-phot exposure folder(s), or a program folder: files go into each exposure folder's `l2/` ([below](#into-a-roman-phot-exposure-folder)) |
| `--exposures N` | Exposures by filename number (`_NNNN_`): `1`, `1,3`, `1-4`. Default all |
| `--scas N` | SCAs: `4`, `1-6`, `1,3,5`. Default all |
| `--kinds K[,K]` | Which files per SCA (see `roman-mast --list-kinds`). Default `cal` |
| `--workers N` | Concurrent downloads (default 4) |
| `--overwrite` | Download files that are already on disk again |
| `--list` | Show the exposures and the file names (marked `[on disk]` when already there), then stop |

Each file goes to a `.part` file first and is renamed when complete, so an
interrupted run leaves no half file under the final name, and a rerun only
fetches what is missing. A file MAST doesn't have (HTTP 404, e.g. the `_gw.asdf`
of 1062 exposure 1 SCA 1) is reported as "not on MAST" and is not an
error; other failures are retried 3 times, then make the exit code 1.

On 1062 (2026-10-12, this container): one `_cal.asdf` is 215 MB and took
11–29 s (two at once, ~15 MB/s total). The pixels (`data`, `dq`, `err`) are
identical to the streamed file. Exposure 1, SCA 1 with
`--kinds cal,cat_sca,segm_sca,wcs,gw` gave `_cat.parquet` 1 MB,
`_segm.asdf` 68 MB, `_wcs.asdf` 50 kB, and no `_gw.asdf` (404).

Things to know:

- `--l2-dir` reads `_cal.asdf` only; the other kinds are just files on
  disk (a tool that wants a catalog finds the `_cat.parquet` next to its
  `_cal.asdf`).
- The command log (`roman_commands.log`, see `roman-cmdlog`) is written
  into the folder too, like every roman-* output folder.
- L3 coadds: a pass can have well over a thousand skycell tiles (1043
  pass 1: 1583). `--exposures`/`--scas` don't apply to them; narrow the
  search instead (`--filter`, `--observation`), and `--list` first.

### Into a `roman-phot` exposure folder

Give `roman-phot` exposure folders instead of search flags, and each
exposure's files go into an `l2/` folder inside its own exposure folder,
next to the catalogs (`l1/` for `--kinds uncal`):

```bash
# All 18 _cal.asdf of one exposure → .../0104303001001001001_0002_f062/l2/
roman-asdf /data/roman/01043/exposures/0104303001001001001_0002_f062

# SCAs 1 and 2 only
roman-asdf /data/roman/01043/exposures/0104303001001001001_0002_f062 --scas 1,2

# Every F158 exposure roman-phot measured in 1062 (a program folder, or its
# exposures/ folder, means all exposure folders in it)
roman-asdf /data/roman/01062 --filter F158 --list

# roman-phot again from the local files, no MAST
roman-phot --l2-dir /data/roman/01043/exposures/0104303001001001001_0002_f062/l2 ...
```

The exposure is read from the folder name (`<visit_id>_<exposure>_<filter>`);
there is one MAST query per visit. With a program folder, these search
flags pick folders by their name: `--filter`, `--program`,
`--execution-plan`, `--pass`, `--segment`, `--observation`, `--visit`,
`--visit-id`, `--exclude-visit-id`, `--no-dark`, plus `--exposures`.
`--detector` (use `--scas`), `--exposure` (use `--exposures`),
`--exposure-type`, `--days`, `--start-date` and `--output-root` are refused.
All 18 SCAs are downloaded, whichever ones roman-phot measured, unless
`--scas` narrows them. L3 coadd tiles belong to no single exposure and are skipped.
`--list` shows the whole visit (all its exposures) in the summary table; the
file list below it is what would be downloaded. An exposure MAST has no L2
for (e.g. made locally by `roman-l1-batch`) is reported as "nothing on MAST".

On 1043 EP3 pass 1, exposure 2 F062 (2026-10-23, this container): SCAs 1
and 2, 0.42 GB in 20 s with `--workers 2`; a rerun skips both, and
`roman-fits --l2-dir <exposure>/l2 --list` finds the exposure.

---

## `roman-diff`, `roman-ratio`: A − B and A / B as ASDF

Two selections, A and B, made with the same search flags, combined pixel
by pixel: `roman-diff` writes A − B, `roman-ratio` writes A / B. Each side
is one SCA or whole exposures, streamed from MAST or read from L2 files on
disk. Use it to see what changed between two exposures (persistence,
settling, a dark against a dark), how one pass of a monitor compares with
the first, or how two SCAs compare.

```bash
# Exposure 2 minus exposure 1 of one visit, every SCA
roman-diff --visit-id 0106201001001005001 --a "--exposures 2" --b "--exposures 1"

# The same for two SCAs; show the pairs first
roman-diff --visit-id 0106201001001005001 --scas 1,10 \
    --a "--exposures 2" --b "--exposures 1" --list

# SCA 7 of every 1043 EP3 pass over pass 1 (A = the shared selection)
roman-ratio --program 1043 --execution-plan 3 --filter F213 --exposures 2 \
    --scas 7 --b "--pass 1"

# Two different SCAs of one exposure
roman-diff --visit-id 0106201001001005001 --exposures 1 --a "--scas 1" --b "--scas 10"

# A file on disk against MAST
roman-diff --a /data/roman/01062/l2/r0106201001001005001_0002_wfi01_f158_cal.asdf \
    --b "--visit-id 0106201001001005001 --exposures 1 --scas 1"
```

**Selecting A and B.** Flags outside `--a`/`--b` apply to both sides.
`--a "..."` and `--b "..."` add flags for one side or override shared
ones (quote them). Every `roman-mast` search flag works there, plus
`--exposures` and `--scas` (filename numbers, as in `roman-fits`) and
`--l2-dir`. A side written as a path (a `_cal.asdf`, a folder, a
`cal_files.txt`) reads those local files. Without `--a`, A is the shared
selection.

- B must come down to one exposure (or one SCA file). Otherwise the tool
  stops and lists what B matched.
- A may match several exposures. Each one is compared with B, and B itself
  is skipped. Each B file is read only once.
- One SCA on each side: they are paired whatever their numbers. Otherwise
  SCAs are paired by number, and SCAs on one side only are reported and
  skipped.
- Only L2 `_cal` images (`--kinds`/`--data-level` other than 2 are
  refused).

**Output.** `<output-root>/<program>/diff/<A>_minus_<B>/` (or
`ratio/<A>_over_<B>/`). `<A>`/`<B>` are exposure labels as in roman-phot
(`0106201001001005001_0002_f158`), plus `_wfiNN` when the two sides are
different single SCAs. `<program>` is A's. `--output-root` (alias
`--out-dir`) defaults to `$ROMAN_PHOT_OUTPUT_ROOT` (set in `env.sh`), else
the current folder. One ASDF per SCA,
`r..._wfi01_f158_minus_r..._wfi01_f158_diff.asdf`, ~170 MB.

The file is a `roman_datamodels` ImageModel: A's file, with its metadata
and WCS (so the result is on A's pixel grid), and these arrays:

| Array | `roman-diff` | `roman-ratio` |
| --- | --- | --- |
| `data` | A − B | A / B (NaN where B = 0) |
| `err` | √(eA² + eB²) | \|r\| √((eA/A)² + (eB/B)²) |
| `var_poisson` (and `var_rnoise`, `var_flat` if present) | vA + vB | r² (vA/A² + vB/B²) |
| `dumo` | dA − dB | (A + dA)/(B + dB) − r |
| `dq` | dqA OR dqB | dqA OR dqB |
| `chisq`, reference pixels | NaN / 0 (no meaning here) | NaN / 0 |

`dumo` is chosen so that `data + dumo` is the same operation on the
uniform-weight ramp fits (see `roman-phot`'s data + dumo). `meta.arithmetic`
records the operation, both input files (name, visit, exposure, SCA,
filter, start time, MAST or local), the DQ mask and the statistics. Ratio
files have `meta.photometry.conversion_megajanskys` set to None (a ratio has
no units). Any ASDF viewer (Pixel Clarity) or `roman_datamodels.open`
reads the files.

**Statistics.** Printed after each comparison and written to
`<A>_minus_<B>_stats.csv` (all columns) and `_stats.txt` (the printed
table) in the same folder. One row per SCA, plus `all` for an exposure (from
every 16th good pixel of every SCA). Pixels count when they are finite and
have none of the `--dq-mask` bits in A or B.

| Column | What it means |
| --- | --- |
| `n_good`, `frac_good` (`good%`) | pixels used, and their fraction of the SCA |
| `median`, `mean`, `std`, `min`, `max`, `p01` … `p99` | of the result |
| `rstd` | robust scatter, 1.4826 × MAD |
| `clip_mean`, `clip_std` | 3σ-clipped (5 iterations) |
| `err_median` (`err_med`) | median propagated error |
| `pull_rstd` (`pull`) | robust scatter of (value − median) / err: ~1 when the result is just noise, > 1 when something changed or the errors are too small |
| `a_median`, `b_median` | A and B on the same pixels |

| Option | What it means |
| --- | --- |
| `--a SPEC`, `--b SPEC` | the two selections (above). `--b` is required |
| `--output-root DIR` | root folder (default `$ROMAN_PHOT_OUTPUT_ROOT`, else current folder) |
| `--dq-mask BITS` | DQ bits left out of the statistics: `default` (`roman-fits`' stack bad bits: DO_NOT_USE, DEAD, HOT, WARM, … + SATURATED), `none`, `any`, or a number. The ASDF keeps every pixel |
| `--workers N` | SCA pairs at a time (default 1; ~1.6 GB each) |
| `--overwrite` | recompute results already on disk (by default they are read back and only their statistics recomputed) |
| `--list` | show what A and B matched and the pairs, then stop |

On this container (2026-10-23): one pair takes 3–4 s from local files and
21–30 s from MAST (A and B stream at the same time), with a peak of
1.5–1.8 GB. 1062 F158 exposure 2 − 1 (SCAs 1 and 10): median 0.0004 and
−0.0002 DN/s on a 0.26 DN/s sky, `pull` 1.01 and 1.00. MAST and local inputs
gave identical files. 1043 EP3 F213 SCA 7, passes 2–6 over pass 1: median
ratio 1.005, 1.002, 0.990, 0.980, 0.980, `pull` 0.99–1.04.

Things to know:

- No reprojection: pixel (x, y) of A is combined with pixel (x, y) of B.
  Between dithered or rolled exposures, stars leave residuals. Same-pointing
  repeats, darks and flats are what this is for.
- `err`, `var_*` and `dumo` are float16 in the L2 schema, so very large
  ratio errors (B near 0) become inf.
- The `all` row's A/B medians are NaN when some SCAs were read back from
  disk (the inputs are not in the result file).
- Re-running with other SCAs adds their rows to the same statistics CSV.

---

## `roman-metadata`: every header keyword in one CSV

Streams the same exposures as `roman-fits`, flattens each SCA's `meta` tree
into dot-separated columns and writes one row per (exposure, SCA). It
prints the selection first, then exports; add `--list` to stop after the
selection. (`--no-list` exists but changes nothing: exporting is already
the default.) `roman-fits` writes the same CSV next to its FITS files
unless `--no-metadata`.

```bash
# Preview, then export exposure 1 of the visit, all SCAs
roman-metadata --visit-id 0106201001001005001 --list
roman-metadata --visit-id 0106201001001005001 --exposures 1 -o meta_1062_f158.csv

# Level 1 (uncal) metadata, a few SCAs, both exposures
roman-metadata --visit-id 0106201001001005001 --data-level 1 --exposures 1-2 --scas 1-6
```

| Option | What it means |
| --- | --- |
| `--exposures SPEC` | Which exposures, by file-name number (`1`, `1-3`, `1,3`, `all`; default all) |
| `--scas SPEC` | Which SCAs (default all) |
| `-o PATH`, `--output PATH` | CSV path. Default `metadata_{visit_id}_exp{NN}.csv` for one exposure, `..._exp{NN}-{MM}.csv` for a range in one visit, `..._plus{K}more.csv` across visits, in the current folder. |
| `--list`, `--max-rows N` | Show the selection (N rows, default 50) and stop |
| `--workers N` | SCAs read at once (default 8) |

Columns: `visit_id`, `exposure`, `sca`; the most-used `meta` fields next
(target RA/Dec, exposure type and times, MA table, statistics, RCS state,
the visit-ID fields, `meta.visit.nexposures`); data statistics
(`data_shape`, `data_dtype`, `data_min`, `data_max`, `data_mean`,
`data_nan_pixels`, `data_valid_pixels`); then every other scalar under
`meta.*` in alphabetical order, e.g. `meta.photometry.conversion_megajanskys`.
That is 166 columns for a 1062 `cal` file; four SCAs took 29 s. Rows are
sorted by visit, start time, exposure and SCA. If fewer exposures come out
than `meta.visit.nexposures` says, a warning is printed.

Read it with `pd.read_csv(path, dtype={'visit_id': str})`, otherwise pandas
turns the visit ID into a number and drops its leading zero.

---

## `roman-view-sca`: one SCA in DS9 or matplotlib

An interactive viewer for one SCA, with the H4RG channel grid, DQ overlay
and an optional quick aperture photometry. It reads from MAST, a local
folder or a public `s3://` path (anonymous, e.g. the pre-launch tutorial
data).

```bash
# MAST mode: SCA 10 of exposure 1, F158 observation 5, pass 1, visit 1
roman-view-sca --program 1062 --pass 1 --observation 5 --visit 1 \
    --exposure 1 --sca 10 --display ds9

# Same in matplotlib, with the 32-channel and 8-section grids
roman-view-sca --program 1062 --pass 1 --observation 5 --visit 1 \
    --exposure 1 --sca 10 --display mpl --channels --grid

# Quick photometry table; keep the streamed arrays so the next run is instant
roman-view-sca --program 1062 --pass 1 --observation 5 --visit 1 \
    --exposure 1 --sca 10 --display mpl --phot --phot-out sca10_phot.csv \
    --cache-dir ./cache

# A local ASDF file (folder + file name)
roman-view-sca --display mpl ./data r0106201001001005001_0001_wfi10_f158_cal.asdf

# Simulated tutorial data on public S3 (no token)
roman-view-sca --display mpl \
    s3://stpubdata/roman/nexus/soc_simulations/tutorial_data/roman-2026.2/ \
    r0003201001001001004_0001_wfi11_f106_cal.asdf
```

MAST mode starts as soon as any of `--program`, `--pass`,
`--execution-plan`, `--segment`, `--observation`, `--visit`, `--detector`
or `--filter` is given; otherwise give a folder (or `s3://` prefix) and a
file name.

| Option | What it means |
| --- | --- |
| `--program`, `--execution-plan`, `--pass`, `--segment`, `--observation`, `--visit` | MAST search fields (no `--visit-id` here; at most four, see the MAST quirks) |
| `--filter`, `--detector` | More MAST filters (count towards the four) |
| `--exposure N` | Exposure by file-name number (default 1). If several visits match, the first is used, with a warning: pin the visit. |
| `--sca N` | Which SCA (required in MAST mode) |
| `--data-level 1\|2` | `uncal` or `cal` (default 2) |
| `--list` | Print the matching exposures and stop |
| `--display ds9\|mpl` | DS9 (default; must be running) or a matplotlib window |
| `--channels`, `--grid` | Draw the 32 readout-channel dividers, the 8 × 8 section grid |
| `--no-dq` | No bad-pixel overlay |
| `--scale zscale`, `--cmap viridis`, `--sip-degree 4`, `--ds9 TARGET` | DS9 only: scale, colour map, SIP degree, which DS9 |
| `--cache-dir PATH` | Save the streamed data, DQ, error and WCS as `PATH/<file name without .asdf>.npz`; later runs read it instead of streaming |
| `--phot`, `--phot-out PATH` | Quick aperture photometry, sources drawn on the image; table to CSV |
| `--bkg`, `--bkg-scale N` | Background model + residuals figure (stretch ±N × rms, default 5). Alone it crashes; works with `--phot`. See below. |

`--phot` options:

| Flag | Default | What it means |
| --- | --- | --- |
| `--fwhm N` | 1.5 | Source FWHM, pixels |
| `--det-sigma N` | 10 | DAOStarFinder threshold, × background rms |
| `--aper N` | 2.5 | Aperture radius, × FWHM |
| `--annulus-inner N`, `--annulus-outer N` | 6, 8 | Sky annulus radii, × FWHM |
| `--snr-threshold N` | 5 | Keep sources above this SNR |

These are **not** the `roman-phot` defaults; use `roman-phot` for science
photometry ([roman-phot.md](roman-phot.md)).

Things to know:

- `--display mpl` opens a window (`plt.show()`); there is no option to save
  a PNG, and on a machine without a display nothing appears. For a picture
  on a headless machine use `roman-color --gray`
  ([roman-color.md](roman-color.md)) or `roman-fits`.
- The background behind `--phot` (and the `--bkg` figure) is a smooth mesh
  (64-px cells, `photutils.Background2D`), not a polynomial, although the
  `--help` text still says "polynomial". `--bkg-poly-degree` has no effect.
- `--bkg` without `--phot` crashes (as of 2026-10-07):
  `TypeError: fit_background() got an unexpected keyword argument
  'poly_degree'`. Add `--phot` to get the figure.

---

## Python API

```python
import os
from roman_mast import list_data, print_summary
from roman_fits import stream_materialized, to_fits_files, to_ds9, download_catalogs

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
dq = dms[10].dq                            # DQ bits (not in the FITS files)

# Write them as FITS: wfi/sca_01.fits, wfi/sca_10.fits (straight into
# out_dir; the CLI adds the v{visit}_exp{NN}/ folder)
os.makedirs('wfi', exist_ok=True)
to_fits_files(dms, exp, out_dir='wfi')

# DS9 (must be running), with the MAST L4 catalogs as regions
cats = download_catalogs(exp, res.missions, scas=[1, 10])   # {sca: parquet path or None}
to_ds9(dms, exp, catalog_paths=cats)

# One-liners (stream + write / stream + DS9)
res.to_fits(exp, out_dir='wfi', scas=[1])  # default out_dir: wfi_fits_{visit}_exp{NN}/
res.to_ds9(exp)                            # with_catalog=True by default
```

`res.stream(key)` returns lazily-opened `AsdfFile`s instead. Their arrays are
read through MAST pre-signed URLs that expire after about 60 s, so read what
you need right away or use `stream_materialized`.

Metadata as rows or a CSV:

```python
from roman_metadata import export_csv, extract_rows, write_metadata_csv

export_csv(res, [1, 2], scas=None, output='meta.csv')   # row numbers of the list
rows = extract_rows(dms, exp)              # from data already streamed: list of dicts
write_metadata_csv(dms, exp, output='meta_exp1.csv')
```

### Search arguments

`list_data` takes the CLI flags as keyword arguments: `program`,
`execution_plan`, `pass_` (Python keyword), `segment`, `observation`,
`visit`, `visit_id`, `exposure`, `detector`, `optical_element` (`'!= DARK'`
is what `--no-dark` sends), `exposure_type` (`WFI_IMAGE`, `WFI_DARK`, …),
`product_type` (`l2` or `p_visit_coadd`), `sca_only`, `data_level` (1, 2,
`'gw'`, `None`), `kinds` (list or `'all'`), `days`, `start_date`,
`enumerate_products`, `l2_dir` (local files), `token`, `server`.
`res.exposures` lists the exposures; `res.coadd_groups` the L3 visit
coadds of a `kinds=['coadd']` search.

`roman_mast.connect()` (called by `list_data`) reads the token as described
[above](#before-you-start-a-mast-token).

---

## Things to know

- **Streaming retries.** A transient error while streaming an SCA is
  retried 3 times (after 2, 4 and 8 s). A file MAST doesn't have (404) is
  skipped at once. Either way the run goes on without that SCA and says so.
- **`--list-kinds` only works in `roman-mast`.** `roman-fits`,
  `roman-metadata` and the other tools accept it but ignore it, so
  `roman-fits --list-kinds` runs the search, and without `--list` it
  streams. Use `roman-mast --list-kinds`.
- **`roman-mast --list` prints the kinds table** (as of 2026-10-07): there is
  no `--list` in `roman-mast`, and Python's option-name shortening reads it
  as `--list-kinds`. Leave it out; listing is the default.
- **`roman-fits --to ds9 --no-catalog` crashes** (as of 2026-10-07) after
  streaming, with `AttributeError: 'NoneType' object has no attribute
  'values'`. Leave `--no-catalog` out; SCAs without a catalog are skipped
  anyway.
- **`--to mosaic` / `--to png` are for `--coadd` only.** For a PNG of
  per-SCA data use `roman-color --gray`; for a gap-filled mosaic,
  `roman-mosaic` ([stacks-and-mosaics.md](stacks-and-mosaics.md)).
- **Writing to S3 mounts.** FITS files are written in one sequential write,
  so output folders on Mountpoint-S3 mounts (RES `/science-*`) work. An
  existing file can only be replaced if the bucket was mounted with
  delete/overwrite allowed.
