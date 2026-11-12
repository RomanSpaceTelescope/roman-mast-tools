---
name: roman-mast-tools
description: Orient before working on `/home/mrizzo/roman_it_shared/roman-mast-tools`. Read this FIRST whenever a task mentions the Roman Space Telescope, WFI, MAST streaming, ASDF products, `roman_datamodels`, `astroquery.mast.MastMissions`, or edits any file in that repo. Explains which files are the clean foundation vs. the legacy layer, the two independent MAST filter axes (product_type vs kinds), the fast-path filename synthesis, the conda env + SSL cert hook, the 60-second pre-signed-URL trap, the parallel `stream_materialized` flow, and the single-SCA viewer script. Skimming this saves you from writing code against the wrong module, triggering the slow `get_unique_product_list` path, or shipping a sink that dies on HTTP 403 halfway through.
---

# Roman MAST tools — orientation

This skill orients a fresh Claude instance on `/home/mrizzo/roman_it_shared/roman-mast-tools`. The user (Maxime Rizzo) develops tools to stream Roman WFI data from MAST for the Space Telescope's commissioning phase.

## Status 2026-10-01: read before the rest

This file was written before launch for one machine, and parts of it are out
of date. The user docs in `docs/` (`docs/README.md`) were checked against
production MAST on 2026-10-01 and win where the two disagree. In particular:

- **Data.** Production MAST (`mast.stsci.edu`) is live and the default.
  Programs 114, 120 and 340 (used as examples below) return nothing there.
  Use **1062** (2026-09-29, six filters, good WCS), e.g.
  `--visit-id 0106201001001005001`. `mastint` is internal to STScI and
  times out from outside.
- **MAST search limits.**
  - At most **four** user filters per search; the tools add `product_type`,
    and more than five criteria gives `InvalidQueryError`.
  - `visit_id` together with `detector` is ignored by MAST, which then
    returns every file of that detector.
  - `pass`/`segment`/`visit` filters were briefly rejected on 2026-10-01.
- **Moved or gone.**
  - `roman-lolo` is no longer a dependency.
  - `fit_background` and `run_aperture_photometry` now live in
    `photometry.py`. `fit_background` uses a `Background2D` mesh, not a
    polynomial, so `roman-view-sca --bkg` currently crashes on its old
    `poly_degree` keyword.
  - `_SCA_ROTATION` is all zeros.
- **Other machines.** The conda path and SSL hook below are for this machine
  only. Elsewhere use `pip install -e .`; see `INSTALL.md`.
- **Not covered here.** `roman_telem*.py`, `roman_color.py`,
  `roman_catalog.py`, `roman_ext_vet.py`, `roman_zoo_*.py`, `roman_zodi.py`,
  `roman_epsf.py`, `roman_phot_batch.py`. See `docs/reference/`, the
  `CLAUDE.md` file map and `docs/reference/module-notes.md`.

## Big picture

The user rewrote the stack **from scratch** on top of three clean modules plus one standalone viewer:

- **`roman_mast.py`** — foundation. Search, filter, filename synthesis, exposure grouping, streaming. No dependency on `astropy.io.fits` or `pyds9`.
- **`roman_fits.py`** — output layer. Streams into local FITS files or into a running DS9 as a WCS mosaic. Imports from `roman_mast` and lazily from `roman_metadata`.
- **`roman_metadata.py`** — metadata layer. Flattens datamodel `meta` trees to CSV; own CLI for bulk export. Imports `stream_materialized` from `roman_fits`. Public surface: `flatten_metadata`, `extract_row`, `extract_rows`, `write_csv`, `write_metadata_csv`, `export_csv`.
- **`roman_view_sca.py`** — single-SCA viewer CLI. Streams one ASDF file from anonymous S3, displays in DS9 or matplotlib with H4RG channel grid and DQ overlay. Optionally fits + subtracts a 2D polynomial background and plots full-scale residuals. See dedicated section below.
- **`roman_phot.py`** — exposure-level point+extended photometry. Fans SCAs out over a reusable process pool (workers stream their own SCA). Writes source/summary CSVs, mosaic PNGs, and `{exp_label}_timing.json`. `roman_phot_batch.py` runs it as a SLURM array. See the dedicated section below.

If you extend metadata extraction, edit `roman_metadata.py`. Do NOT copy its helpers elsewhere.

**If the user asks for a new tool**, build it on top of `roman_mast.py` (import `list_data`, `DataResults`, `Exposure`, `stream_exposure`, `PRODUCT_KINDS`, `add_list_data_args`, `list_data_from_args`).

## Conda env

Run everything with **`conda run -n roman-mast-tools python ...`** (or activate that env first). The user also has `comm_streaming_env` — do NOT use it, it's a different environment.

**Path caveat:** conda's `conda activate` isn't on PATH by default in fresh shells here. Source it explicitly:

```bash
source /shared/spack/opt/spack/linux-zen2/miniforge3-25.3.0-3-wyxgbjkw5ewvy7ckmryhyoadzi75ufom/etc/profile.d/conda.sh
conda activate roman-mast-tools
```

**SSL cert fix — activation hook is installed.** The env's baked-in OpenSSL default cafile path (`/home/mrizzo/roman-mast-tools/ssl/cert.pem`) does not exist. `requests`-based calls (astroquery auth + `query_criteria`) work because they use `certifi` directly, but `MastMissions.read_product()` streams via `fsspec`->`aiohttp` which uses OpenSSL's default context and fails with `SSLCertVerificationError`. That failure is hidden -- fsspec wraps it as a bare `FileNotFoundError(url)`, so all you see is `ERROR streaming SCA NN (...): <giant S3 pre-signed URL>` with no error class or message.

The fix is an activation hook at `/home/mrizzo/.conda/envs/roman-mast-tools/etc/conda/activate.d/ssl_cert.sh` that exports `SSL_CERT_FILE=$CONDA_PREFIX/lib/python3.12/site-packages/certifi/cacert.pem`. If streaming ever regresses to URL-only error messages, that's the first thing to check -- `echo $SSL_CERT_FILE` inside an activated env; if empty, the hook is missing.

## Reference notebook

`notebooks/comm_streaming_example.ipynb` (inside the repo) is the canonical example of how MAST streaming works. Anything you build here should reproduce its idiom cleanly:

```python
missions = MastMissions(mission='roman')
missions.login(token=...)
results  = missions.query_criteria(program=114, pass=57, detector='WFI04', select_cols=...)
products = missions.get_unique_product_list(results)   # <- SLOW; the foundation avoids this
filtered = missions.filter_products(products, file_suffix='_cal')
af       = missions.read_product(filtered['filename'][3])   # streaming reader
```

## Two independent filter axes -- do not fuse them

This is the single most important thing to internalize. MAST returns two families of rows, and each row can have several file kinds. The old `data_level` argument fused them and hid mosaics; the new API separates them:

| Axis | Lever | Where filtered |
|---|---|---|
| **Which rows** MAST returns | `product_type` (`'l2'` = per-SCA, `'p_visit_coadd'` = mosaic tile) | Server-side, in `query_criteria` |
| **Which files per row** | `kinds` (list of keys from `PRODUCT_KINDS`) | Client-side, in `_synthesize_products` |

**`PRODUCT_KINDS` is the single source of truth** for the file suffixes Roman writes. Adding a new suffix is a one-line entry there and every path (fast synthesis, `--kinds` selection, `--list-kinds` help, `enumerate_products=True`) picks it up automatically. Kinds are **family-aware** -- a `'cal'` kind only expands `product_type='l2'` rows, a `'coadd'` kind only expands `product_type='p_visit_coadd'` rows. Mixing them in one call (`kinds=['cal', 'coadd']`) is safe.

`data_level` is a **backwards-compat shortcut** (`1->'uncal'`, `2->'cal'`, `'gw'->'gw'`, `None->all`). If a task needs anything else -- mosaics, catalogs, segmentation maps -- use `kinds`, not `data_level`.

## The fast path is not optional

`missions.get_unique_product_list(results)` batches to 1000 rows per HTTP call but the server does per-row product enumeration internally. For wide searches (hundreds of rows) it will appear to hang.

**Default path** (`enumerate_products=False`): derive filenames locally from the `fileSetName` column. Roman filenames follow strict patterns:

- **Per-SCA** (`product_type='l2'`): `r{19-digit visit_id}_{4-digit exp}_wfi{SCA:02}_{filter}{suffix}{ext}`
- **Mosaic** (`product_type='p_visit_coadd'`): `r{5-digit program}_p_v{...}p{...}x{X}y{Y}_{filter}{suffix}{ext}`

Two regexes in `roman_mast.py` encode this: `_FILESET_RE` (per-SCA, in `_group_exposures`) and `_COADD_FILENAME_RE` (in `_classify_products`, disambiguates `_segm`/`_cat` between families).

Only use `enumerate_products=True` when the user is auditing for **unknown** suffixes we haven't registered -- otherwise the fast path is always correct and always faster.

## visit_id decodes as PPPPPCCAAASSSOOOVVV

19 digits, packed 5/2/3/3/3/3:

- **PPPPP** program (5)
- **CC** execution_plan (2)
- **AAA** pass (3)
- **SSS** segment (3)
- **OOO** observation (3)
- **VVV** visit (3)

`parse_visit_id()` is the public helper. All six are:
1. First-class **filters** on `list_data()` and the CLI (`--program --execution-plan --pass --segment --observation --visit`). MAST accepts them as native query fields -- no client-side wildcard synthesis. Limit: at most four filters per search (see the status block).
2. Auto-decoded **fields** on `Exposure` (via `__post_init__`).
3. Chunk-colored **columns** in `print_summary`.

## Exposure is the display unit

`DataResults.exposures` groups rows by `(visit_id, exposure_number)` -- the natural unit (18 SCAs per exposure nominally). Each `Exposure` carries:

- `visit_id`, `exposure` -- identity
- `program`, `execution_plan`, `pass_`, `segment`, `observation`, `visit` -- decoded components
- `optical_element`, `exposure_start_time`, `exposure_time` -- display metadata
- `scas`, `filenames` -- per-SCA files at the current `data_level`
- `.n_scas`, `.missing_scas` -- health check (nominal 18)

Selection: `res.select(1)` (1-based index, matches `print_summary` numbering), `res.select(('visit_id', exp))`, or pass an `Exposure` through unchanged.

## DataResults carries the auth'd session

`res.missions` is the still-logged-in `MastMissions` -- reuse it for streaming, don't re-auth. Convenience methods:

- `res.stream(key)` -> `{sca: AsdfFile}` (uses `stream_exposure`)
- `res.to_fits(key, out_dir=..., compress=..., sip_degree=4)` -- stream + write, closes buffers
- `res.to_ds9(key, dq_overlay=True)` -- stream + XPA pipe, closes buffers

`close_streams(af_dict)` is the manual cleanup. All streams are `AsdfFile` objects; wrap with `rdm.open(af)` for a Roman datamodel.

These library methods are **single-consumer, single-URL-lifetime**. If you're writing library code that needs to feed the stream to multiple sinks (FITS + DS9 + CSV, etc.), use `roman_fits.stream_materialized(exp, res.missions, ..., max_workers=8)` instead -- it fans out over a thread pool, materializes arrays inline, and returns a `{sca: DataModel}` dict that stays valid past URL expiry. See the streaming trap section below for why this matters.

## CLI arg block is shared

`roman_mast.add_list_data_args(parser)` + `list_data_from_args(args)` are the shared entry points. Any new CLI (`roman_export.py`, etc.) plugs in with two lines and inherits every filter for free. `roman_fits.py` already works this way.

## Diagnostics + color

- `_log(msg)` prints `[roman_mast] msg` to **stderr** (leaves stdout clean for piping).
- `_timed(label)` is a context manager that logs start/end/elapsed -- wrap slow calls in it.
- `VERBOSE` module global (toggled by `--quiet`) silences diagnostics.
- `COLOR` module global (`--color always/never/auto`, respects `NO_COLOR` env var). Auto-disabled when stdout isn't a TTY. `_ansi(text, *codes)` is the low-level helper.
- Table color uses **change-highlighting**: repeats dim, changed values bold. `_CHUNK_COLORS` maps the six visit_id chunks to consistent colors used in the header row AND when coloring the raw visit_id string.

## Streaming traps to know about

Three problems bit us in real use -- the fixes are in place, but the traps are structural to how MAST + fsspec + roman_datamodels compose, so any new sink can trip them again.

### 1. Pre-signed S3 URLs expire in 60 seconds

MAST-issued URLs carry `X-Amz-Expires=60`. Every `read_product(filename)` mints a fresh URL, and every byte read pulls through fsspec's HTTP cache -- but the cache is keyed on byte ranges, so any block that hasn't been read yet needs a live URL to fetch. Concretely: if you open all 18 SCAs at t=0, then walk them at t=90s asking for `dm.dq[...]`, SCA 1's DQ block hasn't been read yet, and its URL is dead -> HTTP 403 `Forbidden`.

**Rule:** if a stream will be consumed by more than one pass, or the passes span > ~30 s, materialize every array you'll need **into numpy** while the URL is fresh.

`roman_fits.stream_materialized(exp, missions, scas=..., max_workers=8)` does this. Per SCA: `read_product` -> `rdm.open` -> `_materialize_dm` -> done. `_MATERIALIZE_ATTRS` at the top of `roman_fits.py` is the single-source list of what gets pulled -- currently `('data', 'dq')`. Add `err` / `var_poisson` / `var_rnoise` / `var_flat` there if a future sink needs them, but each one is another 17-67 MB x 18 SCAs, so keep the list minimal.

### 2. Datamodels close their underlying AsdfFile on gc

`rdm.open(af)` returns a datamodel that holds a strong reference to `af` -- but the moment the datamodel is dropped, the AsdfFile closes. If you build a dict of raw AsdfFiles and hand it to two sinks that each internally call `rdm.open(af)`, the first sink's datamodel closes the AsdfFile when it goes out of scope, and the second sink then sees "Cannot access data from closed ASDF file".

**Rule:** if a stream will be consumed by more than one sink, wrap **once** into datamodels up front and pass the `{sca: DataModel}` dict around. All sink `_open_dm` helpers already pass dm-like objects through unchanged. `stream_materialized` returns exactly this dict.

### 3. Errors from `read_product` are opaque

fsspec wraps any HTTP/SSL/etc. failure as a bare `FileNotFoundError(url)`. The exception `str()` is just the URL -- no error class, no cause message. If you see `ERROR streaming SCA NN (...): https://s3...`, that is the error being surfaced, not a truncated log line. Real causes we've seen:

- **SSL cert path broken** -> see the conda-env section above.
- **URL expired** -> the 60-second rule above.
- **AWS token revoked mid-stream** -> same shape; retry the whole stream.

`_stream_one_sca` in `roman_fits.py` logs `{type(e).__name__}: {e}` to at least surface the exception class. When debugging, wrap `read_product` in `try/except` and print `traceback.format_exc()` -- the real cause is chained under `__cause__`.

## Parallel streaming

`stream_materialized` fans out over a `ThreadPoolExecutor` (default `max_workers=8`). Threads are the right shape here because each `read_product` is a blocking network read that releases the GIL, and MAST mints an independent pre-signed URL per request, so there's nothing shared to contend on. Empirically 8 workers takes an 18-SCA exposure from ~2m40s sequential to ~16s.

- CLI flag: `--workers N` on `roman_fits.py`. Default 8, set 1 for the sequential path (still preserved verbatim in the function body -- one less thing to debug when a machine misbehaves).
- Results are re-sorted into ascending SCA order before returning, so downstream logs / CSV rows come out `01...18` regardless of who finished first.
- If a machine is bandwidth-shared or hits S3 throttling, drop to `--workers 4`. Diminishing returns past ~8 in current tests.

## The `roman_fits.py` CLI is the reference multi-sink flow

`python roman_fits.py --program ... --to {fits,ds9}` is the canonical example of streaming one exposure and dispatching to multiple sinks. The current flow per exposure is:

1. `stream_materialized(exp, res.missions, scas=..., max_workers=args.workers)` -- parallel fetch, arrays materialized inline. Returns `{sca: DataModel}`.
2. `write_metadata_csv(dm_dict, exp, output=...)` from `roman_metadata` -- unless `--no-metadata`. Runs first because it's cheap and self-contained.
3. `to_fits_files(dm_dict, exp, ...)` OR `to_ds9(dm_dict, exp, ...)` -- image sink.
4. `close_streams(dm_dict)` in a `finally`.

If you add a third sink, follow the same shape: take a `dm_dict` (not an af_dict, not a res+key pair), never re-stream, don't call `rdm.open` yourself. Put opt-out flags on the CLI (`--no-metadata` is the template) so users can skip sinks they don't need.

**Why the metadata CSV runs on every FITS/DS9 output by default:** we're already streaming the whole exposure into memory -- extracting metadata is essentially free (~200 ms per exposure) and the CSV is often the artifact the user actually goes back to. Filename convention: `metadata_{visit_id}_exp{NN}.csv`, dropped into `--out-dir` in fits mode or cwd in ds9 mode (overridable with `--metadata-dir`).

## Single-SCA viewer (`roman_view_sca.py`)

Dual-mode viewer: query MAST via `roman_mast` filters for authenticated L2 SCA viewing, or stream directly from anonymous S3/local paths. Optionally runs aperture photometry.

**Installation & dependencies:**

`roman-mast-tools` is pip-installable via `pyproject.toml` (roman-lolo is no longer used; photometry comes from the local `photometry.py`):

```bash
pip install -e .
```

Or via conda+pip:

```bash
conda env create -f environment.yml  # runs pip install -e . as part of env creation
```


**Two input modes:**

1. **MAST query mode** (new): `--program 114 --pass 57 --sca 1 [--exposure N] [--list]`
   - Query via `roman_mast.list_data()` with any combination of filters: `--program`, `--pass`, `--execution-plan`, `--segment`, `--observation`, `--visit`, `--detector`, `--optical-element`, `--data-level`
   - `--list` prints matching exposures (via `print_summary()`) and exits—no display
   - `--exposure N` selects which exposure (1-based, matching `--list` order; default 1)
   - `--sca N` (required) specifies which SCA (1-18) to view from the selected exposure
   - Uses authenticated `MastMissions` session for streaming (avoids anonymous S3 limits)

2. **Direct S3/local mode** (backward compatible): `<uri> <filename>`
   - `uri` is either `s3://...` (anonymous) or a local directory path
   - `filename` is the ASDF filename (e.g. `r0003...wfi11_f106_cal.asdf`)
   - Example: `python roman_view_sca.py s3://stpubdata/roman/... r0003201001001001004_0001_wfi11_f106_cal.asdf`

**Core functions:**

- `stream_sca(uri, filename=None, *, asdf_file=None, sip_degree=4)` -- opens an ASDF file from either an open AsdfFile (from MAST), S3 URI, or local path. Materializes `data` (float32) and `dq` (int32), computes SIP WCS while the ASDF tree is live. Returns `(data, detector, wcs_hdr, dq)`.
- `make_channel_regions(data, detector, *, show_channels=False, show_gridlines=False)` -- builds a DS9 region string for the 32 H4RG readout channel dividers and 8-section major grid.
- `fit_background(...)` -- **moved to `photometry.py` and now a `Background2D` mesh (`box_size`, `filter_size`); the text below describes the old polynomial version.** Was: fits a 2D polynomial background. Bad pixels masked via `dq`. Downsamples 4× for speed. Returns `(bkg_fit, data_sub, mask, bkg_level, residual_rms)`. This is the canonical background-fitting primitive; both `run_aperture_photometry` and the standalone `--bkg` CLI path call it.
- `run_aperture_photometry(data, *, dq=None, fwhm_pix=1.5, detection_sigma=20.0, aperture_radius_fwhm=2.5, annulus_inner_fwhm=6.0, annulus_outer_fwhm=8.0, bkg_poly_degree=3, snr_threshold=5.0)` -- calls `fit_background`, then source detection via DAOStarFinder, aperture photometry, SNR filtering. Returns `(sources, phot_table, sp, stats)`. The `stats` dict contains: `bkg_level`, `bkg_rms`, `threshold`, `n_sources`, `bkg_fit` (the model surface), `data_sub` (residuals array), `poly_degree`.
- `phot_to_region_str(sources, phot_table, sp)` -- generates a DS9 region string with SNR-colour-coded apertures (green ≥50, cyan ≥20, yellow ≥10, magenta ≥5, red <5) and dashed background annuli. No text labels—details are in the CSV output.
- `display_in_ds9(..., data_sub=None)` -- sends science image to DS9 frame 1. When `data_sub` is provided (via `--bkg`), pushes the residuals to frame 2 (bb colourmap, zscale) for blinking.
- `display_in_mpl(...)` -- matplotlib backend with WCSAxes projection, DQ overlay, photometry apertures, background stats text box.
- `display_residuals_mpl(data_sub, detector, *, bkg_fit=None, bkg_level, residual_rms, poly_degree, dq=None, n_sigma=5.0)` -- two-panel diagnostic figure. Left: polynomial background model (viridis, full range). Right: `data_sub` with RdBu_r diverging colormap at ±`n_sigma`×RMS. DQ overlay optional. Called automatically when `--bkg` is active and display is `mpl`.

**Photometry background subtraction:**

The `fit_background` function is the shared primitive (called by both `run_aperture_photometry` and the standalone `--bkg` path):

1. Create bad-pixel mask from `dq` layer (`dq != 0`)
2. Downsample by 4× for speed; extract unmasked pixels on the coarse grid
3. Fit `Polynomial2D(degree=bkg_poly_degree)` (default 3) using `LinearLSQFitter`
4. Evaluate polynomial on full image grid → `bkg_fit`
5. Subtract → `data_sub = data - bkg_fit`
6. Sigma-clipped RMS (sigma=5.0) of `data_sub` over unmasked finite pixels → `residual_rms`
7. `run_aperture_photometry` passes `residual_rms` as the DAOStarFinder threshold scale (`detection_sigma × rms`)

This avoids the old Background2D stack, which produced spurious detections. Result: ~2,300 high-confidence sources per SCA instead of ~24,000 false positives.

**Photometry output:**

When `--phot-out PATH` is given, an ASCII CSV is written with columns:
- `id`, `xcenter`, `ycenter` — source position
- `aperture_sum_0`, `aperture_sum_1` — raw sums (aperture and annulus)
- `local_bkg_per_pix`, `local_bkg_total` — background estimates from the annulus
- `flux_bkgsub` — background-subtracted flux
- `flux_err` — photon + background noise in quadrature
- `snr` — signal-to-noise ratio

**CLI usage:**

MAST query mode (with exposure discovery):
```bash
# List matching exposures:
python roman_view_sca.py --program 114 --pass 57 --list

# View SCA 1 from 1st exposure in DS9:
python roman_view_sca.py --program 114 --pass 57 --sca 1

# View SCA 11 from 2nd exposure with matplotlib + photometry:
python roman_view_sca.py --program 114 --pass 57 --exposure 2 --sca 11 \
  --display mpl --phot --phot-out phot.csv

# View with any roman_mast filter (e.g. detector, optical_element):
python roman_view_sca.py --program 114 --pass 57 --detector WFI04 \
  --optical-element F106 --sca 4 --display ds9
```

Direct S3/local mode (backward compatible):
```bash
# Display with photometry overlay (matplotlib):
python roman_view_sca.py --display mpl --phot --phot-out phot.csv <s3_uri> <filename>

# DS9 with photometry:
python roman_view_sca.py --display ds9 --phot --phot-out phot.csv <s3_uri> <filename>

# Display without photometry (local path):
python roman_view_sca.py /cache/path/ r0003...asdf
```

**Query + exposure selection CLI flags** (MAST mode only):
- `--list` -- print matching exposures (via `print_summary()`) and exit; useful for discovery before selecting `--exposure N`
- `--exposure N` -- select which exposure to view (1-based index, matching `--list` order; default 1)

**Roman MAST filter flags** (MAST mode only; any combination):
- `--program N` -- APT program ID
- `--pass N` -- pass within program
- `--execution-plan N` -- execution plan within program
- `--segment N`, `--observation N`, `--visit N` -- further decomposition
- `--detector NAME` -- e.g. WFI04
- `--optical-element ELEM` -- e.g. F106, F129
- `--data-level {1,2}` -- 1=uncal, 2=cal (default 2)
- `--sca N` -- SCA number (1-18); **required** for MAST mode

**Background subtraction CLI flags:**
- `--bkg` -- fit and subtract 2D polynomial background; show two-panel residuals figure (model + residuals). Works standalone or combined with `--phot` (shares the same polynomial fit — no double-fitting).
- `--bkg-scale N` -- residuals plot colour stretch in units of sigma-clipped RMS (default 5.0). Symmetric around zero; most sky pixels fall within ±5σ, sources are clipped.
- `--bkg-poly-degree N` -- 2D polynomial degree (default 3; applies to both `--bkg` and `--phot`)

**Photometry CLI flags:**
- `--phot` -- enable aperture photometry (errors if roman-lolo not installed)
- `--fwhm N` -- source FWHM in pixels (default 1.5)
- `--det-sigma N` -- DAOStarFinder detection threshold σ (default 10.0)
- `--aper N` -- aperture radius as multiple of FWHM (default 2.5)
- `--annulus-inner N` -- inner annulus as multiple of FWHM (default 6.0)
- `--annulus-outer N` -- outer annulus as multiple of FWHM (default 8.0)
- `--snr-threshold N` -- minimum SNR to report (default 5.0)
- `--phot-out PATH` -- write photometry table to CSV

**Display options** (both modes):
- `--display {ds9,mpl}` -- default `ds9`
- `--channels` / `--grid` -- both off by default; opt-in
- `--no-dq` -- skip DQ overlay
- `--sip-degree N` -- SIP polynomial degree (default 4; lower for faster WCS)
- `--scale SCALE` -- DS9 scale algorithm (default zscale; DS9 only)
- `--cmap CMAP` -- DS9 colourmap (default viridis; DS9 only)
- `--ds9 TARGET` -- XPA target name of a running DS9 instance (DS9 only)

**Display modes:**

DS9: sends FITS with SIP WCS header. DQ sent separately with `mask mark nonzero`, red, 50% transparency. Photometry apertures sent as a second region set (colour-coded by SNR, no text labels). DS9 must be running; connect to a named instance with `--ds9 TARGET`.

Matplotlib: creates axes with WCS projection so ticks show RA/Dec. DQ overlaid as red at 50% alpha. Photometry apertures as circle patches (colour-coded by SNR, alpha=0.8) plus dashed background annuli.

**H4RG focal-plane rotation:** `_SCA_ROTATION = {n: 0 for n in range(1, 19)}` -- MAST data are already correctly oriented, so nothing is rotated. Detector string read from `dm.meta.instrument.detector` (always 'WFI01'..'WFI18').

**DQ handling:** Kept as full int32 throughout (not binarized). Hover readout shows the actual integer so users can inspect which flags are set.

**MAST mode streaming notes:** Uses the authenticated `MastMissions` session from `roman_mast.list_data()` and closes the AsdfFile immediately after materializing arrays, avoiding the 60-second pre-signed URL expiry trap. Backward compatible with direct S3/local URIs—omit all `--program`/`--pass`/etc. filters to use S3 mode.

## `roman_phot.py` — exposure-wide aperture photometry

Fans the point+extended pipeline (`roman_pointext_demo` + `roman_photometry`) out over the SCAs of one or more exposures through **one long-lived spawn `ProcessPoolExecutor`** (`make_worker_pool`), reused across exposures. Worker count = `--workers`, else `SLURM_CPUS_PER_TASK` / CPU affinity, capped by `--mem-per-worker` under SLURM and at 18. BLAS/OpenMP threads are pinned to 1 per worker.

Three input paths share one per-SCA core (`_phot_sca_core`), so they produce identical catalogs:

- `--uri-file` (S3/local) → `phot_one_sca` streams in the worker via `roman_view_sca.stream_sca`.
- MAST (default) → `phot_one_sca_mast`: **each worker streams its own SCA** with its own `MastMissions` (`roman_mast.connect()`, token from env), with retry/backoff on the opaque fsspec `FileNotFoundError`. There are no arrays in the main process and no 60 s URL race.
- MAST `--prefetch` → the old flow: `stream_materialized` in the main process, then `phot_one_sca_from_arrays`.

Outputs are unchanged, plus `{exp_label}_timing.json` (per-SCA stage wall/CPU/peak RSS, written last, so it doubles as the "done" marker). PNG renders (overlays, mosaics, histograms) run as pool tasks and overlap with the next exposure. `--profile DIR` writes one cProfile `.prof` per SCA and one for the main process.

Many exposures / SLURM: `roman_phot_batch.py` (`plan` / `run` / `report` / `warm-cache`) plus `slurm/` scripts. See `slurm/README.md`.

Traps found while profiling (2026-09):

- **photutils 3.0 removed `ApertureStats.npixels`.** The annulus-background code swallowed the AttributeError and zeroed every local background. Use `center_aper_area`.
- **`ApertureStats` is memory-bound.** With `sigma_clip` it materializes every cutout for all sources at once (~80 KB per annulus). A crowded SCA (40k+ sources) OOMs. Use `roman_photometry.annulus_sigclip_stats` (vectorized, chunked, identical results) or `aperture_stats_chunked`.
- **roman_datamodels `ImageModel` can't be weak-referenced.** `roman_fits.attach_sip_wcs` keys its WeakKeyDictionary on `dm._asdf` instead.
- **`roman_pointext_demo` imports `roman_photometry` names by value.** Monkeypatches must target `roman_pointext_demo.<name>` (this is how `--no-stpsf` was silently ignored).
- **Units:** the L2 `err` array is DN/s like `data`. When data are converted to MJy/sr, `err` must be scaled by the same factor.

Knobs that change results (opt-in): `--share-bkg` (reuse the photometry background for the mosaics), `--deblend-nlevels` (fewer is faster), `--synth-err` (the old MAST-path error model).

**Focal-plane layout:** `_WFI_SCA_LAYOUT = {sca: (x_mm, y_mm, rot_deg)}` — 18-SCA focal-plane positions in mm, used for the mosaic PNGs.

## What's deliberately deferred

- **Guide-star region overlay** -- old `stream_to_ds9` emitted an fk5 polygon per SCA for the guide-window window. Port as `guide_star_regions(dm_dict) -> region text` when needed.
- **Interactive prompts** -- the old CLIs had `prompt_query_params`. The new stack replaces this with the `--list` -> adjust -> re-run pattern (`roman_fits.py --list`). Don't add interactive prompts back.
- **Per-SCA streaming pipeline (option: stream one SCA -> drain through all sinks -> discard -> next).** Would cut peak RAM from ~1.5 GB (all 18 SCAs' data+dq) to ~85 MB (one SCA). Not implemented because DS9's mosaic API (`fits mosaicimage wcs` via XPA) wants the whole MEF at once -- going per-SCA would force two divergent code paths (fits vs ds9). Leave until we hit a real memory ceiling.

## Working style

- The user prefers **structured filters over string parsing**. If you find yourself writing `'1-3,5'` parsing, the answer is `parse_int_spec()` in `roman_mast.py` -- already exists.
- **New CLIs get a `--list` mode** that prints the summary without side effects. Encourages recon before commit.
- Progress bars: **tqdm on streaming loops** (over SCAs). Not on metadata queries.
- **Sanity-check every non-trivial addition end-to-end** on real data (program 1062; 114/57 was the pre-launch reference and is gone from production). A query takes ~5-10 seconds and catches many mistakes:
  ```bash
  roman-mast --visit-id '01062010010010*' --max-rows 6
  roman-fits --visit-id 0106201001001005001 --exposures 1 --scas 10 --list
  ```
- Style: **short comments explaining WHY**, matching the density in `roman_mast.py`. Avoid boilerplate docstrings on trivial helpers. Do not add heavyweight docstring headers to short functions.

## Repository layout at a glance

```
roman-mast-tools/
|-- pyproject.toml          <- pip-installable package metadata (console scripts, py-modules).
|-- environment.yml         <- conda env definition; runs pip install -e . for editable install.
|-- roman_mast.py           <- foundation. Auth, filters, list_data, exposures, sequential streaming.
|-- roman_fits.py           <- output layer. stream_materialized, to_fits_files, to_ds9, CLI.
|-- roman_metadata.py       <- metadata layer. flatten_metadata, extract_row(s), write_csv.
|-- roman_view_sca.py       <- single-SCA viewer. stream_sca, make_channel_regions, phot_to_region_str,
|                              display_in_ds9, display_in_mpl, display_residuals_mpl.
|-- roman_phot.py           <- exposure-wide photometry. phot_one_sca, phot_exposure,
|                              background_map_one_sca, make_bkg_mosaic_png, build_summary.
|-- photometry.py           <- fit_background, run_aperture_photometry (roman-view-sca --phot, --legacy-phot)
|-- (many more: see the CLAUDE.md file map and docs/reference/module-notes.md)
|-- docs/                   <- user documentation (workflows + reference)
|-- .claude/skills/roman-mast-tools.md   <- this file (also mirrored to ~/.claude/skills/)
|
|-- notebooks/
|   |-- comm_streaming_example.ipynb   <- reference notebook
|   `-- mast_scratch.ipynb
|
`-- explore/                <- one-off exploration scripts; not part of the public API
```

## When something surprises you

- If a query returns a row family you don't recognize -> check `product_type` on the metadata result. Two known values: `'l2'`, `'p_visit_coadd'`. Anything else is new and worth logging.
- If `_classify_products` puts something in `'other'` -> that filename ends with a suffix not in `PRODUCT_KINDS`. Add the entry; that's the intended signal.
- If the fast path fails but `enumerate_products=True` works -> `fileSetName` was missing from `results.colnames`. Check the `columns=` list.
- If `Exposure.__post_init__` leaves the decoded fields as `None` -> the visit_id isn't 19 digits. Rare in real MAST data but not impossible for engineering datasets.
- **If streaming logs `ERROR streaming SCA NN (...): <full S3 URL>` with no error class** -> that's fsspec masking the real cause. Check `echo $SSL_CERT_FILE` first (cert-path breakage on this machine has bitten us; activation hook should be installed). If SSL is fine, it's URL expiry -- you're consuming a stream more than 60 s after opening it. Switch to `stream_materialized`.
- **If a second consumer sees `Cannot access data from closed ASDF file`** -> an earlier consumer's `rdm.open(af)` datamodel went out of scope and closed the underlying AsdfFile. Wrap into `{sca: DataModel}` once, up front, and pass the dm_dict -- see the streaming-traps section.
- **If streaming is slow (>10 s per SCA)** -> check `--workers`. Default is 8; if someone downgraded to 1 or the machine is bandwidth-shared, single-stream is ~9 s/SCA and 8-stream is ~1 s/SCA amortized.
- **If `roman_view_sca.py --display mpl` hover shows no RA/Dec** -> WCSAxes is not being used; check that `wcs_hdr` is not None (i.e. `to_fits_sip` succeeded) and `astropy.wcs.WCS(wcs_hdr)` is valid.

## M13 light curves (program 1055)

For the F146 time series of M13 (aperture + difference imaging, candidates, scripts in `m13/`), start at `docs/workflows/m13-light-curves.md` and `m13/README.md`.
