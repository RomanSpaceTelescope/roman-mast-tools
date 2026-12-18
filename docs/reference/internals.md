# How the code fits together, settings, other scripts, tips

This page is for when you want to read or change the code, run the tools
somewhere new, or find a script that is not one of the `roman-*` commands.

---

## Modules

Every science tool builds on `roman_mast` (search MAST, group rows into
exposures, stream files). Everything that writes FITS or opens DS9 goes
through `roman_fits`. The telemetry tools build on `roman_telem`. Every
module below is installed by `pip install -e .` (the `py-modules` list in
`pyproject.toml`).

**Data access and images**

```
roman_mast.py         roman-mast: MAST login, search (list_data → DataResults of Exposure),
                      visit-ID parsing, streaming (astroquery MastMissions.read_product),
                      --l2-dir local files (list_local, LocalMissions)
roman_fits.py         roman-fits: stream_materialized (parallel, arrays read at once),
                      FITS/DS9 output, SIP WCS, L4 catalog overlays, same-SCA stacks,
                      L3 coadds, --group-by dither
roman_stack.py        reprojected stacks for roman-fits --stack (exact gwcs, registration)
roman_drizzle.py      roman-fits --stack --stack-oversample: sub-pixel drizzle
roman_destripe.py     row destriping for --stack-destripe / roman-mosaic --destripe
roman_mosaic.py       roman-mosaic: gap-filled sky mosaics; --from-tiles re-render
roman_zoom.py         roman-zoom: browser tile pyramid, MBTiles, pyramidal BigTIFF
roman_hips.py         roman-hips: roman-mosaic folders → HiPS (HEALPix tiles for Aladin, Pixel Clarity)
roman_color.py        roman-color: RGB / grayscale of one SCA or the focal plane
roman_metadata.py     roman-metadata: meta tree → CSV
roman_view_sca.py     roman-view-sca: one SCA in DS9 / matplotlib, from MAST, S3 or a file
roman_logo.py         the Roman patch drawn on roman-phot / roman-color PNGs
```

**Photometry**

```
roman_phot.py         roman-phot: per-exposure driver, worker pool, mosaics, outputs
roman_photometry.py   the pipeline per SCA: DQ masks, Background2D, segmentation,
                      aperture photometry, STPSF aperture corrections, CRDS PAM/zeropoint
roman_pointext_demo.py  point/extended classification (Fixes A–H) and its tunables;
                      also runs as a demo: python roman_pointext_demo.py [file.asdf]
roman_epsf.py         effective PSF per SCA and the ePSF fit of every star
roman_epsf_lib.py     roman-epsf-lib: 9-zone ePSF library per filter + SCA
roman_epsf_lib_batch.py  roman-epsf-lib-batch: the library build as a SLURM array
roman_zodi.py         roman-zodi: zodipy zodiacal light per filter; grism/prism PHOTMJSR
roman_rbt.py          roman-rbt: STScI Roman Background Tool sky (zodi + ISM + thermal)
photometry.py         the original DAOStarFinder pipeline (--legacy-phot, roman-view-sca --phot)
roman_phot_batch.py   roman-phot-batch: roman-phot as a SLURM array (with slurm/)
roman_zoo_stamps.py   zoo-stamp FITS writer/reader (roman-phot, zoo-force, zoo-align)
```

**Program level**

```
roman_catalog.py       roman-catalog: one source catalog per program, Gaia names
roman_catalog_plots.py roman-catalog-plots: Hess, colour-colour, depth, repeatability
roman_trend.py         roman-trend: repeatability and epoch-to-epoch photometry trends
roman_ext_vet.py       roman-ext-vet: are extended detections real?
roman_zoo_force.py     roman-zoo-force: forced cutouts in every exposure covering a source
roman_zoo_align.py     roman-zoo-align: aligned zoo images across exposures
roman_sky.py           roman-sky: all-sky map of every program in an output root
roman_group_batch.py   roman-group-batch: roman-fits --stack / roman-mosaic per group on SLURM
```

**Calibration and operations** ([calibration-and-ops.md](calibration-and-ops.md))

```
roman_l1_batch.py      roman-l1-batch: romancal L1 → L2 on SLURM
roman_lolo_fit.py      roman-lolo: lamp-on/lamp-off count-rate non-linearity
roman_cmdlog.py        roman-cmdlog and the command log every tool writes
roman_phot_digest.py   roman-phot-digest: one record per exposure roman-phot processed
roman_s3.py            roman-s3-check: S3 network path and cost
```

**Telemetry** ([telemetry.md](telemetry.md))

```
roman_telem.py         roman-telem: EDB query (MASTEngDBQuery), groups YAML, derived mnemonics, CLI
roman_telem_plot.py    trend plots (python -m roman_telem_plot; no console script)
roman_telem_cars.py    CAR bands
roman_telem_mast.py    --program-spans (exposure windows from the science MAST)
roman_telem_ice.py     --ice-monitor (programs 1039 + 1063)
```

Where each tool is documented: [data-access.md](data-access.md),
[stacks-and-mosaics.md](stacks-and-mosaics.md), [roman-color.md](roman-color.md),
[roman-phot.md](roman-phot.md), [epsf-library.md](epsf-library.md),
[program-tools.md](program-tools.md), [telemetry.md](telemetry.md),
[calibration-and-ops.md](calibration-and-ops.md). Design decisions, test
results and traps per module: [module-notes.md](module-notes.md).

### Streaming

1. `list_data(...)` searches MAST and groups the rows into `Exposure`
   objects, one per (visit ID, exposure number). It builds file names from
   `fileSetName` without listing products; `--enumerate-products` asks MAST
   instead. With `--l2-dir`, `list_local` builds the same `Exposure`s from
   local `*_cal.asdf` files.
2. Each SCA file is opened with `MastMissions.read_product`, which reads the
   ASDF from S3 through a **pre-signed URL that expires after about 60 s**.
   `stream_materialized` reads the arrays (`data`, `dq`, `err`) right away,
   in a thread pool, so nothing touches the URL later.
3. `roman_datamodels` gives an `ImageModel` with `data` in DN/s and the gwcs
   in `meta.wcs`. The tools convert to MJy/sr with
   `meta.photometry.conversion_megajanskys`.
4. For FITS/DS9 the gwcs is fitted with a SIP polynomial (degree 4,
   `--sip-degree`), good to about 0.1 px across an SCA. Stacks, mosaics and
   drizzle resample with the exact gwcs instead.

`MastMissions.read_product` exists only in the astroquery fork pinned in
`pyproject.toml`. With stock astroquery every SCA fails with
`'MastMissionsClass' object has no attribute 'read_product'`.

Streaming one SCA pulls ~132 MB (data + dq + err of a 210 MB file), about
2.4 GB per exposure; every tool that streams the same exposure downloads it
again (see [`roman-s3-check`](calibration-and-ops.md#roman-s3-check-s3-traffic-costs)).

### Focal-plane layout

The 18 SCAs are drawn in the WFI layout (`roman_phot._WFI_SCA_LAYOUT`), with
no rotation per SCA (`roman_view_sca._SCA_ROTATION` is all zero). All
mosaics (roman-phot, roman-color, ext-vet detector plots) use the same layout.

---

## Settings

### Output root (`config.ini`)

`roman-phot`, `roman-color`, `roman-fits --stack`, `roman-sky` (without a
ROOT) and the batch runners take their output root from a `config.ini`:
`--config FILE` (roman-phot, roman-color), else `~/config.ini`, else
`./config.ini`. Without one, or when the folder is not writable, outputs go
to the current folder. `~` and `$VARS` in the path are expanded. Copy
`config.ini.example`:

```ini
[paths]
output_root = /data/phot
```

`roman-phot` then writes `<output_root>/<PPPPP>/exposures/<exp_label>/...`.
`roman-phot` does **not** read `$ROMAN_PHOT_OUTPUT_ROOT`; the SLURM runners
pass it on as `--out-dir`/`--output-root` themselves.

### Environment variables

**Access**

| Variable | What it means |
| --- | --- |
| `MAST_API_TOKEN` | MAST token, for science data and the Engineering DB. The science tools also read a file `mast_api_token.txt` in the current folder; `roman-telem` does not |
| `MAST_API_TOKEN_INT` | Token for `roman-telem --server int` (internal test server) |
| `AWS_PROFILE` | Not needed: public S3 data is read anonymously. Only s3fs/botocore read it |

**Where things go**

| Variable | What it means |
| --- | --- |
| `ROMAN_PHOT_OUTPUT_ROOT` | Output root for `roman-l1-batch`, `roman-group-batch` and the `slurm/` scripts (not `roman-phot` itself, see above) |
| `ROMAN_PHOT_ENV` | The `env.sh` every `slurm/` script sources ([slurm/env.sh.example](../../slurm/env.sh.example)) |
| `ROMAN_SCRATCH` | In `env.sh`: the SLURM group and L1 tasks set `TMPDIR` under it |
| `TMPDIR` | Scratch: memmap accumulators of stacks and mosaics, L1 ramps |
| `ROMAN_APCORR_CACHE_DIR` | STPSF aperture-correction grids (default `~/.cache/roman-mast-tools/apcorr`); `roman-phot-batch warm-cache` fills it |
| `ROMAN_RBT_CACHE` | Downloaded Roman Background Tool sky files (default `~/.cache/roman-mast-tools/rbt`) |
| `CRDS_PATH`, `CRDS_SERVER_URL` | CRDS reference files: `roman-phot` pixel-area map and zeropoint, all reference types for `roman-l1-batch` (which defaults them to `~/crds_cache` and `https://roman-crds.stsci.edu`) |
| `STPSF_PATH` | STPSF data files, read by the `stpsf` package for aperture corrections |
| `ROMAN_TELEM_GROUPS` | Default groups file for `roman-telem GROUP ...` (before `./tlm_groups.yaml`) |

**Command log** ([roman-cmdlog](calibration-and-ops.md#roman-cmdlog-what-was-run-and-what-it-wrote))

| Variable | What it means |
| --- | --- |
| `ROMAN_CMDLOG=0` | Turn the command log off |
| `ROMAN_CMDLOG_DIR` | Folder of `commands.jsonl` (default `~/.roman-mast-tools`) |
| `ROMAN_CMDLOG_FOLDER_LOGS=0` | No `roman_commands.log` in output folders |
| `ROMAN_CMDLOG_MAX_FILES` | List files one by one up to this many (20) |
| `ROMAN_CMDLOG_IGNORE` | Extra folders that never count as outputs (`:`-separated) |
| `ROMAN_CMDLOG_SINK`, `ROMAN_CMDLOG_PARENT` | Set by the log itself for workers and child commands; don't set them |
| `ROMAN_PHOT_DIGEST` | [roman-phot digest](calibration-and-ops.md#roman-phot-digest-what-roman-phot-processed) file (default `$ROMAN_CMDLOG_DIR/roman_phot_digest.jsonl`); `0` = don't record |

**Performance and debugging**

| Variable | What it means |
| --- | --- |
| `ROMAN_PHOT_PROFILE` | Default for `roman-phot --profile DIR` (cProfile files per SCA) |
| `ROMAN_APCORR_THREADS` | Threads computing STPSF aperture corrections (default 2) |
| `ROMAN_APSTATS_CHUNK` | Sources per aperture-statistics chunk (default 2000); bounds worker memory on crowded SCAs |
| `ROMAN_VECTORIZED_ANNULUS=0` | Go back to photutils' per-source clipping for the local-background annulus |
| `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, ... | `roman-phot` and `roman-epsf-lib --workers` set these to 1 in their worker processes unless already set |
| `SLURM_CPUS_PER_TASK` | Default number of `roman-phot` workers inside a SLURM task |
| `SLURM_ARRAY_TASK_ID`, `SLURM_JOB_ID`, ... | Default task index of the batch `run` commands; recorded in timing files and the command log |
| `MPLBACKEND=Agg` | No windows (set in `env.sh.example`) |
| `NO_COLOR` | No colours in `roman-mast` terminal output |
| `AWS_EC2_METADATA_SERVICE_ENDPOINT`, `AWS_ENDPOINT_URL_S3`, `AWS_ENDPOINT_URL` | Read by `roman-s3-check` |

Notebooks: `LOLO_L2_DIR` and `LOLO_OUT` (`lolo_exploration.ipynb`),
`ROMAN_PHOT_ROOT` (`phot_products/`).

---

## Dependencies

Installed by `pip install -e .` (see [INSTALL.md](../../INSTALL.md)):

- **Roman:** `roman_datamodels`, `rad`, `romancal` (imported only by
  `roman-l1-batch`; it pulls in galsim, which has no Windows build), and the
  **astroquery fork** with `read_product`.
- **Science:** `numpy`, `scipy`, `astropy`, `photutils`, `reproject`,
  `scikit-image`, `astroalign`, `zodipy`, `matplotlib`, `pandas`, `pyyaml`.
- **I/O:** `fsspec[s3]`, `s3fs`, `requests`, `tqdm`, `keyring`,
  `python-dotenv`.

Optional, used when present:

| Package | For |
| --- | --- |
| `stpsf` (+ its data files) | STPSF aperture corrections in `roman-phot` (else 1.0, with a warning) |
| `crds` (+ `CRDS_PATH`, `CRDS_SERVER_URL`) | Pixel-area map and zeropoint. **Without it every SCA gets `zp_ab` = 27.5** and fluxes are not calibrated; `roman-catalog` warns about it. Comes with `romancal` |
| `pyds9` + DS9 | Every DS9 display |
| `pyarrow` | L4 catalog overlays (`roman-fits --to ds9`), Parquet output |
| `tables` | HDF5 output in `roman-telem` |
| `openpyxl` | `extract_car_info.py` |
| `botocore` (comes with s3fs) | Route-table lookup in `roman-s3-check` |
| `tifffile` (`pip install -e .[zoom]`) | `roman-zoom --format tiff` |
| `py-spy`, `snakeviz` (`.[profile]`) | Profiling `roman-phot` |
| `roman_opup_tools` | Not needed: `roman_attitude` replaces it. `ROMAN_ATTITUDE_BACKEND=opup` uses it for a side-by-side check |
| `jdaviz` | `notebooks/imviz.ipynb` |

After pulling a version that adds a module, re-run `pip install -e .`:
editable installs don't pick up new modules by themselves.

---

## Other scripts in the repo

| File | What it is |
| --- | --- |
| `aggregate_summaries.py` | Combine many roman-phot `*_summary.csv` into one table, optionally for one execution plan |
| `plot_filter_summary.py` | QA dashboard per filter from that table (incl. the rbt sky) |
| `plot_wfi_background.py` | Old name of `roman-background` ([program-tools.md](program-tools.md#roman-background-wfi-sky-background-vs-pitch-and-roll)); still runs it |
| `plot_bkg_vs_zodi.py` | Measured background vs predicted sky (`--model rbt` for the rbt total), by pitch and roll, per filter |
| `plot_prism_bkg_vs_pitch.py` | Prism background vs pitch for 1020 and 1022, with the other filters overlaid (folder paths in the script) |
| `plot_sources_vs_gaia.py` | Sky plot of `roman-phot` sources vs Gaia DR3 and the MAST L4 catalog |
| `scripts/make_pitch_mosaic.py` | Pitch-sorted mosaic of background-fit PNGs for program 1022 (paths are hard-coded) |
| `extract_car_info.py` | CAST spreadsheet → `car_summary.csv` ([telemetry](telemetry.md#car-activity-bands)) |
| `roman_hist.py` | Old histogram script for the legacy `aperture_sum_0` column; `roman-phot` makes its own histograms |
| `cache_sca.py`, `download_all_scas.sh` | Download simulated tutorial SCAs (public S3, no token) for offline work |
| `roman_phot_script.sh` | A one-node SLURM wrapper for `roman-phot "$@"` (use `slurm/` for arrays) |
| `slurm/` | SLURM runners for roman-phot, groups, L1, ePSF library, and `run_tool.sbatch` for one run of any tool ([slurm/README.md](../../slurm/README.md)) |
| `scripts/claude_issue_*.sh` | The unattended GitHub-issue routine (queue, schedule, watch) |
| `explore/` | Sandboxes for the MAST `segm`/`cat_sca`/`wcs` products |
| `00340_f062_exp1.txt`, `tutorial_*uris*.txt`, `single_sca.txt` | URI lists of **simulated** pre-launch data (program 340, tutorial set) for `roman-phot --uri-file` |
| `tlm_groups.yaml`, `wfi_mce_srcs.yaml` | Telemetry groups files |
| `telemfiles/ACS_Attitude.txt` | Attitude-control mnemonic list, for `roman-telem --mnemonics-file` |
| `config.ini.example` | Output-root config (above) |
| `plans/s3_streaming.md` | Design note on S3 streaming |
| `MAST_INT_WORKAROUND.md` | Notes on the pre-launch internal MAST server |

The `plot_*.py`, `aggregate_summaries.py`, `cache_sca.py`,
`extract_car_info.py` and `roman_hist.py` scripts are not installed as
commands; run them with `python <script> --help`. All but
`plot_prism_bkg_vs_pitch.py` are recorded by the command log.

## Notebooks (`notebooks/`)

| Notebook | What it shows |
| --- | --- |
| `tutorial_1_pipeline_stages.ipynb` | The `roman-phot` pipeline step by step on one SCA |
| `tutorial_2_morphology_classification.ipynb` | How point and extended sources are told apart |
| `tutorial_parameter_tuning.ipynb` | How the classification parameters act |
| `star_galaxy_separation.ipynb`, `bright_stars_extended_sources.ipynb`, `optimize_pointext_params.ipynb` | How the point/extended split and bright-star handling were worked out |
| `epsf_reconstruction.ipynb` | The ePSF and the PSF photometry |
| `catalog_repeatability_transients.ipynb` | Repeatability between exposures, transient candidates |
| `photometry_trending.ipynb` | Repeatability and trends over epochs from roman-catalog detections (1043 ice monitor); the same as `roman-trend` |
| `sca_trending.ipynb` | Mean magnitude offset per SCA and filter over epochs, from a roman-catalog folder |
| `lolo_exploration.ipynb` | Lamp-on/lamp-off non-linearity on one SCA and filter (`roman-lolo`) |
| `comm_streaming_example.ipynb` | Streaming from MAST in Python (`comm_streaming_example_int.ipynb` is the pre-launch I&T-server copy) |
| `acs_attitude.ipynb` | Attitude-control telemetry |
| `imviz.ipynb` | Viewing SCAs in jdaviz Imviz |
| `phot_proto.ipynb`, `mast_scratch.ipynb` | Scratch |
| `phot_products/` | Browse `roman-phot` outputs on the Roman Research Nexus ([README](../../notebooks/phot_products/README.md)) |

`nb_common.py` holds helpers shared by the tutorial notebooks: each streams
its SCAs once through the same path `roman-phot` uses and caches them as
`.npz` under `notebooks/cache/`.

---

## Tips and gotchas

- **The 60 s URL.** Arrays from `res.stream()` must be read within about a
  minute. Use `stream_materialized`, as every tool does.
- **Memory.** One SCA is 4088 × 4088 float32 (67 MB) per array; a
  materialized SCA with `data`, `dq` and `err` is ~200 MB, a full exposure
  ~3.6 GB. `roman-phot` workers peak at 2–3 GB each. On a 7–8 GB machine:
  `roman-phot --workers 2`, no RGB `--mosaic`.
- **Workers.** `roman-fits` and `roman-metadata` stream 8 SCAs at once by
  default (`--workers`); `roman-phot` defaults to the CPUs it may use (the
  SLURM allocation inside a task). `--workers 1` is easiest to debug.
- **Streaming vs a local copy.** Every run streams again. For repeated work
  on the same files, keep a local copy: `roman-l1-batch` output or any
  folder of `*_cal.asdf` works with `--l2-dir`; `cache_sca.py` /
  `download_all_scas.sh` fetch the simulated tutorial set.
- **Exposure numbers.** On the command line they are file-name numbers
  inside a visit; in Python `res.select(n)` is the row number of the printed
  list.
- **Visit IDs in pandas.** `dtype={'visit_id': str}`, or the leading zero is
  lost.
- **DS9.** Start DS9 first (`ds9 &`). `roman-fits` picks one with
  `--ds9-target`, `roman-view-sca` with `--ds9`. On a headless machine use
  `--to fits`, `roman-color --gray`, or the PNGs `roman-phot` writes; for DS9
  in a container use X11 forwarding or `xvfb-run`.
- **Catalog overlays.** Not every SCA has an L4 catalog on MAST; those draw
  nothing.
- **Telemetry volume.** EDB times are UTC and inclusive. A day of a 1 Hz
  mnemonic is 86 400 rows; use groups and short windows when exploring, and
  Parquet (`-o data.parquet`) for big tables.
- **CAR numbers are not in MAST.** Every commissioning program is titled
  `WFI_IMAGING`; map CAR → program from the CAR itself.
- **mastint.** `mastint.stsci.edu` (the pre-launch I&T server) is internal
  to STScI and just times out from outside. A hang there means wrong
  server, not a bad token. See [MAST_INT_WORKAROUND.md](../../MAST_INT_WORKAROUND.md).

## FAQ

**Do I need a MAST token?** For anything from MAST (science data and the
Engineering DB), yes: `MAST_API_TOKEN`. Not for the simulated tutorial data
on public S3 (`s3://stpubdata/...`), local files (`--l2-dir`, a URI list of
local paths), or re-plotting a saved telemetry file.

**How do I work offline?** `bash download_all_scas.sh` pulls the 18
simulated tutorial SCAs into `./cache/`; `python cache_sca.py URI FILENAME`
fetches one. Then pass local paths (`roman-view-sca ./cache FILENAME`, or a
URI file of local paths for `roman-phot --uri-file`).

**Can I run it headless?** Yes. `roman-view-sca --display mpl`, `roman-fits
--to fits|png`, `roman-color --no-ds9 --save-png`, and the PNGs `roman-phot`
writes need no display. Set `MPLBACKEND=Agg` on batch nodes.

**What does the "source mask" percentage in background maps mean?** The
fraction of pixels left out of the background fit (sources, bad pixels,
cosmic rays). 15–20 % is typical.

**My telemetry query is slow or times out.** Narrow the time window, pick
groups with `--select-groups`, raise `--max-retries` / `--retry-delay`, and
save Parquet rather than CSV.

**The SIP WCS looks off at the edges.** The FITS WCS is a degree-4 SIP fit
to the gwcs, good to ~0.1 px. Use `--sip-degree 5` for more, or the gwcs in
the ASDF file for cross-SCA astrometry.

## References

- [Roman User Documentation (RDox)](https://roman-docs.stsci.edu/)
- [Roman Space Telescope at NASA GSFC](https://roman.gsfc.nasa.gov/)
- [MAST](https://mast.stsci.edu/), [MAST API tokens](https://auth.mast.stsci.edu/token)
- [`roman_datamodels`](https://github.com/spacetelescope/roman_datamodels),
  [`romancal`](https://github.com/spacetelescope/romancal),
  [roman-lolo](https://github.com/RomanSpaceTelescope/roman-lolo)
- [`photutils`](https://photutils.readthedocs.io/), [`astropy`](https://docs.astropy.org/),
  [`zodipy`](https://github.com/Cosmoglobe/zodipy)
- [SAOImage DS9](https://sites.google.com/cfa.harvard.edu/saoimageds9) /
  [XPA](https://github.com/ericmandel/xpa)
