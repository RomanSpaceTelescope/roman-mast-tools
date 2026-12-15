# How the code fits together, settings, other scripts, tips

This page is for when you want to read or change the code, run the tools
somewhere new, or find a script that is not one of the `roman-*` commands.

---

## Modules

Every science tool builds on `roman_mast` (search MAST, group rows into
exposures, stream files). Everything that writes FITS goes through
`roman_fits`. The telemetry tools build on `roman_telem`. Every module below
lives in `src/` and is installed by `pip install -e .` from the repository
root (the `py-modules` list in `pyproject.toml`).

**Data access and images**

```
roman_token.py        the optional MAST token: --api-token, $MAST_API_TOKEN, ~/.mast_token, --save-token
roman_attitude.py     pitch, roll, yaw, V3PA (ported from roman-opup-tools); roman-radec-to-pitchyaw
roman_mast.py         roman-mast: MAST login, search (list_data → DataResults of Exposure),
                      visit-ID parsing, streaming (astroquery MastMissions.read_product),
                      --l2-dir local files (list_local, LocalMissions)
roman_fits.py         roman-fits: stream_materialized (parallel, arrays read at once),
                      FITS output, SIP WCS, Imviz (to_imviz), same-SCA stacks,
                      L3 coadds, --group-by dither
roman_stack.py        reprojected stacks for roman-fits --stack (exact gwcs, registration)
roman_drizzle.py      roman-fits --stack --stack-oversample: sub-pixel drizzle
roman_destripe.py     row destriping for --stack-destripe / roman-mosaic --destripe
roman_mosaic.py       roman-mosaic: gap-filled sky mosaics; --from-tiles re-render
roman_zoom.py         roman-zoom: browser tile pyramid, MBTiles, pyramidal BigTIFF
roman_hips.py         roman-hips: roman-mosaic folders → HiPS (HEALPix tiles for Aladin, Pixel Clarity)
roman_color.py        roman-color: RGB / grayscale of one SCA or the focal plane
roman_metadata.py     roman-metadata: meta tree → CSV
roman_view_sca.py     roman-view-sca: one SCA in matplotlib, from MAST, S3 or a file
roman_logo.py         the Roman patch drawn on roman-phot / roman-color PNGs
```

**Photometry**

```
roman_phot.py         roman-phot: per-exposure driver, worker pool, mosaics, outputs
roman_photometry.py   the pipeline per SCA: DQ masks, Background2D, segmentation,
                      aperture photometry, STPSF aperture corrections, CRDS PAM/zeropoint
roman_pointext_demo.py  point/extended classification (Fixes A–H) and its tunables;
                      also runs as a demo: python src/roman_pointext_demo.py [file.asdf]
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
4. For FITS the gwcs is fitted with a SIP polynomial (degree 4,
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

### Output root (`$ROMAN_PHOT_OUTPUT_ROOT`, `config.ini`)

`roman-phot`, `roman-color`, `roman-fits --stack`, `roman-sky` (without a
ROOT), `roman-zoo-trainer` and the batch runners take their output root
from `$ROMAN_PHOT_OUTPUT_ROOT` first, then from a `config.ini`:
`--config FILE` (roman-phot, roman-color), else `~/config.ini`, else
`./config.ini`. Without either, or when the folder is not writable, outputs
go to the current folder. `~` and `$VARS` in the path are expanded.

```bash
export ROMAN_PHOT_OUTPUT_ROOT=/data/phot
```

or copy `config/config.ini.example`:

```ini
[paths]
output_root = /data/phot
```

`roman-phot` then writes `<output_root>/<PPPPP>/exposures/<exp_label>/...`.
`roman-zoo-align --nexus-dir` also defaults to `$ROMAN_PHOT_OUTPUT_ROOT`.

### Environment variables

**Access**

| Variable | What it means |
| --- | --- |
| `MAST_API_TOKEN` | Optional MAST token, for science data and the Engineering DB (public data work without one). Every tool looks for it after `--api-token`; then in `~/.mast_token` (`roman-mast --save-token` writes it), then `./mast_api_token.txt` (older setups) |
| `MAST_TOKEN_FILE` | Read the token from this file instead of `~/.mast_token` |
| `ROMAN_SUN_SOURCE` | `jpl`, `astropy` or `auto` (default): where `roman_attitude` gets the Sun for pitch/roll/yaw ([attitude.md](attitude.md)) |
| `ROMAN_ATTITUDE_BACKEND` | `builtin` (default) or `opup`: `roman_mast.compute_pitch_roll` through `roman_attitude` or roman-opup-tools (if installed) |
| `ROMAN_TEST_CACHE`, `ROMAN_TESTS_OFFLINE` | Tests: cache folder for the real-data (`network`) tests (default `~/.cache/roman-wfi-tools-tests`); `1` skips them |
| `AWS_PROFILE` | Not needed: public S3 data is read anonymously. Only s3fs/botocore read it |

**Where things go**

The tools keep their own files in `~/.roman-wfi-tools` (command log, digest,
zoo labels and model) and `~/.cache/roman-wfi-tools` (downloads that can be
rebuilt). If you only have the folders from before the rename
(`~/.roman-mast-tools`, `~/.cache/roman-mast-tools`), those stay in use until
you move them ([INSTALL.md](../../INSTALL.md#if-you-installed-it-as-roman-mast-tools)).

| Variable | What it means |
| --- | --- |
| `ROMAN_PHOT_OUTPUT_ROOT` | Output root for `roman-phot` (and `roman-color`, `roman-sky`, `roman-zoo-trainer`), `roman-zoo-align --nexus-dir`, `roman-l1-batch`, `roman-group-batch` and the `slurm/` scripts; wins over `config.ini` |
| `ROMAN_PHOT_ENV` | The `env.sh` every `slurm/` script sources ([slurm/env.sh.example](../../slurm/env.sh.example)) |
| `ROMAN_SCRATCH` | In `env.sh`: the SLURM group and L1 tasks set `TMPDIR` under it |
| `TMPDIR` | Scratch: memmap accumulators of stacks and mosaics, L1 ramps |
| `ROMAN_APCORR_CACHE_DIR` | STPSF aperture-correction grids (default `~/.cache/roman-wfi-tools/apcorr`); `roman-phot-batch warm-cache` fills it |
| `ROMAN_RBT_CACHE` | Downloaded Roman Background Tool sky files (default `~/.cache/roman-wfi-tools/rbt`) |
| `CRDS_PATH`, `CRDS_SERVER_URL` | CRDS reference files (zeropoints; every reference type for `roman-l1-batch`). Optional: every CLI (via `roman_cmdlog.logged`) and `roman_photometry` set `~/crds_cache` and `https://roman-crds.stsci.edu` when unset (`roman_env.py`); a value you set is kept |
| `STPSF_PATH` | STPSF data files (aperture corrections). Needed by `roman-phot` unless stpsf finds its data by itself; `roman-phot` checks the data version at start and stops with how to fix it |
| `ROMAN_TELEM_GROUPS` | Default groups file for `roman-telem GROUP ...` (before `./tlm_groups.yaml` and `config/tlm_groups.yaml`) |

**Command log** ([roman-cmdlog](calibration-and-ops.md#roman-cmdlog-what-was-run-and-what-it-wrote))

| Variable | What it means |
| --- | --- |
| `ROMAN_CMDLOG=0` | Turn the command log off |
| `ROMAN_CMDLOG_DIR` | Folder of `commands.jsonl` (default `~/.roman-wfi-tools`) |
| `ROMAN_CMDLOG_FOLDER_LOGS=0` | No `roman_commands.log` in output folders |
| `ROMAN_CMDLOG_MAX_FILES` | List files one by one up to this many (20) |
| `ROMAN_CMDLOG_IGNORE` | Extra folders that never count as outputs (`:`-separated) |
| `ROMAN_CMDLOG_SINK`, `ROMAN_CMDLOG_PARENT` | Set by the log itself for workers and child commands; don't set them |
| `ROMAN_PHOT_DIGEST` | [roman-phot digest](calibration-and-ops.md#roman-phot-digest-what-roman-phot-processed) file (default `$ROMAN_CMDLOG_DIR/roman_phot_digest.jsonl`); `0` = don't record |

**Optional data kept outside the repository**

| Variable | What it means |
| --- | --- |
| `ROMAN_ZOO_STORE` | `roman-zoo-trainer`'s label and model folder, whose `class_model.json` roman-phot uses by default (default `~/.roman-wfi-tools/zoo`) |
| `ROMAN_RBT_EFFAREA` | CRDS effective-area table for `roman-rbt` band averages (default `~/.roman-wfi-tools/wfi_effective_area_0090.npz`; a top-hat band without it) |
| `ROMAN_CROWDPHOT_PROJECT`, `ROMAN_JULIA` | Julia project with CrowdPhot.jl, and the `julia` launcher, for `roman-phot --crowdphot` (default: the ones `roman-crowdphot-install` set up; [crowdphot.md](crowdphot.md)) |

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

Notebooks: `LOLO_L2_DIR` (a local L2 folder instead of the public MAST
1024 files) and `LOLO_OUT` (`lolo_exploration.ipynb`),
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

Required since 1.0.0 (installed by `pip install -e .`):

| Package | For |
| --- | --- |
| `stpsf` (+ its data files, downloaded by hand) | STPSF aperture corrections in `roman-phot`, which stops at start without them (`--no-stpsf` to run anyway) |
| `crds` (comes with `romancal`) | Zeropoints. If the CRDS server can't be reached every SCA gets `zp_ab` = 27.5; `roman-catalog` warns about it |

Optional, used when present:

| Package | For |
| --- | --- |
| `pyarrow` | Parquet output |
| `tables` | HDF5 output in `roman-telem` |
| `openpyxl` | `src/extract_car_info.py` |
| `botocore` (comes with s3fs) | Route-table lookup in `roman-s3-check` |
| `tifffile` (`pip install -e .[zoom]`) | `roman-zoom --format tiff` |
| `py-spy`, `snakeviz` (`.[profile]`) | Profiling `roman-phot` |
| `roman_opup_tools` | Not needed: `roman_attitude` replaces it. `ROMAN_ATTITUDE_BACKEND=opup` uses it for a side-by-side check |
| `pysiaf` | Not needed: WFI_CEN's V2/V3 reference is built in; when installed, its SIAF value is used |
| `jdaviz` | `roman_fits.to_imviz` (Imviz) |

After pulling a version that adds a module, re-run `pip install -e .`:
editable installs don't pick up new modules by themselves.

---

## Other scripts in the repo

| File | What it is |
| --- | --- |
| `src/extract_car_info.py` | CAST spreadsheet → `car_summary.csv` ([telemetry](telemetry.md#car-activity-bands)) |
| `slurm/` | SLURM runners for roman-phot, groups, L1, ePSF library, and `run_tool.sbatch` for one run of any tool ([slurm/README.md](../../slurm/README.md)) |
| `config/tlm_groups.yaml`, `config/wfi_mce_srcs.yaml` | Telemetry groups files |
| `config/ACS_Attitude.txt` | Attitude-control mnemonic list, for `roman-telem --mnemonics-file` |
| `config/car_summary.csv` | Not shipped. If you make one with `extract_car_info.py` and put it here, `roman-telem` draws its CARs as bands by default |
| `config/config.ini.example` | Output-root config (above) |
| `examples/carina_1059_color.json` | Pixel Clarity colors of the Carina mosaic (README workflow 6) |
| `src/roman_crowdphot_jl/` | The Julia driver scripts for `roman-phot --crowdphot` and `juliapkg.json`, the pinned optional CrowdPhot.jl dependency ([crowdphot.md](crowdphot.md)) |
| `tests/` | Offline tests (`python -m pytest`), including the README workflows on synthetic L2 data ([DEVELOPMENT.md](../../DEVELOPMENT.md#testing)) |

`src/extract_car_info.py` is not installed as a command; run it with
`python src/extract_car_info.py --help`. It is recorded by the command log.

## Notebooks (`notebooks/`)

| Notebook | What it shows |
| --- | --- |
| `tutorial_1_pipeline_stages.ipynb` | The `roman-phot` pipeline step by step on one SCA |
| `tutorial_2_morphology_classification.ipynb` | How point and extended sources are told apart |
| `tutorial_parameter_tuning.ipynb` | How the classification parameters act |
| `photometry_trending.ipynb` | Repeatability and trends over epochs from roman-catalog detections (1043 ice monitor); the same as `roman-trend` |
| `lolo_exploration.ipynb` | Lamp-on/lamp-off non-linearity on one SCA and filter (`roman-lolo`) |
| `comm_streaming_example.ipynb` | Streaming from MAST in Python |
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
  folder of `*_cal.asdf` works with `--l2-dir`; `roman-view-sca
  --cache-dir` keeps a streamed SCA as `.npz`.
- **Exposure numbers.** On the command line they are file-name numbers
  inside a visit; in Python `res.select(n)` is the row number of the printed
  list.
- **Visit IDs in pandas.** `dtype={'visit_id': str}`, or the leading zero is
  lost.
- **Looking at pixels.** `roman-fits --to fits` writes FITS that open in
  any FITS viewer; `roman-color --gray`, `roman-view-sca --save-png` and the
  PNGs `roman-phot` writes need no display.
- **Telemetry volume.** EDB times are UTC and inclusive. A day of a 1 Hz
  mnemonic is 86 400 rows; use groups and short windows when exploring, and
  Parquet (`-o data.parquet`) for big tables.
- **CAR numbers are not in MAST.** Every commissioning program is titled
  `WFI_IMAGING`; map CAR → program from the CAR itself.

## FAQ

**Do I need a MAST token?** No. Roman data on MAST and the Engineering DB
telemetry are public, and every tool works anonymously. A token is used when
one is found, for data still in an exclusive-access period: save it once
with `roman-mast --save-token` (or set `MAST_API_TOKEN`); `roman-mast
--check-token` tests it.

**How do I work offline?** Download the files once (`roman-asdf`, see
[data-access.md](data-access.md)) and read them with `--l2-dir`, or give
`roman-phot --uri-file` a list of local paths. `roman-view-sca --cache-dir`
keeps one streamed SCA as `.npz`. The test suite (`python -m pytest`) runs
offline on synthetic L2 data.

**Can I run it headless?** Yes. `roman-view-sca --save-png`, `roman-fits
--to fits|png`, `roman-color --save-png`, and the PNGs `roman-phot`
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
