# How the code fits together, other scripts, tips

## Modules

**Data access**

```
roman_mast.py        MAST login, search (list_data → DataResults of Exposure), visit-ID
                     parsing, streaming (astroquery MastMissions.read_product)
roman_fits.py        stream_materialized (parallel, arrays read at once), FITS/DS9 output,
                     SIP WCS, L4 catalog overlays, same-SCA stacking
roman_metadata.py    meta tree → CSV
roman_view_sca.py    single-SCA viewer (DS9 / matplotlib), MAST, S3 or local file
```

**Photometry**

```
roman_phot.py        roman-phot: per-exposure driver, worker pool, mosaics, outputs
roman_photometry.py  the pipeline per SCA: DQ masks, Background2D, segmentation,
                     aperture photometry, STPSF aperture corrections, CRDS PAM/zeropoint
roman_pointext_demo.py  point/extended classification (Fixes A–F) and its tunables;
                     also runs as a demo: python roman_pointext_demo.py [file.asdf]
roman_epsf.py        effective PSF per SCA and the ePSF fit of every star
roman_zodi.py        zodipy wrapper (roman-zodi)
photometry.py        the original DAOStarFinder pipeline (--legacy-phot, roman-view-sca --phot)
roman_phot_batch.py  roman-phot-batch (SLURM), with slurm/
```

**Program level**

```
roman_catalog.py     roman-catalog
roman_ext_vet.py     roman-ext-vet
roman_zoo_force.py   roman-zoo-force
roman_zoo_stamps.py  zoo-stamp FITS writer/reader (shared by roman-phot, zoo-force, zoo-align)
roman_zoo_align.py   roman-zoo-align
roman_color.py       roman-color
```

**Telemetry**

```
roman_telem.py       roman-telem: EDB query (MASTEngDBQuery), groups YAML, derived mnemonics, CLI
roman_telem_plot.py  trend plots
roman_telem_cars.py  CAR bands
roman_telem_mast.py  --program-spans (exposure windows from the science MAST)
roman_telem_ice.py   --ice-monitor
extract_car_info.py  CAST spreadsheet → car_summary.csv
```

### Streaming

1. `list_data(...)` searches MAST and groups the rows into `Exposure`
   objects, one per (visit ID, exposure number). It builds file names from
   `fileSetName` without listing products; `--enumerate-products` asks MAST
   instead.
2. Each SCA file is opened with `MastMissions.read_product`, which reads the
   ASDF from S3 through a **pre-signed URL that expires after about 60 s**.
   `stream_materialized` reads the arrays (`data`, `dq`, `err`) right away,
   in a thread pool, so nothing touches the URL later.
3. `roman_datamodels` gives an `ImageModel` with `data` in DN/s and the gwcs
   in `meta.wcs`. The tools convert to MJy/sr with
   `meta.photometry.conversion_megajanskys`.
4. For FITS/DS9 the gwcs is fitted with a SIP polynomial (degree 4).

`MastMissions.read_product` exists only in the astroquery fork pinned in
`pyproject.toml`. With stock astroquery every SCA fails with
`'MastMissionsClass' object has no attribute 'read_product'`.

### Focal-plane layout

The 18 SCAs are drawn in the WFI layout (`roman_phot._WFI_SCA_LAYOUT`), with
no rotation per SCA (`roman_view_sca._SCA_ROTATION` is all zero). All
mosaics (roman-phot, roman-color, ext-vet detector plots) use the same layout.

---

## Dependencies

Installed by `pip install -e .` (see [INSTALL.md](../../INSTALL.md)):

- **Roman:** `roman_datamodels`, `rad`, `romancal` (not imported by the
  code; it pulls in galsim, which has no Windows build), and the
  **astroquery fork** with `read_product`.
- **Science:** `numpy`, `astropy`, `photutils`, `scipy`, `reproject`,
  `zodipy`, `matplotlib`, `pandas`, `pyyaml`.
- **I/O:** `fsspec[s3]`, `s3fs`, `requests`, `tqdm`.

Optional, used when present:

| Package | For |
| --- | --- |
| `stpsf` (+ its data files) | STPSF aperture corrections in `roman-phot` (else 1.0, with a warning) |
| `crds` (+ `CRDS_PATH`, `CRDS_SERVER_URL`) | Pixel-area map and zeropoint. **Without it every SCA gets `zp_ab` = 27.5** and fluxes are not calibrated; `roman-catalog` warns about it. Not installed by `pip install -e .` |
| `pyds9` + DS9 | Every DS9 display |
| `pyarrow` | L4 catalog overlays (`roman-fits --to ds9`), Parquet output |
| `tables` | HDF5 output in `roman-telem` |
| `openpyxl` | `extract_car_info.py` |
| `roman_opup_tools` | Sun pitch/roll (`roman-mast --pitch-roll`, mosaic titles) |
| `jdaviz` | `notebooks/imviz.ipynb` |

---

## Other scripts in the repo

| File | What it is |
| --- | --- |
| `aggregate_summaries.py`, `plot_filter_summary.py` | Combine many `*_summary.csv` into per-filter tables and a QA dashboard |
| `plot_wfi_background.py`, `plot_prism_bkg_vs_pitch.py` | Background vs pitch/roll across programs (1020, 1022, 1043) |
| `plot_sources_vs_gaia.py` | Sky plot of `roman-phot` sources vs Gaia DR3 and the MAST L4 catalog |
| `roman_hist.py` | Old histogram script for the legacy `aperture_sum_0` column; `roman-phot` makes its own histograms |
| `cache_sca.py`, `download_all_scas.sh` | Download simulated tutorial SCAs (public S3, no token) for offline work |
| `roman_phot_script.sh` | A one-node SLURM wrapper for `roman-phot "$@"` (use `slurm/` for arrays) |
| `explore/` | Sandboxes for the MAST `segm`/`cat_sca`/`wcs` products |
| `00340_f062_exp1.txt`, `tutorial_*uris*.txt`, `single_sca.txt` | URI lists of **simulated** pre-launch data (program 340, tutorial set) for `roman-phot --uri-file` |
| `telemfiles/ACS_Attitude.txt` | Attitude-control mnemonic list, for `roman-telem --mnemonics-file` |
| `plans/s3_streaming.md` | Design note on S3 streaming |

## Notebooks (`notebooks/`)

| Notebook | What it shows |
| --- | --- |
| `tutorial_1_pipeline_stages.ipynb`, `tutorial_2_morphology_classification.ipynb`, `tutorial_parameter_tuning.ipynb` | The `roman-phot` pipeline step by step on one SCA, and how the classification parameters act |
| `star_galaxy_separation.ipynb`, `bright_stars_extended_sources.ipynb`, `optimize_pointext_params.ipynb` | How the point/extended split and bright-star handling were worked out |
| `epsf_reconstruction.ipynb` | The ePSF and the PSF photometry |
| `catalog_repeatability_transients.ipynb` | Repeatability between exposures, transient candidates |
| `comm_streaming_example.ipynb` | Streaming from MAST in Python (`comm_streaming_example_int.ipynb` is the pre-launch I&T-server copy) |
| `acs_attitude.ipynb` | Attitude-control telemetry |
| `imviz.ipynb` | Viewing SCAs in jdaviz Imviz |
| `phot_proto.ipynb`, `mast_scratch.ipynb` | Scratch |
| `phot_products/` | Browse `roman-phot` outputs on the Roman Research Nexus ([README](../../notebooks/phot_products/README.md)) |

`nb_common.py` holds helpers shared by the notebooks.

---

## Tips and gotchas

- **The 60 s URL.** Arrays from `res.stream()` must be read within about a
  minute. Use `stream_materialized`, as every tool does.
- **Memory.** One SCA is 4088 × 4088 float32 (67 MB) per array; a
  materialized SCA with `data`, `dq` and `err` is ~200 MB, a full exposure
  ~3.6 GB. `roman-phot` workers peak at 2–3 GB each. On a 7–8 GB machine:
  `roman-phot --workers 2`, no RGB `--mosaic`.
- **Exposure numbers.** On the command line they are file-name numbers
  inside a visit; in Python `res.select(n)` is the row number of the printed
  list.
- **Visit IDs in pandas.** `dtype={'visit_id': str}`, or the leading zero is
  lost.
- **DS9.** Start DS9 first (`ds9 &`). `roman-fits` picks one with
  `--ds9-target`, `roman-view-sca` with `--ds9`. On a headless machine use
  `--to fits`, `roman-color --gray`, or the PNGs `roman-phot` writes.
- **Catalog overlays.** Not every SCA has an L4 catalog on MAST; those draw
  nothing.
- **Telemetry volume.** EDB times are UTC and inclusive. A day of a 1 Hz
  mnemonic is 86 400 rows; use groups and short windows when exploring.
- **CAR numbers are not in MAST.** Every commissioning program is titled
  `WFI_IMAGING`; map CAR → program from the CAR itself.
- **mastint.** `mastint.stsci.edu` (the pre-launch I&T server) is internal
  to STScI and just times out from outside. A hang there means wrong
  server, not a bad token. See [MAST_INT_WORKAROUND.md](../../MAST_INT_WORKAROUND.md).
