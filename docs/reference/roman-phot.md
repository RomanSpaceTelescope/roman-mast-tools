# `roman-phot`: photometry of every SCA in an exposure (and `roman-zodi`)

`roman-phot` streams the SCAs of one or more exposures from MAST, finds
sources, splits them into point sources, extended sources, bright
(saturated) stars and artifacts, measures fluxes, maps the background, and
writes catalogs, focal-plane mosaics and zoo pages. It is the first step of
every program-level tool (`roman-catalog`, `roman-ext-vet`,
`roman-zoo-force`, `roman-zoo-align`).

Walk-through on real data: [workflows/photometry.md](../workflows/photometry.md).
Many exposures on a cluster: [`slurm/README.md`](../../slurm/README.md)
(`roman-phot-batch`).

---

## Selecting exposures

Same search flags as `roman-mast` (see [data-access.md](data-access.md)),
then `--exposures` (file-name number inside the visit) and `--scas`:

```bash
roman-phot --visit-id '01062010010010*' --list                 # what would run
roman-phot --visit-id 0106201001001005001 --exposures 1        # one exposure, 18 SCAs
roman-phot --visit-id 0106201001001005001 --exposures 1,2 --scas 1,10   # quick test
roman-phot --program 1062 --observation 5 --filter F158        # all 8 F158 exposures
roman-phot --uri-file my_files.txt                             # S3 or local paths, one per line
```

Exposures run one after another; SCAs inside an exposure run in parallel.

## Where the outputs go

The output root is `[paths] output_root` from `--config FILE`, else
`~/config.ini`, else `./config.ini`, else the current folder
(see `config.ini.example`). Each exposure gets its own folder:

```
<output_root>/<PPPPP>/exposures/<exp_label>/        exp_label = {visit_id}_{NNNN}_{filter}
                                                     e.g. 0106201001001005001_0001_f158
```

Every file in it starts with `{exp_label}_`:

| File | When | What it holds |
| --- | --- | --- |
| `point_sources.csv` | always | Point sources: ePSF and aperture fluxes, `mag_ab`, shape, `ra`/`dec` |
| `extended_sources.csv` | always | Extended sources: Kron flux and `mag_ab`, shape, `ext_flag` |
| `bright_stars.csv` | always | Saturated stars, measured on their wings (ePSF) |
| `artifacts.csv` | always | Rows screened out as not real: bright-star rings/spikes, star fans, streaks, too-sharp hits (`psf_flag` says why) |
| `sources.csv` | always | Point + extended, columns they share |
| `summary.csv` | always | One row per SCA: counts, background, zodi, `zp_ab`, PSF FWHM, ePSF stats, screen counts |
| `metadata.csv` | always | Exposure metadata (pointing, times, zodi medians) |
| `timing.json` | unless `--no-timing` | Wall/CPU/memory per stage. Written last: it marks the exposure as done |
| `errors.json` | if an SCA failed | Which SCA, which stage, traceback |
| `sca{NN}_epsf.fits`, `epsf_mosaic.png` | unless `--no-epsf` | Effective PSF per SCA |
| `overlays/…_sca{NN}_overlay.png` | image mosaic on | Each SCA with its sources drawn |
| `zoo/…_extended_zoo_pNN.png`, `zoo_stamps.fits` | image mosaic on, unless `--no-zoo` | A stamp of every extended source, brightest first (400 per page); the stamps as FITS for `roman-zoo-align` |
| `mosaic_data.npz` | background mosaic on | The arrays behind the mosaics (`--remake-mosaics`) |
| `sca{NN}_gaia_dr3.ecsv` | `--gaia` | Gaia stars drawn on the overlays |
| `histograms.png`, `magnitudes.png` | unless `--no-hist` | Flux/SNR and magnitude histograms |
| `sca{NN}_{point,ext,artifact,bright_star}.csv` | `--per-sca` | Catalogs split by SCA |

With image and background mosaics on (the default) the exposure folder also
gets `image_mosaic.png`, `stamp_mosaic.png`, `source_mosaic.png`,
`bkg_mosaic_{fit,residual,full_fit,full_residual}.png`,
`bkg_stamp_{fit,residual}.png` and, unless `--no-zodi`,
`zodi_mosaic.png` and `bkg_over_zodi_mosaic.png`.

These PNGs are drawn in a process pool after the catalogs are written. If
those processes are killed for memory, the run still finishes and writes
`timing.json`, but the PNGs are missing. The log then says
`render task failed`, and `timing.json` lists them under `render_errors`.

Program-level folders hold **links** to these PNGs, so a whole program can be
flipped through in one place (a dangling link means that render failed):

```
<output_root>/<PPPPP>/image/{exp_label}_image_mosaic.png
<output_root>/<PPPPP>/image/postage-stamp/{exp_label}_stamp_mosaic.png
<output_root>/<PPPPP>/background/coarse/{exp_label}_bkg_mosaic_{fit,residual}.png
<output_root>/<PPPPP>/background/full_fit/…, full_residual/…
<output_root>/<PPPPP>/background/postage-stamp/stamp_{fit,residual}/…
<output_root>/<PPPPP>/background/zodi/{exp_label}_{zodi,bkg_over_zodi}_mosaic.png
```

`<PPPPP>` is the 5-digit program (`01062`). The program-level tools write
next to these, in `<PPPPP>/catalog/` and `<PPPPP>/analysis/`.

## What it does to each SCA

1. **Units and masks.** Data are converted to MJy/sr (`--DN` keeps DN/s).
   Only selected DQ bits are masked; saturated pixels are grown by
   `--sat-dilate` (8 px). Single hot pixels are masked (Fix A).
2. **Background.** An iterative, source-masked `Background2D` mesh.
3. **Detection.** Two segmentation passes, for point-like and for extended
   sources (`--det-sigma`, `--det-sigma-extended`), with deblending.
4. **Classification.** The PSF width is measured from the data (Fix D); the
   stars are found as the most concentrated population (Fix E, the "stellar
   locus"; on star-dominated fields this often doesn't form, and it falls
   back to Fix D). Fragments around bright stars become artifacts (Fix B).
   The extended class is then screened for things that are not galaxies:
   star pairs, star fans, streaks, coreless halo patches (Fix F).
5. **Point-source fluxes.** Aperture photometry (2.5 × FWHM, local sky in
   a 10–15 × FWHM annulus), corrected to total with STPSF aperture
   corrections when `stpsf` is installed. Then the per-SCA effective PSF
   (`roman_epsf`) is fitted to every point source and bright star. One
   factor per SCA (`psf_flux_scale`) keeps the aperture-corrected flux
   scale. Saturated cores are left out of the fit, so bright stars are
   measured on their wings.
6. **Extended fluxes.** Kron flux.
7. **Zeropoint.** `zp_ab` from the CRDS pixel-area map and photometry
   reference files. This needs the `crds` package, which `pip install -e .`
   does **not** install. Without it (or without a reachable CRDS server)
   every SCA gets `zp_ab` = 27.5, with only a Python warning.
   `roman-catalog` then warns that the fluxes are not calibrated. Check
   `zp_ab` in `summary.csv`.

### Columns worth knowing

- **Point sources and bright stars.** `flux_corrected`,
  `flux_corrected_err`, `mag_ab`, `mag_err` hold the ePSF flux on the
  aperture-corrected scale. The other flux columns:
  - `flux_aper*` and `mag_aper*`: the aperture values.
  - `flux_psf*`, `snr_psf`, `x_psf`, `y_psf`: the raw ePSF fit.
  - `psf_chi2r`: reduced χ² of the fit.
  - `psf_masked_frac`: share of the model flux on masked pixels.
  - `psf_box`: 7 or 25 px (25 when the core is saturated).
  - `flux_method`: `psf`, or `aper` if the fit failed.
  - `psf_fit_flag`: `extrapolated` when more than 90 % of the flux was
    masked (about 0.15 mag too faint on 1043 F158), `failed` when the fit
    failed.
- **Extended sources.** `ext_flag` marks extended rows kept but doubtful:

  | `ext_flag` | What it means |
  | --- | --- |
  | `edge` | Segment touches the detector edge |
  | `multi` | Two or more peaks, the brightest off-centre (likely a blend) |
  | `star_blend` | Blended with a star |
  | `masked` | Much of it under masked pixels |

  The zoo hides `edge` and `multi` unless `--zoo-all` is given.
- **Artifacts.** `psf_flag` gives the reason: `too_sharp` (narrower than
  the PSF: hot pixel or cosmic ray), `star_fan`, `streak`,
  `masked_border`, `no_core`, or a bright-star fragment (`bs_flag`).
- **Summary.** Background and zodi:
  - `bkg_level_mjysr`, `bkg_rms`: initial sky level and rms (MJy/sr).
  - `bkg_fit_median`, `bkg_fit_mean`: the fine background map (DN/s).
  - `bkg_fit_mjysr`: the same in MJy/sr.
  - `zodi_mjysr`, `bkg_over_zodi`: see below.

  Counts, PSF and calibration:
  - `n_point`, `n_extended`, `n_artifact`, `n_bright_stars`.
  - `fwhm_psf`, `n_psf_stars`.
  - `epsf_fwhm`, `epsf_ee50`, `epsf_ee80`.
  - `psf_flux_scale`, `zp_ab`.
  - `n_ext_screen_*`: how many rows each Fix F screen removed.

## Options

### Photometry

| Option | Default | What it means |
| --- | --- | --- |
| `--fwhm` | 1.5 px | Starting PSF FWHM (the real one is measured) |
| `--det-sigma` | 5 | Point-source detection threshold (σ) |
| `--det-sigma-extended` | 5 | Extended-source detection threshold (σ) |
| `--aper` | 2.5 | Aperture radius, × FWHM |
| `--annulus-inner`, `--annulus-outer` | 10, 15 | Sky annulus, × FWHM |
| `--snr-threshold` | 5 | Drop point sources below this SNR (0 = keep all) |
| `--max-ellipticity` | 0.3 | Point sources must be rounder than this |
| `--sat-dilate` | 8 px | Growth around saturated pixels |
| `--no-psf-phot` | | Aperture fluxes instead of the ePSF fit (bright stars then unreliable) |
| `--no-epsf` | | Skip the ePSF (≈3–5 s per SCA); implies aperture fluxes |
| `--no-stpsf`, `--no-pam` | | Skip STPSF aperture corrections / CRDS pixel-area map |
| `--DN` | | Keep DN/s |
| `--synth-err` | | Ignore the L2 `err` array and use √(data + rms²) |

### Classification switches

Each fix can be turned off to compare with older catalogs: `--no-hotpix-mask`
(A), `--no-bright-stars` (B), `--no-measure-fwhm` (D), `--no-stellar-locus`
(E), `--no-ext-screen` (F), or all of A–E with `--legacy-classify`.
`--conc-ext-nsigma` (3) and `--psf-ext-nsigma` (2) set how far from the
stellar locus counts as extended. `--legacy-phot` runs the original
DAOStarFinder + polynomial-sky pipeline (`photometry.py`): one catalog, no
point/extended split.

### Images and background

| Option | Default | What it means |
| --- | --- | --- |
| `--no-image-mosaic` | on | Image mosaic, stamp mosaic, overlays, zoo. **Also turns off `zoo_stamps.fits`**, which `roman-zoo-align` needs. |
| `--no-zoo`, `--zoo-max N`, `--zoo-all` | on, 10000 | Extended-source zoo pages |
| `--no-bkg-mosaic` | on | Background and source-density mosaics and `mosaic_data.npz` |
| `--bkg-method mesh\|poly`, `--bkg-poly N` | mesh, 3 | Background model for the mosaics |
| `--bkg-superpixel`, `--bkg-superpixel-full` | 512, 32 px | Mosaic binning |
| `--bkg-mask-sigma`, `--bkg-dilate` | 1.5 σ, 20 px | Source mask for the background maps |
| `--share-bkg` | | Reuse the photometry background for the maps (faster, not bit-identical) |
| `--bkg-only` | | Background maps only, no photometry |
| `--remake-mosaics FILE.npz` | | Redraw the mosaics from a saved `mosaic_data.npz` (zodi mosaics are not redrawn) |
| `--gaia`, `--gaia-g-limit`, `--gaia-cache-dir` | off, 21 | Gaia DR3 on the overlays. The cache folder must already exist. |
| `--no-zodi` | on | Zodiacal-light prediction |
| `--no-hist`, `--no-plot-all-sources` | | Skip histograms; limit overlays to the brightest sources |

### Running

| Option | Default | What it means |
| --- | --- | --- |
| `--workers N` | CPUs, max 18 | SCA worker processes. Under SLURM also capped by `--mem-per-worker` (3 GB). |
| `--prefetch`, `--stream-threads` | | Stream everything first, then process (old flow) |
| `--deblend-nlevels`, `--deblend-max-area` | 32, 100000 | Deblending cost vs. quality |
| `--profile DIR` | | cProfile per SCA and main process |
| `--per-sca` | | Per-SCA CSVs as well |
| `--config FILE` | | Output root (see above) |

**Time and memory.** On 1062 F158 one SCA took about 65 s in a worker (15 s
of it streaming), with a peak of 1.7 GB; plan for 2–3 GB per worker, plus the
render pool that draws the PNGs afterwards. On a 7–8 GB machine use `--workers 2`. A worker killed for memory
breaks the pool: `roman-phot` rebuilds it (up to 3 times per run) and runs
that exposure once more. The failed attempt stays in `errors.json` even when
the retry worked, so check that the catalogs have every SCA
(`summary.csv`). Render tasks that die leave PNGs missing but catalogs
intact.

---

## Predicted zodiacal light (`roman-zodi`)

`roman-phot` predicts the zodiacal light each exposure should see with
[zodipy](https://github.com/Cosmoglobe/zodipy) (the DIRBE model of Kelsall
et al. 1998, observer at Sun–Earth L2). It does this at the centre of
every background superpixel, from each SCA's WCS and the start time, and
averages over the filter band.

- `summary.csv`: `zodi_mjysr`, `bkg_fit_mjysr` (measured) and
  `bkg_over_zodi` per SCA.
- `metadata.csv`: focal-plane medians `zodi_exp_mjysr`, `bkg_over_zodi_exp`,
  plus `zodi_filter`, `zodi_model`, `zodi_extrap_frac`.
- `background/zodi/` mosaics, and `zodi_NN` maps in `mosaic_data.npz`.

`bkg_over_zodi ≈ 1` means the zodiacal light explains the sky. Above 1 means
extra light: stray light, or telescope thermal emission in F184/F213, which
zodipy does not model. On 1062 F158 (2026-09-29) the prediction was
0.103 MJy/sr and the ratio 1.7–1.9.

The DIRBE model starts at 1.25 µm. For F062, F087, F106 and the blue parts of
F129/F146 the 1.25 µm value is scaled by the solar colour;
`zodi_extrap_frac` is the fraction of the band this covers. Treat those
filters as less certain.

```bash
roman-zodi --ra 58.62 --dec -49.36 --time 2026-09-29T04:13:10      # every filter
roman-zodi --filter F158 --csv pointings.csv                        # columns ra, dec, time
```

---

## Sharing and browsing outputs

Outputs synced to the Roman Research Nexus S3 bucket
(`s3://smdc-rom-com-ops/rrn-ops/<user>/`) can be searched and previewed with
[`notebooks/phot_products/explore_phot_products.ipynb`](../../notebooks/phot_products/README.md).
