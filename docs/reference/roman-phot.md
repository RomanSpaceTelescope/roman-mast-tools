# `roman-phot`: photometry of every SCA in an exposure (and `roman-zodi`, `roman-rbt`)

`roman-phot` reads the SCAs of one or more exposures (from MAST, local L2
files, a URI list or a stack), finds sources, splits them into point
sources, extended sources, bright (saturated) stars and artifacts, measures
fluxes, maps the background, compares it with two sky models, and writes
catalogs, focal-plane mosaics and zoo pages. It is the first step of every
program-level tool (`roman-catalog`, `roman-catalog-plots`, `roman-trend`,
`roman-ext-vet`, `roman-zoo-force`, `roman-zoo-align`; see
[program-tools.md](program-tools.md)).

Walk-through on real data: [workflows/photometry.md](../workflows/photometry.md).
ePSF library (`--epsf-lib`, `roman-epsf-lib`): [epsf-library.md](epsf-library.md).
Many exposures on a cluster: [`roman-phot-batch`](program-tools.md#roman-phot-batch-many-exposures-on-slurm)
and [`slurm/README.md`](../../slurm/README.md).

---

## Choosing the input

There are five ways to say what to measure. Give one of them.

| Input | What it means |
| --- | --- |
| MAST search flags | Same flags as `roman-mast` (`--program`, `--visit-id`, `--filter`, ...; see [data-access.md](data-access.md)), then `--exposures` and `--scas`. Each SCA is streamed from MAST inside its worker. `--list` prints what would run. |
| `--l2-dir PATH` | Local L2 `*_cal.asdf` files instead of MAST: a folder (searched recursively), a `cal_files.txt` list, or one file; repeatable. The search flags above still pick among them, and no MAST login is needed. Made for `roman-l1-batch` output (`<root>/<program>/l2`). |
| `--uri-file PATH` | A text file with one S3 or local path per line (`#` comments OK). The files must keep the MAST names (`r<visit_id>_<NNNN>_wfiNN_<filter>_cal.asdf`). All lines are treated as one exposure, and there is no pointing metadata. For local files prefer `--l2-dir`. |
| `--stack-dir PATH` | A folder of `sca_NN.fits` written by `roman-fits --stack` ([stacks-and-mosaics.md](stacks-and-mosaics.md)). Measured as if it were one exposure. Reprojected stacks carry ERR and DQ, which are used; same-SCA stacks have neither, so the error is made up from the image and no pixel is flagged. |
| `--mosaic-dir PATH` | A `roman-mosaic` folder (or its `tiles/`). Each full-res tile is measured like an SCA (see [Mosaic tiles](#mosaic-tiles)). |

```bash
roman-phot --visit-id '01062010010010*' --list                 # what would run
roman-phot --visit-id 0106201001001005001 --exposures 1        # one exposure, 18 SCAs
roman-phot --visit-id 0106201001001005001 --exposures 1,2 --scas 1,10 --workers 2   # quick test
roman-phot --program 1062 --observation 5 --filter F158        # all 8 F158 exposures
roman-phot --l2-dir $ROMAN_PHOT_OUTPUT_ROOT/01024/l2 --filter F158 --exposure 1   # local L2, no MAST
roman-phot --uri-file my_files.txt                             # S3 or local paths, one per line
roman-phot --stack-dir stacks/0106201001001005001_f158         # a roman-fits --stack folder
roman-phot --mosaic-dir 01084/mosaics/filter_F158_n91           # a roman-mosaic folder
roman-phot --remake-mosaics <exp_folder>/<exp_label>_mosaic_data.npz   # redraw background mosaics only
```

`--exposures` is the 4-digit file-name number inside the visit (`1`, `1-4`,
`1,3`, `all`); it is ignored with `--uri-file`. `--scas` works in every
mode. Exposures run one after another; the SCAs of an exposure run in
parallel.

On 1043 (2026-10-06), reading two SCAs of one exposure from local L2 files
gave catalogs identical to the MAST run (3589 sources) in 85 s instead of
115 s.

## Where the outputs go

The output root is `$ROMAN_PHOT_OUTPUT_ROOT`, else `[paths] output_root`
from `--config FILE`, else `~/config.ini`, else `./config.ini`, else the
current folder (see `config/config.ini.example`). `roman-color`,
`roman-sky` and `roman-zoo-trainer` find it the same way. Each exposure
gets its own folder:

```
<output_root>/<PPPPP>/exposures/<exp_label>/        exp_label = {visit_id}_{NNNN}_{filter}
                                                     e.g. 0106201001001005001_0001_f158
```

With `--stack-dir`, `exp_label` is the stack folder name plus the filter,
and `<PPPPP>` comes from the visit ID in the stack header.

With `--mosaic-dir`, the folder is `<PPPPP>/mosaic_phot/<MOSLABEL>/`
(e.g. `01084/mosaic_phot/filter_F158_n91/`), kept out of `exposures/` so
`roman-catalog` and the other program tools don't read the mosaic as one
more exposure.

### Mosaic tiles

`--mosaic-dir` reads the full-res tiles (`*_xNNyNN.fits`: SCI in MJy/sr,
ERR, NEXP) of a `roman-mosaic` folder. One worker per tile:

- Each tile is padded with `--mosaic-pad` px (default 128) from its
  neighbours, so a source on a tile edge is detected and measured whole. A
  source belongs to the tile its centre is in, so there are no duplicates
  across tiles.
- Pixels with NEXP = 0 (gaps, outside the mosaic) are masked. There is no
  other DQ: anything that got into the mosaic (hot pixels, persistence) is
  measured.
- The zeropoint comes from the pixel area in the WCS:
  `zp = −2.5 log10(1e6 Ω) + 8.90` for MJy/sr pixels. CRDS is not used.
- The aperture correction is one value per tile: STPSF's value at the centre
  of `WFI10`, which stands in for the missing detector. The ePSF is built
  from each tile's own stars, as for an SCA.
- Tiles are numbered 1…N in name order. That number goes in the `sca`
  column and the `sca{NN}` file names. Extra columns: `tile` (`x01y03`),
  `x_mosaic`/`y_mosaic` (0-based mosaic grid pixel) and `nexp` (exposures
  at the source).
- No image or background mosaics, zodi or rbt, since these assume the 18 SCAs
  of one exposure. `--crowdphot` and `--epsf-lib-add` are refused.
  `--mosaic-tiles x01y03,x01y04` (or tile numbers) runs a subset.

On 1084 F158 (`filter_F158_n91`, 91 exposures), two tiles took 200 s with
2 workers and ≤ 2.8 GB per worker. They gave 8100 and 9100 point
sources, with no pair closer than 0.2″ across the shared edge.
Roman − Gaia RP at G − RP = 0.8 was +0.08 mag (single exposures of the same
area: +0.13).

Every file in the folder starts with `{exp_label}_`:

| File | When | What it holds |
| --- | --- | --- |
| `point_sources.csv` | always | Point sources: ePSF and aperture fluxes, `mag_ab`, shape, `ra`/`dec` |
| `extended_sources.csv` | always | Extended sources: Kron flux and `mag_ab`, shape, `ext_flag` |
| `bright_stars.csv` | always | Saturated stars, measured on their wings (ePSF) |
| `artifacts.csv` | always | Rows screened out as not real (`psf_flag` / `bs_flag` say why) |
| `sources.csv` | always | Point + extended, the columns they share |
| `summary.csv` | always | One row per SCA: counts, background, sky models, `zp_ab`, PSF width, ePSF stats, 5σ depth, screen counts, guiding NEA (`nea_*_mas`, same on every row) |
| `metadata.csv` | always | Exposure: V1 pointing, ecliptic and galactic coordinates, start/end time, pitch/roll/yaw (`roman_attitude`), guiding NEA, focal-plane sky-model medians |
| `nea.csv`, `nea.png` | MAST/`--l2-dir` input, unless `--no-nea` | Fine-guidance attitude error (ε, δ, ζ in mas) during the exposure and its noise-equivalent angle ([telemetry.md](telemetry.md#guiding-noise-equivalent-angle-nea-roman-phot-and-roman-nea)) |
| `l4.csv`, `l4/r…_cat.parquet` | MAST/`--l2-dir` input, unless `--no-l4` | MAST's own (L4) source catalog of each SCA file, as MAST gives it (`l4/`) and as one CSV with the roman-phot row each L4 source matched ([below](#masts-own-catalogs-next-to-roman-phots-l4)) |
| `psf_fit.csv` | when the PSF fit ran | How well the ePSF fits this exposure's stars, per SCA zone ([epsf-library.md](epsf-library.md#fit-quality-in-every-run)) |
| `timing.json` | unless `--no-timing` | Wall time, CPU and peak memory per stage, per SCA and for the exposure; `render_errors`. Written last: it marks the exposure as done |
| `errors.json` | if an SCA or stage failed | Which SCA, which stage, the error |
| `digest.json` | always (unless `ROMAN_PHOT_DIGEST=0`) | This exposure's line in the [roman-phot digest](calibration-and-ops.md#roman-phot-digest-what-roman-phot-processed): status, SCAs done/failed, source counts, who/where/when |
| `sca{NN}_epsf.fits`, `epsf_mosaic.png` | unless `--no-epsf` | Effective PSF per SCA |
| `overlays/…_sca{NN}_overlay.png` | image mosaic on | Each SCA at full resolution with its sources drawn |
| `zoo/…_extended_zoo_pNN.png` | image mosaic on, unless `--no-zoo` | A stamp of every extended source, brightest first, 400 per page |
| `zoo/…_zoo.html` | with the zoo PNGs, unless `--no-zoo-html` | The same zoo as one web page where each stamp can be marked galaxy / star / artifact, plus what the screens took out and the borderline point sources ([labelling](#telling-roman-phot-what-is-a-galaxy-zoo-labels)) |
| `zoo_stamps.fits` | `--zoo-stamps-fits` | The zoo stamps as FITS (~300 MB per exposure), for `roman-zoo-align` without re-streaming |
| `mosaic_data.npz` | background mosaic on | The arrays behind the mosaics: `bkg_fit_NN`, `bkg_res_NN`, `bkg_full_fit_NN`, `bkg_full_res_NN`, `zodi_NN`, `rbt_NN` |
| `sca{NN}_gaia_dr3.ecsv` | `--gaia` | Gaia stars drawn on the overlays (in `--gaia-cache-dir` if given) |
| `histograms.png`, `magnitudes.png` | unless `--no-hist` | Point-source flux/SNR histograms; `mag_ab` of all stars with bright stars highlighted |
| `sca{NN}_{point,ext,artifact,bright_star}.csv` | `--per-sca` | Catalogs split by SCA |

With image and background mosaics on (the default) the folder also gets
`image_mosaic.png`, `stamp_mosaic.png`, `source_mosaic.png`,
`bkg_mosaic_{fit,residual,full_fit,full_residual}.png`,
`bkg_stamp_{fit,residual}.png`, and the sky-model maps
`zodi_mosaic.png`, `bkg_over_zodi_mosaic.png` (unless `--no-zodi`) and
`rbt_mosaic.png`, `bkg_over_rbt_mosaic.png` (unless `--no-rbt`). The
background mosaics are in DN/s; a corner note quotes both sky models in
MJy/sr and DN/s.

These PNGs are drawn by the same worker processes after the catalogs are
written, while the next exposure's SCAs start. If a drawing process is
killed for memory, the run still finishes and writes `timing.json`, but the
PNGs are missing. The log then says `render task failed`, and `timing.json`
lists them under `render_errors`.

Program-level folders hold **links** to these PNGs, so a whole program can be
flipped through in one place (a dangling link means that render failed):

```
<output_root>/<PPPPP>/image/{exp_label}_image_mosaic.png
<output_root>/<PPPPP>/image/postage-stamp/{exp_label}_stamp_mosaic.png
<output_root>/<PPPPP>/background/coarse/{exp_label}_bkg_mosaic_{fit,residual}.png
<output_root>/<PPPPP>/background/full_fit/…, full_residual/…
<output_root>/<PPPPP>/background/postage-stamp/stamp_{fit,residual}/…
<output_root>/<PPPPP>/background/zodi/{exp_label}_{zodi,bkg_over_zodi,rbt,bkg_over_rbt}_mosaic.png
```

`<PPPPP>` is the 5-digit program (`01062`). The program-level tools write
next to these, in `<PPPPP>/catalog/` and `<PPPPP>/analysis/`.

`--remake-mosaics FILE.npz` redraws the background and source-density
mosaics from a saved `mosaic_data.npz` without redoing the photometry. It
does not redraw the zodi or rbt maps.

## What it does to each SCA

1. **Units and masks.** Data are converted to MJy/sr (`--DN` keeps DN/s).
   Only selected DQ bits are masked; saturated pixels are grown by
   `--sat-dilate` (8 px). Single hot pixels are masked (Fix A).
2. **Background.** An iterative, source-masked `Background2D` mesh. In
   crowded fields a finer local background is added (Fix H, below).
3. **Detection.** Two segmentation passes, for point-like and for extended
   sources (`--det-sigma`, `--det-sigma-extended`), with deblending. With
   `--epsf-lib` the point pass is smoothed with the library ePSF instead of
   the `--fwhm` Gaussian.
4. **Classification.** The PSF width is measured from the data (Fix D); the
   stars are found as the most concentrated population (Fix E, the "stellar
   locus"; on star-dominated fields this often doesn't form, and it falls
   back to Fix D). Fragments around bright stars become artifacts (Fix B).
   The extended class is then screened for things that are not galaxies:
   star pairs, star fans, streaks, coreless halo patches (Fix F), and
   pieces on a bright star's diffraction spike or of a galaxy that already
   has its own row (Fix G).
5. **Point-source and bright-star fluxes.** Aperture photometry first, then
   the ePSF fit (below).
6. **Extended fluxes.** Kron flux.
7. **Zeropoint.** In MJy/sr (the default), `zp_ab` = −2.5 log10(10⁶ Ω) + 8.90
   with Ω the file's nominal pixel area (≈ 25.28–25.35). Before 2026-10-21 it
   was the CRDS `photmjsr` (DN/s) zeropoint applied to MJy/sr data (27.5
   without `crds`), so per-exposure magnitudes were off by
   −2.5 log10(`photmjsr`): too faint by 0.2–1.0 mag in most filters and
   1.5–1.9 in F146, and within ±0.2 mag in F184/F213, per SCA (mosaic
   catalogs were not affected). Fix older outputs in place with
   [`roman-phot-rezp`](#fixing-older-outputs-roman-phot-rezp), no re-streaming. With `--DN`,
   `zp_ab` comes from the CRDS photometry reference file. `crds` comes
   with `romancal`, and every tool uses `CRDS_SERVER_URL=https://roman-crds.stsci.edu`
   and `CRDS_PATH=~/crds_cache` unless you set them (`roman_env`). If the
   CRDS server can't be reached, every SCA gets `zp_ab` = 27.5. Only a
   Python warning says so, and `--quiet` hides even that. `roman-catalog`
   then warns that the fluxes are not calibrated. Check `zp_ab` in
   `summary.csv`.
8. **Pixel-area map (point sources, on by default since 1.0.0).** The
   zeropoint uses the SCA's nominal pixel area, but the area changes over
   an SCA (0.977–1.019 of nominal on 1043 and 1084, mostly along y). Every
   point-source and bright-star flux is multiplied by `pam` = Ω(x, y) / Ω,
   with Ω(x, y) the area of the pixel under the star from the exposure's
   SIP WCS, and its magnitudes move by −2.5 log10(`pam`), as MAST's L4
   catalogs do. `pam` is written as a column. On 1043 EP6 P1 this took the
   spread of L4 − roman-phot between 1024-px cells of one SCA from 5–11 to
   1–3 mmag in all 8 filters (issue #243; [photometry.md](../workflows/photometry.md#the-pam-column-point-sources-on-the-pixel-area-map)).
   Not applied to extended sources or to `--mosaic-dir` tiles. `--no-pam`
   turns it off (the behaviour before 1.0.0, when `--no-pam` did nothing).

   **WFI flux-scale correction (`--zp-correction ECSV`, off by default; issue #213).**
   The CRDS calibration reads 0.05–0.3 mag faint, differently per filter
   and SCA: the CRDS flats are not normalised to 1 per SCA (medians
   0.88–1.22) while photom already carries the per-SCA level, and photom is
   built on the end-of-life throughput. With `--zp-correction ECSV` (a table
   you supply: `filter`, `sca`, `dmag` columns, one row per filter × SCA; none
   ships with the tools) roman-phot adds its `dmag` to the zeropoint above, in
   MJy/sr and with `--DN`, so every magnitude and the depths follow; the
   fluxes in the CSVs don't change. `summary.csv` records what was applied
   per SCA: `zp_correction_dmag` (0 = none) and `zp_correction_table` (the
   file name). Against 6 CALSPEC standards it takes the per-SCA rms from
   71–85 to 22–42 mmag and the per-filter Roman/CALSPEC level from
   1.07–1.16 to 0.95–1.08 (the table's header lists what it does not
   correct). CrowdPhot
   SCAs get it too. It is **not** applied to `--mosaic-dir` tiles (a tile
   mixes SCAs: the correction belongs in the images, × k per input SCA,
   before mosaicking), to GRISM/PRISM, or to SCAs on the 27.5 fallback.
   The image mosaics (`*_image_mosaic.png`, stamp and per-SCA overlay
   images) and the background products (`bkg_*` maps, summary `bkg_level_mjysr`,
   `bkg_rms`, `bkg_fit_*`, the zodi/rbt ratios, `*_mosaic_data.npz`) are
   multiplied by the same flux factor k = 10^(−0.4·dmag), so the sky levels
   and the focal-plane brightness agree with the corrected magnitudes (the
   photometry itself is not scaled twice: its `zp_ab` already has dmag).
   Without a table roman-phot gives the CRDS calibration (`--no-zp-correction`
   is a no-op kept for old command lines). Outputs made
   before this change keep uncorrected images and sky levels. Older outputs, and outputs made with an older
   table: [`roman-zp-correct`](#wfi-zp-correction-on-finished-outputs-roman-zp-correct).
   **Not applied to L2s from romancal ≥ 1.2.0 with CRDS context ≥ `roman_0102`**,
   even when a table is given (MAST's reprocessing from 2026-11-30, fixed
   flats/photom), decided per SCA from
   the L2's `meta.calibration_software_version` and `meta.ref_file.crds.context`;
   both are written to the summary (`calibration_software_version`, `crds_context`).
8. **Depth.** The 5σ point-source depth on empty sky, in aperture and in
   ePSF photometry (below; `--no-depth` skips it).
9. **Background maps and sky models** (unless `--no-bkg-mosaic`): a fine
   source-masked background map per SCA, compared with zodipy and rbt
   predictions on the same grid (sections below).

**Grism and prism exposures** get no photometry: only the background maps
and the sky-model comparison run.

### Point-source and bright-star fluxes

Point sources are first measured with an aperture of 2.5 × FWHM and a local
sky in a 10–15 × FWHM annulus, corrected to total with STPSF aperture
corrections from STPSF. roman-phot needs `stpsf` and its data files of
the version it asks for, and stops at start when they are missing
([INSTALL.md](../../INSTALL.md#for-roman-phot-stpsf-data-and-crds-required));
`--no-stpsf` runs without them on purpose (correction 1.0).

Then point sources and bright stars are measured the same way: the per-SCA
effective PSF (`roman_epsf`, built from that exposure's stellar-locus stars,
or the [ePSF library](epsf-library.md)) is fitted to each star, flux and
position, in a 7x7 px box. Only DQ-saturated pixels (grown by 1 px) and bad
pixels are left out of the fit. When a star's core is saturated, the fit
moves to the 25x25 px ePSF stamp with a free local sky, so the unsaturated
wings measure the flux. One factor per SCA (`psf_flux_scale` in the summary:
median aperture-corrected / ePSF flux over clean stars with SNR ≥ 50) keeps
the aperture-corrected flux scale and zeropoint. With fewer than 10 such
stars the aperture fluxes are kept.

Why: aperture photometry can't measure bright stars. The 8 px saturation
mask covers the whole 3.75 px aperture, and the sky annulus sits in the
star's own halo, so bright-star magnitudes were NaN or too faint, and the
magnitude histogram broke where the bright-star table took over.

Without an ePSF (`--no-epsf`, or too few stars) or with `--no-psf-phot`,
the aperture fluxes are kept.

### The uniform-weight ramp fit (data + dumo)

Every L2 file has a `dumo` array next to `data`: the slope fitted with
uniform weights over all resultants, minus the optimally weighted slope in
`data` ("difference uniform minus optimal", romancal's ramp_fit step). So
`data + dumo` is the uniform-weight slope. roman-phot measures point sources
and bright stars on it a second time, so each star has four fluxes:

| | aperture | ePSF |
| --- | --- | --- |
| `data` (optimal weights) | `mag_aper` | `mag_psf` |
| `data + dumo` (uniform weights) | `mag_aper_dumo` | `mag_psf_dumo` |

Everything except the image stays the same: detection, classification,
background model and ePSF come from `data`. The aperture, sky annulus and
aperture correction are the same. The ePSF fit is the same fit (same
starting position and box), with the same `psf_flux_scale`. So any
difference between the two comes from the ramp fit alone: with `dumo` set
to zero, both reproduce the `data` fluxes bit for bit.

**Cosmic rays.** romancal fits the uniform slope ignoring every resultant
flag:

- **Jumps stay in.** Where the optimal fit split a ramp at a cosmic ray
  (DQ `JUMP_DET`), `data + dumo` still has the cosmic ray in it.
- **Saturated resultants are used.** A ramp that saturates part-way reads
  low. The pixel's `SATURATED` flag is only set when every resultant
  saturated, so nothing marks these.

Off `JUMP_DET` pixels the two fits agree to a few hundredths of `err`.
But `JUMP_DET` also flags most bright-star cores, where the jump is often
not real, so masking all of them would erase the stars. `--dumo-jumps`
sets what happens on `JUMP_DET` pixels:

| `--dumo-jumps` | What it means |
| --- | --- |
| `clip` (default) | Keep `data + dumo` unless \|dumo\| > N × √(`err`² + (F × signal)²), with N = `--dumo-cr-nsigma` (5), F = `--dumo-cr-frac` (0.2) and signal = the background-subtracted data; there, use the `data` value. A cosmic ray on faint pixels (dumo > 0) moves the uniform fit by many σ. On star cores the two fits differ by several % of the signal, which the F term allows for; only a jump that more than doubles a core pixel is taken out. |
| `keep` | Keep every `JUMP_DET` pixel as it is, cosmic rays included |
| `data` | Use `data` on every `JUMP_DET` pixel. Since the two fits agree elsewhere, this reproduces the `data` fluxes (a check) |

`--no-dumo` skips all of this: the `dumo` array is not downloaded (~33 MB
per SCA) and no `*_dumo` columns are written. Otherwise it costs ~1 s and
~80 MB per SCA.

Results (2026-10-16, 1043 EP3 pass 1 F062, exposures 2–4, WFI01–02):

- **Repeatability.** Each star's magnitude difference between two
  exposures of the same pointing, over three exposure pairs. Robust σ in
  mmag:

  | SNR | aperture, `data` | aperture, `data + dumo` | ePSF, `data` | ePSF, `data + dumo` |
  | --- | --- | --- | --- | --- |
  | 5–20 | 104 | 101 | 66 | 69 |
  | 20–50 | 41 | 42 | 34 | 35 |
  | 50–200 | 30 | 14 | 24 | 19 |
  | > 200 | 27 | 6 | 26 | 13 |
  | bright stars (saturated core) | 34 | 5 | 28 | 14 |

  Bright stars repeat 2–5 times better on `data + dumo`. Faint stars are
  the same, and have as few > 5σ outliers as on `data`.
- **The `clip` threshold.** It was chosen on these exposures. `keep`
  matches `clip` for the brightest stars, but faint stars get 5–6 times as
  many > 5σ outliers (cosmic rays). `--dumo-cr-frac 0` (an `err`-only
  test) loses most of the bright-star gain.
- **Flux.** `data + dumo` reads brighter than `data` for stars with
  `JUMP_DET` pixels in the core: aperture flux +0.8 % at SNR ~150 and
  +1.4–1.6 % at SNR 250–350, 0 below SNR ~100. The ePSF reads +0.5–1 %.
  The summary's `dumo_aper_ratio` (all SNR ≥ 50 stars) is 1.001–1.002.

### Crowded fields (Fix H)

On a globular cluster the normal background (smooth over hundreds of pixels)
can't follow the cluster's light, so the whole core became one undeblended
"artifact". And because the PSF width was measured on the brightest stars
only, ordinary stars looked narrower than the PSF and were thrown out as
`too_sharp`. Fix H, on by default, does three things:

| Part | What it means |
| --- | --- |
| Crowded islands | Patches at least ~500×500 px that are both brighter than the sky and dense in stars get a local 32 px background as well (faded in at the edge). `crowd_frac` in the summary = share of the SCA inside an island. |
| Width vs brightness | With more than 500 PSF candidates, the PSF width is measured as a function of SNR and each source is compared with stars of its own brightness. `n_psf_trend_bins` = number of SNR bins (0 = one width). |
| Local bright-star zones | Inside islands, the "bright star" and halo thresholds use the local crowding level. |

Sparse fields (fewer than 500 PSF stars, no island) give the same catalogs
either way. `--no-crowded` turns Fix H off.

Results (2026-10-03):

- **M13** (1055, visit 0105501001001004005 exposure 5, F146, WFI02): point
  sources 38 214 → 103 354, `too_sharp` artifacts 35 079 → 2611. Gaia stars
  (G 17–19) recovered 300–700 px from the centre: 0 % → 81 %. One island
  covered 44 % of the detector. The SCA took 230 s instead of 143 s, peak
  2.15 GB with one worker.
- **1043 EP3 WFI10** (F158, star-rich, no island): `too_sharp` 926 → 90.
  95–100 % of the rescued rows were found again at the same sky position in
  the next exposure, so they are real stars fainter than Gaia.
- **LMC** (1028 WFI04): `too_sharp` 8899 → 1743.
- **Sparse fields** (1020 and 1031 WFI04): catalogs byte-identical.

Star *finding* is what Fix H fixes; crowded-field *photometry* is not.
Point-source `mag_ab` at SNR 50–500 scatters 0.3–0.5 mag around `mag_aper`
on M13 and the LMC, and "extended" rows inside a cluster are mostly blends
of stars.

For crowded-field *photometry*, `--crowdphot auto` sends crowded SCAs to
CrowdPhot.jl (Julia) instead: [crowdphot.md](crowdphot.md). To check whether the photometry of a crowded SCA can be trusted (residual images, neighbour-subtracted refit, artificial stars): [crowded-photometry.md](crowded-photometry.md).

### Depth (5σ, per SCA)

How faint a point source each SCA can measure at SNR 5, in AB magnitudes,
for both flux methods. It is measured, not predicted: roman-phot puts
3000 measurements (`--depth-apertures`) on random empty patches of sky and
takes the robust scatter (1.4826 × MAD) of the fluxes they give. The method
is the one of the `roman-stack-depth` work, with roman-phot's own
photometry, so the numbers describe its catalogs:

| Column | What it means |
| --- | --- |
| `depth_ap` | Aperture photometry: roman-phot's aperture, local sky annulus and masks, times the aperture correction (as `mag_aper` of a point source) |
| `depth_psf` | ePSF photometry: the SCA's ePSF fitted at a fixed position in the 7x7 box, times `psf_flux_scale` (as `mag_ab` of a point source) |
| `depth_ap_pred`, `depth_psf_pred` | The same, from the median error the catalog quotes for those positions instead of the measured scatter |
| `depth_ap_err_ratio`, `depth_psf_err_ratio` | Measured scatter / quoted error. Above 1: the catalog's errors are too small (correlated noise, faint sources); below 1: too large |
| `depth_ap_sigma_ujy`, `depth_psf_sigma_ujy` | The measured 1σ in µJy (needs a real `zp_ab`) |
| `depth_n_ap`, `depth_n_psf` | Measurements used |
| `depth_free_frac` | Share of the SCA where a measurement fits: the whole aperture (and PSF box) clear of bad pixels and of every detected source grown by 3 px |
| `depth_flag` | Empty, or: `crowded` (Fix H `crowd_frac` > 0.1: values kept, but confusion sets them), `few_apertures` (< 200 clear positions: NaN), `no_psf` / `no_psf_scale` (no ePSF or no `psf_flux_scale`: aperture only), `failed` |

Things to know:

- The depth is `zp_ab` − 2.5 log10(5σ), so it inherits the zeropoint. With
  the 27.5 fallback (no `crds`) it is meaningless as an absolute number;
  differences between SCAs and exposures of one filter still hold.
- With `--no-stpsf` the aperture correction is 1, so `depth_ap` is the depth
  of the uncorrected aperture flux (fainter by the aperture loss), while
  `depth_psf` is still put on that same scale by `psf_flux_scale`.
- Empty sky is where nothing was detected. Faint sources below the detection
  threshold stay in, as they do under real sources; this is what makes the
  scatter larger than the error array predicts.
- In crowded fields (globular clusters, the LMC) little sky is empty, and
  what there is sits between stars: the depth there is set by confusion and
  is flagged, or not measured. `--crowdphot` SCAs get no depth.
- Cost: under 1 s per SCA (0.5–0.6 s on 1043, 3000 positions).

### MAST's own catalogs next to roman-phot's (L4)

The Roman pipeline makes its own source catalog for every L2 SCA file
(`r{visit_id}_{exp}_wfi{NN}_{filter}_cat.parquet`, 0.5–8 MB: PSF, aperture
and Kron fluxes in nJy, a point/extended flag, fit flags). For MAST and
`--l2-dir` runs, roman-phot puts those files in the exposure folder and
matches them to its own catalogs, so both measurements of a source sit on
one row (`--no-l4` turns this off):

- **Where the files come from.** `<exposure>/l4/` if already there, else
  copied from `<exposure>/l2/` (where roman-phot put them before issue
  #242, and where `roman-asdf <exposure> --kinds cat_sca` puts them),
  `<program>/l2/` (where `roman-l4 fetch` and `roman-asdf --kinds cat_sca`
  keep them) or the folder of the local `_cal.asdf`, else MAST. An SCA
  with no catalog on MAST (404) just gets blank columns.
- **Matching.** Per SCA file, on the sky: each roman-phot row (point
  sources, bright stars, extended sources, artifacts) takes the nearest
  L4 source within 0.1" (`--l4-match-radius`; extended sources 0.3"), one
  to one: an L4 source two rows want stays with the closer one.

Columns added to every catalog (blank or −1 where nothing matched):

| Column | What it means |
| --- | --- |
| `l4_label` | The L4 `label` (its source number in that SCA file) |
| `l4_sep_mas` | Distance to it, in mas |
| `l4_class` | `point` or `extended` (L4's `is_extended`) |
| `l4_mag_psf`, `l4_mag_psf_err` | AB magnitude of the L4 PSF flux |
| `l4_mag_aper`, `l4_mag_aper_err` | The 0.4" aperture flux divided by the file's encircled-energy fraction (a total magnitude, like `mag_aper`) |
| `l4_mag_kron`, `l4_mag_kron_err` | Kron magnitude |
| `l4_psf_flux`, `l4_aper04_flux`, `l4_kron_flux` | The fluxes as MAST gives them (nJy; aperture not corrected) |
| `l4_warning_flags`, `l4_psf_flags`, `l4_image_flags` | L4 flags (0 = clean). Kept as given: the magnitudes are not blanked where they are set |
| `l4_psf_gof`, `l4_sharpness`, `l4_fwhm` | PSF fit goodness, DAOFind sharpness (hot pixels and cosmic rays: 1.25–1.3), FWHM (arcsec) |

`{exp_label}_l4.csv` holds every L4 source of the exposure (the columns
above without `l4_`, plus position, roundness, segment area) with the
roman-phot row it matched: `phot_table` (`point`, `bright_star`,
`extended`, `artifact` or empty), `phot_id` (`source_id`, or `label` for
extended rows and artifacts), `phot_sep_mas`, `phot_mag_ab`. The L4
sources roman-phot did not find are the rows with an empty `phot_table`.

The summary gets, per SCA: `l4_n_sources`, `l4_n_matched`,
`l4_matched_frac` (share of L4 sources with a roman-phot match),
`l4_point_matched_frac` (share of roman-phot point sources with an L4
match), `l4_dmag_psf` / `l4_dmag_aper` with `_rsigma` (median and robust
scatter of L4 − roman-phot `mag_ab` over `l4_n_dmag` stars: roman-phot
point sources matched to a clean L4 point source, SNR > 50 in both),
`l4_romancal`, `l4_file`.

Outputs written before this: `roman-l4 merge PHOT_DIR ...` adds the same
files and columns ([program-tools.md](program-tools.md#roman-l4-masts-own-source-catalogs-instead-of-roman-phots)).

### Columns worth knowing

- **Point sources and bright stars.** `flux_corrected`,
  `flux_corrected_err`, `mag_ab`, `mag_err` hold the ePSF flux on the
  aperture-corrected scale. The other flux columns:
  - `flux_aper*`, `mag_aper*`: the aperture values.
  - `flux_psf*`, `snr_psf`, `x_psf`, `y_psf`: the raw ePSF fit.
  - `psf_chi2r`: reduced χ² of the fit.
  - `psf_masked_frac`: share of the model flux on masked pixels.
  - `psf_box`: 7 or 25 px (25 when the core is saturated).
  - `flux_method`: `psf`, or `aper` if the fit failed.
  - `psf_fit_flag`: `extrapolated` when more than 90 % of the flux was
    masked (about 0.15 mag too faint on 1043 F158), `failed` when the fit
    failed.
  - `mag_psf`, `mag_psf_err`: the ePSF magnitude alone (NaN where the fit
    failed; `mag_ab` falls back to the aperture there).
  - On `data + dumo` (see above):
    - `flux_aper_dumo*`, `mag_aper_dumo*`: like `flux_aper*` / `mag_aper*`.
    - `flux_psf_dumo*`: like `flux_psf*` (raw ePSF units).
    - `mag_psf_dumo*`: like `mag_psf*`.
    - `psf_chi2r_dumo`: like `psf_chi2r`.
    - `dumo_n_jump`: `JUMP_DET` pixels in the aperture.
    - `dumo_n_replaced`: how many of those took the `data` value.
- **Extended sources.** `ext_flag` marks extended rows kept but doubtful:

  | `ext_flag` | What it means |
  | --- | --- |
  | `edge` | Segment touches the detector edge |
  | `multi` | Two or more peaks, the brightest off-centre (likely a blend) |
  | `star_blend` | Blended with a star |
  | `masked` | Much of it under masked pixels |
  | `on_spike` | A galaxy (or knot) that a bright star's diffraction spike crosses |
  | `fragment` | A piece of a galaxy that also has its own whole-segment row |
  | `model_doubt` | `--class-model` scored it below its threshold (kept; see [zoo labels](#telling-roman-phot-what-is-a-galaxy-zoo-labels)) |

  The zoo hides `edge`, `multi`, `fragment` and `on_spike` unless
  `--zoo-all` is given.
- **Every row.** `snr_est` is the SNR the classifier works with (segment
  flux over its error). With `--zoo-labels` or `--class-model`:
  `class_source` (`label`, `model` or empty) and `p_galaxy` (the model's
  probability).
- **Artifacts.** `psf_flag` gives the reason: `too_sharp` (narrower than
  the PSF: hot pixel or cosmic ray), `star_fan`, `streak`,
  `masked_border`, `no_core`, `spike_ray` (on a diffraction spike),
  `user_label` (labelled artifact, `--zoo-labels`), `class_model`
  (`--class-model-action remove`); or `bs_flag` for bright-star fragments
  (`bs_halo`, `bs_spike`).
- **Summary.** Background and sky models:
  - `bkg_level_mjysr`, `bkg_rms`: initial sky level and rms (MJy/sr).
  - `bkg_fit_median`, `bkg_fit_mean`: the fine background map (DN/s).
  - `bkg_fit_mjysr`: the same in MJy/sr.
  - `zodi_mjysr`, `bkg_over_zodi`; `rbt_mjysr`, `rbt_{zodi,ism,thermal}_mjysr`,
    `bkg_over_rbt`: see the sky-model sections below.

  Counts, PSF and calibration:
  - `n_sources`, `n_point`, `n_extended`, `n_artifact`, `n_bright_stars`,
    `snr_min/median/max`.
  - `fwhm_psf`, `n_psf_stars`, `locus_conc`, `n_locus_stars`.
  - `epsf_fwhm`, `epsf_ee50`, `epsf_ee80`, `epsf_ellip`, `epsf_n_stars`,
    `epsf_reason`, `epsf_source` (`exposure` or `library`).
  - `psf_flux_scale`, `n_psf_scale_stars`, `n_psf_extrapolated`, `zp_ab`.
  - `psf_fit_chi2r`, `psf_fit_resid`, `psf_fit_n_flagged`: whole-SCA fit
    quality ([epsf-library.md](epsf-library.md#fit-quality-in-every-run)).
  - `crowd_frac`, `n_psf_trend_bins`: Fix H.
  - `depth_ap`, `depth_psf` (+ `_pred`, `_err_ratio`, `_sigma_ujy`),
    `depth_n_ap`, `depth_n_psf`, `depth_free_frac`, `depth_flag`: 5σ depth
    ([above](#depth-5σ-per-sca)).
  - `dumo_n_jump`, `dumo_n_replaced`: `JUMP_DET` pixels on the SCA, and how
    many took the `data` value. `dumo_median_clean`: median `dumo` off them
    (≈ 0). `dumo_aper_ratio`, `dumo_psf_ratio`: median `data + dumo` /
    `data` flux of the SNR ≥ 50 point sources (`n_dumo_*_ratio` stars).
    Only in runs that used `dumo`.
  - `n_ext_screen_*`: how many rows each Fix F/G screen changed.
  - `n_feedback_galaxy`, `_star`, `_artifact`, `_model` (only with
    `--zoo-labels` / `--class-model`): rows the labels moved to each class,
    and rows the model flagged or removed.

## Telling roman-phot what is a galaxy (zoo labels)

The zoo page `zoo/{exp_label}_zoo.html` (one file, stamps inside, opens in
any browser) has three tabs:

| Tab | What it shows | Clicking marks |
| --- | --- | --- |
| Extended | Every extended source, brightest first (`--zoo-max` limits only the PNGs) | not galaxies (artifact) |
| Screened out | Extended detections the screens moved to the artifact table (the 400 highest-SNR) or hid from the zoo (all; `psf_flag` / `ext_flag` in the corner), and what `--class-model` or `--zoo-labels` took out | real galaxies |
| Borderline points | Point sources that Fix F turned back into points (`size_locus`, `pair`), then the ones closest to the extended cut | galaxies |

Keys 1–4 switch what a click marks (artifact, star, galaxy, unsure; 0
erases). Hover a stamp for its position and the classifier's numbers;
right-click it for the SIMBAD objects there (nearest first) and links to
SIMBAD, NED and Aladin Lite.
Labels are kept in the browser and saved with **Download labels** as
`{exp_label}_zoo_labels.csv`; with `roman-zoo-label serve` they are written
next to the page as you click.

The labels go back into `roman-phot` two ways:

```bash
# 1. The labelled objects themselves, in this and every later exposure of the field
roman-phot ... --zoo-labels /data/phot/01062        # finds every *_zoo_labels.csv below
# 2. A model learned from them (needs >= 10 galaxies and 10 non-galaxies on the Extended tab)
roman-zoo-label train /data/phot/01062 -o f158_model.json --threshold 0.3
roman-phot ... --class-model f158_model.json        # doubted rows: ext_flag model_doubt
```

Labels are matched on the sky, so they need a WCS good to ~0.3" between
exposures. A label wins over the model. Details, the model report and the
1062 test: [`roman-zoo-label`](program-tools.md#roman-zoo-label-mark-galaxies-in-the-zoo-and-feed-it-back).

**Repo-wide model (issue #235).** `roman-zoo-trainer` labels candidates from
every program in one app and keeps one label file and one model in
`~/.roman-mast-tools/zoo/` (or `$ROMAN_ZOO_STORE`). When `class_model.json`
there exists and is good enough, roman-phot uses it
as its default `--class-model` (flag only, the log says so); `--no-class-model`
skips it, `--class-model PATH` uses another one. No model ships with the
tools, so outputs don't change until you train one.
See [`roman-zoo-trainer`](program-tools.md#roman-zoo-trainer-one-labelling-app-for-every-program).

## ePSF library

By default each SCA's ePSF is rebuilt from that exposure's own stars. An ePSF
library is built once from exposures you choose (9 ePSFs per filter and SCA,
a 3x3 grid of zones) and then used for every run:

```bash
roman-phot --program 1043 --execution-plan 3 --pass 1 --observation 4 --epsf-lib-add ~/epsf_lib   # collect stars
roman-epsf-lib build ~/epsf_lib --workers 4                      # build or rebuild
roman-phot --visit-id 0106201001001005001 --epsf-lib ~/epsf_lib  # detect and PSF-fit with it
```

Options, outputs, results and the SLURM build: [epsf-library.md](epsf-library.md).

## Options

### Photometry

| Option | Default | What it means |
| --- | --- | --- |
| `--fwhm N` | 1.5 px | Starting PSF FWHM and detection kernel (the real width is measured) |
| `--det-sigma N` | 5 | Point-source detection threshold (σ) |
| `--det-sigma-extended N` | 5 | Extended-source detection threshold (σ) |
| `--aper N` | 2.5 | Aperture radius, × FWHM |
| `--annulus-inner N`, `--annulus-outer N` | 10, 15 | Sky annulus, × FWHM |
| `--snr-threshold N` | 5 | Drop point sources below this SNR (0 = keep all) |
| `--max-ellipticity N` | 0.3 | Point sources must be rounder than this |
| `--sat-dilate PX` | 8 | Growth around saturated pixels before masking |
| `--no-psf-phot` | | Aperture fluxes instead of the ePSF fit (bright stars then unreliable) |
| `--no-epsf` | | Skip the ePSF (≈3–5 s per SCA); implies aperture fluxes |
| `--no-dumo` | | Skip the second measurement on `data + dumo` (no `*_dumo` columns, `dumo` not downloaded) |
| `--dumo-jumps MODE` | `clip` | `JUMP_DET` pixels in `data + dumo`: `clip`, `keep` or `data` (see above) |
| `--dumo-cr-nsigma N` | 5 | `clip` threshold N (see above) |
| `--dumo-cr-frac F` | 0.2 | `clip` signal fraction F (0 = `err` only) |
| `--no-stpsf` | | No STPSF aperture correction (factor 1.0): fluxes miss the light outside the aperture. Without this flag roman-phot needs STPSF and its data |
| `--no-depth` | | Skip the 5σ depth (`depth_*` summary columns NaN) |
| `--depth-apertures N` | 3000 | Empty-sky measurements per SCA for the depth |
| `--zp-correction ECSV` | none (off) | WFI flux-scale correction table (`filter`, `sca`, `dmag`) added to `zp_ab` per filter × SCA, older L2s only (step 7) |
| `--no-zp-correction` | | No-op, kept for old command lines (no correction is the default) |
| `--no-pam` | | Point-source fluxes on the nominal pixel area (default: on the WCS pixel-area map, `pam` column; step 8) |
| `--DN` | | Keep DN/s instead of converting to MJy/sr |
| `--synth-err` | | Ignore the L2 `err` array and use √(data + rms²) |
| `--deblend-nlevels N` | 32 | Deblending levels in the point pass; fewer is faster and changes the catalog |
| `--deblend-max-area PX` | 100000 | Point-pass segments larger than this are not deblended (0 = all: can take hours on crowded fields) |
| `--legacy-phot` | | The original DAOStarFinder + polynomial-sky pipeline (`photometry.py`): one catalog, no point/extended split, no STPSF |

### Classification switches

Each fix can be turned off to compare with older catalogs:

| Option | What it turns off |
| --- | --- |
| `--no-hotpix-mask` | A: masks every pixel above 100× sky rms (also bright-star cores) instead of single hot pixels |
| `--no-bright-stars` | B: ring/spike fragments around bright stars stay in the catalogs |
| `--no-measure-fwhm` | D: detect with `--fwhm` and classify on the stellar locus instead of the measured PSF width |
| `--no-stellar-locus` | E: PSF stars from the Fix D point class, classify by width only. Also turns off F and G |
| `--no-ext-screen` | F: keep every row D/E call extended. Also turns off G |
| `--no-ext-context` | G: keep extended rows on diffraction spikes; no `on_spike`/`fragment` flags |
| `--no-crowded` | H: no local background in crowded islands, one PSF width for all SNRs |
| `--crowdphot auto\|on` | Crowded SCAs (auto) or all SCAs (on) measured by CrowdPhot.jl instead; needs Julia, see [crowdphot.md](crowdphot.md) |
| `--legacy-classify` | All of the above (A–H): the pre-2026-09 catalogs, no artifact table |
| `--conc-ext-nsigma N` (3) | E: extended if this many σ below the stellar-locus concentration |
| `--psf-ext-nsigma N` (2) | D/E: extended if this many σ wider than the PSF |

### ePSF library

| Option | What it means |
| --- | --- |
| `--epsf-lib DIR` | Use the library in DIR for the PSF fit and as the point-source detection kernel |
| `--no-epsf-lib-detect` | With `--epsf-lib`: keep the `--fwhm` Gaussian for detection |
| `--epsf-lib-add DIR` | Save this exposure's clean ePSF stars, and bright-star stamps for the ePSF wings, to the library (catalogs unchanged) |

Details: [epsf-library.md](epsf-library.md).

### Images and background

| Option | Default | What it means |
| --- | --- | --- |
| `--no-image-mosaic` | on | Image mosaic, stamp mosaic, overlays and zoo |
| `--no-zoo` | on | Extended-source zoo pages |
| `--zoo-max N` | 1000 | Zoo PNG pages show the N brightest extended sources (0 = all). The catalog and the zoo web page keep every one |
| `--zoo-all` | | Also show `edge`, `multi`, `fragment` and `on_spike` rows in the zoo |
| `--zoo-stamps-fits` | off | Also write `zoo_stamps.fits` (~300 MB) for `roman-zoo-align` without re-streaming |
| `--no-zoo-html` | on | The labelling page `zoo/…_zoo.html` |
| `--zoo-labels PATH` | | Labels from zoo pages (a `*_zoo_labels.csv`, a `roman-zoo-label collect` file or a folder; repeatable): each detection within 0.3" of a labelled object takes its class |
| `--class-model JSON` | `~/.roman-mast-tools/zoo/class_model.json` (or `$ROMAN_ZOO_STORE`) if it exists and is good enough | Model from `roman-zoo-trainer` / `roman-zoo-label train`: extended rows it doubts get `ext_flag` `model_doubt` |
| `--no-class-model` | | Apply no model, not even the store's default `class_model.json` |
| `--class-model-action flag\|remove` | flag | `remove` moves the doubted rows to the artifact table instead (`psf_flag` `class_model`) |
| `--no-bkg-mosaic` | on | Background and source-density mosaics, sky-model maps and `mosaic_data.npz` |
| `--bkg-only` | | Background maps only, no photometry |
| `--bkg-method mesh\|poly`, `--bkg-poly N` | mesh, 3 | Background model for the maps (`poly` = one 2D polynomial per SCA) |
| `--bkg-superpixel N`, `--bkg-superpixel-full N` | 512, 32 px | Binning of the coarse and fine background maps (the sky models use the coarse grid) |
| `--bkg-mask-sigma N`, `--bkg-dilate N` | 1.5 σ, 20 px | Source mask for the background maps |
| `--share-bkg` | | Reuse the photometry background for the maps (faster, not bit-identical) |
| `--remake-mosaics FILE.npz` | | Redraw the background mosaics from a saved `mosaic_data.npz` |
| `--gaia`, `--gaia-g-limit MAG`, `--gaia-cache-dir DIR` | off, 21 | Gaia DR3 on the overlays (queries the Gaia archive; needs the image mosaic) |
| `--no-zodi` | on | zodipy zodiacal-light prediction |
| `--no-rbt` | on | STScI Roman Background Tool prediction (downloads, see below) |
| `--no-nea` | on | Guiding noise-equivalent angle from the EDB (`nea_*_mas` columns, NEA in the mosaic titles, `nea.csv`/`.png`) |
| `--no-l4` | on | MAST's L4 source catalogs next to roman-phot's (`l4_*` columns, `l4.csv`, `l4/*_cat.parquet`; [below](#masts-own-catalogs-next-to-roman-phots-l4)) |
| `--l4-match-radius ARCSEC` | 0.1 | Match radius to the L4 catalog for point sources, bright stars and artifacts (extended sources: 0.3) |
| `--no-hist` | | Skip the histograms |
| `--no-plot-all-sources` | | Overlays show only the 2000 brightest point and 1000 brightest extended sources |

### Running

| Option | Default | What it means |
| --- | --- | --- |
| `--workers N` | CPUs, max 18 | SCA worker processes (`SLURM_CPUS_PER_TASK` under SLURM) |
| `--mem-per-worker GB` | 3 | Under SLURM, when `--workers` isn't given, cap workers so they fit the job's memory |
| `--prefetch`, `--stream-threads N` | off, 8 | Stream every SCA into the main process first, then process (old flow) |
| `--per-sca` | | Per-SCA CSVs as well |
| `--config FILE` | | Output root (see above) |
| `--profile DIR` | `$ROMAN_PHOT_PROFILE` | cProfile the main process and every SCA worker: `{exp_label}_main.prof`, `{exp_label}_scaNN.prof` (view with `snakeviz`) |
| `--no-timing` | | Don't write `timing.json` |
| `--quiet` | | Less output. Worker messages and Python warnings are hidden too |

## Things to know

- **Time and memory.** On 1062 F158 (2026-10-01) one SCA took about 65 s
  in a worker (15 s of it streaming), with a peak of 1.7 GB; plan for
  2–3 GB per worker, more on crowded fields. On a 7–8 GB machine use
  `--workers 2`, or `--workers 1` if PNGs go missing.
- **PNG renders on small machines.** On ≤ 8 GB machines the drawing
  processes are often killed for memory (seen 2026-10-01 to 2026-10-06 even
  with 2–3 SCAs). Catalogs are fine; PNGs are missing and listed under
  `render_errors` in `timing.json`. Redraw the background mosaics with
  `--remake-mosaics`.
- **A killed worker.** It breaks the pool: `roman-phot` rebuilds it (up to
  3 times per run) and runs that exposure once more. The failed attempt
  stays in `errors.json` even when the retry worked, so check that
  `summary.csv` has every SCA.
- **Zeropoint fallback.** When CRDS can't be reached, `zp_ab` is 27.5 on
  every SCA (step 7 above).
- **NEA left empty.** `nea_*_mas` are NaN when the Engineering DB has no
  guiding data for the exposure (`no FAC telemetry ... (not guiding?)`) or
  did not answer (`the Engineering DB did not answer (503 ...)`: run again
  later). The rest of the run is not affected.
- **`--uri-file` with `--no-bkg-mosaic`** only draws the image and stamp
  mosaics and measures nothing (a bug as of 2026-10-07). Add
  `--no-image-mosaic` too, or use `--l2-dir` for local files.
- **Sky positions.** `ra`/`dec` come from each SCA's WCS in the L2 file;
  check it (e.g. against Gaia in `roman-catalog`) before merging exposures.

---

## Fixing older outputs (`roman-phot-rezp`)

roman-phot before 2026-10-21 measured MJy/sr images but used the zeropoint
meant for DN/s (step 7 above). The fluxes were right. Every magnitude of an
SCA was off by the same amount, −2.5 log10(`photmjsr`). That is +0.2 to
+1.0 mag (too faint) in F062–F158, +1.5 to +1.9 in F146, and −0.2 to +0.2
in F184/F213. Where `zp_ab` was the 27.5 fallback it is about 2.2 mag. `roman-phot-rezp` shifts the
magnitudes back in the files roman-phot wrote. It reads no images and
streams nothing.

```bash
roman-phot-rezp /data/phot --dry-run --report rezp.csv   # what would change, per SCA
roman-phot-rezp /data/phot                               # fix every exposure folder under the root
roman-catalog /data/phot/01043                           # then re-run the CSV-only tools it lists
```

It finds every exposure folder under the paths given (output root, program
or exposure folders). The pixel area Ω isn't in the outputs, so it comes
from the SCA's CRDS photom file (`pixelareasr`, the number romancal writes
into the L2 file), through the same JSON-RPC client as `--crowdphot`
(no `crds` package needed; files cached in `$CRDS_PATH`). There are two
generations of photom files: the pre-flight ones (contexts up to
`roman_0067`) and the flight ones (`roman_0072`, 2026-09-24, on). Their Ω
differs by 0.3 % and their `photmjsr` by up to 25 %. The stored `zp_ab`
tells which pair roman-phot used: the tool tries each combination and keeps
the one that reproduces it to 10⁻⁶ mag. The new zeropoint is then
−2.5 log10(10⁶ Ω) + 8.90, which is what roman-phot computes now.

| Status | What it means |
| --- | --- |
| `fixed` | `zp_ab` was a CRDS DN/s zeropoint; shifted exactly |
| `fallback` | `zp_ab` was 27.5 (roman-phot ran without `crds`). Ω is the flight one, or the pre-flight one when the background columns show that generation's L2 conversion; ~3 mmag uncertain when they can't tell |
| `ok` | already the MJy/sr zeropoint (fixed roman-phot, CrowdPhot SCAs, a folder fixed before): nothing to do |
| `dn` | the run used `--DN` (from `roman_commands.log`, or the photometry sky equals the DN/s sky); its zeropoint was right |
| `unknown` | nothing matches (e.g. `--mosaic-dir` outputs, which were never affected); left alone |
| `no_zp`, `no_crds` | no zeropoint (GRISM/PRISM, failed SCA), or CRDS unreachable; left alone |

What changes in each exposure folder, for the SCAs with a shift:

- Every `mag_*` column that is not an error (`mag_ab`, `mag_aper`,
  `mag_psf`, the `_dumo` ones) in the point, bright-star, extended,
  combined and artifact CSVs and the `--per-sca` CSVs. The rest of each
  line stays as it was, byte for byte.
- `summary.csv`: `zp_ab`, `depth_ap`, `depth_psf` (and `_pred`), and the
  `depth_*_sigma_ujy` columns.
- `magnitudes.png` is re-drawn from the corrected catalogs. The zoo page
  (`zoo/*_zoo.html`), `zoo_stamps.fits` and `digest.json`
  (`depth_psf_median`) get the new values.
- `{exp}_zp_fix.json` records the old and new zeropoint of each SCA and the
  CRDS file behind it.

Running it again is safe: a fixed folder reads as `ok`. Files are staged
in a local temporary folder and then copied into place, summary last, so it
works on a Mountpoint-S3 output root too. If a run stops half-way, the
record stays `in_progress` and the next run skips that folder until you
delete the record.

Not changed:

- The zoo PNGs (labels to 0.1 mag; re-cutting the stamps needs the images).
- The order of the zoo page and `zoo_stamps.fits`. They are sorted brightest
  first over the whole exposure, and the shift differs per SCA.
- The central digest log.
- Anything downstream. At the end the tool lists each program's `catalog/`
  and `analysis/` folders and the command that made each one (from its
  `roman_commands.log`). Re-run them. `roman-catalog`, `roman-catalog-plots`,
  `roman-trend` and `roman-ext-vet` read only CSVs. `roman-catalog-force` and
  `roman-zoo-force` re-stream as usual.

Options: `--dry-run`, `--report CSV` (one row per exposure and SCA),
`--crds-context PMAP` (repeatable; default the operational context and
`roman_0067.pmap`), `--no-png`, `--quiet`.

Outputs that carry the WFI correction (`zp_correction_dmag` in the summary)
are solved on `zp_ab` − `zp_correction_dmag`, and the correction is kept in
the new `zp_ab`: the two tools can run in either order.

---

## WFI zp correction on finished outputs (`roman-zp-correct`)

Brings roman-phot (and `roman-l4`) exposure folders to a correction table
(`--table ECSV`, required unless `--remove`) in place, with no images (step 7 above). Per SCA the shift is the table's
`dmag` minus the `zp_correction_dmag` already in `summary.csv` (none = 0).
So:

- outputs made before the correction get the whole `dmag`;
- running it again changes nothing;
- with a newer table (`--table NEW.ecsv`), the same command moves everything
  by the difference;
- `--remove` takes the correction out again.

SCAs whose summary says romancal ≥ 1.2.0 and CRDS ≥ `roman_0102` are left
uncorrected (status `new_cal`; a correction applied to them earlier is taken out,
status `removed`). Summaries from before 2026-12-01 have no such columns and count
as old data.

```bash
roman-zp-correct /data/phot --table my_zp.ecsv --dry-run --report zp.csv   # what would change, per SCA
roman-zp-correct /data/phot --table my_zp.ecsv --update-catalogs           # every folder, then the catalogs
roman-zp-correct /data/phot/01043 --remove                     # back to the CRDS calibration
```

The files it changes are the ones roman-phot-rezp changes (every `mag_*`
that is not an error, `zp_ab` and the depths in `summary.csv`,
`magnitudes.png`, zoo page and stamps FITS, `digest.json`), plus the
`zp_correction_dmag` / `zp_correction_table` summary columns (added when
missing). Same staging and `in_progress` guard. `{exp}_zp_correction.json`
keeps the history: one entry per run with the table and the old/new `dmag`
of each SCA.

| Status | What it means |
| --- | --- |
| `applied` | first correction on this SCA |
| `updated` | another table (or another `dmag`) than the one applied |
| `removed` | `--remove`, or the table no longer covers this filter/SCA |
| `current` | already at the table: nothing to do |
| `fallback` | `zp_ab` is the 27.5 fallback: left alone (roman-phot-rezp first, then this again) |
| `not_in_table` | filter not in the table (GRISM, PRISM, DARK) |
| `mosaic` | a roman-phot `--mosaic-dir` output: never corrected |
| `no_zp` | no zeropoint (failed SCA) |

`--update-catalogs` then redoes every roman-catalog catalog under the
changed programs' `catalog/` folders from its `_catalog_state.json`
(inputs, selection, match radius, `--max-sources`, ID prefix, format, Gaia
cache). By default it is a rebuild, so the `--max-sources` cap is
re-evaluated on the corrected fluxes; the IDs come from the positions,
which the zeropoint doesn't move (1043 F062 test: the same 10000 IDs, every
flux × k exactly). `--catalog-mode update` runs `roman-catalog --update`
instead, which keeps the stored µJy cap: sources whose flux went down can
drop out (8173 of 10000 in the same test). The state file doesn't record
`--no-gaia`: pass it with `--catalog-args=--no-gaia`. The other outputs
made from the old numbers (`analysis/`, `catalog/forced/`, ...) are listed
at the end with the commands that made them, as roman-phot-rezp does.

Options: `--table ECSV`, `--remove`, `--update-catalogs`, `--catalog-mode
rebuild|update`, `--catalog-args "..."`, `--dry-run`, `--report CSV`,
`--no-png`, `--quiet`.

---

## Predicted zodiacal light (`roman-zodi`)

`roman-phot` predicts the zodiacal light each exposure should see with
[zodipy](https://github.com/Cosmoglobe/zodipy) (the COBE/DIRBE model of
Kelsall et al. 1998, observer at Sun–Earth L2). It does this at the centre
of every coarse background superpixel, from each SCA's WCS and the exposure
start time, and averages over the filter band.

- `summary.csv`: `zodi_mjysr` (predicted), `bkg_fit_mjysr` (measured, from
  the source-masked background map) and `bkg_over_zodi` per SCA.
- `metadata.csv`: focal-plane medians `zodi_exp_mjysr`, `bkg_over_zodi_exp`,
  plus `zodi_filter`, `zodi_model`, `zodi_extrap_frac`.
- `zodi_mosaic.png`, `bkg_over_zodi_mosaic.png` (linked under
  `background/zodi/`), and `zodi_NN` maps in `mosaic_data.npz`.

`bkg_over_zodi ≈ 1` means the zodiacal light explains the sky. Above 1 means
extra light: stray light, or telescope thermal emission (large in F184 and
F213), which zodipy does not model. On 1062 F158 (2026-09-29) the prediction
was 0.103 MJy/sr and the ratio 1.7–1.9.

The DIRBE model starts at 1.25 µm. For F062, F087, F106 and the blue parts of
F129/F146 the 1.25 µm value is scaled by the solar colour (zodiacal light
there is scattered sunlight); `zodi_extrap_frac` is the fraction of the band
this covers. Treat those filters as less certain than F158–F213.

Stand-alone, for any pointing and time (prints CSV: position, ecliptic
coordinates, filter, `zodi_mjysr`, `extrap_frac`):

| Option | What it means |
| --- | --- |
| `--ra`, `--dec`, `--time` | One pointing (ICRS degrees, UTC) |
| `--csv PATH` | Many pointings: a CSV with columns `ra`, `dec`, `time` |
| `--filter F` | One of F062–F213, `PRISM`, `GRISM`, or `all` (default) |
| `--observer NAME` | zodipy observer (default `semb-l2`; `earth` for comparison) |

```bash
roman-zodi --ra 58.62 --dec -49.36 --time 2026-09-29T04:13:10      # every filter
roman-zodi --filter F158 --csv pointings.csv                        # columns ra, dec, time
```

## Predicted total sky (`roman-rbt`)

`roman-phot` also predicts the whole sky background with the STScI Roman
Background Tool
([rbt.py](https://github.com/spacetelescope/roman_notebooks/blob/main/notebooks/background_visualization_tool/rbt.py)),
on the same superpixel grid. rbt reads a precomputed cache hosted at STScI
(one file per 0.46° sky pixel, every day of the year) and adds three parts:

| Part | What it means |
| --- | --- |
| zodi | zodiacal light on that calendar day (Jan 1 = day 0; no interpolation between days) |
| ism | in-field galactic light (starlight scattered by dust) |
| thermal | Roman's own thermal emission (fixed spectrum); dominates F213 |

As in rbt, a NIRCam-based correction scales the model down below 1.67 µm
(0.66× at 0.7 µm). `roman_rbt.py` re-implements rbt's data path (no healpy
needed; spectra agree with rbt to 3e-16) and adds band averaging (same bands
and weights as `roman-zodi`) and linear interpolation between sky-pixel
centres, so the maps have no steps.

- `summary.csv`: `rbt_mjysr` (total), `rbt_zodi_mjysr`, `rbt_ism_mjysr`,
  `rbt_thermal_mjysr` and `bkg_over_rbt` per SCA.
- `metadata.csv`: `rbt_exp_mjysr`, `rbt_{zodi,ism,thermal}_exp_mjysr`,
  `bkg_over_rbt_exp`, `rbt_model`, `rbt_day`.
- `rbt_mosaic.png`, `bkg_over_rbt_mosaic.png` (linked under
  `background/zodi/`), and `rbt_NN` maps in `mosaic_data.npz`.

Measured / predicted, median over SCAs, exposure 1 of 1043 EP3 pass 1 and
1062 EP1 pass 1 visit 1 (2026-10-02):

| | F062 | F087 | F106 | F129 | F146 | F158 | F184 | F213 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1043 / zodipy | 1.46 | 1.35 | 1.55 | 1.70 | 1.83 | 1.85 | 2.48 | 19.9 |
| 1043 / rbt | 2.04 | 1.73 | 1.66 | 1.43 | 1.35 | 1.28 | 1.06 | 0.66 |
| 1062 / zodipy | 1.13 | 1.15 | | | | 1.67 | 2.19 | |
| 1062 / rbt | 1.76 | 1.64 | | | | 1.31 | 1.08 | |

- rbt explains F184 almost exactly; zodipy misses it by 2.2–2.5× because it
  has no thermal term.
- In F213, rbt's thermal term alone (1.86 MJy/sr) is larger than the whole
  measured sky (1.29 MJy/sr).
- In the blue, the NIRCam correction makes rbt fit worse: without it,
  measured / rbt is a flat 1.1–1.3 from F062 to F158 in both programs.
- Galactic light is 1–11 % of the total outside F213.

The first use of a sky pixel downloads ~0.6 MB from archive.stsci.edu (one
exposure touches ~15–25 sky pixels), plus two small reference files from
GitHub. Files are kept in `$ROMAN_RBT_CACHE` (default
`~/.cache/roman-mast-tools/rbt`); on a cluster point it at a shared folder.
Without network the prediction is skipped with a warning. `--no-rbt` skips
it.

Stand-alone (prints CSV: position, `day`, filter, `rbt_mjysr` and the three
parts):

| Option | What it means |
| --- | --- |
| `--ra`, `--dec`, `--time` | One pointing (ICRS degrees, UTC) |
| `--csv PATH` | Many pointings: a CSV with columns `ra`, `dec`, `time` |
| `--filter F` | One of F062–F213, `PRISM`, `GRISM`, or `all` (default) |

```bash
roman-rbt --ra 293.84 --dec 45.96 --time 2026-09-28T05:56:04       # every filter
roman-rbt --filter F158 --csv pointings.csv                        # columns ra, dec, time
```

`roman-background` (measured / zodipy and measured / rbt vs pitch and
roll, [program-tools.md](program-tools.md#roman-background-wfi-sky-background-vs-pitch-and-roll))
plots these columns across many exposures.

## Grism and prism exposures

`roman-phot` runs only the background maps on grism and prism exposures
(`--bkg-only` is not needed). Their L2 files carry no DN/s → MJy/sr factor,
so for the sky comparison only the factor is derived from the grism/prism
effective-area curves in the CRDS photom files (the same formula reproduces
every imaging-filter factor in those files exactly). Grism ≈ 0.31–0.41 and
prism ≈ 0.17–0.22 MJy/sr per DN/s, depending on the SCA. With it,
`bkg_fit_mjysr`, `bkg_over_zodi`, `bkg_over_rbt` and the ratio mosaics are
filled for grism and prism as for filters; the images and DN/s maps are
unchanged. The sky models average over the band between the half-maximum
edges of the throughput (prism 0.763–1.816 µm, grism 1.008–1.908 µm, first
order only).

On program 1022 (2026-10-05), at one field within 75 minutes, measured /
zodipy and measured / rbt were: grism 2.84 / 2.40, F146 3.99 / 3.31, prism
4.63 / 4.61, F087 3.28 / 4.46.

The factors are a fixed table from the in-flight photom files (useafter
2026-09-01). Data calibrated on an older CRDS context (1022 used
`roman_0067`) have imaging factors up to 14 % different, so compare grism
with imaging filters there only at the ~15 % level.

---

## Sharing and browsing outputs

Outputs synced to an S3 bucket (for example on the Roman Research Nexus)
can be searched and previewed with
[`notebooks/phot_products/explore_phot_products.ipynb`](../../notebooks/phot_products/README.md).
