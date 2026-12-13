# Workflow: photometry of an exposure with `roman-phot`

Catalogs, background maps and zoo pages for one exposure, on real 1084
F158 data (a deep field 7° from the north ecliptic pole). All numbers below
are from a run on 2026-12-13 with roman-mast-tools 1.0.0, on a 16-CPU node
with 8 workers and **no MAST token**. Reference:
[roman-phot.md](../reference/roman-phot.md).

Before you start: roman-phot needs STPSF and its data files for the
aperture correction ([INSTALL.md](../../INSTALL.md#for-roman-phot-stpsf-data-and-crds-required)).
Without them it stops at once and says what to install.

## 1. Say where outputs go

```bash
export ROMAN_PHOT_OUTPUT_ROOT=/data/phot
```

Or set it in a config file (`~/config.ini`, `./config.ini`, or
`--config FILE`; see `config/config.ini.example`):

```ini
[paths]
output_root = /data/phot
```

`$ROMAN_PHOT_OUTPUT_ROOT` wins over the config file. With neither, outputs
go to the current folder.

Each exposure lands in `/data/phot/<PPPPP>/exposures/<exp_label>/`. The
program-level tools later write next to it.

## 2. Check the selection, then run

```bash
roman-phot --visit-id 0108404003001008001 --list

# A quick test: two SCAs of one exposure
roman-phot --visit-id 0108404003001008001 --exposures 4 --scas 1,10 --workers 2

# The real thing: all 18 SCAs of exposure 4
roman-phot --visit-id 0108404003001008001 --exposures 4 --workers 8
```

The two-SCA test took 3 min 54 s and peaked at 3.1 GB.

`--list` shows the visit's four F158 exposures (2026-10-05, 297 s each,
PI Barclay) and its 72 `_cal.asdf` files, and says it searched
anonymously:

```
[roman_mast] No MAST token: anonymous access (public data only). ...
  1  0108404003001008001   1084   4     3    1    8    1     1  F158       18   264.04339   +72.99183 ...
  ...
  4  0108404003001008001   1084   4     3    1    8    1     4  F158       18   263.96299   +72.93993 ...
```

The full exposure took **8 min 21 s** (`timing.json`: `total_wall_s`
501), with the main process at 3.4 GB. The log, shortened:

```
[roman_phot] 1 exposure(s), 8 worker process(es)
[roman_phot] SCA 01 (WFI01): bkg=0.119  rms=0.0133  point=437  extended=2576  bright_star=135  depth5=25.68(ap)/26.62(psf)
[roman_phot] SCA 10 (WFI10): bkg=0.119  rms=0.0128  point=493  extended=2792  bright_star=123  depth5=25.67(ap)/26.63(psf)
  ... (18 SCAs)
[roman_phot] bkg map: 8×8 superpixels  source mask=31.6%  rms=0.0276
[roman_phot] point sources (6570 rows) -> .../0108404003001008001_0004_f158_point_sources.csv
[roman_phot] extended sources (41511 rows) -> ..._extended_sources.csv
[roman_phot] artifacts (17413 rows) -> ..._artifacts.csv
[roman_phot] bright stars (2623 rows) -> ..._bright_stars.csv
[roman_phot] predicted zodi (F158): 0.08808 MJy/sr; measured background / zodi = 1.34
[roman_phot] predicted background (rbt, day 277): 0.1157 MJy/sr = zodi 0.105 + galactic 0.00788 + thermal 0.00237; measured background / rbt = 1.02
[roman_nea] NEA ε/δ/ζ: 38.8 / 29.2 / 984 mas (1504 samples)
[roman_l4] L4 catalogs: 18/18 SCA(s) in .../l4
[roman_l4] SCA 10: 3386/9162 L4 sources matched; roman-phot point sources with an L4 match 90%; L4 − roman-phot (SNR > 50, n 185): psf +0.111, aper +0.002 mag
```

- `source mask=31.6%` is the share of pixels masked (sources, bad pixels)
  before the background map is fitted. About a third is normal here.
- `depth5` is the 5σ point-source depth of the SCA, aperture / PSF.
- `NEA` is the guiding jitter during the exposure, from the Engineering DB
  (no token needed). This early-October exposure guided much worse than
  December 1084 data (ε 3.2 mas on 2026-12-07).
- The `roman_l4` lines compare with the MAST L4 catalog of each SCA
  (fetched into `l4/`, see [l4-vs-roman-phot.md](l4-vs-roman-phot.md)):
  aperture magnitudes agree to 0.002 mag.

Warnings you can expect:

- `JPL Horizons unavailable ... using the geocentric Sun`: no network to JPL; pitch/roll come from astropy's Sun (within 0.5°).
- `the Engineering DB did not answer (503 ...)`: a MAST outage. NEA is left empty, the rest of the run is not affected; run again later for NEA.
- `no FAC telemetry ... (not guiding?)`: the EDB has no guiding data for that time. NEA is left empty.
- A download `attempt 1 failed (ConnectionError ...); retry`: MAST dropped a connection; the retry handles it.

On a small machine, 18 SCAs at once can be killed for memory: use fewer
`--workers`, or fewer `--scas` per call. A broken worker pool is rebuilt and
the SCAs retried; failed attempts are recorded in `…_errors.json`.

## 3. What came out

```
/data/phot/01084/
  exposures/0108404003001008001_0004_f158/
    …_point_sources.csv   …_extended_sources.csv   …_bright_stars.csv   …_artifacts.csv
    …_sources.csv  …_summary.csv  …_metadata.csv  …_timing.json  …_digest.json  …_mosaic_data.npz
    …_sca01_epsf.fits … …_sca18_epsf.fits  …_psf_fit.csv
    …_nea.csv  …_nea.png                              guiding jitter (when the EDB has it)
    …_l4.csv  l4/r…_wfiNN_f158_cat.parquet            MAST L4 catalogs and the match
    …_image_mosaic.png  …_stamp_mosaic.png  …_epsf_mosaic.png  …_source_mosaic.png
    …_bkg_mosaic_{fit,residual,full_fit,full_residual}.png  …_bkg_stamp_{fit,residual}.png
    …_zodi_mosaic.png  …_bkg_over_zodi_mosaic.png  …_rbt_mosaic.png  …_bkg_over_rbt_mosaic.png
    …_histograms.png  …_magnitudes.png
    overlays/…_sca{NN}_overlay.png                    one per SCA
    zoo/…_extended_zoo_p01.png …                      (5 pages here)
  image/  background/                                 links to the mosaics above, one
                                                      folder per kind, for flipping
                                                      through a program
```

`summary.csv`, one row per SCA (two of the 18):

| sca | n_point | n_extended | n_artifact | n_bright_stars | fwhm_psf | epsf_fwhm | bkg_fit_mjysr | zodi_mjysr | bkg_over_zodi | zp_ab |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 437 | 2576 | 714 | 135 | 1.50 | 1.72 | 0.119 | 0.088 | 1.35 | 25.28 |
| 10 | 493 | 2792 | 1363 | 123 | 1.50 | 1.72 | 0.119 | 0.088 | 1.35 | 25.28 |

How to read it:

- **Mostly galaxies.** 1084 is a deep extragalactic field, so there are
  about 6 extended rows for every point source.
- **Bright stars** are saturated stars measured on their wings with the
  ePSF. They are in their own table, not in the point sources.
- **Artifacts** are what the classifier screened out: mostly pieces of
  bright-star halos and spikes, plus hot pixels (`psf_flag` `too_sharp`).
- **`bkg_over_zodi` ≈ 1.35, background / rbt = 1.02**: zodiacal light
  alone underpredicts the sky; STScI's background model (zodi + galactic
  light + thermal) gets it within 2 %.
- **`zp_ab` = 25.28** comes from CRDS (`photmjsr` and the pixel area). If
  you ever see 27.5, the CRDS lookup failed and the magnitudes are not
  calibrated.
- **`fwhm_psf`** ran from 1.48 to 1.63 px over the 18 SCAs.

### The `pam` column: point sources on the pixel-area map

An L2 pixel holds surface brightness (MJy/sr). A star's flux is its summed
pixels times the pixel's area on the sky, and that area changes over an
SCA. roman-phot multiplies every point-source and bright-star flux by
`pam` = (pixel area at the star, from the exposure's WCS) / (the SCA's
nominal pixel area), and moves the magnitudes by −2.5 log10(`pam`), as
MAST's L4 catalogs do. Here `pam` runs from 0.977 to 1.018, mostly along
y: without it, magnitudes would drift by ~25 mmag from the bottom to the
top of every SCA. `--no-pam` turns it off. Extended sources are not
changed.

![L4 − roman-phot vs y on the SCA, without and with the pixel-area map](../img/pam_l4_1043.jpg)

*L4 − roman-phot (aperture) on 1043, without (left) and with (middle) the
pixel-area map, and the spread of the per-cell offsets within each SCA in
all 8 filters (right): 5–11 mmag → 1–3 mmag.*

## 4. Look before you trust it

- `…_image_mosaic.png`: the SCAs in their focal-plane layout at 1/2
  resolution. Check that every SCA is there and looks normal.
- `overlays/…_sca10_overlay.png`: the full SCA (4088 × 4496 px with the
  title and colour bar in MJy/sr). Point sources are drawn as circles,
  extended sources as squares and bright stars as red circles, with counts
  in the legend (493 / 2792 / 123 on SCA 10). Artifacts are not drawn. Zoom
  in on bright stars: their spikes should carry no extended squares.
- `zoo/…_extended_zoo_p01.png`: extended sources, brightest first, with
  their Kron ellipse and a label "SCA mag". Bright "galaxies" that are
  really star fragments, streaks or hot pixels show up here first.
- `background/coarse/…_bkg_mosaic_residual.png`: structure left after the
  background fit (stray light, glows).
- `…_epsf_mosaic.png` and `epsf_*` in the summary: the PSF of each SCA.
  Below is the one from the 18-SCA run of exposure 4 (re-run 2026-12-13 on
  an Apple M-series Mac, no token, `--workers 4`: 10 min 46 s, 50 704
  sources, no failed SCA). Each SCA's ePSF is built from 100 of its own
  stars: FWHM 1.72 px, EE50 1.14–1.27 px, EE80 2.60–2.77 px; the right
  panel overlays the 18 radial profiles, which agree to a few percent out
  to 12 px.

  <p align="center"><img src="../img/epsf_mosaic_1084_f158.jpg" width="760" alt="ePSF of each of the 18 SCAs of 1084 exposure 4 (F158), in focal-plane layout, with their radial profiles"></p>
- `…_nea.png`: the guiding during the exposure.

## Next

- Many exposures: run `roman-phot` per visit, or `roman-phot-batch` on SLURM
  ([program-catalog.md](program-catalog.md)).
- Merge them into one catalog: `roman-catalog`
  ([program-catalog.md](program-catalog.md)).
- Compare with the MAST L4 catalogs: [l4-vs-roman-phot.md](l4-vs-roman-phot.md).
- Vet the extended sources against each other:
  [zoo-artifacts.md](zoo-artifacts.md).
