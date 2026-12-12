# Workflow: photometry of an exposure with `roman-phot`

Catalogs, background maps and zoo pages for one exposure, on real 1062
F158 data. All numbers below are from a run on 2026-10-01 in an 8 GB
container with 2 workers. Reference: [roman-phot.md](../reference/roman-phot.md).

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
roman-phot --visit-id 0106201001001005001 --list

# A quick test: two SCAs of both exposures in the visit
roman-phot --visit-id 0106201001001005001 --exposures 1,2 --scas 1,10 --workers 2

# The real thing: all 18 SCAs of exposure 1
roman-phot --visit-id 0106201001001005001 --exposures 1
```

The two-SCA test took about 3 minutes per exposure. The log, for exposure 1:

```
[roman_phot] 2 exposure(s), 2 worker process(es)
[roman_phot] output directory: /data/phot/01062/exposures/0106201001001005001_0001_f158/
[roman_phot] SCA 10 (WFI10): bkg=0.174  rms=0.0159  point=339  extended=2330  bright_star=83
[roman_phot] SCA 01 (WFI01): bkg=0.19  rms=0.0186  point=287  extended=2355  bright_star=73
[roman_phot] bkg map: 8×8 superpixels  source mask=32.8%  rms=0.02715
[roman_phot] point sources (626 rows) -> .../0106201001001005001_0001_f158_point_sources.csv
[roman_phot] extended sources (4685 rows) -> ..._extended_sources.csv
[roman_phot] artifacts (1612 rows) -> ..._artifacts.csv
[roman_phot] bright stars (156 rows) -> ..._bright_stars.csv
[roman_phot] predicted zodi (F158): 0.1027 MJy/sr; measured background / zodi = 1.78
```

Each SCA took about 65 s (15 s of streaming, 7.5 s of background) and peaked
at 1.7 GB. `source mask=32.8%` in the `bkg map` lines is the share of pixels
masked (sources, bad pixels) before the background map is fitted; a third
is normal for this field.

Warnings you can expect:

- `stpsf not available`: no STPSF aperture correction (factor 1.0).
- `JPL Horizons unavailable ... using the geocentric Sun`: no network to JPL; pitch/roll come from astropy's Sun (within 0.5°).
- The CRDS zeropoint lookup failing: `zp_ab` = 27.5 (see below).

With 18 SCAs on a small machine, workers can be killed for memory. On the
second exposure here the pool broke once
(`worker pool broke (no SCAs completed successfully); rebuilding`), and the
retry finished with identical catalogs. The failed attempt is still recorded
in `…_errors.json`.

## 3. What came out

```
/data/phot/01062/
  exposures/0106201001001005001_0001_f158/
    …_point_sources.csv   …_extended_sources.csv   …_bright_stars.csv   …_artifacts.csv
    …_sources.csv  …_summary.csv  …_metadata.csv  …_timing.json  …_mosaic_data.npz
    …_sca01_epsf.fits  …_sca10_epsf.fits  …_psf_fit.csv
    …_zoo_stamps.fits                                 (only with --zoo-stamps-fits)
    …_image_mosaic.png  …_stamp_mosaic.png  …_epsf_mosaic.png  …_source_mosaic.png
    …_bkg_mosaic_{fit,residual,full_fit,full_residual}.png  …_bkg_stamp_{fit,residual}.png
    …_zodi_mosaic.png  …_bkg_over_zodi_mosaic.png  …_rbt_mosaic.png  …_bkg_over_rbt_mosaic.png
    …_histograms.png  …_magnitudes.png
    overlays/…_sca{NN}_overlay.png
    zoo/…_extended_zoo_p01.png …                      (400 sources per page)
  image/  image/postage-stamp/                         links to the mosaics above,
  background/{coarse,full_fit,full_residual,zodi}/     one folder per kind,
  background/postage-stamp/stamp_{fit,residual}/       for flipping through a program
```

**Did the pictures get made?** The PNGs are drawn in a separate process pool
after the catalogs are written. In the 2-SCA, 2-worker test above, every
render task was killed for memory: the catalogs and
`timing.json` were written, the PNGs were not, and the links in `image/` and
`background/` pointed at nothing. The log shows
`WARNING: render task failed: …`, and `timing.json` lists them under
`render_errors`. The same exposure with **one SCA and `--workers 1`** drew
all of them (1 min 25 s). On a small machine, run fewer SCAs per call. To
redraw only the background mosaics, use `--remake-mosaics …_mosaic_data.npz`.

`summary.csv`, one row per SCA:

| sca | n_point | n_extended | n_artifact | n_bright_stars | fwhm_psf | epsf_fwhm | bkg_fit_mjysr | zodi_mjysr | bkg_over_zodi | zp_ab |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 287 | 2355 | 1035 | 73 | 1.53 | 1.60 | 0.190 | 0.103 | 1.85 | 27.5 |
| 10 | 339 | 2330 | 577 | 83 | 1.53 | 1.60 | 0.174 | 0.103 | 1.70 | 27.5 |

Re-checked on 2026-10-07 with the current code (SCA 10 only,
`--workers 1`, 1 min 25 s): 339 point, 2329 extended, 83 bright stars,
background / zodi 1.7. The run now also predicts the total sky with the
STScI background model (zodi + galactic light + thermal = 0.131 MJy/sr),
and logs `measured background / rbt = 1.33`; see
[roman-phot.md](../reference/roman-phot.md#predicted-total-sky-roman-rbt).

How to read it:

- **Mostly galaxies.** 1062 is a high-latitude field (b = −48°), so about 9
  extended rows for every point source is expected.
- **Bright stars** are saturated stars measured on their wings with the
  ePSF. They are in their own table, not in the point sources.
- **Artifacts** are what the classifier screened out. Here they are mostly
  pieces of bright-star halos and spikes, plus hot pixels (`psf_flag`
  `too_sharp`).
- **`bkg_over_zodi` ≈ 1.7–1.85**: the sky is brighter than zodiacal light
  alone predicts.
- **`zp_ab` = 27.5** is the fallback used when the `crds` package is
  missing. Calibrated magnitudes need `crds` installed; see
  [INSTALL.md](../../INSTALL.md).

## 4. Look before you trust it

- `…_image_mosaic.png`: the SCAs in their focal-plane layout at 1/2
  resolution. Check that every SCA is there and looks normal.
- `overlays/…_sca10_overlay.png`: the full SCA (4088 × 4496 px with the
  title and colour bar in MJy/sr). Point sources are drawn as circles,
  extended sources as squares and bright stars as red circles, with counts
  in the legend (339 / 2330 / 83 on SCA 10). Artifacts are not drawn. Zoom
  in on bright stars: their spikes should carry no extended squares.
- `zoo/…_extended_zoo_p01.png`: every extended source, brightest first,
  with its Kron ellipse and a label "SCA mag" (page 1 of 6 for SCA 10: 2282
  objects, mag 19.1 down to 24.2). Bright "galaxies" that are really star
  fragments, streaks or hot pixels show up here first.
- `background/coarse/…_bkg_mosaic_residual.png`: structure left after the
  background fit (stray light, glows).
- `…_epsf_mosaic.png` and `epsf_*` in the summary: the PSF of each SCA.

## 5. Same SCA, different exposure

The second F158 exposure of pass 2 (`0106201002001005001`, exposure 2)
gave SCA 1 a measured PSF FWHM of **1.83 px**, against 1.51–1.53 px for
every other exposure and SCA here. With the wider PSF, 773 rows were
classified as point sources instead of ~290. When counts jump like this, look
at `fwhm_psf` and the ePSF first. The overlays show whether it is the
optics, the guiding or the classifier.

## Next

- Many exposures: run `roman-phot` per visit, or `roman-phot-batch` on SLURM
  ([program-catalog.md](program-catalog.md)).
- Merge them into one catalog: `roman-catalog`
  ([program-catalog.md](program-catalog.md)).
- Vet the extended sources against each other:
  [zoo-artifacts.md](zoo-artifacts.md).
