# Workflow: one catalog for a whole program

Run `roman-phot` on every exposure of a program, then merge the
per-exposure catalogs into one source list with `roman-catalog`. The example
uses the four F158 exposures of 1084 visit 0108404003001008001 (execution
plan 4, pass 3, observation 8; 2026-10-05), all 18 SCAs. The four exposures
are four dither positions about 3′ apart, so most sources fall on different
pixels in each. Exposure 4 is the one in [photometry.md](photometry.md).
Every number below is from a run on 2026-12-13 with no MAST token.
Reference: [program-tools.md](../reference/program-tools.md).

## 1. Photometry of every exposure

One exposure per call (here one SLURM task each, 16 CPUs, 96 GB):

```bash
for e in 1 2 3 4; do
    roman-phot --visit-id 0108404003001008001 --exposures $e --workers 8 --zoo-stamps-fits
done
```

Each exposure took 10 min and gave 6570–6786 point sources.
`--zoo-stamps-fits` is only needed for `roman-zoo-align`
([zoo-artifacts.md](zoo-artifacts.md)). For a whole program (1084 has
hundreds of exposures) use the cluster:

```bash
export ROMAN_PHOT_ENV=/shared/roman/env.sh
slurm/submit.sh --visit-id '01084*'
```

See [`slurm/README.md`](../../slurm/README.md). A finished exposure has
`{exp_label}_timing.json`; rerunning skips it.

**Only use exposures with a good WCS.** A WCS error larger than the match
radius (0.25") splits every source in two. The `gaia_recovered_frac` check
below catches bad ones; 1031 EP3 pass 3 gave 1–2 %.

## 2. Merge

```bash
roman-catalog /data/phot/01084 --list
```

```
[roman_catalog] these exposures span PA_V3 263.65-263.89 deg, all meridian convergence between pointings (one roll)
  #  exp_label                      EP   P   O filter exp_start              PA_V3  catalogs
  1  0108404003001008001_0001_f158   4   3   8 F158   2026-10-05T16:52:00   263.89  point,bright_star,extended
  2  0108404003001008001_0002_f158   4   3   8 F158   2026-10-05T17:06:32   263.72  point,bright_star,extended
  3  0108404003001008001_0003_f158   4   3   8 F158   2026-10-05T17:12:51   263.65  point,bright_star,extended
  4  0108404003001008001_0004_f158   4   3   8 F158   2026-10-05T17:19:07   263.81  point,bright_star,extended
```

```bash
roman-catalog /data/phot/01084
```

```
[roman_catalog] 0108404003001008001_0001_f158: 51123 detections
[roman_catalog] 0108404003001008001_0002_f158: 51312 detections
[roman_catalog] 0108404003001008001_0003_f158: 50939 detections
[roman_catalog] 0108404003001008001_0004_f158: 50704 detections
[roman_catalog] matched 204078 detections from 4 exposures into 85485 sources (r=0.25") in 0.6s
[roman_catalog] Gaia: 8184 sources (G<21.0) from 11 cell(s)
[roman_catalog] Gaia: 2471 sources matched within 0.3" (1.0" for bright stars; epoch 2026-10-05T17:12:51)
[roman_catalog] kept 10000 sources (--max-sources; brightest dropped peak flux 11.22 uJy)
[roman_catalog] 10000 rows x 54 columns -> /data/phot/01084/catalog/01084_catalog.csv
[roman_catalog] 24967 rows x 25 columns -> /data/phot/01084/catalog/01084_detections.csv
[roman_catalog] 10000 sources: 4749 star, 5095 galaxy, 7782 seen more than once, 2450 with a Gaia name
```

This took 18 s, most of it Gaia.

**Keep every source with `--max-sources 0`.** The default keeps only the
10,000 brightest sources (and their detections). Here that dropped 75,485 of
the 85,485 sources: everything fainter than 11.2 µJy (about mag 21.3).
Number counts, depth and faint-star trends need `--max-sources 0`.

The Gaia archive is sometimes flaky. If a cell fails
(`InvalidQueryError` or `DALQueryError`), the catalog is still written,
with fewer or no Gaia names. Run it again; finished cells are cached in
`catalog/gaia_cache/`.

## 3. Check the merge

`catalog/01084_exposures.csv`, one row per exposure:

| exposure | n_det | dra / ddec vs merged (mas) | dra / ddec vs Gaia (mas) | Gaia covered | `gaia_recovered_frac` |
|---|---|---|---|---|---|
| exp 1 | 6316 | −3.0 / +1.2 | +0.0 / −13.0 | 1196 | 0.87 |
| exp 2 | 6247 | +1.2 / +0.1 | +6.0 / −14.3 | 1179 | 0.87 |
| exp 3 | 6178 | +0.1 / −1.8 | +3.8 / −19.2 | 1198 | 0.87 |
| exp 4 | 6226 | +1.5 / +0.3 | +4.8 / −16.5 | 1183 | 0.87 |

(`n_det` counts the detections kept with the 10,000 sources.)

- The exposures agree with each other to 3 mas, and 87 % of the Gaia stars
  they cover (14 < G < 20) are recovered: a good WCS.
- All four sit 13–19 mas south of Gaia. A shift shared by every exposure
  does not split sources; it is the absolute astrometry of the L2 WCS.
- A bad WCS shows up as a low `gaia_recovered_frac`. The median offsets
  alone can look fine, because they come from chance matches.

`roman-catalog-plots /data/phot/01084` (4 s) draws number counts, depth,
repeatability, the Gaia comparison and a sky map into
`analysis/catalog_plots/`. With one filter there is no colour–magnitude
diagram. Its `01084_summary.csv`: 5σ depth 25.4 (stars) and 25.1
(galaxies), repeatability floor 14 mmag, over 741 arcmin².

## 4. Use it

```python
import pandas as pd
cat = pd.read_csv('/data/phot/01084/catalog/01084_catalog.csv')
stars = cat[cat['class'] == 'star']
print(stars[['roman_source_id', 'ra', 'dec', 'f158_mag', 'f158_mag_err',
             'f158_nobs', 'f158_chi2nu', 'gaia_name', 'gaia_g_mag']].head())
```

- `f158_flux`, `f158_flux_err` (µJy), `f158_mag`: the inverse-variance mean
  over exposures. `f158_aper_*` and `f158_psf_*` are the same for the
  aperture and PSF fluxes alone.
- `f158_nobs` counts the detections; `f158_chi2nu` is large for variables
  and outliers.
- `f158_<visit>_<exp>_flux` holds each exposure's own flux.
- NaN means not detected **or** not covered.
- `class` is the majority vote (`star`, `galaxy`, `ambiguous`). `star_frac`
  is the share of detections that were point-like.

With more filters in the program, each filter gets its own set of columns:
`f062_*`, `f106_*`, … . Choose subsets with `--filter`, `--pass` and so on;
these select exposure folders on disk and don't query MAST.

The fluxes are calibrated: `roman-phot` took its zeropoints from CRDS
(`zp_ab` ≈ 25.28 on every SCA here), and point-source fluxes include the
pixel-area correction (`pam` column in the exposure catalogs). If `zp_ab` is
27.5 on an SCA, the CRDS lookup failed there and its fluxes are not
calibrated; `roman-catalog` warns about it.

## 5. Fill the gaps with forced photometry

A source has a flux only in the exposures where `roman-phot` detected it.
`roman-catalog-force` streams every covering SCA once more and measures
every catalog source in every exposure that covers it:

```bash
roman-catalog-force /data/phot/01084 --plan          # 72 SCA files cover 27043 source x exposure pairs
roman-catalog-force /data/phot/01084 --workers 4     # -> catalog/forced/01084_catalog_forced.csv
```

```
[roman_catalog_force] 26981 forced measurements in 72 SCA files, 2014 where the source was not detected (1644 usable)
[roman_catalog_force] 1644 per-exposure gaps filled for 929 of 10000 sources -> .../catalog/forced/01084_catalog_forced.csv
[roman_catalog_force] forced/blind aper flux, same stars (SNR >= 50): median 1.0018 (SCA files 0.9946-1.0088)
[roman_catalog_force] forced/blind psf flux, same stars (SNR >= 50): median 0.9799 (SCA files 0.9269-0.9948); forced ePSF fluxes divided by it
```

It took 10.5 min (about 35 s per SCA file, 4 at a time) and 4.9 GB.
`--plan` also prints the SCA files one per line, and the
`--array=0-71` to run them as a SLURM array instead.

- Forced and blind aperture fluxes of the same bright stars agree to
  0.2 %. The forced PSF fluxes come out 2 % lower (up to 7 % on one SCA
  file) and are divided by that ratio, so the two kinds match.
- Only 929 of the 10,000 sources needed filling: they are the brightest
  10,000, so most were detected in every exposure. With
  `--max-sources 0` many more faint sources get gaps filled.

In the filled catalog:

- `f158_<visit>_<exp>_flux`: the blind flux, or the forced one where
  there was none (`01084_forced.csv` says which).
- `f158_forced_flux`, `f158_forced_mag`: the mean of the forced fluxes
  over every covering exposure, detected or not. Use these for colours.
- `f158_flux`, `f158_mag`: the blind means, as before.

Details: [reference/program-tools.md](../reference/program-tools.md#roman-catalog-force-fill-the-catalogs-gaps-with-forced-photometry).
