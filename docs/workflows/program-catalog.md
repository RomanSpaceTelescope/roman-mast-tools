# Workflow: one catalog for a whole program

Run `roman-phot` on every exposure of a program, then merge the
per-exposure catalogs into one source list with `roman-catalog`. The example
uses the four F158 exposures of 1062 observation 5 (2 passes × 2
exposures, ~55" apart, 2026-09-29), SCAs 1 and 10. Reference:
[program-tools.md](../reference/program-tools.md).

## 1. Photometry of every exposure

On a workstation, one visit at a time:

```bash
for v in 0106201001001005001 0106201002001005001; do
    roman-phot --visit-id $v --exposures 1,2 --scas 1,10 --workers 2
done
```

The four exposures took about 3 minutes each. For a whole program (here 48
exposures × 18 SCAs) use the cluster:

```bash
export ROMAN_PHOT_ENV=/shared/roman/env.sh
slurm/submit.sh --visit-id '01062*'
```

See [`slurm/README.md`](../../slurm/README.md). A finished exposure has
`{exp_label}_timing.json`; rerunning skips it.

**Only use exposures with a good WCS.** A WCS error larger than the match
radius (0.25") splits every source in two. 1062 EP1 is good. The
`gaia_recovered_frac` check below catches bad ones; 1031 EP3 pass 3 gave
1–2 %.

## 2. Merge

```bash
roman-catalog /data/phot/01062 --list
```

```
  #  exp_label                      filter exp_start            catalogs
  1  0106201001001005001_0001_f158  F158   2026-09-29T04:13:10  point,bright_star,extended
  2  0106201001001005001_0002_f158  F158   2026-09-29T04:18:32  point,bright_star,extended
  3  0106201002001005001_0001_f158  F158   2026-09-29T07:11:23  point,bright_star,extended
  4  0106201002001005001_0002_f158  F158   2026-09-29T07:16:45  point,bright_star,extended
```

```bash
roman-catalog /data/phot/01062
```

```
[roman_catalog] 0106201001001005001_0001_f158: 5467 detections
[roman_catalog] WARNING 0106201001001005001_0001_f158: zp_ab = 27.5 (roman-phot fallback) on some SCAs; their fluxes are not calibrated
...
[roman_catalog] matched 21842 detections from 4 exposures into 7055 sources (r=0.25") in 0.4s
[roman_catalog] Gaia: 1258 sources (G<21.0) from 3 cell(s)
[roman_catalog] Gaia: 138 sources matched within 0.3" (1.0" for bright stars; epoch 2026-09-29T07:11:23)
[roman_catalog] 7055 rows x 30 columns -> /data/phot/01062/catalog/01062_catalog.csv
[roman_catalog] 21842 rows x 17 columns -> /data/phot/01062/catalog/01062_detections.csv
[roman_catalog] 7055 sources: 905 star, 5795 galaxy, 6297 seen more than once, 138 with a Gaia name
```

This took 9 s, nearly all of it Gaia.

**Keep every source with `--max-sources 0`.** Since 2026-10-01 the default
keeps only the 10,000 brightest sources (and their detections). The 7055
sources here fit under that cap. A full program does not: re-run on
2026-10-07, the default kept 10,000 of 116,912 sources from 12 exposures
of 1062 EP1 pass 1. Number counts, depth and faint-star trends need
`--max-sources 0`.

The Gaia archive is flaky. In this run one of the three cells failed
(`InvalidQueryError: Catalog 'dbo.gaia_source' is not recognized…`). In an
earlier run all three failed (`DALQueryError`), and the catalog was written
with no Gaia names. If that happens, run it again; finished cells are cached
in `catalog/gaia_cache/`.

## 3. Check the merge

`catalog/01062_exposures.csv`, one row per exposure:

| exposure | n_det | dra / ddec vs merged (mas) | dra / ddec vs Gaia (mas) | Gaia covered | `gaia_recovered_frac` |
|---|---|---|---|---|---|
| p1 exp 1 | 5467 | +1.7 / −2.9 | +7.5 / −1.0 | 94 | 0.81 |
| p1 exp 2 | 5485 | +0.6 / +0.7 | +4.1 / +1.2 | 94 | 0.82 |
| p2 exp 1 | 5503 | −2.5 / +1.3 | +1.2 / +1.1 | 90 | 0.79 |
| p2 exp 2 | 5387 | +0.2 / +0.9 | +3.2 / +0.4 | 90 | 0.79 |

Offsets of a few mas and ~80 % of Gaia stars (14 < G < 20) recovered: a good
WCS. A bad WCS shows up as a low `gaia_recovered_frac`. The median offsets
alone can look fine, because they come from chance matches.

## 4. Use it

```python
import pandas as pd
cat = pd.read_csv('/data/phot/01062/catalog/01062_catalog.csv')
stars = cat[cat['class'] == 'star']
print(stars[['roman_source_id', 'ra', 'dec', 'f158_mag', 'f158_mag_err',
             'f158_nobs', 'f158_chi2nu', 'gaia_name', 'gaia_g_mag']].head())
```

- `f158_flux`, `f158_flux_err` (µJy), `f158_mag`: the inverse-variance mean
  over exposures.
- `f158_nobs` counts the detections; `f158_chi2nu` is large for variables
  and outliers.
- `f158_<visit>_<exp>_flux` holds each exposure's own flux.
- NaN means not detected **or** not covered.
- `class` is the majority vote (`star`, `galaxy`, `ambiguous`). `star_frac`
  is the share of detections that were point-like.

With more filters in the program, each filter gets its own set of columns:
`f062_*`, `f106_*`, … . Choose subsets with `--filter`, `--pass` and so on;
these select exposure folders on disk and don't query MAST.

**Fluxes need `crds`.** Here every SCA used the fallback `zp_ab` = 27.5, so
the µJy values are not calibrated and can't be compared between filters.
Install `crds` (see [INSTALL.md](../../INSTALL.md)) before trusting colours.

## 5. Fill the gaps with forced photometry

A source has a flux only in the exposures where `roman-phot` detected it.
`roman-catalog-force` streams every covering SCA once more and measures
every catalog source in every exposure that covers it:

```bash
roman-catalog-force /data/phot/01062 --plan            # 216 SCA files for 12 exposures x 18 SCAs
roman-catalog-force /data/phot/01062 --workers 2       # -> catalog/forced/01062_catalog_forced.csv
```

On SCAs 9 and 10 of 1062 EP1 pass 1 (12 exposures, F106/F129/F158/F184),
stars with a flux in all four filters went from 41 % to 99 %. The new
fluxes are real sources below the detection threshold (median SNR 9–15);
at blank positions only ~1 % read above SNR 5. In the filled catalog:

- `f184_<visit>_<exp>_flux`: the blind flux, or the forced one where
  there was none (`01062_forced.csv` says which).
- `f184_forced_flux`, `f184_forced_mag`: the mean of the forced fluxes
  over every covering exposure, detected or not. Use these for colours.
- `f184_flux`, `f184_mag`: the blind means, as before.

Details: [reference/program-tools.md](../reference/program-tools.md#roman-catalog-force-fill-the-catalogs-gaps-with-forced-photometry).
