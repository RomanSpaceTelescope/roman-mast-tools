# ePSF library: `roman-epsf-lib`, `roman-epsf-lib-batch`, `roman-phot --epsf-lib`

By default `roman-phot` builds each SCA's effective PSF (ePSF) from that
exposure's own stars: one ePSF per SCA, from at most 100 stars, and nothing
at all on sparse fields. An **ePSF library** is built once from exposures
you choose and then used for every run: 9 ePSFs per filter and SCA (a 3x3
grid of zones), each from up to 200 stars taken in turn from every exposure
collected. It can be added to as new data come in.

Back to [roman-phot.md](roman-phot.md).

---

## The three steps

```bash
# 1. Collect clean stars from exposures you trust (catalogs unchanged).
roman-phot --program 1043 --execution-plan 3 --pass 1 --observation 4 --epsf-lib-add ~/epsf_lib
# 2. Build (or rebuild) the library and its report.
roman-epsf-lib build ~/epsf_lib --workers 4
roman-epsf-lib status ~/epsf_lib                                  # what is collected and built
# 3. Detect and PSF-fit with it (and keep collecting for the next build).
roman-phot --visit-id 0106201001001005001 --epsf-lib ~/epsf_lib --epsf-lib-add ~/epsf_lib
```

**Collecting** (`roman-phot --epsf-lib-add LIB`) saves the stars the
exposure's own ePSF uses: on the stellar locus, SNR ≥ 50, isolated, no
masked pixel near the core, up to 40 per zone (the brightest). Each
exposure and SCA becomes one file, `LIB/stars/FILTER/scaNN/<exp_label>.fits`,
so parallel jobs never write the same file. The files are kept, so running
`build` again after collecting more exposures augments the library.

**Building** (`roman-epsf-lib build LIB`) makes one ePSF per zone from up to
`--max-stars` stars, taken in turn from each exposure so a new exposure
counts as much as old ones. Stars the first model fits much worse than the
rest of their zone (blends, cosmic rays) are dropped and the zone is rebuilt.
A zone with fewer than `--min-stars` stars gets the whole-SCA ePSF. The
finished library is then fitted to every star collected, for the report.

**Using** (`roman-phot --epsf-lib LIB`):

- **PSF photometry:** each star is fitted with the library ePSF interpolated
  to its position (bilinear between the 4 nearest zone centres; held
  constant beyond the outer zone centres, ~680 px from the edges). No
  per-exposure ePSF is built.
- **Detection:** point sources are detected with the middle zone's ePSF as
  the smoothing kernel (a matched filter) instead of the `--fwhm` Gaussian.
  The threshold is scaled so pure noise crosses it as often as before.
  `--no-epsf-lib-detect` keeps the Gaussian.
- **Classification** still measures the PSF width and stellar locus on the
  exposure, and the flux scale (`psf_flux_scale`) is still measured on the
  exposure's stars.
- SCAs or filters missing from the library fall back to the exposure ePSF,
  with a warning; `epsf_source` in `summary.csv` says which was used.

## `roman-epsf-lib build` options

| Option | Default | What it means |
| --- | --- | --- |
| `LIB` | | Library folder |
| `--filters F …`, `--scas N …` | all | Build only these filters / SCAs |
| `--programs P …` | all | Use stars from these programs only |
| `--exclude EXP …` | | Leave out exposures whose label starts with any of these (a visit ID, or one the report flags) |
| `--since`, `--until YYYY-MM-DD` | | Only exposures taken in this date range (e.g. one library per focus epoch) |
| `--max-stars N` | 200 | Stars per zone, taken in turn from each exposure |
| `--min-stars N` | 15 | Zones with fewer stars use the whole-SCA ePSF |
| `--oversampling N` | 2–4 | ePSF oversampling (default: from the star count) |
| `--maxiters N` | 5 | EPSFBuilder iterations |
| `--smoothing K` | `quartic` | EPSFBuilder's smoothing kernel at each iteration: `quartic`, `quadratic` or `none` |
| `--reject FLAG …` | | Also drop stars that `inspect` flags (`neighbour`, `core_hit`, `masked_core`) under the first model, then rebuild. Without it only the residual outliers go |
| `--out DIR` | | Write the ePSFs and the report to `DIR/epsf` and `DIR/report` instead of into the library (the stars still come from `LIB`), so builds with different options sit side by side for `compare` |
| `--workers N` | 1 | Build N (filter, SCA) pairs at once, one process each (~0.5–1 GB each) |
| `--quiet` | | Less output |

`roman-epsf-lib status LIB` lists, per filter and SCA, the exposures and
stars collected, their programs, and when the ePSF was built.

## Comparing ePSFs: `roman-epsf-lib compare`

Fits several ePSF models to the same stars, the way roman-phot fits them
(7x7 box, free position and flux), and reports how well each one does. Use
stars from exposures that no build used (`build --exclude`), so the test is
out of sample.

```bash
roman-epsf-lib compare LIB --filter F158 --scas 10 --exposures <held-out labels> \
    --model new=BUILD_DIR --model old=OLD_LIB \
    --model exposure=own:<roman-phot output folder> --ref new --out CMP
```

| Model spec | What it means |
| --- | --- |
| `NAME=DIR` | An ePSF library, or a `build --out DIR` |
| `NAME=FILE.fits` | One ePSF for the whole SCA: a roman-phot `{exp}_scaNN_epsf.fits` (or a library cube file) |
| `NAME=own:ROOT` | Each star's own exposure ePSF from the roman-phot outputs under `ROOT`: what roman-phot does without a library. This is in-sample (the exposure's ePSF was built from some of these stars) |

Only stars that every model fits are used. Outputs in `CMP/`:

| File / column | What it means |
| --- | --- |
| `compare_F_zones.csv` | One row per model × SCA × zone (zone −1 = whole SCA) |
| `chi2r_med`, `resid_frac`, `core_resid` | As in `psf_fit.csv` (7x7 box) |
| `wing_resid` | Summed \|median normalised residual\| over the rest of the 23x23 box, with the flux from the 7x7 fit: errors in the wings and halo |
| `flux_rstd_pct` | Robust scatter (%) of ePSF flux / 4 px aperture flux over stars with SNR ≥ 200: what a wrong model costs star by star |
| `zone_offset_pct` | Spread (%) of that ratio's median between zones: what a model without position dependence costs |
| `compare_F_exposures.csv` | The same per held-out exposure |
| `compare_F_shape.csv` | Per zone centre: EE50/EE80/ellipticity of the model, `neg_frac` (negative flux), and `diff_rms_pct` / `diff_max_pct`, the difference from the `--ref` model on the native pixel grid (% of its peak) |
| `compare_F_summary.png` | The whole-SCA numbers per model, in the order given |
| `compare_F_scaNN_resid.png` | Each model (log) and its median residual image over the held-out stars |

## Looking at every star: `roman-epsf-lib inspect`

```bash
roman-epsf-lib inspect LIB --filter F158 --scas 10 [--model BUILD_DIR] [--max-pages 3]
```

Fits the built library to every star collected and draws contact sheets,
100 stars per page, worst first: the stamp (asinh) and its residual
(data − model) / flux at ±1 %. Flagged stars have a red frame. Writes
`inspect_F_scaNN_pNN.png` and `inspect_F_scaNN_stars.csv` (per star: SNR,
χ²ᵣ, summed residual, flag numbers) to `MODEL/report/inspect/`.

| Flag | What it means |
| --- | --- |
| `outlier` | Summed \|residual\| in the 7x7 box above the build's own rejection limit (the build drops these) |
| `neighbour` | A residual peak more than 3 px from the star above 6σ and above 1 % of the star's peak pixel: a companion, a diffraction spike or a cosmic ray in the stamp |
| `core_hit` | A pixel within 3 px above 10σ on a star fitted 2× worse than its zone's median: a close double or a cosmic ray on the core |
| `masked_core` | A masked pixel in the central 7x7 |
| `fit_failed` | The fit did not converge |

## Outputs

```
LIB/stars/FILTER/scaNN/<exp_label>.fits     star stamps + weights, one file per exposure and SCA
LIB/epsf/FILTER/scaNN.fits                   cube of 9 ePSFs + ZONES and EXPOSURES tables
LIB/report/FILTER_zones.csv                  per zone: stars used and rejected, EE50/EE80/FWHM/ellipticity, fit quality
LIB/report/FILTER_exposures.csv              each contributing exposure's stars fitted with the library
LIB/report/FILTER_rejected.csv               every star dropped from the build, with its residual
LIB/report/FILTER_epsf_grid.png              the 9 ePSFs of each SCA, with EE50 per zone
LIB/report/history.csv                       one row per (filter, SCA) per build
```

In `FILTER_exposures.csv`, `resid_high` marks an exposure whose PSF differs
from the rest (e.g. after a focus change); drop it with `--exclude`. This
check is in-sample (the library was partly built from that exposure's
stars), so it catches an odd exposure but understates errors.

## Fit quality in every run

Every `roman-phot` run that fits PSFs, library or not, reports how well the
ePSF fits that exposure's point sources with SNR ≥ 50 in the 7x7 box.

`{exp_label}_psf_fit.csv`, one row per SCA zone (zone −1 = whole SCA):

| Column | What it means |
| --- | --- |
| `n_fit` | Stars used |
| `chi2r_med` | Median reduced χ² |
| `resid_frac` | Summed \|median normalised residual\| over the 7x7 box: the fraction of flux the model gets systematically wrong |
| `core_resid` | Median residual in the central pixel: > 0 the model is broader than these stars, < 0 sharper |
| `n_outlier` | Stars with a large residual of their own |
| `dx_med`, `dy_med` | Fitted minus catalogue position (px) |
| `lib_chi2r_med`, `lib_resid_frac` | The library's own build values for that zone (with `--epsf-lib`) |
| `flag` | `resid_high` (above 5 %, and with a library also above 2× its value), `chi2_high` (above 2× the library's χ²), `few_stars` (fewer than 5 stars) |

Summary columns: `epsf_source`, `psf_fit_chi2r`, `psf_fit_resid`,
`psf_fit_n_flagged`.

Zone values are medians over the stars in that zone. On sparse fields
(1062: 6–13 stars per zone) they are noisy at the 1–2 % level; the whole-SCA
row is the steadier number.

## Results (F158, SCAs 9 and 10, 2026-10-02)

Library from 1043 EP3 pass 1 obs 4 exposures 1–3 (1080 stars per SCA),
tested on the held-out exposure 4 and on 1062 EP1 pass 1 obs 5 visit 1 (a
sparse galaxy field):

- **Without `--epsf-lib` nothing changes:** catalogs are byte-identical.
- **Better fits:** on 1043 exposure 4, median χ²ᵣ 1.98 → 1.15 (SCA 9) and
  1.72 → 1.18 (SCA 10); whole-SCA residual 1.4 % → 0.5 % and 1.1 % → 0.45 %.
  The worst zone, an SCA 9 corner, 5.0 % → 0.9 %: EE50 runs from 1.28 to
  1.35 px across SCA 9, which one ePSF per SCA can't follow.
- **Unsaturated magnitudes hardly move:** < 0.003 mag (median) at mag 18–24,
  and repeatability is about the same (0.0083 vs 0.0081 mag at 20–22).
- **Saturated stars move most on sparse fields:** on 1062, bright stars at
  mag 16–18 come out 0.07–0.13 mag brighter, with χ²ᵣ 160–235 → 30–40. On
  1043 they shift +0.01 to +0.03 mag. Which is right has not been checked
  against Gaia.
- **Detection finds more, fainter sources:** on 1043 point sources +1–6 %,
  extended +25–30 % (new rows median mag 25.3); only 24–35 % of the new rows
  repeat in ≥ 2 of the other 3 exposures (vs 52–71 % for the default). On
  1062 point +20 %, extended +17–25 %, 60–71 % repeating. Use
  `--no-epsf-lib-detect` if that is too deep.
- **Augmenting works:** adding the two 1062 exposures and rebuilding grew
  zones from ~110 to 160–187 stars from 6 exposures, none flagged.

## Results on 1059 (F158 SCAs 1 and 10, F062 SCA 10, 2026-10-24)

The option sweep and the comparison with earlier ePSFs are in
[workflows/epsf-1059.md](../workflows/epsf-1059.md). In short: 600 stars
per zone at oversampling 4 with `--zone-smooth 1` fits held-out stars 2.5–5×
better (χ²ᵣ) than roman-phot's per-exposure ePSF and halves to thirds the
star-to-star flux scatter; dropping flagged stars (`--reject`) makes the
wings worse.

## Many filters and SCAs: `--workers` or SLURM

Each (filter, SCA) builds on its own in about half a minute to a minute, so
a library of 8 filters × 18 SCAs takes over two hours in one process. On 2026-10-06, 8 SCAs of one filter
took 186 s in one process and 56 s with `--workers 4`. The output is the same
either way.

On a cluster, `slurm/submit_epsf_lib.sh` builds each (filter, SCA) as its
own SLURM array task and writes the same report at the end:

```bash
ROMAN_PHOT_ENV=/shared/roman/env.sh slurm/submit_epsf_lib.sh /shared/roman/epsf_lib                  # everything collected
ROMAN_PHOT_ENV=/shared/roman/env.sh slurm/submit_epsf_lib.sh /shared/roman/epsf_lib --filters F158 F213  # build options pass through
ROMAN_PHOT_ENV=/shared/roman/env.sh slurm/submit_epsf_lib.sh --retry $ROMAN_PHOT_OUTPUT_ROOT/_runs/epsf-lib-<time>  # rerun what failed
```

The script runs `roman-epsf-lib-batch` in three steps; you can also run them
by hand:

| Step | What it does |
| --- | --- |
| `roman-epsf-lib-batch plan --manifest M LIB [build options] [--chunk N]` | Lists the (filter, SCA) pairs that have star files into a manifest; the last line printed is the number of array tasks |
| `roman-epsf-lib-batch run --manifest M [--index I]` | Builds task I's pair(s) into `LIB/epsf/` (`--index` defaults to `$SLURM_ARRAY_TASK_ID`) |
| `roman-epsf-lib-batch report --manifest M` | Writes `LIB/report/` from every pair that built (`history.csv` once per build, even if the report runs again), plus `epsf_summary.csv` (one row per pair: `ok` / `empty` / `failed` / `missing`, stars, seconds, peak memory) and `retry.txt` in the run folder |

Knobs (environment): `CHUNK` pairs per task (1), `THROTTLE` concurrent tasks
(64), `CPUS` / `MEM` / `TIME` per task (1 / 8G / 1 h), `PARTITION`,
`RUN_ROOT` (`$ROMAN_PHOT_OUTPUT_ROOT/_runs`). More in
[`slurm/README.md`](../../slurm/README.md#epsf-library-one-task-per-filter-and-sca).

## Things to know

- **Storage:** about 1.8 MB per SCA per exposure collected (~33 MB for an
  18-SCA exposure, ~3 GB for 100 exposures).
- **Memory:** a build worker needs ~0.25 GB plus ~8 kB per star collected on
  its SCA. The fit-quality pass runs 5000 stars at a time; with more than
  5000 stars on an SCA the report's zone numbers change by ~1e-11 compared
  with one pass (82 650 stars on one SCA: peak 0.88 GB instead of 3.05 GB).
- **Run time with the library:** each detection pass takes ~2 s longer (the
  ePSF kernel is not separable), but the ~5 s per-SCA ePSF build is skipped.
- **Don't run two builds of the same library at once** (local or SLURM):
  they write the same `LIB/epsf/` files.
- **With `CHUNK` > 1**, a retry reruns the whole task, including pairs that
  were already fine.
- **Time dependence:** a rebuild mixes every exposure collected. If the PSF
  changes (focus updates), keep one library per epoch with `--since` /
  `--until`, or separate folders.
- The SLURM scripts were tested with a stand-in `sbatch` only, not on a real
  cluster (2026-10-06).
