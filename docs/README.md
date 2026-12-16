# roman-mast-tools documentation

Start with the [README](../README.md) for installation, the token and every
workflow in short. The pages here have the full detail. The examples use
real commissioning programs (1024, 1043, 1062, 1084, the 1039/1063 ice
monitor) on production MAST, with the real output and how long it took.
The first audit was on 2026-10-01; this one, on 2026-10-07, covers every
tool on master.

## Workflows: step by step on real data

| Page | You want to... |
| --- | --- |
| [look-at-an-exposure.md](workflows/look-at-an-exposure.md) | find what was observed, get FITS, see it in DS9 or as a PNG, read the headers |
| [photometry.md](workflows/photometry.md) | run `roman-phot` on an exposure and judge the result |
| [program-catalog.md](workflows/program-catalog.md) | merge many exposures into one source catalog with Gaia names |
| [zoo-artifacts.md](workflows/zoo-artifacts.md) | decide which extended sources are real (ext-vet → zoo-force → zoo-align), and label them for roman-phot (zoo-label) |
| [epsf-1059.md](workflows/epsf-1059.md) | choose ePSF-library build options on 1059 (stars per zone, oversampling, `--zone-smooth`), compare with earlier ePSFs on held-out stars, look at every star |
| [trending.md](workflows/trending.md) | measure repeatability and throughput trends in a revisited field (1043) |
| [ice.md](workflows/ice.md) | from L2 to an ice growth rate per SCA and cell: data + dumo photometry, trend, thin-film ice model (1043) |
| [mosaics.md](workflows/mosaics.md) | put dithered exposures on one sky grid and pan around it in a browser (1084) |
| [pixel-clarity-colour.md](workflows/pixel-clarity-colour.md) | set colours by eye in Pixel Clarity, export the JSON, and make the full-resolution browser zoom and colour HiPS with them (any number of filters) |
| [ramps-to-l2.md](workflows/ramps-to-l2.md) | make L2 from L1 ramps on SLURM, use local L2, fit non-linearity (1024) |
| [telemetry.md](workflows/telemetry.md) | trend engineering telemetry, mark CARs, run the RCS ice monitor |
| [m13-light-curves.md](workflows/m13-light-curves.md) | use or reuse the M13 (1055) F146 light curves: what exists, how they were made, how good they are, where the code is |

## Reference: every option and output

| Page | Tools |
| --- | --- |
| [data-access.md](reference/data-access.md) | `roman-mast`, `roman-fits` (incl. L3 `--coadd`), `roman-asdf`, `roman-diff`/`roman-ratio`, `roman-metadata`, `roman-view-sca`, `--l2-dir`; selecting data; Python API; MAST quirks |
| [mast-watch.md](reference/mast-watch.md) | `roman-mast-watch`: what ran recently on MAST, a weekly Markdown log with DSS and L3 pictures (watchdog or `--once`) |
| [stacks-and-mosaics.md](reference/stacks-and-mosaics.md) | `roman-fits --stack` (repeats, reprojected dithers, drizzle, destripe), `roman-mosaic` (+ `--selfcal` detector pattern), `roman-stack-depth`, `roman-zoom`, `roman-hips`, `roman-group-batch` |
| [roman-color.md](reference/roman-color.md) | `roman-color` (RGB and grayscale; single SCA, focal plane, stacks, mosaic folders) |
| [roman-phot.md](reference/roman-phot.md) | `roman-phot`, `roman-phot-rezp` (fix older zeropoints), `roman-zp-correct` (WFI zp correction on finished outputs), `roman-zodi`, `roman-rbt`, grism/prism sky |
| [gdps.md](reference/gdps.md) | `roman-gdps`: grism spectral traces (x, y, wavelength per order) from the SSC GDPS optical model |
| [ssc-spec.md](reference/ssc-spec.md) | `roman-ssc-spec`: list, plot, export SSC prism `*_spec.asdf` spectra (flux, wav, edges, cutout box) |
| [epsf-library.md](reference/epsf-library.md) | `roman-epsf-lib`, `roman-epsf-lib-batch`, `roman-phot --epsf-lib` |
| [psf-grating.md](reference/psf-grating.md) | `roman-psf-grating` (grating spectra in saturated-star wings) |
| [halo.md](reference/halo.md) | `roman-halo` (remove saturated-star halos down to the background) |
| [clean.md](reference/clean.md) | `--clean` / `roman-clean` (mask bad pixels and fill saturated star cores for display) |
| [program-tools.md](reference/program-tools.md) | `roman-catalog`, `roman-catalog-plots`, `roman-trend`, `roman-sky`, `roman-ext-vet`, `roman-zoo-force`, `roman-zoo-align`, `roman-zoo-label`, `roman-zoo-trainer`, `roman-phot-batch` |
| [grating-spec.md](reference/grating-spec.md) | `roman-grating-spec` (clean grating spectrum of one bright star vs a stellar template) |
| [program-tools.md](reference/program-tools.md) | `roman-catalog`, `roman-l4`, `roman-catalog-plots`, `roman-trend`, `roman-sky`, `roman-stars`, `roman-ext-vet`, `roman-zoo-force`, `roman-zoo-align`, `roman-zoo-label`, `roman-zoo-trainer`, `roman-phot-batch` |
| [calibration-and-ops.md](reference/calibration-and-ops.md) | `roman-l1-batch`, `roman-lolo`, `roman-flat`, `roman-cmdlog`, `roman-phot-digest`, `roman-s3-check` |
| [telemetry.md](reference/telemetry.md) | `roman-telem`, `roman_telem_plot`, CAR bands, `--ice-monitor`, `roman-nea` (guiding NEA) |
| [internals.md](reference/internals.md) | modules, streaming, settings and environment variables, dependencies, other scripts, notebooks, tips, FAQ |
| [module-notes.md](reference/module-notes.md) | per-module developer notes: design decisions, defaults, test results, traps (the detail behind `CLAUDE.md`'s file map) |

Also: [INSTALL.md](../INSTALL.md), [DEVELOPMENT.md](../DEVELOPMENT.md),
[slurm/README.md](../slurm/README.md) (batch runs),
[notebooks/phot_products/README.md](../notebooks/phot_products/README.md)
(browsing outputs on the Roman Research Nexus).

## Known problems (checked 2026-10-07)

Every problem from the 2026-10-01 list is still there; none was fixed in
between. New ones are marked *new*. "Workaround" is what the pages above
recommend.

| Where | Problem | Workaround |
| --- | --- | --- |
| MAST | More than four search filters → `InvalidQueryError`; `--visit-id` with `--detector` → the visit ID is ignored | Use `--visit-id` (exact or wildcard) and `--scas` |
| `roman-phot` | On ≤ 8 GB machines the PNG render processes are killed for memory; catalogs are fine, PNGs missing (`render_errors` in `timing.json`) | Fewer SCAs per call; `--remake-mosaics` |
| `roman-phot` | Without `crds` every `zp_ab` is 27.5 and only a Python warning says so (nothing at all with `--quiet`); `crds` is not a dependency | Install `crds` |
| `roman-phot` | *new* `--uri-file F --no-bkg-mosaic` only draws image mosaics and measures nothing | Add `--no-image-mosaic`, or use `--l2-dir` |
| `roman-phot` | *new* `--no-pam` has no effect (the pixel-area map is never applied either way) | — |
| `roman-view-sca` | `--display mpl` can't save a PNG; `--bkg` without `--phot` crashes (`TypeError … 'poly_degree'`); `--bkg-poly-degree` does nothing | `--bkg --phot` works |
| `roman-fits` | `--to ds9 --no-catalog` crashes after streaming | Leave the catalog on |
| `roman-mast` | `--list` is silently read as `--list-kinds`; *new* `--list-kinds` is ignored by the other tools | Listing is `roman-mast`'s default |
| `--l2-dir` | *new* `--data-level 1` or `--kinds` ends in a traceback instead of a message | `_cal` files only |
| `roman-color` | `visit_id=` in a layer spec, and misspelled spec keys (*new*), are silently dropped, so the search runs without them | Use `observation=`, `visit=`, `exposure=` |
| `roman-color` | *new* `--gray` with `--exposure 1-2` co-adds, but the title and file name say exposure 1 (overwrites its PNG); RGB cache folders ignore visit, so `--from-cache` can pick the wrong visit | Separate `--out-dir` per selection |
| `roman-color` | *new* `--gray-hi-mjysr` / `--gray-hi-pct` / `--gray-lo-sigma` do nothing without a roman-phot summary on disk | Run `roman-phot` on the exposure first |
| `roman-catalog` | *new* `--max-sources` defaults to 10000, silently cutting big programs (10,000 of 116,912 sources on 1062 EP1 pass 1) | `--max-sources 0` |
| `roman-zoo-align` | `--nexus-dir` defaults to one developer's home folder | Always pass `--nexus-dir` |
| `roman-zoo-align` | *new* `--forced` finds no stamps since `roman-zoo-force` moved them into `analysis/forced/fieldNN/` | Symlink them up one level (see [zoo-artifacts.md](workflows/zoo-artifacts.md)) |
| `roman-phot-batch` | `plan` forces `--gaia`; `report` given the output root writes empty tables; `plan --snr-threshold` breaks the roman-phot call | `report --output-root <root>/<PPPPP>` |
| `roman-mosaic` | *new* `--from-tiles` on an unreadable folder exits 0; CSVs are written after the PNGs, so a PNG killed for memory loses them; `--bin 1` on a full field makes a PNG Pillow won't open | Crop with `--near`; use `roman-zoom` for full resolution |
| `roman-telem` | `--mnemonics` is read as `--mnemonics-file`, and the error text still suggests `--mnemonics`; *new* `python -m roman_telem_plot` can't read Parquet/HDF5 | Use `-m`; save CSV |
| `roman-telem --ice-monitor` | *new* 1039 passes 71–73 (from 2026-10-06) jump by up to 10 % with PD1 and PD2 disagreeing; not a known reset | `--ice-reset-after 11 57` |
| `roman-cmdlog` | *new* `roman-l1-batch`, `roman-zoom`, `roman-s3-check`, `roman_telem_plot` and `plot_prism_bkg_vs_pitch.py` are not logged | — |
| `roman-phot`, `roman-color` | *new* Every run prints `could not compute pitch/roll: roman_opup_tools is required for --pitch-roll` even without asking for it | Harmless; the title just has no pitch/roll |
| `download_all_scas.sh` | *new* Uses macOS `stat -f%z`; on Linux the "already cached" check fails and everything is downloaded again | — |

## External references

- [Roman User Documentation (RDox)](https://roman-docs.stsci.edu/)
- [MAST](https://mast.stsci.edu/) and [MAST API tokens](https://auth.mast.stsci.edu/token)
- [`roman_datamodels`](https://github.com/spacetelescope/roman_datamodels),
  [`romancal`](https://github.com/spacetelescope/romancal),
  [`photutils`](https://photutils.readthedocs.io/), [`astropy`](https://docs.astropy.org/),
  [`zodipy`](https://github.com/Cosmoglobe/zodipy)
- [SAOImage DS9](https://sites.google.com/cfa.harvard.edu/saoimageds9)
