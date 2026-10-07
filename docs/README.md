# roman-mast-tools documentation

Start with the [README](../README.md) for installation, the token and a
five-minute tour. The examples use program 1062 (2026-09-29) and were run
against production MAST on 2026-10-01; each shows the real output and how
long it took.

## Workflows: step by step on real data

| Page | You want to... |
| --- | --- |
| [look-at-an-exposure.md](workflows/look-at-an-exposure.md) | find what was observed, get FITS, see it in DS9 or as a PNG, read the headers |
| [photometry.md](workflows/photometry.md) | run `roman-phot` on an exposure and judge the result |
| [program-catalog.md](workflows/program-catalog.md) | merge many exposures into one source catalog with Gaia names |
| [zoo-artifacts.md](workflows/zoo-artifacts.md) | decide which extended sources are real (ext-vet → zoo-force → zoo-align) |
| [telemetry.md](workflows/telemetry.md) | trend engineering telemetry, mark CARs, run the RCS ice monitor |

## Reference: every option and output

| Page | Tools |
| --- | --- |
| [data-access.md](reference/data-access.md) | `roman-mast`, `roman-fits`, `roman-metadata`, `roman-view-sca`; selecting data; Python API; MAST quirks |
| [roman-color.md](reference/roman-color.md) | `roman-color` (RGB and grayscale) |
| [roman-phot.md](reference/roman-phot.md) | `roman-phot`, `roman-zodi` |
| [program-tools.md](reference/program-tools.md) | `roman-catalog`, `roman-ext-vet`, `roman-zoo-force`, `roman-zoo-align`, `roman-phot-batch` |
| [telemetry.md](reference/telemetry.md) | `roman-telem`, `roman_telem_plot`, CAR bands, `--ice-monitor` |
| [internals.md](reference/internals.md) | modules, streaming, dependencies, other scripts, notebooks, tips |

Also: [INSTALL.md](../INSTALL.md), [DEVELOPMENT.md](../DEVELOPMENT.md),
[slurm/README.md](../slurm/README.md) (batch runs),
[notebooks/phot_products/README.md](../notebooks/phot_products/README.md)
(browsing outputs on the Roman Research Nexus).

## Known problems found while writing these pages (2026-10-01)

| Where | Problem |
| --- | --- |
| MAST | More than four search filters → `InvalidQueryError`; `--visit-id` with `--detector` → the visit ID is ignored |
| `roman-phot` | On ≤ 8 GB machines the PNG render processes are killed for memory; catalogs are fine, PNGs missing (`render_errors` in `timing.json`) |
| `roman-phot` | Without `crds` every `zp_ab` is 27.5 and nothing says so except a Python warning |
| `roman-view-sca` | `--display mpl` can't save a PNG; `--bkg` crashes (`TypeError … 'poly_degree'`) |
| `roman-fits` | `--to ds9 --no-catalog` crashes |
| `roman-mast` | `--list` is silently read as `--list-kinds` |
| `roman-color` | `visit_id=` in a layer spec is silently ignored |
| `roman-telem` | `--mnemonics` is read as `--mnemonics-file` (use `-m`) |
| `roman-zoo-align` | `--nexus-dir` defaults to one developer's home folder |
| `roman-phot-batch` | `plan` forces `--gaia`; `report` tables come out empty; `plan --snr-threshold` breaks |

## External references

- [Roman User Documentation (RDox)](https://roman-docs.stsci.edu/)
- [MAST](https://mast.stsci.edu/) and [MAST API tokens](https://auth.mast.stsci.edu/token)
- [`roman_datamodels`](https://github.com/spacetelescope/roman_datamodels),
  [`photutils`](https://photutils.readthedocs.io/), [`astropy`](https://docs.astropy.org/),
  [`zodipy`](https://github.com/Cosmoglobe/zodipy)
- [SAOImage DS9](https://sites.google.com/cfa.harvard.edu/saoimageds9)
