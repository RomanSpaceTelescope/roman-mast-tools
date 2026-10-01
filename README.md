# roman-mast-tools

Tools for Roman Space Telescope WFI commissioning: find exposures on MAST,
stream them straight into memory (no bulk download), look at them, run
photometry on every SCA, merge and vet catalogs across a program, and trend
engineering telemetry.

Everything below was checked against production MAST on 2026-10-01 with
program **1062** (2026-09-29: six filters, two pointings per pass, two
passes, good WCS). Each example says what it printed and how long it took.

---

## The tools

| Command | What it does | Docs |
| --- | --- | --- |
| `roman-mast` | List exposures on MAST (by program, visit ID, filter, date, ...) | [data access](docs/reference/data-access.md) |
| `roman-fits` | Stream SCAs to FITS files or a DS9 mosaic; co-add repeats | [data access](docs/reference/data-access.md) |
| `roman-metadata` | Every header keyword of every SCA, as a CSV | [data access](docs/reference/data-access.md) |
| `roman-view-sca` | Look at one SCA in DS9 or matplotlib, with a quick photometry option | [data access](docs/reference/data-access.md) |
| `roman-color` | RGB composite of three filters, or a full-resolution grayscale PNG, for one SCA or the focal plane | [roman-color](docs/reference/roman-color.md) |
| `roman-phot` | Photometry of every SCA of an exposure: point / extended / bright-star / artifact catalogs, ePSF fluxes, background and zodi maps, zoo pages | [roman-phot](docs/reference/roman-phot.md) |
| `roman-zodi` | Predicted zodiacal light for any pointing and time | [roman-phot](docs/reference/roman-phot.md#predicted-zodiacal-light-roman-zodi) |
| `roman-phot-batch` | `roman-phot` over many exposures as a SLURM job array | [slurm/README.md](slurm/README.md) |
| `roman-catalog` | Merge a program's catalogs into one source list with Roman IDs and Gaia names | [program tools](docs/reference/program-tools.md#roman-catalog-one-catalog-per-program) |
| `roman-ext-vet` | Flag extended sources that are detector features, persistence or deblending artifacts, using the other exposures | [program tools](docs/reference/program-tools.md#roman-ext-vet-flag-extended-source-artifacts-across-exposures) |
| `roman-zoo-force` | Cutouts and forced fluxes at chosen positions in every exposure that covers them | [program tools](docs/reference/program-tools.md#roman-zoo-force-forced-cutouts-wherever-a-source-is-covered) |
| `roman-zoo-align` | The same objects in the same grid in every exposure, plus difference zoos | [program tools](docs/reference/program-tools.md#roman-zoo-align-the-same-objects-in-the-same-tiles-every-exposure) |
| `roman-telem` | Telemetry from the MAST Engineering DB: query, save, plot, CAR bands, RCS ice monitor | [telemetry](docs/reference/telemetry.md) |

Plus `python -m roman_telem_plot` (re-plot saved telemetry) and a few
analysis scripts and notebooks ([internals](docs/reference/internals.md)).

## Workflows

Step-by-step, with the real output of each step:

1. [Find an exposure and look at it](docs/workflows/look-at-an-exposure.md):
   `roman-mast` → `roman-fits` / DS9 → `roman-color` → `roman-metadata`
2. [Photometry of an exposure](docs/workflows/photometry.md): `roman-phot`,
   what it writes, what to check
3. [One catalog for a whole program](docs/workflows/program-catalog.md):
   many exposures → `roman-catalog`
4. [Are these extended sources real?](docs/workflows/zoo-artifacts.md):
   `roman-ext-vet` → `roman-zoo-force` → `roman-zoo-align`
5. [Telemetry trends and the RCS ice monitor](docs/workflows/telemetry.md)

---

## Install

```bash
git clone https://github.com/RomanSpaceTelescope/roman-mast-tools.git
cd roman-mast-tools
python -m venv .venv && source .venv/bin/activate
pip install -e .
```

Two things are easy to get wrong:

- `astroquery` **must** be the fork pinned in `pyproject.toml`; only that one
  has the `read_product` call used for streaming.
- `crds` is needed for calibrated zeropoints.

Details, conda, Windows and checks: [INSTALL.md](INSTALL.md).

## MAST token

Every MAST search, and the Engineering DB, needs a token, including for
public programs.

1. Sign in at <https://auth.mast.stsci.edu/token> and create a token with
   Roman access.
2. Keep it out of the repo, e.g. in `~/.mast_token` (`chmod 600`).
3. Give it to the tools through the environment:

```bash
export MAST_API_TOKEN=$(cat ~/.mast_token)
```

A file `mast_api_token.txt` in the current folder also works.

## Five minutes on real data

```bash
# 1. What did pass 1 of program 1062 take?  (24 exposures, 9 s)
roman-mast --visit-id '01062010010010*'

# 2. Two SCAs of the first F158 exposure as FITS  (23 s, 67 MB each)
roman-fits --visit-id 0106201001001005001 --exposures 1 --scas 1,10 --out-dir /data/wfi

# 3. A full-resolution picture of SCA 10  (23 s)
roman-color --sca 10 --program 1062 --pass 1 --gray observation=5,visit=1,exposure=1 \
    --no-ds9 --out-dir /data/color

# 4. Photometry of that SCA  (about 1.5 min; catalogs, overlays, zoo, background maps)
echo -e "[paths]\noutput_root = /data/phot" > config.ini
roman-phot --visit-id 0106201001001005001 --exposures 1 --scas 10 --workers 1
```

Step 4 found 339 point sources, 2330 extended sources and 83 bright stars on
SCA 10, with a sky 1.7 × the predicted zodiacal light. Outputs are in
`/data/phot/01062/exposures/0106201001001005001_0001_f158/`.

---

## Configuration

`roman-phot` and `roman-color` take their output root from a `config.ini`
(`--config FILE`, else `~/config.ini`, else `./config.ini`, else the
current folder):

```ini
[paths]
output_root = /data/phot
```

| Environment variable | Used for |
| --- | --- |
| `MAST_API_TOKEN` | MAST and the Engineering DB |
| `MAST_API_TOKEN_INT` | `roman-telem --server int` (internal test server) |
| `ROMAN_TELEM_GROUPS` | Default groups file for `roman-telem GROUP ...` |
| `CRDS_PATH`, `CRDS_SERVER_URL` | CRDS reference files for `roman-phot` zeropoints |
| `STPSF_PATH` | STPSF data for aperture corrections |

## Notes

- Production MAST (`mast.stsci.edu`) is the default and holds the
  commissioning data. The pre-launch I&T server `mastint` is internal to
  STScI; see [MAST_INT_WORKAROUND.md](MAST_INT_WORKAROUND.md) for history.
- MAST occasionally rejects some filter combinations or fails searches
  for a while. Use `--visit-id` and retry; see
  [data access](docs/reference/data-access.md#search-flags-shared-by-all-tools).
- Development notes: [DEVELOPMENT.md](DEVELOPMENT.md). Licence:
  [LICENSE.md](LICENSE.md), [NOTICE.md](NOTICE.md).
- Questions about Roman data products or MAST access: the Roman Help Desk
  at STScI.
