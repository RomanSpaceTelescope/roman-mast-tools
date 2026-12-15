# Installation

roman-wfi-tools is a pip-installable package (`pyproject.toml`). The
Python modules live in `src/`. Installing it from the repository root puts
the command-line tools (`roman-mast`, `roman-fits`, `roman-phot`,
`roman-telem`, …) on your `PATH` and their modules on `sys.path`.

## Requirements

- Python 3.10 or newer (3.11 and 3.12 are in use).
- `git` on your `PATH`: pip clones the astroquery fork (below).
- Optional: a MAST API token, only for data still in an exclusive-access period (see [docs/reference/data-access.md](docs/reference/data-access.md#before-you-start-a-mast-token)). Public Roman data need none.

## venv + pip (recommended)

```bash
git clone https://github.com/RomanSpaceTelescope/roman-wfi-tools.git
cd roman-wfi-tools
python3 -m venv .venv
source .venv/bin/activate
pip install --upgrade pip
pip install -e ".[dev]"          # editable, with jupyter and pytest
pip install crds                 # calibrated zeropoints (see Optional packages)

# optional extras
pip install -e ".[profile]"      # py-spy, snakeviz (roman-phot --profile)
pip install -e ".[crowd]"        # roman-phot --crowdphot, then: roman-crowdphot-install
```

`pip install -e .` without `[dev]` installs the tools only.

## conda / mamba

```bash
mamba env create -f environment.yml      # creates "roman-wfi-tools", installs the repo with -e
mamba activate roman-wfi-tools
# later: mamba env update -f environment.yml --prune
```

## The astroquery fork (required)

Streaming uses `MastMissions.read_product`, which exists only in Sam
Bianco's astroquery fork (branch `mast-beta-release`). `pyproject.toml`
pins the tested commit:
`git+https://github.com/snbianco/astroquery.git@0afaaeeeb602` (a later commit of the
branch broke downloads). Released astroquery from PyPI
or conda-forge does **not** have it.

Two ways to lose it:

- `conda create --clone` or `conda env export`/`create` can drop
  pip-from-git packages.
- Another package can pull in a released astroquery over it.

The symptom is that every SCA fails with
`'MastMissionsClass' object has no attribute 'read_product'`. To fix it:

```bash
pip install --force-reinstall --no-deps "git+https://github.com/snbianco/astroquery.git@0afaaeeeb602b7856ff5e83d568e42cad82c7f75"
```

## For roman-phot: STPSF data and CRDS (required)

`roman-phot` corrects every aperture flux for the light outside the
aperture with a model PSF from **STPSF** (about 0.2 mag at the default
3.75 px radius). `pip install -e .` installs the `stpsf` package, but not
its data files (a few GB), so:

1. Download the STPSF data files **of the version stpsf asks for**, from
   <https://stpsf.readthedocs.io/en/stable/installation.html#data-install>,
   and unpack them anywhere.
2. Point to them, e.g. in your shell profile:
   ```bash
   export STPSF_PATH=/path/to/stpsf-data
   ```
3. Check it: `python -c "import roman_photometry as r; print(r.stpsf_ready())"` prints `True`.

If the data are missing or too old, `roman-phot` stops at start with a
message saying what to fix. `--no-stpsf` runs without it on purpose
(aperture correction 1.0, so fluxes are too faint).

**CRDS** (installed with `romancal`) gives the zeropoints. Nothing to set:
the tools use `CRDS_SERVER_URL=https://roman-crds.stsci.edu` and
`CRDS_PATH=~/crds_cache` unless you set them yourself (a shared cache
saves downloads on a cluster).

No other environment variable is needed. `roman-phot` and the program tools
write under `$ROMAN_PHOT_OUTPUT_ROOT`, else the `output_root` of a
`config.ini` (home folder, then current folder), else the current folder;
most other tools take `--out-dir`.

## Optional packages

`pip install -e .` does not install these. Without them some features are
skipped, usually with a warning.

| Package | Install | Without it |
| --- | --- | --- |
| CrowdPhot.jl (Julia) | `pip install -e ".[crowd]"`, then `roman-crowdphot-install` | No `roman-phot --crowdphot auto\|on`; everything else works ([crowdphot.md](docs/reference/crowdphot.md)) |
| `crds` | `pip install crds` | roman-phot zeropoints fall back to 27.5 |
| `tables` | `pip install tables` | No HDF5 output in `roman-telem` |
| `openpyxl` | `pip install openpyxl` | `extract_car_info.py` can't read the CAST spreadsheet |
| `tifffile` | `pip install -e ".[zoom]"` | No `roman-zoom --format tiff` |
| `gaiaxpy` | `pip install -e ".[seds]"` | `roman-seds` uses only the archive-sampled XP spectra |

## Windows

`romancal` (listed in the dependencies, though the code doesn't import it)
pulls in `galsim`, which has no Windows build. If `pip install -e .` fails
in galsim's `setup.py`, install everything else and skip romancal:

```bash
pip install --no-deps -e .
pip install numpy scipy pandas pyyaml "astropy>=5.0" "matplotlib>=3.3" tqdm keyring python-dotenv requests "roman_datamodels>=1.2.0" "rad>=1.2.1" "stpsf>=2.3" pyarrow "fsspec[s3]" s3fs photutils reproject astropy-healpix scikit-image astroalign "zodipy>=1.1" "git+https://github.com/snbianco/astroquery.git@0afaaeeeb602b7856ff5e83d568e42cad82c7f75"
```

## Check the install

```bash
python - <<'EOF'
import roman_datamodels, astroquery, photutils, zodipy, pandas
from astroquery.mast import MastMissions
assert hasattr(MastMissions, 'read_product'), 'wrong astroquery: install the snbianco fork'
print('roman_datamodels', roman_datamodels.__version__)
print('astroquery      ', astroquery.__version__)
try:
    import crds; print('crds            ', crds.__version__)
except ImportError:
    print('crds             missing: roman-phot zeropoints fall back to 27.5')
print('OK')
EOF

roman-mast --check-token     # optional: says whether a token is set (none is needed)
roman-mast --visit-id 0106201001001005001     # 2 exposures, F158, ~5 s
```

## Notebooks

```bash
pip install -e ".[dev]"
python -m ipykernel install --user --name roman-wfi-tools --display-name "Python (roman-wfi-tools)"
jupyter lab notebooks/
```

Start with `notebooks/comm_streaming_example.ipynb`. It needs no token; if you
have one it is found the same way as by the tools: `$MAST_API_TOKEN` (set it
before starting Jupyter), then `~/.mast_token` from `roman-mast --save-token`.
For the others see [docs/reference/internals.md](docs/reference/internals.md#notebooks-notebooks).

## After pulling changes

Editable installs pick up code changes at once. If a new top-level module or
console script was added (`py-modules` / `[project.scripts]` in
`pyproject.toml`), run `pip install -e .` again so it can be found.

## If you installed it as roman-mast-tools

The repository was called roman-mast-tools until 2026-12-14. The commands
(`roman-mast`, `roman-phot`, …) and Python modules keep their names. To switch
an existing clone and environment:

```bash
git remote set-url origin https://github.com/RomanSpaceTelescope/roman-wfi-tools.git
pip uninstall -y roman-mast-tools     # first: both packages install the same commands
pip install -e .
```

An existing conda environment or Jupyter kernel named `roman-mast-tools`
still works; `environment.yml` and the kernel command above now use
`roman-wfi-tools`.

Your files stay where they are: as long as only `~/.roman-mast-tools` exists
(command log, zoo labels and model), the tools keep using it, and the same for
`~/.cache/roman-mast-tools`. To use the new names, move them while no
`roman-*` command is running:

```bash
mv ~/.roman-mast-tools ~/.roman-wfi-tools
mv ~/.cache/roman-mast-tools ~/.cache/roman-wfi-tools
```

## Troubleshooting

| Symptom | Cause |
| --- | --- |
| `MAST login with the token from ... failed; going on without a token` | The saved token expired or was revoked: public data still work; for exclusive-access data make a new one and run `roman-mast --save-token` |
| `'MastMissionsClass' object has no attribute 'read_product'` | Released astroquery; reinstall the fork (above) |
| `ModuleNotFoundError: No module named 'pandas'` from `roman-telem` | Install from before 2026-10 that didn't list pandas; `pip install -e .` again |
| `401 Only authorized users can make search API calls` | A MAST-side outage (seen 2026-10-01, cleared within hours); retry later |
| `command not found: roman-zoo-align` (or another new tool) | Run `pip install -e .` again |
