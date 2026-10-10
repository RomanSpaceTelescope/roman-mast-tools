# roman-mast-tools

Tools for Roman Space Telescope WFI commissioning:

- find exposures on MAST and stream them straight into memory (no bulk download);
- look at them, as FITS, PNGs, colour composites, mosaics and browser zooms;
- run photometry on every SCA, then merge, vet and trend catalogs across a program;
- calibrate L1 ramps, fit detector non-linearity, and trend engineering telemetry.

The workflows below were run against production MAST on real commissioning
data (programs 1024, 1043, 1062, 1084 and the 1039/1063 ice monitor). Each
shows the commands, what came out and how long it took. The re-checks
are dated 2026-10-07; the full walk-throughs are in [docs/](docs/README.md).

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
- Install `crds` for calibrated zeropoints. Without it every `zp_ab` is 27.5,
  and only a Python warning says so.

After pulling changes that add a module, run `pip install -e .` again.
Details, conda, Windows and checks: [INSTALL.md](INSTALL.md).

## MAST token

Every MAST search and every Engineering DB query needs a token, including
for public programs. Only local files (`--l2-dir`, `roman-view-sca` on a
folder or `s3://` path) work without one.

1. Sign in at <https://auth.mast.stsci.edu/token> and create a token with
   Roman access.
2. Keep it out of the repo, e.g. in `~/.mast_token` (`chmod 600`).
3. Give it to the tools through the environment:

```bash
export MAST_API_TOKEN=$(cat ~/.mast_token)
```

A file `mast_api_token.txt` in the current folder also works.

`roman-phot`, `roman-color` and the program tools write under an output
root from `config.ini` (`--config FILE`, else `~/config.ini`, else
`./config.ini`):

```ini
[paths]
output_root = /data/phot
```

---

## Workflows

Each workflow below lists the commands in order, with a comment each, and
the key result. Follow the link under it for every step's real output.

| # | You want to... | Tools |
| --- | --- | --- |
| 1 | [Find an exposure and look at it](#1-find-an-exposure-and-look-at-it) | `roman-mast`, `roman-fits`, `roman-color`, `roman-metadata`, `roman-view-sca` |
| 2 | [Photometry of an exposure](#2-photometry-of-an-exposure) | `roman-phot`, `roman-zodi`, `roman-rbt`, `roman-epsf-lib` |
| 3 | [One catalog for a whole program](#3-one-catalog-for-a-whole-program) | `roman-catalog`, `roman-catalog-plots`, `roman-sky` |
| 4 | [Are these extended sources real?](#4-are-these-extended-sources-real) | `roman-ext-vet`, `roman-zoo-force`, `roman-zoo-align` |
| 5 | [Photometric trends in a revisited field](#5-photometric-trends-in-a-revisited-field) | `roman-catalog`, `roman-trend` |
| 6 | [A gap-filled mosaic, viewed in the browser](#6-a-gap-filled-mosaic-viewed-in-the-browser) | `roman-mosaic`, `roman-zoom`, `roman-fits --stack` |
| 7 | [L1 ramps → L2, then detector non-linearity](#7-l1-ramps--l2-then-detector-non-linearity) | `roman-l1-batch`, `--l2-dir`, `roman-lolo` |
| 8 | [Telemetry and the RCS ice monitor](#8-telemetry-and-the-rcs-ice-monitor) | `roman-telem` |
| 9 | [Many exposures on a SLURM cluster](#9-many-exposures-on-a-slurm-cluster) | `slurm/submit*.sh`, `roman-cmdlog` |

### 1. Find an exposure and look at it

```bash
# What did pass 1 of program 1062 take?  (24 exposures in 6 filters, 11 s)
roman-mast --visit-id '01062010010010*'

# Two SCAs of the first F158 exposure as FITS  (30 s, 67 MB each, + a metadata CSV)
roman-fits --visit-id 0106201001001005001 --exposures 1 --scas 1,10 --out-dir /data/wfi

# A full-resolution picture of SCA 10, no DS9 needed  (30 s, 4088 x 4990 px PNG)
roman-color --sca 10 --program 1062 --pass 1 --gray observation=5,visit=1,exposure=1 \
    --no-ds9 --out-dir /data/color

# Every header keyword of 4 SCAs as one CSV  (166 columns)
roman-metadata --visit-id 0106201001001005001 --exposures 1 --scas 1-4 -o meta_f158.csv

# All 18 SCAs as one WCS mosaic in DS9, with the MAST catalog and DQ layers
roman-fits --visit-id 0106201001001005001 --exposures 1 --to ds9 --dq-flags default
```

<p align="center"><img src="docs/img/gray_1062_sca10.jpg" width="360" alt="1062 F158 SCA 10, roman-color --gray"></p>

The 19-digit visit ID is program / execution plan / pass / segment /
observation / visit. MAST rejects more than four search filters. It also
ignores `--visit-id` when `--detector` is given, so use `--scas` instead.
→ [workflows/look-at-an-exposure.md](docs/workflows/look-at-an-exposure.md)

### 2. Photometry of an exposure

```bash
roman-phot --visit-id 0106201001001005001 --list                          # what would run
roman-phot --visit-id 0106201001001005001 --exposures 1 --scas 10 --workers 1   # 1 SCA, 1.5 min
roman-phot --visit-id 0106201001001005001 --exposures 1                   # all 18 SCAs
roman-zodi --ra 58.6 --dec -49.4 --time 2026-09-29T04:13:00 --filter F158 # predicted zodi only
```

On 2026-10-07, SCA 10 gave 339 point sources, 2329 extended sources and 83
bright stars (ePSF-fitted). The measured sky was 1.7 × the zodipy zodi
prediction and 1.33 × the STScI background model (zodi + galactic +
thermal). Outputs go to `<output_root>/01062/exposures/<exp_label>/`:
catalogs, a per-SCA summary, overlays, zoo pages, background, zodi and ePSF
mosaics. On machines with ≤ 8 GB, run few SCAs per call: the PNG step
can be killed for memory while the catalogs are fine.

For many exposures of one filter, build an ePSF library once and fit with
it: `roman-phot --epsf-lib-add LIB` → `roman-epsf-lib build LIB` →
`roman-phot --epsf-lib LIB`.
→ [workflows/photometry.md](docs/workflows/photometry.md),
[reference/epsf-library.md](docs/reference/epsf-library.md)

### 3. One catalog for a whole program

```bash
roman-catalog /data/phot/01062 --list                 # which exposures would be merged
roman-catalog /data/phot/01062 --max-sources 0        # merge, Gaia DR3 names, every source kept
roman-catalog-force /data/phot/01062                  # forced photometry of every source in every covering exposure
roman-catalog-plots /data/phot/01062                  # Hess, colour-colour, counts, depth, repeatability, vs Gaia
roman-sky /data/phot                                  # every program in the output root on one sky map
```

Four 1062 F158 exposures gave 7055 sources (905 stars, 5795 galaxies, 138
with a Gaia name) in 9 s, with ~80 % of Gaia stars recovered and offsets of
a few mas. **Use `--max-sources 0`.** The default keeps only the 10,000
brightest sources: on 12 exposures of 1062 that was 10,000 of 116,912. Merge
only exposures whose WCS is good (`gaia_recovered_frac` ≈ 0.8 in
`catalog/*_exposures.csv`).
→ [workflows/program-catalog.md](docs/workflows/program-catalog.md)

### 4. Are these extended sources real?

```bash
roman-ext-vet /data/phot/01062                                      # verdicts from the catalogs alone (2 s)
roman-zoo-force /data/phot/01062 --n-objects 20 --workers 4         # same positions in every exposure (49 s)
roman-zoo-force /data/phot/01062 --verdicts transient --n-objects 6 # look at what was flagged
roman-zoo-align --program 1062 --nexus-dir /data/phot --n-objects 60   # aligned + difference zoos
```

On 1062 F158, 80 % of the extended detections were seen again on other
pixels. The six "transients" were all halo pieces cut differently by the
deblender. Only a dither separates sky from detector: repeats at one
pointing land on the same pixels. `roman-zoo-align` needs
`roman-phot --zoo-stamps-fits`.
→ [workflows/zoo-artifacts.md](docs/workflows/zoo-artifacts.md)

### 5. Photometric trends in a revisited field

```bash
roman-phot --program 1043 --execution-plan 3 --pass 1 --observation 8 --no-zoo   # each visit
roman-catalog /data/phot/01043 --execution-plan 3 --max-sources 0
roman-trend /data/phot/01043 --max-zp-offset 20 --cell 512    # repeatability + trend per filter/SCA/cell
```

<p align="center"><img src="docs/img/trend_1043.jpg" width="520" alt="1043 EP3 trend per filter"></p>

1043 EP3, passes 1–4: back-to-back exposures repeat to ~12 mmag per star
and < 1 mmag per exposure (F158–F213). F184 and F213 lose ~0.35 % in 1.5
days. The first F062 exposure after the slew is 54–86 mmag faint, with a
broader PSF; `--max-zp-offset` keeps such exposures out of the trend.
→ [workflows/trending.md](docs/workflows/trending.md)

### 6. A gap-filled mosaic, viewed in the browser

```bash
roman-mosaic --program 1084 --pass 2 --filter F158 --list            # groups, nothing streamed
roman-mosaic --program 1084 --pass 2 --filter F158 --exposures 1,4 \
    --near 264.35 73.184 --radius 4 --north-up --out-dir /data/mosaics   # a crop: 3.5 min
roman-mosaic --from-tiles /data/mosaics/<label> --stretch sqrt       # new look, no MAST
roman-zoom /data/mosaics/<label>                                     # open <label>_zoom/index.html
```

<p align="center"><img src="docs/img/mosaic_1084_f158.jpg" width="360" alt="1084 F158 mosaic of 3 exposures"></p>

Three exposures on one north-up grid (4366 × 4366 px at 0.11″/px): 80 % of
it covered twice or more, every SCA's sky matched, and 3 s to make the
browser zoom. For photometry on summed repeats, use `roman-fits --stack`
then `roman-phot --stack-dir`. For a finer grid from sub-pixel dithers, add
`--stack-oversample 2`.
→ [workflows/mosaics.md](docs/workflows/mosaics.md),
[reference/stacks-and-mosaics.md](docs/reference/stacks-and-mosaics.md)

### 7. L1 ramps → L2, then detector non-linearity

```bash
roman-l1-batch plan --manifest /tmp/l1/manifest.jsonl --output-root /tmp/l1 --program 1024  # MAST only
slurm/submit_l1.sh --program 1024 --limit 1          # one SCA file first, to size the jobs
roman-mast --l2-dir $ROMAN_PHOT_OUTPUT_ROOT/01024/l2 # local L2 behaves like MAST, no token
roman-lolo run $ROMAN_PHOT_OUTPUT_ROOT/01024/l2 --out-dir lolo --scas 1 --filter F106
```

Program 1024 has only L1 on MAST: 828 SCA files in 46 exposures to
calibrate. `--l2-dir` works with `roman-mast`, `roman-fits`, `roman-phot`,
`roman-mosaic`, `roman-color` and `roman-metadata`. `roman-lolo` fits
count-rate non-linearity from lamp-on/lamp-off sets: 32 s per set and SCA.
The full romancal pipeline has not yet been run end to end on a 1024 ramp,
because it ran out of memory on the 7 GB development machine.
→ [workflows/ramps-to-l2.md](docs/workflows/ramps-to-l2.md)

### 8. Telemetry and the RCS ice monitor

```bash
roman-telem --plot-groups tlm_groups.yaml --list-groups                       # what groups exist
roman-telem -m WFI_MCE_SRCS_PD1_V WFI_MCE_SRCS_PD2_V -s 2026-09-29 -e 2026-09-30 \
    -o pd.csv --plot-output pd.png                                            # two mnemonics, one day
roman-telem --ice-monitor --ice-cache-dir ~/ice_cache -o ice.csv --plot-output ice.png
```

<p align="center"><img src="docs/img/ice_monitor.jpg" width="520" alt="RCS photodiode trend, 1039 + 1063"></p>

The ice monitor trend covers 185 passes of programs 1039 and 1063 (2026-09-12
to 10-07; 50 s with a cache). Up to 10-01 the dark and bands 1–3 were flat to
±0.2 %, and the red LEDs (bands 4–6) rose by up to 1.6 %. On 2026-10-06
every state jumps by several per cent, and PD1 and PD2 now disagree; this is
not a known reset (`--ice-reset-after 11 57` splits it off). Use `-m`, not
`--mnemonics`, which argparse reads as `--mnemonics-file`.
→ [workflows/telemetry.md](docs/workflows/telemetry.md)

### 9. Many exposures on a SLURM cluster

```bash
slurm/submit.sh --program 1043 --execution-plan 3      # roman-phot, one array task per exposure
slurm/submit_groups.sh roman-mosaic --program 1084 --filter F158   # one task per mosaic (or stack) group
slurm/submit_epsf_lib.sh LIB                           # ePSF library, one task per (filter, SCA)
slurm/submit_l1.sh --program 1024                      # romancal L1 → L2, one task per SCA file
roman-cmdlog --failed                                  # what failed, where, with SLURM job ids
```

Every `roman-*` command logs what it ran and what it wrote to
`~/.roman-mast-tools/commands.jsonl`. `roman-cmdlog --find PATH` tells you
which command made a folder. Setup, sizing and retries:
[slurm/README.md](slurm/README.md),
[reference/calibration-and-ops.md](docs/reference/calibration-and-ops.md).

---

## All the tools

| Command | What it does | Reference |
| --- | --- | --- |
| `roman-mast` | List exposures and products on MAST (program, visit ID, filter, date, ...) or in local L2 folders | [data-access](docs/reference/data-access.md) |
| `roman-fits` | Stream SCAs to FITS files or a DS9 mosaic; L3 visit coadds (`--coadd`) | [data-access](docs/reference/data-access.md) |
| `roman-fits --stack` | Stack repeats or dithers on the SCA grids; drizzle (`--stack-oversample`); destripe | [stacks-and-mosaics](docs/reference/stacks-and-mosaics.md) |
| `roman-metadata` | Every header keyword of every SCA, as a CSV | [data-access](docs/reference/data-access.md) |
| `roman-view-sca` | One SCA in DS9 or matplotlib, with a quick photometry option | [data-access](docs/reference/data-access.md) |
| `roman-color` | RGB composite of three filters, or a full-resolution grayscale PNG: one SCA, the focal plane, stacks or mosaics | [roman-color](docs/reference/roman-color.md) |
| `roman-mosaic` | Gap-filled sky mosaics straight from MAST, one per dither group; `--from-tiles` re-renders | [stacks-and-mosaics](docs/reference/stacks-and-mosaics.md) |
| `roman-zoom` | Tile pyramid of a mosaic or big image for the browser (HTML), map viewers (MBTiles) or BigTIFF | [stacks-and-mosaics](docs/reference/stacks-and-mosaics.md) |
| `roman-group-batch` | `roman-fits --stack` or `roman-mosaic` as a SLURM array, one task per group | [stacks-and-mosaics](docs/reference/stacks-and-mosaics.md) |
| `roman-phot` | Photometry of every SCA: point / extended / bright-star / artifact catalogs, ePSF fluxes, background, zodi and sky-model maps, zoo pages | [roman-phot](docs/reference/roman-phot.md) |
| `roman-zodi` | Predicted zodiacal light (zodipy) for any pointing, time and filter | [roman-phot](docs/reference/roman-phot.md#predicted-zodiacal-light-roman-zodi) |
| `roman-rbt` | Predicted total sky (STScI Roman Background Tool: zodi + galactic + thermal) | [roman-phot](docs/reference/roman-phot.md#predicted-total-sky-roman-rbt) |
| `roman-epsf-lib` | Build and check a 9-zone ePSF library per filter and SCA | [epsf-library](docs/reference/epsf-library.md) |
| `roman-epsf-lib-batch` | The library build as a SLURM array | [epsf-library](docs/reference/epsf-library.md) |
| `roman-phot-batch` | `roman-phot` over many exposures as a SLURM array | [program-tools](docs/reference/program-tools.md), [slurm/README.md](slurm/README.md) |
| `roman-catalog` | Merge a program's catalogs into one source list with Roman IDs and Gaia names | [program-tools](docs/reference/program-tools.md) |
| `roman-catalog-force` | Forced aperture + ePSF photometry of every catalog source in every covering exposure (re-streams once), filling the gaps | [program-tools](docs/reference/program-tools.md) |
| `roman-catalog-plots` | Diagnostic plots of that catalog: Hess, colour-colour, counts, depth, repeatability, Gaia | [program-tools](docs/reference/program-tools.md) |
| `roman-trend` | Repeatability and epoch-to-epoch photometric trends for revisited fields | [program-tools](docs/reference/program-tools.md) |
| `roman-sky` | All programs in an output root on one all-sky map (PNG + interactive HTML) | [program-tools](docs/reference/program-tools.md) |
| `roman-ext-vet` | Flag extended sources that are detector features, persistence or deblending artifacts | [program-tools](docs/reference/program-tools.md) |
| `roman-zoo-force` | Cutouts and forced fluxes at chosen positions in every exposure that covers them | [program-tools](docs/reference/program-tools.md) |
| `roman-zoo-align` | The same objects in the same grid in every exposure, plus difference zoos | [program-tools](docs/reference/program-tools.md) |
| `roman-l1-batch` | romancal L1 → L2 for programs with no archive L2, as a SLURM array | [calibration-and-ops](docs/reference/calibration-and-ops.md) |
| `roman-lolo` | Count-rate non-linearity from lamp-on / lamp-off L2 | [calibration-and-ops](docs/reference/calibration-and-ops.md) |
| `roman-cmdlog` | What was run, where, and what it wrote | [calibration-and-ops](docs/reference/calibration-and-ops.md) |
| `roman-s3-check` | Where this machine's S3 traffic goes and what it costs | [calibration-and-ops](docs/reference/calibration-and-ops.md) |
| `roman-telem` | Engineering DB telemetry: query, save, plot, CAR bands, RCS ice monitor | [telemetry](docs/reference/telemetry.md) |
| `python -m roman_telem_plot` | Re-plot a saved telemetry CSV | [telemetry](docs/reference/telemetry.md) |

Modules, settings, environment variables, notebooks and the other scripts:
[reference/internals.md](docs/reference/internals.md).

## Known problems

The bugs found while checking these pages are listed, with how to work
around them, in [docs/README.md](docs/README.md#known-problems-checked-2026-10-07).

## Notes

- Production MAST (`mast.stsci.edu`) is the default and holds the
  commissioning data. The pre-launch I&T server `mastint` is internal to
  STScI; see [MAST_INT_WORKAROUND.md](MAST_INT_WORKAROUND.md) for history.
- MAST sometimes fails searches for a while (`401 Only authorized users…`
  with the token accepted). Wait and retry.
- Development notes: [DEVELOPMENT.md](DEVELOPMENT.md). Licence:
  [LICENSE.md](LICENSE.md), [NOTICE.md](NOTICE.md).
- Questions about Roman data products or MAST access: the Roman Help Desk
  at STScI.
