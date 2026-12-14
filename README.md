# roman-wfi-tools
(old roman-mast-tools)

Command-line tools and a Python API for Roman Space Telescope Wide Field
Instrument (WFI) data on [MAST](https://mast.stsci.edu/):

- find exposures on MAST and stream them straight into memory (no bulk
  download), or read local L2 files the same way;
- look at them, as FITS, PNGs, color composites, mosaics and browser zooms;
- run photometry on every detector (SCA), then merge, vet and trend
  catalogs across a program;
- calibrate L1 ramps, fit detector non-linearity, and trend engineering
  telemetry;
- run all of it on a SLURM cluster, continuously if you like.

New here? Read [the workflows](#workflows) to see what the tools do, then
follow [Getting started](#getting-started-step-by-step).

---

## Workflows

Each workflow lists its commands in order, with a comment for each. The
linked page walks through every step on real data. Every workflow is also
covered by an offline test on synthetic data
(`tests/test_workflow_N_*.py`, see [Tests](#tests)).

| # | You want to... | Tools |
| --- | --- | --- |
| 1 | [Find an exposure and look at it](#1-find-an-exposure-and-look-at-it) | `roman-mast`, `roman-fits`, `roman-color`, `roman-metadata`, `roman-view-sca` |
| 2 | [Photometry of an exposure](#2-photometry-of-an-exposure) | `roman-phot`, `roman-zodi`, `roman-rbt`, `roman-epsf-lib` |
| 3 | [One catalog for a whole program](#3-one-catalog-for-a-whole-program) | `roman-catalog`, `roman-catalog-plots`, `roman-sky` |
| 4 | [Are these extended sources real?](#4-are-these-extended-sources-real) | `roman-ext-vet`, `roman-zoo-force`, `roman-zoo-align` |
| 5 | [Photometric trends in a revisited field](#5-photometric-trends-in-a-revisited-field) | `roman-catalog`, `roman-trend` |
| 6 | [A gap-filled mosaic, viewed in the browser](#6-a-gap-filled-mosaic-viewed-in-the-browser) | `roman-mosaic`, `roman-zoom`, `roman-fits --stack` |
| 7 | [L1 ramps → L2, then detector non-linearity](#7-l1-ramps--l2-then-detector-non-linearity) | `roman-l1-batch`, `--l2-dir`, `roman-lolo` |
| 8 | [Telemetry, attitude and the RCS ice monitor](#8-telemetry-attitude-and-the-rcs-ice-monitor) | `roman-telem`, `roman-nea`, `roman-radec-to-pitchyaw` |
| 9 | [Many exposures on a SLURM cluster, and the roman-phot watchdog](#9-many-exposures-on-a-slurm-cluster-and-the-roman-phot-watchdog) | `slurm/submit*.sh`, `slurm/watch.sbatch`, `roman-cmdlog` |

The examples use commissioning programs (1024, 1043, 1059, 1084, and the
1039 ice monitor), which are public on MAST: no token needed. Outputs go
under `$ROMAN_PHOT_OUTPUT_ROOT`, here `/data/phot`.

### 1. Find an exposure and look at it

```bash
# What did pass 1 of program 1059 (Carina) take?
roman-mast --visit-id '01059010010010*'

# Two SCAs of the first F158 exposure as FITS (+ a metadata CSV)
roman-fits --visit-id 0105901001001005001 --exposures 1 --scas 1,10 --out-dir /data/wfi

# A full-resolution grayscale PNG of SCA 10 (--mosaic instead of --sca: all 18 SCAs)
roman-color --sca 10 --program 1059 --pass 1 --gray observation=5,visit=1,exposure=1 \
    --out-dir /data/color

# Every header keyword of 4 SCAs as one CSV
roman-metadata --visit-id 0105901001001005001 --exposures 1 --scas 1-4 -o meta_f158.csv

# One SCA with its amplifier-channel grid (1084 visit 0108404003001008001, exposure 4)
roman-view-sca --program 1084 --execution-plan 4 --pass 3 --segment 1 --observation 8 \
    --visit 1 --exposure 4 --sca 10 --grid --save-png wfi10.png
```

<p align="center"><img src="docs/img/view_sca_1084_wfi10.jpg" width="420" alt="roman-view-sca on SCA 10 of a program 1084 exposure, with the channel grid"><br>
<sub>roman-view-sca on SCA 10 of program 1084 (F158), streamed from MAST with no token.</sub></p>

The 19-digit visit ID is program / execution plan / pass / segment /
observation / visit. MAST rejects more than four search filters, and it
ignores `--visit-id` when `--detector` is given, so use `--scas` instead.
→ [workflows/look-at-an-exposure.md](docs/workflows/look-at-an-exposure.md)

### 2. Photometry of an exposure

```bash
roman-phot --visit-id 0108404003001008001 --list                               # what would run
roman-phot --visit-id 0108404003001008001 --exposures 4 --scas 1,10 --workers 2  # 2 SCAs, ~4 min
roman-phot --visit-id 0108404003001008001 --exposures 4 --workers 8            # all 18 SCAs, ~8 min
roman-zodi --ra 58.6 --dec -49.4 --time 2026-09-29T04:13:00 --filter F158      # predicted zodi only
```

Outputs go to `<output root>/01084/exposures/<exp_label>/`: point-source,
extended-source and bright-star catalogs, a per-SCA summary, overlays, zoo
pages, background, zodi and ePSF mosaics. On machines with 8 GB of memory
or less, run a few SCAs per call: the PNG step can be killed for memory
while the catalogs are fine.

<p align="center"><img src="docs/img/epsf_mosaic_1084_f158.jpg" width="640" alt="ePSF of each of the 18 SCAs of 1084 exposure 4 (F158) with their radial profiles"><br>
<em><code>…_epsf_mosaic.png</code> of the 18-SCA run above: each SCA's ePSF from 100 of its own stars (FWHM 1.72 px, EE50 1.14–1.27 px).</em></p>

For many exposures of one filter, build an ePSF library once and fit with
it: `roman-phot --epsf-lib-add LIB` → `roman-epsf-lib build LIB` →
`roman-phot --epsf-lib LIB`.
→ [workflows/photometry.md](docs/workflows/photometry.md),
[reference/epsf-library.md](docs/reference/epsf-library.md)

### 3. One catalog for a whole program

```bash
roman-catalog /data/phot/01084 --list            # which exposures would be merged
roman-catalog /data/phot/01084 --max-sources 0   # merge, Gaia DR3 names, every source kept
roman-catalog-force /data/phot/01084             # forced photometry of every source in every covering exposure
roman-catalog-plots /data/phot/01084             # Hess, color-color, counts, depth, repeatability, vs Gaia
roman-sky /data/phot                             # every program in the output root on one sky map
```

**Use `--max-sources 0`.** The default keeps only the 10,000 brightest
sources. Merge only exposures whose WCS is good (`gaia_recovered_frac`
≈ 0.8 in `catalog/*_exposures.csv`).
→ [workflows/program-catalog.md](docs/workflows/program-catalog.md)

### 4. Are these extended sources real?

```bash
roman-ext-vet /data/phot/01084                                      # verdicts from the catalogs alone
roman-zoo-force /data/phot/01084 --n-objects 20 --workers 4         # same positions in every exposure
roman-zoo-force /data/phot/01084 --verdicts transient --n-objects 6 # look at what was flagged
roman-zoo-align --program 1084 --n-objects 60                       # aligned + difference zoos
roman-zoo-label serve /data/phot                                    # click stamps: galaxy / star / artifact
roman-zoo-trainer serve /data/phot                                  # the same over every program; model refits
roman-phot ... --zoo-labels /data/phot/01084                        # use those labels in later runs
```

Only a dither separates sky from detector: repeats at one pointing land on
the same pixels. `roman-zoo-align` needs `roman-phot --zoo-stamps-fits`.
→ [workflows/zoo-artifacts.md](docs/workflows/zoo-artifacts.md)

### 5. Photometric trends in a revisited field

```bash
roman-phot --program 1043 --execution-plan 3 --pass 1 --observation 8 --no-zoo   # each visit
roman-catalog /data/phot/01043 --execution-plan 3 --max-sources 0
roman-trend /data/phot/01043 --max-zp-offset 20 --cell 512    # repeatability + trend per filter/SCA/cell
```

`roman-trend` measures how well back-to-back exposures repeat, star by
star and per exposure, and how throughput changes from epoch to epoch.
`--max-zp-offset` keeps outlier exposures (for example the first after a
slew) out of the trend. `roman-trend --flux aper_dumo --ice` fits a
thin-film ice model to all filters at once.
→ [workflows/trending.md](docs/workflows/trending.md),
[workflows/ice.md](docs/workflows/ice.md)

### 6. A gap-filled mosaic, viewed in the browser

```bash
roman-mosaic --program 1059 --group-by filter --near 159.223629 -58.617608 --box 6 6 \
    --north-up --write-grid grid.json                                 # one grid for every filter
for g in 1 3 4 5 7; do                                                # F062 F106 F129 F158 F213
  roman-mosaic --program 1059 --group-by filter --groups $g --grid-from grid.json \
      --near 159.223629 -58.617608 --box 6 6 --sky overlap --out-dir mosaics
done
roman-zoom --color-json examples/carina_1059_color.json mosaics      # colour picture, open index.html
```

<p align="center"><img src="docs/img/mosaic_1059_carina_5filter.jpg" width="480" alt="Five-filter Roman colour mosaic of the Carina nebula"><br>
<sub>6′ of the Carina nebula (program 1059), five filters, colours set in Pixel Clarity and made with <code>roman-zoom --color-json</code> (<a href="docs/workflows/mosaics.md">how</a>).</sub></p>

The dithers fill the gaps between SCAs. `--sky overlap` levels each SCA
on its overlaps with the others; the default `--sky match` uses each SCA's
median, which in a nebula is mostly nebula and leaves steps. For photometry on summed repeats, use `roman-fits --stack` then
`roman-phot --stack-dir`. For a finer grid from sub-pixel dithers, add
`--stack-oversample 2`.
→ [workflows/mosaics.md](docs/workflows/mosaics.md),
[reference/stacks-and-mosaics.md](docs/reference/stacks-and-mosaics.md)

### 7. L1 ramps → L2, then detector non-linearity

```bash
roman-l1-batch plan --manifest /tmp/l1/manifest.jsonl --output-root /data/phot --program 1024
slurm/submit_l1.sh --program 1024 --limit 1          # one SCA file first, to size the jobs
roman-mast --l2-dir /data/phot/01024/l2              # local L2 behaves like MAST, no token
roman-lolo run /data/phot/01024/l2 --out-dir lolo --scas 1 --filter F106
```

Some programs have only L1 ramps on MAST. `roman-l1-batch` runs romancal on
them, one SCA file per task, and writes `cal_files.txt` lists. `--l2-dir`
then works with `roman-mast`, `roman-fits`, `roman-phot`, `roman-mosaic`,
`roman-color` and `roman-metadata`. `roman-lolo` fits the count-rate
non-linearity from lamp-on / lamp-off sets. Size the romancal jobs from a
one-file test: a 16-resultant ramp needs more than 7 GB.
→ [workflows/ramps-to-l2.md](docs/workflows/ramps-to-l2.md)

### 8. Telemetry, attitude and the RCS ice monitor

```bash
roman-telem --plot-groups config/tlm_groups.yaml --list-groups                # what groups exist
roman-telem -m WFI_MCE_SRCS_PD1_V WFI_MCE_SRCS_PD2_V -s 2026-09-29 -e 2026-09-30 \
    -o pd.csv --plot-output pd.png                                            # two mnemonics, one day
roman-telem --plot-groups config/tlm_groups.yaml --select-groups temp_mpa_ctrl \
    -s 2026-10-23T06:00 -e 2026-10-23T08:00 --program-spans --program-filter 1059 \
    --plot-output mpa.png                                                     # detector temperature, 1059 shaded
roman-telem --mnemonics-file config/ACS_Attitude.txt -s 2026-09-29T02:31:31 \
    -e 2026-09-29T02:36:42 -o acs.csv                                         # attitude quaternion over one exposure
roman-telem -m WFIF_FAC_EPSILON WFIF_FAC_DELTA WFIF_FAC_ZETA -s 2026-09-29T02:31:31 \
    -e 2026-09-29T02:36:42 -o fac.csv --plot-output fac.png --plot-per-mnemonic   # guiding errors
roman-radec-to-pitchyaw 83.82 -5.39 2026-11-21                                # pitch/yaw/PA of a target on a date
roman-mast --visit-id 0105901001001001001 --pitch-roll                        # pitch/roll/yaw of real exposures
roman-telem --ice-monitor --ice-cache-dir ~/ice_cache -o ice.csv --plot-output ice.png
```

<p align="center"><img src="docs/img/telem_rcs_pd_led_sequence.png" width="560" alt="The two RCS photodiodes through one LED sequence, from roman-telem"><br>
<sub>The two RCS photodiodes through one LED sequence on 2026-09-29 (<code>roman-telem -m WFI_MCE_SRCS_PD1_V WFI_MCE_SRCS_PD2_V</code>, 30 min of public Engineering DB telemetry). More plots: <a href="docs/workflows/telemetry.md">workflows/telemetry.md</a>.</sub></p>

The ice monitor follows the RCS photodiodes through every pass of the ice
monitor programs (1039 and 1063), per LED band, relative to a reference
pass. Use `-m`, not `--mnemonics`, which argparse reads as
`--mnemonics-file`. The telemetry is public: no token. More examples (the
attitude quaternion turned into RA/Dec/PA and checked against MAST, guiding
NEA, Python API, parquet output):
→ [workflows/telemetry.md](docs/workflows/telemetry.md),
attitude: [reference/attitude.md](docs/reference/attitude.md)

### 9. Many exposures on a SLURM cluster, and the roman-phot watchdog

```bash
export ROMAN_PHOT_ENV=/shared/roman/env.sh             # your copy of slurm/env.sh.example
slurm/submit.sh --program 1043 --execution-plan 3      # roman-phot, one array task per 8 exposures
slurm/submit_groups.sh roman-mosaic --program 1084 --filter F158   # one task per mosaic (or stack) group
slurm/submit_epsf_lib.sh LIB                           # ePSF library, one task per (filter, SCA)
slurm/submit_l1.sh --program 1024                      # romancal L1 → L2, one task per SCA file
roman-cmdlog --failed                                  # what failed, where, with SLURM job ids
roman-phot-digest                                      # programs/exposures done since you last looked
```

**The watchdog keeps roman-phot up with new data.** Each `submit.sh` call
is one plan → array → report cycle. It skips exposures that are already
done or claimed by a running cycle, so it can run on a schedule. There are
two ways to schedule it:

```bash
# With scrontab (`scrontab -e`): every 3 hours, the last 2 days of data
#SCRON --time=00:10:00 --job-name=roman-phot-cron
0 */3 * * * ROMAN_PHOT_ENV=/shared/roman/env.sh /path/to/roman-mast-tools/slurm/submit.sh --days 2

# Without scrontab: a job that queues its own next run, then runs one cycle
sbatch --export=ALL,ROMAN_PHOT_ENV=/shared/roman/env.sh slurm/watch.sbatch --days 2
scancel --name=roman-phot-watch                        # stop it
```

`INTERVAL` (default `3hours`) sets the time between `watch.sbatch` runs.
Every `roman-*` command logs what it ran and what it wrote to
`~/.roman-mast-tools/commands.jsonl`. `roman-cmdlog --find PATH` tells you
which command made a folder. Setup, sizing and retries:
[slurm/README.md](slurm/README.md),
[reference/calibration-and-ops.md](docs/reference/calibration-and-ops.md).

---

## Getting started, step by step

### 1. Install

You need Python 3.10 or newer (tested with 3.12) and git.

```bash
git clone https://github.com/RomanSpaceTelescope/roman-mast-tools.git
cd roman-mast-tools
python -m venv .venv
source .venv/bin/activate
pip install -e ".[dev]"
```

This installs every `roman-*` command (see [All the tools](#all-the-tools))
and the pinned `astroquery` that streaming needs. For `roman-phot`, also
download the STPSF data files and set `STPSF_PATH`
([INSTALL.md](INSTALL.md#for-roman-phot-stpsf-data-and-crds-required));
nothing else needs setting up. Conda, Windows and troubleshooting:
[INSTALL.md](INSTALL.md).

### 2. Check the install (no network, no token)

```bash
python -m pytest -q tests/test_workflow_1_look.py   # about 30 s
python -m pytest -q                                 # everything, a few minutes
```

The tests make small synthetic L2 files and run every workflow above on
them, offline.

### 3. Look at real Roman data (no token)

Roman data on MAST are public. Stream one SCA of program 1084 and save a
picture:

```bash
roman-view-sca --program 1084 --execution-plan 4 --pass 3 --segment 1 --observation 8 \
    --visit 1 --exposure 4 --sca 10 --grid --save-png wfi10.png
```

That takes under a minute, most of it for the ~70 MB download. Then run
photometry on the same SCA:

```bash
export ROMAN_PHOT_OUTPUT_ROOT=$HOME/roman_phot     # where outputs go
roman-phot --visit-id 0108404003001008001 --exposures 4 --scas 10 --workers 1
ls $ROMAN_PHOT_OUTPUT_ROOT/01084/exposures/*/
```

### 4. Search MAST (no token)

Roman data on MAST and the Roman Engineering DB telemetry are public, so
searches, streaming and telemetry work without a token:

```bash
roman-mast --program 1059 --execution-plan 1 --pass 1    # one line per exposure
roman-mast --help                                        # every filter
roman-telem -m SCF_AC_SDR_QBJ_1 -s 2026-11-10T00:00:00 -e 2026-11-10T00:01:00 -o q.csv  # telemetry
```

### 5. A MAST token (optional)

You only need a token for data that are still in an exclusive-access
period. Every tool uses one when it finds one, and runs anonymously
otherwise.

1. Sign in at <https://auth.mast.stsci.edu/token> and create a token with
   Roman access.
2. Save it once on each machine:

```bash
roman-mast --save-token      # paste the token; saved to ~/.mast_token, readable only by you
roman-mast --check-token     # says where the token comes from and whether MAST accepts it
```

Every tool finds the token the same way: `--api-token` on the command line,
then the `MAST_API_TOKEN` environment variable, then `~/.mast_token` (or the
file named by `MAST_TOKEN_FILE`). A token MAST refuses gives a warning, and
the tool goes on anonymously. Never commit the token.

### 6. Choose where outputs go

`roman-phot` and the program tools write under one output root: the
`ROMAN_PHOT_OUTPUT_ROOT` environment variable, else `[paths] output_root`
in `~/config.ini` or `./config.ini` (example: `config/config.ini.example`),
else the current folder.

```bash
echo 'export ROMAN_PHOT_OUTPUT_ROOT=/data/phot' >> ~/.bashrc
```

### 7. Pick a workflow

Go back to [the workflows](#workflows). Each page under
[docs/workflows/](docs/README.md) walks through one on real data.

---

## All the tools

| Command | What it does | Reference |
| --- | --- | --- |
| `roman-mast` | List exposures and products on MAST (program, visit ID, filter, date, ...) or in local L2 folders, with pitch/roll/yaw (`--pitch-roll`); save and check an optional MAST token | [data-access](docs/reference/data-access.md) |
| `roman-fits` | Stream SCAs to FITS files; L3 visit coadds (`--coadd`) | [data-access](docs/reference/data-access.md) |
| `roman-fits --stack` | Stack repeats or dithers on the SCA grids; drizzle (`--stack-oversample`); destripe | [stacks-and-mosaics](docs/reference/stacks-and-mosaics.md) |
| `roman-asdf` | Download the ASDF files themselves, names unchanged | [data-access](docs/reference/data-access.md) |
| `roman-diff`, `roman-ratio` | A − B or A / B of two selections (SCAs or whole exposures, MAST or local) | [data-access](docs/reference/data-access.md) |
| `roman-metadata` | Every header keyword of every SCA, as a CSV | [data-access](docs/reference/data-access.md) |
| `roman-view-sca` | One SCA in matplotlib (window or PNG), with channel grid, background and quick photometry options | [data-access](docs/reference/data-access.md) |
| `roman-color` | RGB composite of three filters, or a full-resolution grayscale PNG: one SCA, the focal plane, stacks or mosaics | [roman-color](docs/reference/roman-color.md) |
| `roman-mosaic` | Gap-filled sky mosaics straight from MAST, one per dither group; `--from-tiles` re-renders | [stacks-and-mosaics](docs/reference/stacks-and-mosaics.md) |
| `roman-zoom` | Tile pyramid of a mosaic or big image for the browser (HTML), map viewers (MBTiles) or BigTIFF | [stacks-and-mosaics](docs/reference/stacks-and-mosaics.md) |
| `roman-hips` | roman-mosaic folders as HiPS (Aladin, Pixel Clarity) | [stacks-and-mosaics](docs/reference/stacks-and-mosaics.md) |
| `roman-stack-depth` | Does stacking reach the depth it should? Random-aperture noise in single exposures and mosaics | [stacks-and-mosaics](docs/reference/stacks-and-mosaics.md) |
| `roman-group-batch` | `roman-fits --stack` or `roman-mosaic` as a SLURM array, one task per group | [stacks-and-mosaics](docs/reference/stacks-and-mosaics.md) |
| `roman-phot` | Photometry of every SCA: point / extended / bright-star / artifact catalogs, ePSF fluxes, background, zodi and sky-model maps, zoo pages | [roman-phot](docs/reference/roman-phot.md) |
| `roman-phot-rezp` | Fix the magnitudes of older roman-phot outputs (DN/s zeropoint on MJy/sr data) in place | [roman-phot](docs/reference/roman-phot.md) |
| `roman-zp-correct` | Bring finished roman-phot / roman-l4 outputs to the WFI flux-scale correction table (per filter × SCA) in place | [roman-phot](docs/reference/roman-phot.md) |
| `roman-nea` | Guiding noise-equivalent angle (FAC telemetry) for roman-phot outputs, and NEA vs pitch and roll | [telemetry](docs/reference/telemetry.md) |
| `roman-phot --crowdphot` | Crowded SCAs measured by [CrowdPhot.jl](https://github.com/crowdphot/CrowdPhot.jl) (Julia, by Chris Garling; optional: `pip install ".[crowd]"`, then `roman-crowdphot-install`) | [crowdphot](docs/reference/crowdphot.md) |
| `roman-crowdphot-install`, `roman-crowdphot-flag` | Install the optional CrowdPhot.jl (and Julia if needed) outside the repository; add or recompute CrowdPhot quality flags in finished catalogs | [crowdphot](docs/reference/crowdphot.md) |
| `roman-crowd-check` | Is the photometry right in a crowded field? Model and residual images, artificial stars, repeatability per method | [crowded-photometry](docs/reference/crowded-photometry.md) |
| `roman-zodi` | Predicted zodiacal light (zodipy) for any pointing, time and filter | [roman-phot](docs/reference/roman-phot.md) |
| `roman-rbt` | Predicted total sky (STScI Roman Background Tool: zodi + galactic + thermal) | [roman-phot](docs/reference/roman-phot.md) |
| `roman-background` | WFI background vs pitch and roll across programs, from roman-phot outputs | [program-tools](docs/reference/program-tools.md) |
| `roman-epsf-lib`, `roman-epsf-lib-batch` | Build and check a 9-zone ePSF library per filter and SCA (also as a SLURM array) | [epsf-library](docs/reference/epsf-library.md) |
| `roman-psf-grating` | Faint grating spectra in the wings of saturated stars | [psf-grating](docs/reference/psf-grating.md) |
| `roman-grating-spec` | Clean spectrum of both grating features for one bright star, compared with a stellar template | [grating-spec](docs/reference/grating-spec.md) |
| `roman-halo` | Remove saturated stars' halos, spikes and streaks from L2 SCAs down to the background | [halo](docs/reference/halo.md) |
| `roman-clean` | Mask bad pixels the DQ array misses and fill saturated star cores from a PSF, for display | [clean](docs/reference/clean.md) |
| `roman-lflat` | Large-scale flat (L-flat) and SCA-to-SCA steps from dithered star photometry | [lflat](docs/reference/lflat.md) |
| `roman-phot-batch` | `roman-phot` over many exposures as a SLURM array | [program-tools](docs/reference/program-tools.md), [slurm/README.md](slurm/README.md) |
| `roman-catalog` | Merge a program's catalogs into one source list with Roman IDs and Gaia names | [program-tools](docs/reference/program-tools.md) |
| `roman-catalog-force` | Forced aperture + ePSF photometry of every catalog source in every covering exposure | [program-tools](docs/reference/program-tools.md) |
| `roman-catalog-plots` | Diagnostic plots of that catalog: Hess, color-color, counts, depth, repeatability, Gaia | [program-tools](docs/reference/program-tools.md) |
| `roman-l4` | MAST's own (L4) per-SCA source catalogs as roman-phot-style exposure folders | [program-tools](docs/reference/program-tools.md) |
| `roman-trend` | Repeatability and epoch-to-epoch photometric trends for revisited fields | [program-tools](docs/reference/program-tools.md) |
| `roman-cog` | Per-exposure aperture corrections from each exposure's own stars | [program-tools](docs/reference/program-tools.md) |
| `roman-sky` | All programs in an output root on one all-sky map (PNG + interactive HTML) | [program-tools](docs/reference/program-tools.md) |
| `roman-stars` | Every good star in all programs of an output root: one star catalog, Gaia/2MASS/PS1 matches, color terms, zeropoint checks | [program-tools](docs/reference/program-tools.md) |
| `roman-seds` | Measured SEDs (Gaia XP + 2MASS/AllWISE/PS1) for the stars of a catalog | [program-tools](docs/reference/program-tools.md) |
| `roman-ext-vet` | Flag extended sources that are detector features, persistence or deblending artifacts | [program-tools](docs/reference/program-tools.md) |
| `roman-zoo-force` | Cutouts and forced fluxes at chosen positions in every exposure that covers them | [program-tools](docs/reference/program-tools.md) |
| `roman-zoo-align` | The same objects on the same grid in every exposure, plus difference zoos | [program-tools](docs/reference/program-tools.md) |
| `roman-zoo-label`, `roman-zoo-trainer` | Label zoo stamps (galaxy / star / artifact) and train the classifier roman-phot uses | [program-tools](docs/reference/program-tools.md) |
| `roman-ssc-spec`, `roman-ssc-spec-compare` | List, plot, export and compare SSC prism spectra | [ssc-spec](docs/reference/ssc-spec.md) |
| `roman-ice`, `roman-ice-rcs`, `roman-ice-public` | Ice on the detectors: a thin-film model fitted to roman-trend tables, the comparison with the RCS LEDs, and a public ice-model correction | [ice workflow](docs/workflows/ice.md) |
| `roman-l1-batch` | romancal L1 → L2 for programs with no archive L2, as a SLURM array | [calibration-and-ops](docs/reference/calibration-and-ops.md) |
| `roman-lolo` | Count-rate non-linearity from lamp-on / lamp-off L2 | [calibration-and-ops](docs/reference/calibration-and-ops.md) |
| `roman-flat` | RCS flat and dark levels per SCA in DN/s and e/s | [calibration-and-ops](docs/reference/calibration-and-ops.md) |
| `roman-cmdlog` | What was run, where, and what it wrote | [calibration-and-ops](docs/reference/calibration-and-ops.md) |
| `roman-phot-digest` | Which programs and exposures roman-phot processed since you last looked; CSV / PostgreSQL export | [calibration-and-ops](docs/reference/calibration-and-ops.md) |
| `roman-s3-check` | Where this machine's S3 traffic goes and what it costs | [calibration-and-ops](docs/reference/calibration-and-ops.md) |
| `roman-telem` | Engineering DB telemetry: query, save, plot, CAR bands, RCS ice monitor | [telemetry](docs/reference/telemetry.md) |
| `roman-radec-to-pitchyaw`, `roman-pitchyaw-to-radec` | Roman pitch, yaw and V3PA for a target and a date, and back (from roman-opup-tools; roman-opup-tools itself is not needed) | [attitude](docs/reference/attitude.md) |
| `python -m roman_telem_plot` | Re-plot a saved telemetry CSV | [telemetry](docs/reference/telemetry.md) |

Every tool takes `--help`. The per-tool manual, with each tool's main
options and examples, is [docs/reference/tools.md](docs/reference/tools.md).

## Repository layout

| Folder | What is in it |
| --- | --- |
| `src/` | The Python modules: one per tool, plus shared ones such as `roman_mast.py` and `roman_token.py`; `src/roman_crowdphot_jl/` holds the Julia scripts that drive the optional CrowdPhot.jl |
| `config/` | Telemetry groups (`tlm_groups.yaml`), the CAR list, `config.ini.example` |
| `slurm/` | SLURM job scripts, `env.sh.example` and the watchdog ([slurm/README.md](slurm/README.md)) |
| `notebooks/` | Tutorial and explanatory notebooks, and `phot_products/` for browsing outputs |
| `examples/` | `carina_1059_color.json`: the Pixel Clarity colors of the Carina mosaic (workflow 6) |
| `docs/` | Workflow walk-throughs, reference pages, lessons learned |
| `tests/` | Unit tests, offline workflow tests on synthetic data (`synthetic.py`), and real-data tests (marked `network`) |

## Tests

```bash
python -m pytest -q                         # all tests, a few minutes
python -m pytest -q --offline               # skip the real-data (network) tests
python -m pytest -q -m network              # only the real-data tests (~1 min, cached)
python -m pytest -q tests/test_workflow_2_photometry.py
```

`tests/synthetic.py` writes real `roman_datamodels` L2 files with stars and
galaxies at known sky positions and a gWCS. It can also add throughput
changes, lamp pedestals and count-rate non-linearity. The workflow tests
read these files through `--l2-dir` and replace MAST, the Engineering DB
and SLURM with small stand-ins. They check results, not only that files
appear. For example, stars must land where the WCS puts them, `roman-trend`
must measure the injected throughput loss, and `roman-lolo` must recover
the injected non-linearity.

Tests marked `network` (`tests/test_real_mast.py`, part of
`tests/test_roman_attitude.py`) use real public data instead, with no
token: MAST searches on program 1062, Engineering DB telemetry for one of
its exposures, and the JPL Horizons Sun. They check that independent real
sources agree, for example the attitude quaternion in the telemetry
against MAST's pointing. Results are cached in `$ROMAN_TEST_CACHE`
(default `~/.cache/roman-mast-tools-tests`); without network they are
skipped. The workflow tests stay synthetic: they need full-size L2 files
(about 130 MB per SCA) and a known truth (injected stars, trends, ice and
non-linearity) to check against.

## Documentation

- [docs/](docs/README.md): every workflow step by step, and reference pages
  for every tool, option and output.
- [docs/reference/tools.md](docs/reference/tools.md): the per-tool manual.
- [docs/lessons-learned.md](docs/lessons-learned.md): what running these
  tools on WFI data taught us (MAST access, memory, PSFs, batch runs).
- Known problems and their workarounds:
  [docs/README.md](docs/README.md#known-problems-checked-2026-10-07).
- [INSTALL.md](INSTALL.md), [DEVELOPMENT.md](DEVELOPMENT.md),
  [slurm/README.md](slurm/README.md).

## Credits

- [CrowdPhot.jl](https://github.com/crowdphot/CrowdPhot.jl), the crowded-field
  PSF photometry behind `roman-phot --crowdphot`, is developed by Chris
  Garling and contributors (MIT license). It is an optional dependency, not
  part of this repository; see [docs/reference/crowdphot.md](docs/reference/crowdphot.md#credits).
- `roman-clean` follows the methods of [flo](https://github.com/darioflute/flo)
  by Dario Fadda (a separate implementation).
- `roman-rbt` is a port of STScI's Roman Background Tool
  ([roman_notebooks](https://github.com/spacetelescope/roman_notebooks)).
- Third-party packages and licenses: [NOTICE.md](NOTICE.md).

## Notes

- MAST sometimes fails searches for a while (`401 Only authorized users…`,
  with or without a token). Wait and retry.
- Questions about Roman data products or MAST access: the Roman Help Desk
  at STScI.
- License: [LICENSE.md](LICENSE.md), [NOTICE.md](NOTICE.md).
