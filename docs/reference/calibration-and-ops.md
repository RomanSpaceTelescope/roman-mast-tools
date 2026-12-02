# Calibration and operations: `roman-l1-batch`, `roman-lolo`, `roman-flat`, `roman-cmdlog`, `roman-phot-digest`, `roman-s3-check`

Six tools that sit around the main data tools rather than on top of them:

| You want to... | Tool |
| --- | --- |
| make L2 files yourself for a program MAST has only as L1 ramps (e.g. 1024) | [`roman-l1-batch`](#roman-l1-batch-l1--l2-with-romancal-on-slurm) |
| measure count-rate non-linearity from lamp-on / lamp-off pairs (1024 pass 27) | [`roman-lolo`](#roman-lolo-count-rate-non-linearity-from-lamp-on--lamp-off) |
| measure RCS flat and dark levels per SCA in DN/s and e/s (1051 RCS tuning) | [`roman-flat`](#roman-flat-rcs-flat-and-dark-levels-per-sca) |
| find out which command made a file, and re-run it | [`roman-cmdlog`](#roman-cmdlog-what-was-run-and-what-it-wrote) |
| see which programs roman-phot processed since you last looked, or load that into PostgreSQL | [`roman-phot-digest`](#roman-phot-digest-what-roman-phot-processed) |
| understand what S3 traffic costs on AWS, and why | [`roman-s3-check`](#roman-s3-check-s3-traffic-costs) |

Batch runs on SLURM in general: [slurm/README.md](../../slurm/README.md).

---

## `roman-l1-batch`: L1 → L2 with romancal, on SLURM

Some programs have no L2 on MAST, only the L1 `_uncal` ramps. Program 1024
is the example: when this tool was written (2026-10-05), MAST had 828 L1
SCA files in 46 exposures, all 16-resultant ramps of 0.5 GB, and no L2 at
all. `roman-l1-batch`
downloads each ramp, runs romancal's full `ExposurePipeline` on it, and
writes the files MAST would have served. The other tools then read them with
`--l2-dir`.

The pipeline picks its own steps per exposure type, as the archive does:
dq_init, saturation, refpix, dark_decay, wfi18_transient, linearity,
rampfit, dark_current, assign_wcs, photom, plus flat_field, source_catalog
and tweakreg for WFI_IMAGE / WFI_LOLO.

```bash
export ROMAN_PHOT_ENV=/shared/roman/env.sh          # sets ROMAN_PHOT_OUTPUT_ROOT, CRDS_PATH, token

# One SCA file first, to size memory and time (read l1_summary.csv in the run folder)
slurm/submit_l1.sh --program 1024 --limit 1

# The rest of the program (files already done are skipped)
slurm/submit_l1.sh --program 1024

# Only some of it
slurm/submit_l1.sh --program 1024 --pass 27 --exposure-type WFI_IMAGE --filter F087,F158

# Rerun the failed or killed tasks of a finished run
slurm/submit_l1.sh --retry $ROMAN_PHOT_OUTPUT_ROOT/_runs/l1-20261005T120000Z

# One ramp already on disk, no MAST, no SLURM
roman-l1-batch calibrate r..._uncal.asdf --out-dir out/ --skip refpix
```

`submit_l1.sh` runs `roman-l1-batch plan` on the login node, submits one
array task per SCA file (`roman-l1-batch run`), and a `report` job after
them. The three steps can also be run by hand, one after another, without
SLURM ([slurm/README.md](../../slurm/README.md#l1--l2-with-romancal-one-task-per-sca-file)).

### Options

`plan` (and `submit_l1.sh`, which passes its arguments on):

| Option | What it means |
| --- | --- |
| `--program`, `--pass`, `--segment`, `--observation`, `--visit`, `--visit-id`, `--exposures`, `--scas` | Which L1 SCA files (MAST `product_type` UNCAL) |
| `--filter F087,F158` | Only these optical elements (`DARK` for darks) |
| `--exposure-type WFI_IMAGE,WFI_LOLO` | Only these exposure types (default: all, darks included) |
| `--days N`, `--start-date DATE` | Only recent exposures |
| `--include-mast-l2` | Also calibrate files MAST already has an L2 for (e.g. to compare) |
| `--skip tweakreg,source_catalog` | Skip pipeline steps in every task (default: none) |
| `--manifest FILE` | Where the plan goes (`submit_l1.sh` sets it) |
| `--output-root DIR` | Root for the outputs (default `$ROMAN_PHOT_OUTPUT_ROOT`) |
| `--chunk N` | SCA files per array task (default 1); raise it if there are more tasks than SLURM's `MaxArraySize` |
| `--limit N` | Only the first N files, for a test |
| `--force` | Redo files that are already calibrated |

`run`: `--index` (default `$SLURM_ARRAY_TASK_ID`), `--scratch` (where the
ramp is downloaded, default `$TMPDIR`), `--keep-uncal`.
`calibrate`: `--out-dir`, `--skip`, `--no-prefetch` (let romancal fetch CRDS
files itself), `--info-json`, `--skip-resultants N` / `--keep-resultants K`
(fit only part of the ramp), `--save-diffs` (below), `--override REFTYPE=FILE`
(use FILE instead of the CRDS choice, e.g. `--override linearity=roman_wfi_linearity_0074.asdf`; a bare CRDS name
is downloaded; repeatable; recorded in `--info-json`). For RCS / DARK-filter ramps under CRDS 0093 add `--no-prefetch`
(the ePSF rules reject DARK and the prefetch retries for ~90 s).

`calibrate --save-diffs` also writes `<name>_diffs.asdf`: the consecutive
differences of the ramp, taken just before the ramp fit, in DN/s. They have the
reference-pixel, dark-decay, WFI18-transient and **linearity** corrections in,
but not the dark (romancal 1.2.0 subtracts the dark from the slope after the
fit) and not the flat. Arrays: `diff` (N−1, 4096, 4096) float32 =
(R[i+1] − R[i]) / (t[i+1] − t[i]); `dq` uint8 = groupdq[i] | groupdq[i+1]
(no JUMP flags: jumps are found inside the ramp fit); `pixeldq`; `t_mid` and
`t_diff` (s); `read_pattern`; `meta`. About 1 GB per SCA for a 16-resultant ramp
(lz4). The L2 from the same run is unchanged (checked bit for bit). Check:
mean(diff) = L2 (data + dumo) × flat + dark to 0.1 %.

`submit_l1.sh` settings, as environment variables: `THROTTLE` (tasks at
once, default 18), `CHUNK` (1), `CPUS` / `MEM` / `TIME` per task (2 / 32G /
2 h), `PARTITION`, `RUN_ROOT` (default `$ROMAN_PHOT_OUTPUT_ROOT/_runs`).

### Outputs

- `$ROMAN_PHOT_OUTPUT_ROOT/<program>/l2/<exp_label>/`, e.g.
  `01024/l2/0102405027001002001_0001_f087/`: `*_cal.asdf`, `*_wcs.asdf`,
  `*_cat.parquet` and `*_segm.asdf`, with MAST's file names.
- A `*_l1.json` per SCA: romancal version, CRDS context, steps run, number
  of resultants, time and peak memory.
- `cal_files.txt` in each exposure folder and one per program.
- In the run folder: `manifest.jsonl`, `l1_summary.csv` (one row per SCA
  file: `ok` / `failed` / `missing`, resultants, download seconds, pipeline
  minutes, `peak_rss_gb`, romancal version, CRDS context), `retry.txt` and
  `logs/`.

The `_cal.asdf` is moved into place last, so a killed task leaves nothing
that looks done, and submitting again only redoes what is missing.

### Using the result

`--l2-dir PATH` makes `roman-mast`, `roman-fits`, `roman-mosaic`,
`roman-phot`, `roman-metadata`, `roman-phot-batch` (and so
`slurm/submit.sh`) and `roman-color` read local `*_cal.asdf` files instead
of MAST. PATH is a folder searched recursively, a `cal_files.txt`, or one
file; repeatable. The usual filters (`--program`, `--pass`, `--filter`,
`--exposure`, `--visit-id`, `--detector`, `--days`, ...) pick among the
local files, exposures are grouped as MAST groups them, and timing, V1
pointing and PI come from the files. No MAST query and no token. Outputs
land where a MAST run would put them. Only `_cal` files (no `--kinds`, no
`--coadd`).

```bash
L2=$ROMAN_PHOT_OUTPUT_ROOT/01024/l2
roman-mast   --l2-dir $L2                                   # list the local exposures
roman-phot   --l2-dir $L2 --filter F158 --exposure 1        # photometry
roman-fits   --l2-dir $L2 --pass 27 --observation 8 --to fits
roman-mosaic --l2-dir $L2 --filter F158                     # one mosaic per dither group
roman-color  --l2-dir $L2 --program 1024 --gray F158 --exposure 1 --sca 1
slurm/submit.sh --l2-dir $L2                                # photometry of all, on SLURM
roman-lolo   list $L2                                       # lamp-on/off sets (below)
```

### Things to know

- **The full pipeline has not been run on a 1024 ramp yet.** On the 7 GB
  development machine romancal 1.1.0 accepted a 1024 ramp, resolved every
  reference file, and then ran out of memory in dq_init (1 GB for the
  16 × 4096 × 4096 float32 copy alone). Whether it gets through refpix,
  linearity and ramp fitting is untested.
- **romancal 1.2.0 needs keys that current L1 ramps lack** (checked on 1006, 2026-11-12). With rad 1.2.1 the
  save fails with `'wfi_acm_z_defocus_size' is a required property`, then `'bam' is a required property`. romancal's
  migration adds them only for old datamodel tags. `calibrate_file` now adds them to the ramp first
  (`_fill_missing_keys`; the same values romancal's migration uses; `bam` stays `"?"`; `keys_added` in the task info).
  Notes: `notes/romancal_1.2.0_upgrade_2026-11-12.md`.
- **Memory and time per task are guesses** (32 GB, 2 h). A 6-resultant ramp
  needed ~3.5 GB without refpix. Run `--limit 1` first and size from
  `peak_rss_gb` in `l1_summary.csv`; then set `MEM=` and `TIME=`.
- **1024's headers say `nresultants: 17`, the data has 16.** This may be why
  the archive pipeline skipped them.
- **Download** is 23–28 s per SCA file; astroquery holds up to ~1.25 GB
  during it.
- **CRDS.** The full pipeline needs every reference type: ~2.1 GB per
  detector, ~38 GB for all 18, in `CRDS_PATH` (put it on shared storage).
  Tasks fetch their references first and retry after 30 s when another task
  is fetching the same file. Defaults when unset: `CRDS_SERVER_URL` =
  `https://roman-crds.stsci.edu`, `CRDS_PATH` = `~/crds_cache`.
- **tweakreg needs the internet** (it aligns to Gaia). Without it on the
  compute nodes, `--skip tweakreg,source_catalog`.
- **Scratch:** one ramp (~0.5 GB) at a time in `TMPDIR`, removed afterwards;
  `ROMAN_SCRATCH` in `env.sh` moves it.
- The romancal version is whatever is installed; MAST's own 1024 L1 files
  say 1.0.2.
- `roman-l1-batch` is not recorded by [`roman-cmdlog`](#roman-cmdlog-what-was-run-and-what-it-wrote).

---

## `roman-lolo`: count-rate non-linearity from lamp-on / lamp-off

Program 1024 (pass 27) tests detector reciprocity. Each filter observes a
star field twice at the same pointing: with the RCS lamp off (WFI_IMAGE),
then with an LED adding a near-uniform pedestal (WFI_LOLO). If the detector
is reciprocal, the lamp adds the same rate to faint and bright pixels. If
not, the added rate depends on how bright the pixel already was.

`roman-lolo` fits the model of
[RomanSpaceTelescope/roman-lolo](https://github.com/RomanSpaceTelescope/roman-lolo),
a power-law count-rate non-linearity (CRNL):

    S = S_cal (s / S_cal)^α        measured rate S, true rate s
    Δ = S_on − S_off               = the pedestal φ for every pixel when α = 1

α − 1 is the CRNL; it is also reported as % per decade of rate. `S_cal`
(100 DN/s) is a convention: changing it rescales φ, not α.

How it works:

1. **Sets.** The lamp state comes from each file's metadata (lamp on/off,
   LED band and counts) and exposure type. A set is one lamp-off observation
   plus the lamp-on observations after it in the same pass and filter.
   On 1024 pass 27 that is 7 sets, one per filter; F106 has four lamp levels
   (LED counts 60, 300, 600, 1200) on one lamp-off observation.
   When the observations of a pass and filter use more than one telescope
   pointing (V1 RA/Dec more than 30″ apart), each pointing is its own set,
   labelled `<lamp-off visit>_<filter>_p<N>`. 1024 pass 34 (F106 only)
   takes every observation at 3 pointings, 2 exposures each, about 0, 3700
   and 10 000 px apart: 3 sets, LED counts 60 / 300 / 600 / 1200 / 3000
   at every pointing, plus one 15000-count exposure at pointing 1.
   Averaging the 6 exposures of an observation (what the tool did before)
   mixed three fields.
2. **Pedestal map.** The lamp is not flat, so φ = k·P(x, y): P is a
   degree-4 polynomial through 32-px cell medians of Δ over source-free
   pixels, and k is fitted per lamp level.
3. **Two estimators,** each fitted per lamp level and jointly (one α for all
   levels):

   | Estimator | What it uses | Strength / weakness |
   | --- | --- | --- |
   | `pixel` | every pixel with lamp-off S/err > 10 and rate > 1 DN/s (400 000 sampled per level) | roman-lolo's per-pixel fit. Reads *any* change of the image between the two observations (pointing, PSF width) as non-linearity |
   | `star` | Δ summed over a 3-px aperture around isolated stars, vs. the summed per-pixel model | Flux moving inside the aperture doesn't matter. Fewer points |

4. **Unbiased selection.** With two lamp-off exposures, pixels are selected
   on one and Δ uses the other, both ways round (selecting on the same
   frame pushed α up by 0.0015 in an injection test). `--off-exposure 1|2`
   takes Δ against one lamp-off exposure only.
5. **Checks.**
   - Two null tests binned the same way: lamp-on exposure 2 − 1 and lamp-off
     exposure 2 − 1 (no lamp change in either).
   - Model-free star photometry of every exposure relative to lamp-off
     exposure 1 (`exposure_flux.png`). Stars that change between the two
     lamp-off exposures change Δ, and the fit reads that as CRNL.
   - With two lamp-off exposures, the whole fit is repeated against each one
     alone (`off_exposure_fits` in fit.json, `joint_off1`/`joint_off2` rows
     in the summary). If the two αs differ, the lamp-off frames differ.
   - Two χ² values. `chi2r` is per pixel or star (what the fit minimises).
     One star's error is ~0.5 % of Δ, so a 0.2 % trend barely moves it.
     `chi2_bin` compares the binned data with the binned model, i.e. what
     you see on the plot.
   - `alpha_consistency`: χ² and p-value of the per-level αs about the joint
     α. A small p means one power law does not describe the levels (a
     warning is logged when p < 0.01).
   - The star centroid shift and width change from lamp-off to lamp-on.
6. **Data and data + dumo.** Every unit is fitted twice: on the L2 `data`
   (optimally weighted ramp fit) in `sca_NN/`, and on data + `dumo` (the
   uniform-weight ramp fit, cosmic rays on JUMP_DET pixels clipped as in
   roman-phot) in `sca_NN/dumo/`, same file names. Optimal weights depend
   on each pixel's rate, so on the pedestal; uniform weights don't. If the
   ramps are not straight lines, the two fits read the pedestal differently
   and α differs between them (`lolo_dumo_vs_data.png`). Files without
   `dumo` get the data fit only, with a note.
7. **Residuals around the stars.** Per lamp level, the residual
   R = on − off − P around isolated stars (no other peak or bad pixel within
   7 px; single-pixel sources, peak > 60 % of the aperture flux, left out:
   hot pixels and cosmic rays in the selecting exposure), with the same
   lamp-off split as the fit, so the star template is not in R's noise.
   Each star's local offset (median of R in a 5–7 px annulus) is taken out.
   - `star_cutouts_counts<N>.png`: example stamps of R/σ, a row per flux bin.
   - `star_stacks_counts<N>.png`: median over the stars of R/F (F = lamp-off
     aperture flux), of the CRNL model M/F on the same pixels, and of
     R − M, with radial profiles. A dipole means the star moved, a ring
     means the PSF changed width, a core excess or deficit that grows with
     flux and matches the model column is non-linearity.
   - `star_decomp.csv/.png`: each star's R fitted (central 11×11 px) as
     flux change × T + shift · ∇T + size change + offset, T = the lamp-off
     star; and again with the CRNL term, which gives that star's own α − 1.
     Plotted as medians per flux bin, one line per lamp level.

Inputs: local romancal L2 (a folder searched for `*_cal.asdf`, files, or a
`cal_files.txt`, e.g. what `roman-l1-batch` wrote), or MAST L2 with
`--program`.

```bash
# Which sets are in the L2 that roman-l1-batch wrote
roman-lolo list /data/phot/01024/l2

# One filter, one SCA (about 40 s); plots and tables in lolo/<set>/
roman-lolo run /data/phot/01024/l2 --out-dir lolo --scas 1 --filter F106

# Everything, 4 units at a time, then the summary
roman-lolo run /data/phot/01024/l2 --out-dir lolo --workers 4
roman-lolo report lolo

# SLURM: one array task per (set, SCA); `list --out-dir` writes the inventory
# and prints the number of units
roman-lolo list /data/phot/01024/l2 --out-dir lolo
sbatch --array=0-125 slurm/run_tool.sbatch roman-lolo run \
    --inventory lolo/lolo_files.csv --out-dir lolo --slurm-array
sbatch slurm/run_tool.sbatch roman-lolo report lolo
```

### Options

`list` and `run`:

| Option | What it means |
| --- | --- |
| `inputs ...` | Folders, `*_cal.asdf` files or `.txt` lists |
| `--program N`, `--pass P` | MAST L2 instead of local files |
| `--scas 1-6`, `--filter F106,F158`, `--sets LABEL,...` | Subsets. A set label is the lamp-off visit ID and the filter, as `list` prints it |
| `--inventory lolo_files.csv` | Reuse the file list of an earlier `list --out-dir` instead of reading every header (what array tasks should do). Inventories written before the per-pointing sets have no `ra_v1`/`dec_v1` columns: their files count as one pointing, so write a new one for pass 34 |
| `--counts 60,300,...` | Only lamp-on observations with these LED counts (default all). E.g. leave out pass 34's single 15000-count exposure, whose DQ otherwise sets the saturation cut for the stars of every level |
| `--out-dir DIR` | Output folder (required for `run`) |

`run` only:

| Option | Default | What it means |
| --- | --- | --- |
| `--s-cal` | 100 | Pivot rate where measured = true (DN/s) |
| `--snr-min` | 10 | Pixels and stars used: lamp-off S/err above this |
| `--rate-min` | 1 | Pixels used: lamp-off rate above this (DN/s) |
| `--pedestal poly\|box` | poly | Pedestal map: polynomial over 32-px cell medians, or photutils box medians |
| `--deg` | 4 | Polynomial degree of the pedestal map |
| `--box` | 128 | Cell size for `--pedestal box` (px) |
| `--channels` | off | Add one offset per 128-column readout channel to the pedestal (bias steps between exposures) |
| `--aperture` | 3 | Star aperture radius (px) |
| `--max-pixels` | 4e5 | Random subsample of fitted pixels per level |
| `--off-exposure both\|1\|2` | both | With two lamp-off exposures: Δ against each in turn, or only against exposure 1 or 2 (the other one selects pixels and stars) |
| `--no-compare-off-exposures` | | Skip the extra fits against each lamp-off exposure alone (they add ~50 % run time) |
| `--recenter pixel\|both\|none` | none | Move each lamp-off exposure onto the lamp-on star positions before the fit: 4× ePSF from its ~2–3k isolated stars, shift from ePSF centroids (bright half, median), every source above 5σ moved by A·[E(u−d) − E(u)]. Removes the pointing dipole that pixel mode reads as CRNL. `both` = star mode too; `none` = old behaviour. fit.json `levels[].recenter` (shift per lamp-off exposure) and `recentered_motion` (shift left after) |
| `--recenter-model shift\|affine` | shift | One (dx, dy) per exposure, or affine in (x, y) (rotation / scale across the SCA) |
| `--image both\|data\|dumo` | both | Fit the L2 data (`sca_NN/`), data + dumo (`sca_NN/dumo/`), or both |
| `--dumo-jumps clip\|keep\|data` | clip | data + dumo on JUMP_DET pixels: keep the uniform value unless it is a cosmic ray (clip), always (keep), or never (data); see `roman_dumo.uniform_delta` |
| `--no-star-residuals` | | Skip the residual stamps around the stars (`star_cutouts_*`, `star_stacks_*`, `star_decomp.*`) |
| `--workers N` | 1 | (set, SCA) units in parallel, one process each |
| `--task I --ntasks N`, `--slurm-array` | | Run one unit of N (round robin); `--slurm-array` takes them from SLURM |
| `--no-plots` | | Skip the PNGs |

`report OUT_DIR` combines the per-unit fits.

### Outputs (in `--out-dir`)

| File | What it is |
| --- | --- |
| `lolo_files.csv` | Every input file and its lamp state |
| `lolo_sets.csv` | One row per set: the lamp-off and lamp-on observations |
| `<set>/sca_NN/fit.json` | Fits per level and joint, per estimator, with `chi2_bin`, `alpha_consistency`, `off_exposure_fits` and `exposure_flux` (brightest 10 % of stars per exposure) |
| `<set>/sca_NN/bins.csv` | Binned Δ / pedestal vs rate: data, per-level model, joint model, both null tests |
| `<set>/sca_NN/stars.csv` | Per star: position, flux, Δ sum, model |
| `<set>/sca_NN/exposure_flux.csv`, `.png` | Star flux in every exposure relative to lamp-off exposure 1, binned by flux |
| `<set>/sca_NN/lolo.png` | Response vs rate (pixel, star) with model and both null tests, and the pedestal map |
| `<set>/sca_NN/joint_money.png` | Joint fit: the joint model drawn per level, residuals about it, both χ² and the one-α p-value |
| `<set>/sca_NN/star_cutouts_counts<N>.png` | Example stamps of (on − off − pedestal − local offset)/σ per flux bin |
| `<set>/sca_NN/star_stacks_counts<N>.png` | Median residual stamps R/F, model M/F and R − M per flux bin, radial profiles |
| `<set>/sca_NN/star_decomp.csv`, `.png` | Per star and level: flux change, shift, size change, offset, own α − 1, aperture residual |
| `<set>/sca_NN/dumo/...` | The same products for data + dumo |
| `lolo_summary.csv` | (`report`) one row per set, SCA, image (data / dumo), level and estimator |
| `lolo_star_residuals.csv` | (`report`) star residual medians per set, SCA, image, level and flux bin |
| `lolo_alpha.png`, `lolo_focal_plane.png` | (`report`) CRNL per filter and vs pedestal, and across the focal plane, for the data (`_dumo` copies for data + dumo) |
| `lolo_dumo_vs_data.png` | (`report`) α(data + dumo) against α(data), and their difference per lamp level |

[`notebooks/lolo_exploration.ipynb`](../../notebooks/lolo_exploration.ipynb)
walks through one set on one SCA with the same functions: images of
lamp-off, lamp-on, Δ and the pedestal map, roman-lolo's two diagnostic
plots, pixel vs star response, all lamp levels, and an injection test.
[`notebooks/lolo_pass34_exploration.ipynb`](../../notebooks/lolo_pass34_exploration.ipynb)
does pass 34 (one SCA and pointing from local L2: `LOLO_L2_DIR`, `LOLO_SCA`,
`LOLO_POINTING`, optional `LOLO_RUN_DIR` = a `roman-lolo run --out-dir`):
residual stamp mosaics of stars and galaxies, the shift / blur of every
exposure (common mode), one α per star, α of galaxy pixels, and per-level α
of every SCA and pointing.

### Does it work?

Tested on 1024 pass 27, SCA 1, F106 and F158 (2026-10-06, when the tool
was written). There was no
romancal L2 of 1024 (see `roman-l1-batch` above), so the files came from a
simplified stand-in calibration without reference-pixel correction or jump
detection. **These numbers test the tool, not the detector.**

- Injection test on the real F106 scene: α = 1.000 / 1.005 / 1.020 in gives
  1.00015 / 1.00516 / 1.02017 (pixel) and 0.99989 / 1.00491 / 1.01990
  (star), errors 0.00015 and 0.00026.
- LED counts 60 / 300 / 600 / 1200 gave 6.4 / 30.7 / 60.9 / 121.6 DN/s on
  SCA 1; the sky is 0.24–0.29 DN/s. The lamp has a 3.5 % gradient in x and
  1 % in y.
- The pixel estimator is dominated by the image changing between
  observations: stars were 0.5 % narrower with the lamp on at level 60, and
  moved by (−0.006, −0.004) px at level 1200. The star estimator stays
  within 0.1–0.8 %.
- At the lowest lamp level the star response falls 0.7 % from faint to
  1000 DN/s stars, and one power law does not fit all four levels
  (χ²/dof 1.5–2). Whether that survives a real romancal calibration is the
  first thing to check.
- Romancal L2, F106, all 18 SCAs (2026-10-08): bright stars (> 500 DN/s in
  the aperture) are 0.52 % fainter in lamp-off exposure 1 than in exposure
  2, on every SCA (0.27–0.90 %). Every lamp-on exposure matches exposure 2
  to about −0.1 %. The other six filters don't show it (< 0.1 %), and the
  pointing and metadata of the two exposures agree. On SCA 3 the star α is
  1.0019 ± 0.0001 against lamp-off 1 alone and 0.9992 ± 0.0001 against
  lamp-off 2 alone (1.0005 with both). The per-point χ²/dof is 1.46, while
  the binned χ²/dof is 11.8. The per-level αs disagree (p ≈ 1e-48) with
  either reference, so one power law still doesn't fit.

- Issue #156 (2026-10-18), same stand-in calibration, now with an
  optimally weighted slope as `data` and romancal's uniform-weight slope as
  `dumo` (no jump detection), F106 SCA 1. Again, **this tests the tool, not
  the detector.**
  - Half of the faintest "stars" (3–9 DN/s) were single pixels (peak
    pixel 90 % of the aperture flux); they showed a −4.5 % core deficit
    in the stacks, in data and data + dumo alike. The residual stamps now
    leave them out (2130 of ~8000 per level). The star estimator still
    uses them.
  - The brightest stars' residual is a dipole: from lamp-off, the stars
    moved by +0.003 / +0.004 px in x at lamp levels 300 / 600 and by
    −0.003 px at level 1200 (the 98 s exposures). The per-level pixel αs
    follow the sign (1.0014, 1.0021 vs 0.9958); level 60 (+0.0015 px, the
    smallest pedestal) gives 0.9966.
  - data + dumo moves the joint pixel α from 0.99954 to 0.99994 (±0.00004)
    and the star α by −0.00002; per level, by −0.001 to +0.0009.

- Pass 34 (archive romancal L2, F106, SCAs 2, 3, 10, 15, 3 pointings,
  LED counts 60–3000, 2026-11-18, issue #229;
  [notes](../../notes/lolo_pass34_2026-11-18.md)):
  - Joint star α 0.9945–1.0014 (errors 0.0002–0.0003) over the 12
    (SCA, pointing) units; the same SCA at different pointings differs
    by up to 0.004. Joint pixel α 0.9981–1.0025.
  - The per-level αs have the same shape on almost every SCA and pointing: lowest
    at LED 300, highest at 1200 (pixel mode: 0.994–0.999 at 300, 1.000–1.004
    at 1200).
    One power law doesn't fit (p < 0.01 for 11 of 12 star fits).
  - Every exposure moves by the same amount on all four SCAs (0.001–0.006 px
    SCA-to-SCA rms): up to 0.065 px between the two lamp-off exposures,
    up to 0.045 px for lamp-on ones. That is pointing motion. The L2 WCS of the
    lamp-on files is about 0.1–0.3 px off in y from where the stars are.
  - As in pass 27, the two lamp-off exposures differ: at pointing 1, bright
    stars are 0.3–1.0 % fainter and slightly blurred (Δσ² = +0.013 px²) in
    exposure 2 on all four SCAs; star α against each one alone differs by
    0.002–0.006.

### Things to know

- Both images (the default) double the run time: two fits per unit, the
  files are read twice. The residual stamps add ~2 s per lamp level.
- About 35–40 s and 1.8 GB peak per (set, SCA) for the 5-level F106 set
  from local files. Pass 27 is 126 units, about 80 min one at a time. Budget
  ~1.8 GB per `--workers` process.
- With only one lamp-off exposure it falls back to the biased selection and
  records `"split": false` in the fit JSON.
- Joint fits treat the lamp levels as independent although they share the
  lamp-off frame, so joint α errors are somewhat optimistic.
- Rates stay in DN/s as in L2; no gain is applied (α does not depend on it).
- Pass 27 observations are at one pointing (pass 34: 3 per observation,
  one set each). Persistence or drift that
  differs between lamp-off and lamp-on would look like CRNL. The null tests
  only cover two exposures within one observation; `exposure_flux.png`
  covers all of them, but only for stars.
- The extra fits against each lamp-off exposure take the run from about
  85 s to about 125 s per unit for the 5-level F106 set.
- The model is re-implemented here (the module is `roman_lolo_fit.py` so it
  can't shadow the `roman_lolo` package).
- The DQ mask keeps JUMP_DET (it marks bright star cores) and drops
  DO_NOT_USE, SATURATED, GW_AFFECTED_DATA, OUTLIER, DEAD, HOT, NONLINEAR,
  NO_FLAT_FIELD, NO_GAIN_VALUE, NO_LIN_CORR, NO_SAT_CHECK and
  REFERENCE_PIXEL.

---

## `roman-flat`: RCS flat and dark levels per SCA

RCS (relative calibration system) flats are exposures with the DARK optical
element and exposure type `WFI_FLAT`: an LED (band 1–6, bank 1 or 2) lights
the detectors. Program 1051 (RCS tuning test, 2026-10-06) steps each LED and
bank through four levels plus one short bright `IM_DIAGNOSTIC` exposure, after
three darks. `roman-flat` measures how much signal each exposure put on each
SCA:

| Number | What it means |
| --- | --- |
| `median_dn_s` | median count rate of the SCA's good pixels, DN/s (as in L2) |
| `median_e_s` | median of DN/s × gain, pixel by pixel, with the CRDS gain map (e/px/s) |
| `mean_median_e_s` | per exposure: the mean of the SCA medians, e/px/s |
| `dark_e_s` | the SCA's dark level (mean of the darks' medians), listed for reference: nothing is dark-subtracted |
| `rms_pct` | pixel-to-pixel spread (1.4826 × MAD) over the median: flat non-uniformity (empty for darks) |
| `n_masked` | pixels left out: not finite, gain not finite or ≤ 0, or a bad DQ bit |

Flats come from MAST L2. Darks (`WFI_IM_DARK`) have no L2 on MAST (only
L1 ramps), so they are calibrated to L2 with `roman-l1-batch` (romancal,
the same pipeline as the archive) and read from that folder:
`$ROMAN_PHOT_OUTPUT_ROOT/<program>/l2` is picked up automatically, and
`--calibrate-darks` runs `roman-l1-batch` first, without romancal's `dark_current`
step. No dark is subtracted from the flats either: every level is as measured.

```bash
# Darks to L2 with romancal (one SCA file at a time, files already done are
# skipped), then measure flats + darks
roman-flat --program 1051 --calibrate-darks --output-root /data/roman --out-dir flat_1051

# Darks already calibrated (roman-l1-batch on SLURM): they are found under
# $ROMAN_PHOT_OUTPUT_ROOT/01051/l2
roman-flat --program 1051 --out-dir flat_1051

# What would be measured
roman-flat --program 1051 --list

# A quick look: one LED / bank, three SCAs
roman-flat --program 1051 --observation 2 --scas 1-3 --out-dir flat_test
```

### Options

| Option | What it does |
| --- | --- |
| `INPUT ...` | local L2: folders (searched for `*_cal.asdf`), files or `.txt` lists. Local files win over MAST rows of the same SCA file |
| `--program`, `--pass`, `--observation`, `--scas` | what to measure; `--program` reads the flats from MAST |
| `--no-darks` | flats only |
| `--no-mast` | local files only |
| `--calibrate-darks` | run `roman-l1-batch plan` + `run` on the program's dark ramps into `--output-root` first (needs romancal); romancal's `dark_current` step is always skipped (the darks are measured as they come off the ramp fit); `--l1-skip refpix` etc. skips more steps, `--scratch` where the ramps go |
| `--workers N` | download threads (default 4) |
| `--list` | print the files and stop |
| `--no-plot` | no PNG |

### Outputs (in `--out-dir`, default `flat_stats`)

- `flat_sca_stats.csv`: one row per exposure and SCA. Medians, robust σ,
  3σ-clipped means in DN/s and e/s, 1/5/95/99 % points in e/s, the dark
  level and `lamp_*`, median gain, counts of masked, non-finite, bad-gain
  pixels and of the DQ flags DO_NOT_USE, SATURATED, JUMP_DET, DEAD, HOT,
  WARM, NO_GAIN_VALUE, MAST's own `image_median`, the RCS settings from the
  file (`led`, `bank`, `rcs_counts`, `rcs_electronics`), MA table, number
  of resultants, gain reference used, and which romancal steps ran
  (`step_refpix`, `step_dark`, ...).
- `flat_exposures.csv`: one row per exposure (flats and darks). Mean,
  standard deviation, lowest and highest of the SCA medians (with the SCA
  numbers), mean in DN/s, mean `lamp_e_s`, total masked / saturated /
  jump-flagged pixels, and one `median_e_s_wfiNN` column per SCA.
- `flat_levels.png`: top, the mean of the SCA medians per exposure in time
  order (colour = LED, circle/square = bank 1/2, bar = lowest to highest
  SCA, hollow gray = darks); bottom, each SCA's median over the exposure
  mean for every flat.

### Things to know

- Masked = DQ bits of the stack's bad class (DO_NOT_USE, DROPOUT,
  NON_SCIENCE, DEAD, HOT, WARM, NONLINEAR, BAD_REF_PIXEL, NO_FLAT_FIELD,
  NO_GAIN_VALUE, NO_LIN_CORR, UNRELIABLE_SLOPE, UNRELIABLE_FLAT,
  REFERENCE_PIXEL), plus non-finite rates and bad gain. SATURATED and
  JUMP_DET pixels are counted and kept: the ramp fit uses their good
  resultants, and pixels saturated from the first resultant are DO_NOT_USE.
- Gain: the best CRDS `gain` reference for each SCA in the operational
  context (`$CRDS_CONTEXT` overrides), fetched over CRDS's web API into
  `$CRDS_PATH` (64 MB per SCA, no `crds` package needed). The gain the L2
  pipeline used is in `l2_gain_ref`.
- MAST flats were dark-subtracted by the archive pipeline (romancal
  `dark_current`) and are not flat-fielded; roman-flat can't undo that. The
  darks it calibrates skip `dark_current`, so they measure the full dark
  current. Darks already in the L2 folder from an earlier run with the dark
  step still have it subtracted (`step_dark` column): recalibrate them into
  a fresh `--output-root`.
- One SCA file takes ~18 s from MAST (data + DQ only). All of 1051 (1080
  flat + 54 dark files) took 93 min with 4 threads, 0.7 GB resident.
- romancal on a 1051 dark (11 resultants) needs more than ~5 GB; it was
  killed for memory on a 7.6 GB machine, also with `refpix` skipped. Run
  `roman-l1-batch` on SLURM (or a bigger machine) for the darks.

---

## `roman-cmdlog`: what was run, and what it wrote

The `roman-*` commands and the `plot_*.py` scripts log themselves, with no
flags needed:

- **Central log** `~/.roman-mast-tools/commands.jsonl` (folder:
  `$ROMAN_CMDLOG_DIR`): one line when a command starts (full command line,
  working folder, time, user, host, code version = git commit/branch and how
  many files had uncommitted changes, SLURM job/task) and one when it ends
  (ok / error / interrupted, run time, error message, and the files written:
  each file when there are at most 20, otherwise the folders with file
  counts). A run killed by SLURM or the OOM killer has no end line and shows
  as `unfinished`, with the files it got to.
- **`roman_commands.log` in each output folder**: a readable entry per
  command that wrote there, starting with a `cd ... && roman-...` line you
  can paste to re-run it.

Written files are found by watching the Python process (and its spawn
workers and roman-* subprocesses) open files for writing, rename and
symlink, so no tool has to report its outputs. Left out: files deleted
before the end (scratch, memmaps in `TMPDIR`), tempfile-named files in
`TMPDIR`, and caches (`~/.cache`, `~/.astropy`, `$CRDS_PATH`,
`$ROMAN_APCORR_CACHE_DIR`, `$ROMAN_RBT_CACHE`, ...).

```bash
roman-cmdlog                                   # last 20 commands
roman-cmdlog --tool roman-phot -n 50           # last 50 roman-phot runs
roman-cmdlog --find out/01043/exposures/EXP    # which commands wrote this file or folder?
roman-cmdlog --failed --since 2026-10-01       # errors and unfinished runs
roman-cmdlog --shell --grep 1043               # just the re-runnable command lines
roman-cmdlog --full                            # every output, code version, host, SLURM ids
```

| Option | What it means |
| --- | --- |
| `-n N` | Last N matching runs (default 20; 0 = all) |
| `--tool NAME` | Only this tool (`roman-phot`, or just `phot`) |
| `--grep TEXT` | Only commands or working folders containing this text |
| `--since DATE` | Only runs started on or after this date |
| `--failed` | Only runs that did not end ok (error, interrupted, unfinished) |
| `--find PATH` | Only runs that wrote this file, or into this folder |
| `--full` | All outputs, code version, host, SLURM ids |
| `--shell` | Only re-runnable `cd DIR && COMMAND` lines |
| `--json` | The merged start/end records, one JSON per line |
| `--log FILE` | Read another log file |

| Variable | What it means |
| --- | --- |
| `ROMAN_CMDLOG=0` | Turn logging off |
| `ROMAN_CMDLOG_DIR` | Where `commands.jsonl` lives (default `~/.roman-mast-tools`) |
| `ROMAN_CMDLOG_FOLDER_LOGS=0` | No `roman_commands.log` in output folders |
| `ROMAN_CMDLOG_MAX_FILES` | List each file up to this many (default 20), else folders only |
| `ROMAN_CMDLOG_IGNORE` | Extra folders whose files never count as outputs (`:`-separated) |

### Things to know

- **Not logged** (no logging hook in this version): `roman-l1-batch`,
  `roman-zoom`, `roman-s3-check`, `python -m roman_telem_plot` and
  `plot_prism_bkg_vs_pitch.py`.
- Calling tool functions directly from Python or a notebook is not logged;
  calling a tool's `main([...])` is.
- Files written by non-Python programs are not seen.
- Logging never stops a command: if the log can't be written, it prints one
  warning and the command carries on.
- Overhead: 3000 small file writes took 60 ms instead of 58 ms; each run
  starts with three quick `git` calls. A record is 1–3 KB, so a 1000-task
  SLURM array adds a few MB.
- Many SLURM tasks append to one file, each record in one locked write. On
  Lustre without `flock`, lines could rarely interleave; the reader skips
  broken lines.
- After pulling a version that adds a module, re-run `pip install -e .` in
  every environment, or every tool fails with
  `No module named 'roman_cmdlog'` (or the new module).

---

## `roman-phot-digest`: what roman-phot processed

`roman-phot` (and `roman-phot-batch`, which runs it) adds one record per
exposure when the exposure is finished, or when it fails. No flags needed.
Each record is one flat row with fixed fields, so the same data reads as a
short summary or loads into a database:

- **Central digest** `~/.roman-mast-tools/roman_phot_digest.jsonl` (next to
  [`commands.jsonl`](#roman-cmdlog-what-was-run-and-what-it-wrote); another
  file with `ROMAN_PHOT_DIGEST=FILE`), one JSON line per exposure.
- **`{exp_label}_digest.json` in the exposure folder**: the same record, so
  a shared output root (S3 included) carries its own history. `--scan ROOT`
  reads these, and rebuilds a record from the summary, metadata, errors and
  timing files for folders written before the digest existed.

```bash
roman-phot-digest                          # programs processed since you last looked
roman-phot-digest --by exposure            # one line per exposure
roman-phot-digest --since 7d --status partial,failed   # what went wrong this week
roman-phot-digest --scan $ROMAN_PHOT_OUTPUT_ROOT --since all   # + everything in an output root
roman-phot-digest --format csv > digest.csv            # flat table, header first
roman-phot-digest --format sql | psql -d roman         # create the table if needed, insert new rows
```

The text view looks like this (one line per program; exposures re-run into
the same folder count once, with the newest result). Real output, from test
folders on the development machine (the 01062 runs measured the sky only,
hence no sources):

```
roman-phot so far: 17 exposure(s) in 2 program(s), 5 with problems (1 earlier run(s) of the same exposures not counted)

program  exposures  ok  partial  failed  filters                                  SCAs ok/failed  point  extended  first (UTC)       last (UTC)
01043    12         11  1        0       F062 F087 F106 F129 F146 F158 F184 F213  148/1           8,369  1,466     2026-10-02 16:00  2026-10-18 22:42
01062    5          1   3        1       F062 F087 F158 F184                      60/30           0      0         2026-10-02 17:07  2026-10-02 17:47

Problems:
  partial  01062  0106201001001005001_0001_f158  2026-10-02 17:07  SCA(s) 3 failed
  failed   01062  0106201002001005001_0001_f158  2026-10-02 17:07  no SCAs completed successfully (first error: BrokenProcessPool: ...)
  partial  01062  0106201001001007001_0001_f087  2026-10-02 17:34  SCA(s) 13,14,15,16,17,18 failed
  partial  01062  0106201001001006001_0001_f184  2026-10-02 17:47  SCA(s) 14,15,16,17,18 failed
  partial  01043  0104303001001004001_0001_f158  2026-10-05 07:20  SCA(s) 11 failed
```

"Since you last looked" is the time of your previous text view: each text
view moves that mark to now (`--no-mark` doesn't). The first time, it shows
everything. The CSV, JSON and SQL outputs never move it and default to the
whole history.

| Option | What it means |
| --- | --- |
| `--since WHEN` | `last` (text default), `all` (default for csv/jsonl/sql), `24h`, `7d`, `90m`, or a date/time (`2026-10-15`, `2026-10-15T08:00`; local time unless it ends in `Z`) |
| `--program LIST` | Only these programs (`1043,1062`) |
| `--status LIST` | Only `ok`, `partial` (some SCAs failed) and/or `failed` (no catalog) |
| `--by program\|exposure` | Text view: one line per program (default) or per exposure |
| `--format text\|jsonl\|csv\|sql` | Summary, or every record as JSON lines, CSV, or PostgreSQL statements |
| `--latest` | csv/jsonl/sql: only the newest record per exposure folder (default: every run) |
| `--scan DIR ...` | Also read output folders (a root, a program folder or one exposure folder) |
| `--no-log` | With `--scan`: leave out the central digest |
| `--log FILE` | Read another digest file |
| `--schema` | Print only the PostgreSQL `CREATE TABLE` |
| `--table NAME` | Table name for `--format sql` / `--schema` (default `roman_phot_digest`) |
| `--no-mark` | Text view: keep your "last looked" mark where it is |

### The record (one row per exposure per run)

| Field | What it means |
| --- | --- |
| `record_id` | Unique key: the `roman-cmdlog` run id + the exposure label |
| `recorded_utc` | When the exposure finished or failed |
| `status` | `ok`, `partial` (some SCAs failed), `failed` (no catalog) |
| `program`, `visit_id`, `exposure`, `exp_label`, `filter` | Which exposure |
| `exposure_start`, `ra_deg`, `dec_deg`, `pa_v3_deg` | When and where it was taken (V1 pointing) |
| `input_mode` | `mast`, `l2` (`--l2-dir`), `uri`, `stack`, `mosaic` |
| `n_scas`, `n_scas_failed`, `failed_scas`, `n_stage_errors` | SCAs with a catalog, SCAs that failed (and which), non-fatal per-SCA errors |
| `n_sources`, `n_point`, `n_extended`, `n_bright_stars`, `n_artifact` | Catalog sizes, summed over SCAs |
| `bkg_level_median`, `epsf_fwhm_median`, `depth_psf_median` | Median over SCAs: sky (MJy/sr), ePSF FWHM (pixels), 5σ ePSF depth (AB) |
| `wall_s` | Photometry + catalog time for the exposure (seconds) |
| `out_dir` | The exposure's output folder |
| `user_name`, `host`, `slurm_job`, `run_id`, `tool`, `command` | Who ran what, where (`run_id` finds the run in `roman-cmdlog --json`) |
| `code_version`, `code_commit`, `code_branch`, `code_modified_files` | Which code (and how many files had uncommitted changes) |
| `error` | Why it failed |
| `source` | `live` (written by the run) or `scan` (rebuilt from an older folder) |
| `schema_version` | Record layout version (1) |

### Into PostgreSQL

`--format sql` writes `CREATE TABLE IF NOT EXISTS roman_phot_digest (...)`
(with column types and comments) and one
`INSERT ... ON CONFLICT (record_id) DO NOTHING` per record, so loading the
whole digest again only adds the new rows. Pipe it into `psql`, or make the
table once (`--schema`) and copy the CSV:

```bash
roman-phot-digest --schema | psql -d roman
roman-phot-digest --format csv > digest.csv
psql -d roman -c "\copy roman_phot_digest FROM 'digest.csv' CSV HEADER"   # fails on rows already loaded: use --format sql to top up
```

A scanned record (`source = scan`) has no run id, so its `record_id` is
`scan:<folder>:<time>`; the same folder scanned again gets the same id.

### Things to know

- The digest is written only by `roman-phot` / `roman-phot-batch`. Other
  tools are in the [command log](#roman-cmdlog-what-was-run-and-what-it-wrote).
- `roman-phot --remake-mosaics` and `--image-mosaic`-only runs make no
  catalog and add no record.
- Many SLURM tasks append to one digest file, each record in one locked
  write (as the command log). If the home folder is not shared between
  nodes, each node has its own digest: use the folder records
  (`--scan ROOT`) for the full picture.
- A record is about 1.1 KB. Writing it takes under 10 ms; it never
  stops the photometry (a problem prints one warning).
- `partial` counts SCAs listed in `errors.json` that have no row in the
  summary. Scanning an old folder, an `errors.json` older than that run is
  ignored.
- `roman-phot-digest` itself is not in the command log (like `roman-cmdlog`).

---

## `roman-s3-check`: S3 traffic costs

On AWS, what S3 traffic costs depends on the network path, not on the
program that sends it. Mountpoint-S3 mounts (`/mnt/roman-science-*`),
boto3, s3fs and the AWS CLI all talk to the same S3 endpoints. The subnet's
route table decides the path:

| Path | What you pay per GB (us-east list price) |
| --- | --- |
| S3 gateway VPC endpoint, bucket in the same region | nothing |
| Internet gateway (public subnet), bucket in the same region | nothing |
| NAT gateway (private subnet, no gateway endpoint) | $0.045, both directions |
| Bucket in another region | + $0.01 (us-east-1 ↔ us-east-2) to $0.02; gateway endpoints don't reach other regions |

The tools move far more bytes **in** from MAST than they write **out**:

- Streaming reads ~132 MB per SCA (data + dq + err of a 210 MB cal file),
  about 2.4 GB per exposure, from MAST's bucket
  `roman-hlpp-arch-stor-l2-ops` in us-east-1 (measured 2026-10-06 on
  program 1043).
- A roman-phot exposure folder is 5–200 MB (5 MB for 1043, 42 MB for 1062,
  184 MB for 1055/M13).
- Each tool that streams the same exposure (roman-phot, roman-fits
  --stack, roman-mosaic, roman-color, ...) downloads it again. Reading
  outputs back from a mount (roman-catalog, roman-trend, `--stack-dir`,
  `--from-tiles`) downloads them again too, unless the mount has a local
  `--cache`.
- Through a NAT gateway, the inputs alone cost about $107 per 1000
  exposures for roman-phot, and the same again for each other tool that
  streams them.

`roman-s3-check` reports the path and the cost from inside the machine: EC2
instance metadata (region, VPC, subnet, public IP), the bucket behind each
Mountpoint mount and that bucket's region, and the subnet's route table and
S3 endpoints.

```bash
roman-s3-check /mnt/roman-science-east-2/mrizzo/outputs            # inputs + this bucket
roman-s3-check /mnt/roman-science-east-2/mrizzo/outputs --sizes    # + bytes per folder/type
roman-s3-check s3://smdc-rom-com-ops/rrn-ops --exposures 5000      # scale the estimate
roman-s3-check --mast-file r0104303001001001001_0001_wfi01_f062_cal.asdf   # re-probe MAST's bucket
```

| Option | What it means |
| --- | --- |
| `PATH ...` | Output folders on Mountpoint-S3 mounts, or `s3://bucket/prefix` |
| `--bucket NAME` | The bucket behind PATH, when it can't be found from the `mount-s3` process (one PATH only) |
| `--exposures N` | Scale the per-exposure estimate to N exposures (default 1000) |
| `--out-gb-per-exposure GB` | Output written per exposure (default: measured by `--sizes`, else 0.1) |
| `--sizes` | Walk each PATH and report bytes by folder and file type, and per roman-phot exposure folder (LIST requests only, no downloads) |
| `--mast-file NAME` | Re-measure MAST's data bucket and region from this file's pre-signed URL (needs `MAST_API_TOKEN`) |

The usual fix is an S3 **gateway endpoint** on the subnet's route table. It
is free, needs no code change, and covers every client, MAST's pre-signed
URLs included. That holds as long as compute, MAST's data (us-east-1) and
the output bucket are in one region and the endpoint policy allows the
buckets.

### Things to know

- Not yet run on a real EC2 node, Mountpoint mount or route table; the
  logic was tested against a fake instance-metadata server and made-up
  route tables (12 cases).
- The route lookup needs `botocore` (installed with s3fs) and
  `ec2:Describe*` permission; without either it says so and gives a price
  range.
- Finding the bucket behind a mount reads the `mount-s3` command line from
  `/proc`; if that is hidden, pass `--bucket`.
- `--sizes` walks the tree through the mount: LIST requests only, but slow
  on a large tree.
- Prices are hard-coded us-east list prices, for orientation. The AWS bill
  line items (`NatGateway-Bytes`, `DataTransfer-Regional-Bytes`, ...) are
  the reference.
- `AWS_EC2_METADATA_SERVICE_ENDPOINT` overrides the metadata address.
  `AWS_ENDPOINT_URL_S3` (or `AWS_ENDPOINT_URL`) tells it that clients use
  an S3 interface-endpoint URL.
