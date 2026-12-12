# roman-phot on SLURM

Runs `roman-phot` on every exposure as a SLURM job array, on a schedule, and
tells you where the time went. `roman-fits --stack` and `roman-mosaic` can
also run one `--group-by` group per array task, see
[Stacks and mosaics](#stacks-and-mosaics-one-task-per-group), and programs
with only L1 on MAST can be calibrated to L2 with romancal, one SCA file per
task, see [L1 → L2 with romancal](#l1--l2-with-romancal-one-task-per-sca-file).
An ePSF library can be built one filter and SCA per task, see
[ePSF library](#epsf-library-one-task-per-filter-and-sca).

```
submit.sh ─► roman-phot-batch plan  ─► manifest.jsonl (exposures not yet done)
          ─► sbatch phot_array.sbatch  (--array=0-N%THROTTLE; CHUNK exposures/task)
                └─ roman-phot-batch run --index $SLURM_ARRAY_TASK_ID
                      one spawn pool per task, one worker per SCA; each worker
                      streams its own SCA (MAST or S3) and photometers it
          ─► sbatch phot_report.sbatch (afterany) ─► timing_report.txt, run_summary.csv
```

## One-time setup

1. `pip install -e .[profile]` into the cluster environment (installs `roman-phot-batch`,
   `roman-group-batch`, `roman-l1-batch` and `roman-epsf-lib-batch`).
2. `cp slurm/env.sh.example /shared/roman/env.sh`, then set the environment
   activation, `ROMAN_PHOT_OUTPUT_ROOT`, the shared cache paths (`CRDS_PATH`,
   `STPSF_PATH`, `ROMAN_APCORR_CACHE_DIR`) and, only if you use one, the MAST token file.
3. Warm the aperture-correction cache once per filter set:
   `sbatch --export=ALL,ROMAN_PHOT_ENV=/shared/roman/env.sh slurm/warm_cache.sbatch`.
   Skip this if you run with `--no-stpsf`.

## Run

```bash
export ROMAN_PHOT_ENV=/shared/roman/env.sh
slurm/submit.sh --visit-id '01062*'               # a MAST query (any roman-mast filters)
slurm/submit.sh --days 2                           # "everything recent"
slurm/submit.sh --s3-prefix s3://bucket/roman/l2   # direct S3, no MAST
slurm/submit.sh --days 2 -- --no-stpsf --share-bkg # roman-phot options after --
```

Each `submit.sh` call is one cycle. To keep up with new data, run cycles on a
schedule (see [Continuous mode](#continuous-mode)). Reruns are idempotent:

- An exposure is **done** when `{exp_label}_timing.json` exists. It is
  written last, so a killed task leaves the exposure to be re-planned.
- Exposures listed by a cycle whose report hasn't run are **claimed** and
  skipped by the next plan. Claims expire after `--stale-hours`, 24 by default.

Knobs (environment variables for `submit.sh`):

| Knob | Default | What it does |
|---|---|---|
| `CHUNK` | 8 | Exposures per array task. Aim for 10–60 min tasks. |
| `THROTTLE` | 20 | Maximum concurrent array tasks. This also bounds load on MAST/S3. |
| `PARTITION` | none | Which partition to submit to. |

sbatch's own input variables also work, e.g. `SBATCH_ACCOUNT=<account>` if
your site needs an account on every job.

## Continuous mode

Every few hours, a cycle asks MAST what's new, runs the exposures that
aren't done yet, and writes everything under one output folder. Nothing
stays running between cycles.

### 1. Output folder

Set `ROMAN_PHOT_OUTPUT_ROOT` in `env.sh`. It must be on storage every node
can see.

```
$ROMAN_PHOT_OUTPUT_ROOT/
  <program>/exposures/<exp_label>/   catalogs, summary/metadata CSVs, PNGs,
                             mosaic_data.npz, <exp_label>_timing.json (written last = done)
  <program>/image/, <program>/background/   links to the mosaic PNGs
  _runs/<UTC timestamp>/     one per cycle: manifest.jsonl, logs/, status/,
                             timing_report.txt, run_summary.csv, report.done
```

Scheduled jobs start with a bare environment, so `env.sh` must also
activate the Python environment (uncomment one of the lines at its top) and,
if you use a MAST token, point at the token file (public data need none).

### 2. What to watch

The plan arguments choose which exposures each cycle looks at:

| Arguments | Watches |
|---|---|
| `--days 2` | every exposure from the last 2 days |
| `--program 1054 --days 2` | one program |
| `--days 2 --no-dark` | skip darks (nothing to photometer) |
| `--days 2 --optical-element F158` | one filter |

`--days N` counts back from now (UTC). Make N longer than the cycle
interval, plus however late data can show up on MAST, plus any time jobs
wait in the queue. An exposure that reaches MAST after it has left the
window is never picked up. To backfill, run
`slurm/submit.sh --start-date 2026-09-01 ...` once by hand.

MAST can list an exposure before all of its SCA files can be downloaded, so
each cycle asks MAST which files exist (only for exposures not already done
or claimed, about 1 s each) and leaves an exposure until all 18 SCAs are
there. The plan log names each one it is waiting for. A few exposures never
get all 18 (4 of 976 in the two weeks to 1 October 2026), so once an
exposure ended more than `--partial-after` hours ago (default 24) it runs
with the SCAs it has. Keep that shorter than `--days`. `--partial-after never`
waits for ever. The SCA count comes from the metadata rows; MAST's product
list is not asked by default (slow and drops rows at random, 2026-11-12);
`--enumerate-products` turns on a one-SCA-per-exposure check, cached in
`<runs-root>/verified_exposures.json`. Searches over a time window find the
programs first (two one-SCA probes), then search each program, 6 at a time. With `-- --scas 1-6` (or `--detector`), only those SCAs need
to be there.

roman-phot options go after `--` and apply to every cycle. Changing them
(or the code) later doesn't redo exposures that are already done. To redo
them, see [Reprocessing](#reprocessing).

### 3. Run one cycle by hand first

```bash
export ROMAN_PHOT_ENV=/shared/roman/env.sh
slurm/submit.sh --program 1054 --days 2 -- --no-stpsf
# submit.sh: 3 task(s) -> array 1234, report 1235, run dir .../_runs/20260925T120000Z
slurm/submit.sh --program 1054 --days 2 -- --no-stpsf
# submit.sh: nothing to do        (claimed by the cycle above)
```

### 4a. Schedule with scrontab

Check that `scrontab -l` works on your cluster. If it says scrontab is
disabled, use 4b. Then run `scrontab -e` and add:

```
#SCRON --time=00:10:00 --job-name=roman-phot-cron
0 */3 * * * ROMAN_PHOT_ENV=/shared/roman/env.sh /shared/roman-mast-tools/slurm/submit.sh --days 2 --no-dark -- --no-stpsf
```

Add `#SCRON --partition=...` / `--account=...` lines if your site needs
them, and put `CHUNK=` / `THROTTLE=` / `PARTITION=` in front of `submit.sh`
to change those. To stop, remove or comment out the line.

### 4b. Without scrontab: a job that queues itself

`watch.sbatch` runs one cycle, then submits itself again to start
`INTERVAL` later (default `3hours`). Start it once, from the repo root:

```bash
sbatch --export=ALL,ROMAN_PHOT_ENV=/shared/roman/env.sh,INTERVAL=3hours \
    slurm/watch.sbatch --days 2 --no-dark -- --no-stpsf
scancel --name=roman-phot-watch     # stop
```

It queues its next run before starting the cycle, so a failed cycle doesn't
break the chain. If a run is already pending, it doesn't add another.
Its logs go to `_runs/watch-<jobid>.out`. If your site allows `crontab` on
login nodes, a crontab line calling `submit.sh` works too.

### 4c. No SLURM (one workstation)

```bash
export ROMAN_PHOT_OUTPUT_ROOT=/data/roman/phot    # plus MAST_API_TOKEN if you use one
while true; do
  RUN=$ROMAN_PHOT_OUTPUT_ROOT/_runs/$(date -u +%Y%m%dT%H%M%SZ); mkdir -p "$RUN"
  N=$(roman-phot-batch plan --manifest "$RUN/manifest.jsonl" --output-root "$ROMAN_PHOT_OUTPUT_ROOT" \
        --chunk 100000 --days 2 --no-dark -- --no-stpsf --workers 8 | tail -n 1)
  if [ "$N" -gt 0 ]; then
    roman-phot-batch run --manifest "$RUN/manifest.jsonl" --index 0
    roman-phot-batch report --manifest "$RUN/manifest.jsonl"
  else
    rm -rf "$RUN"
  fi
  sleep 3h
done
```

### Keeping an eye on it

- `squeue -u $USER` shows the `roman-phot-cron`/`roman-phot-watch`,
  `roman-phot` (array) and `roman-phot-report` jobs.
- The newest `_runs/*/timing_report.txt` ends with how many exposures
  failed or went missing, and names the missing ones. `status/task_*.json`
  lists failures per task.
- `roman-phot-batch report --output-root $ROMAN_PHOT_OUTPUT_ROOT` summarizes
  everything processed so far into CSVs in the output root.
- `roman-cmdlog --failed --since YYYY-MM-DD` lists tasks that errored or
  were killed (timeout, OOM: no end record), with their SLURM job/task ids
  (`--full`). Every task logs to `~/.roman-mast-tools/commands.jsonl`.

Things to know:

- A failed exposure gets no timing file, so every cycle retries it. One
  that always fails is retried every cycle. Watch the failed count in
  `timing_report.txt`.
- The report job runs even when array tasks fail (`afterany`). If it is
  cancelled, that cycle's exposures stay claimed for `--stale-hours` (24 h).
- Cycles don't pile up. `flock` stops two cycles planning at once, and
  claims stop them running the same exposure. A cycle that takes longer than
  the interval just means the next one picks up only what's new.
- Cycles with nothing to do delete their run directory. The others stay in
  `_runs/` and are small; prune them as you like.
- After rotating the MAST token, overwrite the token file. The next cycle
  uses the new one; tasks already running keep the old one.

## Reprocessing

After a code or option change, add `--reprocess` to the plan arguments to
redo exposures that are already done. Outputs are overwritten in place, so
you don't need to delete any folders:

```bash
slurm/submit.sh --program 1047 --reprocess -- --no-stpsf
# [batch] 212 exposure(s) found: 212 to run, 0 already done, 0 claimed by unfinished runs
# [batch] reprocessing outputs finished before 2026-09-28T18:04:11Z; to resume this
#         reprocess later, plan again with --reprocess 2026-09-28T18:04:11Z
```

- **What gets redone:** every exposure the other arguments select whose
  `{exp_label}_timing.json` is older than the cutoff. With a bare
  `--reprocess` the cutoff is the moment of planning. The cutoff is stored
  in the manifest, so the array tasks need no extra flag, and a requeued
  task skips exposures this reprocess has already redone.
- **Resuming:** if some tasks time out or fail, run the same command with
  the printed time, e.g. `--reprocess 2026-09-28T18:04:11Z`. Only
  exposures not yet redone since then are planned. To redo everything
  finished before a code change, give that time instead:
  `--reprocess 2026-09-28` (dates and times are UTC).
- **Continuous mode:** never put a bare `--reprocess` in the scrontab or
  `watch.sbatch` line, because every cycle would redo everything again. A
  fixed time is safe: add `--reprocess 2026-09-28T18:00Z` to the scheduled
  line to spread a large reprocess over several cycles alongside new data.
  Once everything is redone the cycles have nothing extra to do, and you
  can remove it.
- **Interrupted tasks:** before an exposure is redone, its old
  `_timing.json` is removed. If the task dies part-way, that exposure no
  longer counts as done, and the next cycle picks it up.
- **Leftover files:** a run only writes files it has content for (e.g. an
  empty per-SCA catalog isn't written). A file the new run didn't produce
  keeps the old run's contents. Files older than the exposure's
  `_timing.json` are leftovers.
- **Claims:** exposures claimed by a cycle that is still running are
  skipped. Resume with the same cutoff once that cycle has reported.

`roman-phot-batch run --force` still exists to re-run one task's slice by
hand. `--include-done` is an old name for a bare `--reprocess`.

## Stacks and mosaics: one task per group

`roman-fits --stack` and `roman-mosaic` make their `--group-by` groups one
after the other. `submit_groups.sh` runs each group as its own array task
instead, so a program's dither groups run side by side:

```
submit_groups.sh ─► roman-group-batch plan  ─► the tool's --list → manifest.jsonl (one line per group)
                 ─► sbatch group_array.sbatch  (--array=0-N%THROTTLE; one group per task)
                       └─ roman-group-batch run --index $SLURM_ARRAY_TASK_ID
                             lists the groups again, checks this one's members,
                             runs the same command with --groups <its number>
                 ─► sbatch group_report.sbatch (afterany) ─► groups_summary.csv, retry.txt
```

Give the tool name and its usual arguments. Check the groups first with the
tool's own `--list`:

```bash
export ROMAN_PHOT_ENV=/shared/roman/env.sh
roman-mosaic --program 1084 --filter F158 --group-by pass,dither --list      # what the groups are
slurm/submit_groups.sh roman-mosaic --program 1084 --filter F158 --group-by pass,dither
slurm/submit_groups.sh roman-fits --stack --group-by observation --program 1031 --pass 3 --sca-only
# submit_groups.sh: tasks 0-11 -> array 1234, report 1235, run dir .../_runs/groups-20261004T120000Z
```

- **Where outputs go:** where the tool puts them. Without `--out-dir`, that
  is `$ROMAN_PHOT_OUTPUT_ROOT/<program>/mosaics/<label>_nNN/` and
  `.../<program>/exposures/v<visit>_<label>_stackNN/`, as for a single run.
  The run folder (`_runs/groups-<time>/`) holds the manifest, `logs/` (one
  log per group), `status/` and the report.
- **Picking groups:** the tool's `--groups 2-5` limits the run to those
  groups, numbered as `--list` shows them. `roman-fits --stack` now takes
  `--groups` too.
- **If MAST changes in between:** group numbers follow the order MAST
  returns the exposures in. Each task lists the groups again and runs the
  one whose exposures match the plan. If new exposures joined that group,
  the task stops with state `changed` rather than make a different stack;
  submit again to plan with the new data.
- **After the run:** `groups_summary.csv` has one row per group: `ok`,
  `failed`, `missing` (the task never finished, e.g. hit its time limit),
  or `changed`, with minutes, peak memory and the output folder. Failed
  and missing tasks are listed in `retry.txt`;
  `slurm/submit_groups.sh --retry <run dir>` reruns just those.
- **Sizing:** each task asks for 4 CPUs, 16 GB and 8 h (`CPUS=`, `MEM=`,
  `TIME=` in front of `submit_groups.sh` change them). A mosaic needs
  ~1.7 GB plus page cache, whatever the number of exposures. Most of the
  time is MAST downloads, about 2.7 min per exposure with the default
  3 download threads (`--workers`), so a 36-exposure group takes ~1.6 h.
  `THROTTLE` (default 6) caps the number of groups running at once, and so
  the load on MAST.
- **Scratch:** mosaics and reprojected stacks keep their sums in memmaps in
  TMPDIR, 18 bytes per mosaic pixel (~9 GB for a 12-exposure 1084 group).
  Set `ROMAN_SCRATCH` in `env.sh` if node-local `/tmp` is small; each task
  then uses (and removes) its own folder there.
- `slurm/run_tool.sbatch` is still there for a single run of any tool as
  one job.

### Very large mosaics (1054 Galactic Centre, ~12 Gpx per filter)

What worked for 1054 (Oct 2026, `hpc-big-mem-st`, hpc6id.32xlarge nodes):

```bash
# 1. One grid for all filters, planned from every plan you will mosaic
#    (~2 min, WCS only). A shared grid is used as is, never extended:
#    inputs outside it are cut, so re-plan when plans are added
#    (1054 p3 grid 111589 px wide, p3+p4+p5 112072 px).
roman-mosaic --program 1054 --execution-plan 3,4,5 --group-by filter \
    --write-grid grids/1054_p3_p4_p5.json
# 2. One task per filter.
PARTITION=hpc-big-mem-st MEM=300G TIME=12:00:00 ROMAN_SCRATCH=/scratch/$USER \
ROMAN_PHOT_ENV=~/env.sh slurm/submit_groups.sh roman-mosaic --program 1054 \
    --execution-plan 3,4,5 --group-by filter --grid-from grids/1054_p3_p4_p5.json \
    --max-mpix 13000 --sky overlap-gain --feather 100 \
    --out-dir $ROMAN_PHOT_OUTPUT_ROOT/01054/mosaics/gapfilled
```

- **`--max-mpix`:** the default 1500 refuses these grids; inputs reach
  10200–11900 Mpx per filter, so 13000.
- **Memory:** 300G ran fine (84 exposures per filter, 3–4 tasks per
  node). sacct MaxRSS sits at the limit because the memmaps' page cache is
  charged to the job; the process itself needs a few GB. Smaller limits
  were not tried.
- **Scratch:** 18 bytes per covered pixel (~214 GB per filter) plus
  `--sky overlap*`'s saved inputs (8 bytes/px, ~95 GB): ~310 GB per task,
  on node-local NVMe (`ROMAN_SCRATCH=/scratch/$USER`; not set in env.sh,
  so the variable on the command line is what the tasks see).
- **Time:** ~3.5–4.2 h for 84 exposures per filter; scales with exposures
  (p3+p4+p5: 112 exposures for F062/F184/F213, 84 for F106/F129/F158 → ~4–6 h).
- **HiPS:** written by default (`<label>/<label>_hips/`, from the
  accumulators); a failure is logged, and `roman-hips <label>` redoes it.

### Splitting one big mosaic: `--split N`

One task per group doesn't help when the program is one big group (1084
F158 is a single 36-exposure dither group, ~1.6 h in one task).
`--split N` (roman-mosaic only) cuts every group into three stages, each
its own array, started one after the other:

```
submit_groups.sh --split N ─► plan: groups → manifest (ref, parts, merge per group)
   ─► ref array    one task per group: plans the grid, puts the first exposure on it
   ─► part array   (after ref) N other exposures per task, registered against
                   the first exposure; all parts of all groups run side by side
   ─► merge array  (after parts) one task per group: adds the parts, writes the
                   usual tiles / binned FITS / PNGs / CSVs, removes _split/
   ─► report       groups_summary.csv (one row per task, with stage and part)
```

```bash
slurm/submit_groups.sh --split 4 roman-mosaic --program 1084 --filter F158
# submit_groups.sh: ref 0-0 -> array 1234;part 0-8 -> array 1235;merge 0-0 -> array 1236; report 1237, ...
```

- **Same mosaic, faster:** a 36-exposure group with `--split 4` is one
  ref task (one exposure), 9 parts of 4 exposures, one merge. At ~2.7 min
  per exposure that is roughly 3 + 11 min plus the merge (reading the
  parts back and writing the tiles) instead of ~1.6 h, if 9 tasks can run
  at once (`THROTTLE`). An estimate: not yet timed at that size.
- **What differs from a single run:** registration. A single run
  registers each SCA against everything already on the grid; a part only
  has the first exposure plus its own exposures, so sky the first exposure
  never covered is registered against fewer inputs. Within a pointing
  pattern that overlaps the first exposure this changes nothing that
  matters (see the PR for the comparison). Sums are added in another
  order, so pixel values differ in the last float32 bits.
- **Disk:** the stages hand over their sums in `<mosaic>/_split/` on the
  output storage (or a `<mosaic>` folder in `--split-dir`), 14 bytes per
  pixel of each part's bounding box: up to the whole grid per part when its exposures span the
  pattern (~7 GB for the 1084 12-exposure grid). The merge removes it.
  Each part and the merge also need the usual 18 bytes per grid pixel of
  TMPDIR scratch.
- **Retry:** the report writes `retry_ref.txt`, `retry_part.txt` and
  `retry_merge.txt`; `submit_groups.sh --retry RUN_DIR` resubmits them in
  that order. A merge fails (and is listed) when any part of its group
  failed.
- **By hand:** the same stages are roman-mosaic flags: `--groups K
  --split-chunk N --split-stage ref`, then `--split-stage 1`, `2`, ...,
  then `--split-stage merge`, all with the same other arguments.

Without SLURM, the same steps run one group after another:

```bash
RUN=$ROMAN_PHOT_OUTPUT_ROOT/_runs/groups-test; mkdir -p "$RUN"
N=$(roman-group-batch plan --manifest "$RUN/manifest.jsonl" roman-mosaic --program 1084 --filter F158 | tail -n 1)
for ((i = 0; i < N; i++)); do roman-group-batch run --manifest "$RUN/manifest.jsonl" --index $i; done
roman-group-batch report --manifest "$RUN/manifest.jsonl"
```

## L1 → L2 with romancal: one task per SCA file

Some programs have no L2 on MAST, only the L1 `_uncal` ramps (1024: 46
exposures of 16-resultant ramps, 828 SCA files of 0.5 GB). `submit_l1.sh`
runs romancal's full exposure pipeline on each one:

```
submit_l1.sh ─► roman-l1-batch plan  ─► MAST product_type UNCAL → manifest.jsonl
                                        (one line per SCA file without a MAST L2, not yet done)
             ─► sbatch l1_array.sbatch  (--array=0-N%THROTTLE; CHUNK SCA files per task)
                   └─ roman-l1-batch run --index $SLURM_ARRAY_TASK_ID
                         downloads the ramp to TMPDIR, runs ExposurePipeline in a
                         child process, moves _cal/_wcs/_cat/_segm into place
             ─► sbatch l1_report.sbatch (afterany) ─► l1_summary.csv, retry.txt, cal_files.txt
```

```bash
export ROMAN_PHOT_ENV=/shared/roman/env.sh
slurm/submit_l1.sh --program 1024 --limit 1          # one SCA file first: check memory and time
slurm/submit_l1.sh --program 1024                    # the rest (done files are skipped)
slurm/submit_l1.sh --program 1024 --pass 27 --exposure-type WFI_IMAGE --filter F087,F158
# submit_l1.sh: tasks 0-826 -> array 1234, report 1235, run dir .../_runs/l1-20261005T120000Z
```

- **What it calibrates:** every L1 SCA file that matches (`--program`,
  `--pass`, `--observation`, `--visit-id`, `--exposures`, `--filter`,
  `--exposure-type`, `--scas`, `--days`), except those MAST already has an
  L2 for (`--include-mast-l2` keeps them, e.g. to compare). Plan prints one
  line per exposure with its type and what it will do.
- **Pipeline:** romancal's `ExposurePipeline` with its own steps for each
  exposure type, as the archive runs it: dq_init, saturation, refpix,
  dark_decay, wfi18_transient, linearity, rampfit, dark_current,
  assign_wcs, photom, plus flat_field, source_catalog and tweakreg for
  WFI_IMAGE / WFI_LOLO. `--skip tweakreg,source_catalog` (or any step)
  drops steps in every task. Each SCA file runs in its own process, so its
  memory goes back to the system when it is done.
- **Where outputs go:** `$ROMAN_PHOT_OUTPUT_ROOT/<program>/l2/<exp_label>/`,
  e.g. `01024/l2/0102405027001002001_0001_f087/`, with the files MAST would
  have (`*_cal.asdf`, `*_wcs.asdf`, `*_cat.parquet`, `*_segm.asdf`) and a
  `*_l1.json` per SCA (romancal version, CRDS context, steps run, time,
  memory). The `_cal.asdf` is moved in last, so a killed task leaves
  nothing that looks done, and submitting again only redoes what is
  missing. `--force` redoes everything (a requeued task skips what it
  already redid).
- **Photometry and images from the result:** `--l2-dir
  $ROMAN_PHOT_OUTPUT_ROOT/01024/l2` makes roman-phot, roman-fits,
  roman-mosaic and roman-color read these files instead of MAST, with the
  usual filters (`--filter F158 --exposure 1`, ...);
  `slurm/submit.sh --l2-dir $ROMAN_PHOT_OUTPUT_ROOT/01024/l2` runs
  photometry on them all. The report also writes `cal_files.txt` in each
  exposure folder and one per program, for `--l2-dir`, `roman-phot
  --uri-file` or `slurm/submit.sh --uri-list`.
- **After the run:** `l1_summary.csv` has one row per SCA file (`ok`,
  `failed`, `missing`), with number of resultants, download seconds,
  pipeline minutes, peak memory, romancal version and CRDS context.
  Failed and missing tasks go to `retry.txt`;
  `slurm/submit_l1.sh --retry <run dir>` reruns just those.
- **Sizing:** each task asks for 2 CPUs, 32 GB and 2 h (`CPUS=`, `MEM=`,
  `TIME=`). Not yet measured on a full 16-resultant ramp: a 6-resultant
  ramp needed ~3.5 GB without refpix, and the 16-resultant one needs 1 GB
  just for its float32 copy in dq_init. Run `--limit 1` first and size
  from `peak_rss_gb` in `l1_summary.csv`. `THROTTLE` (default 18) caps the
  tasks running at once; with 828 SCA files, keep `CHUNK` (default 1)
  such that the task count stays under the cluster's `MaxArraySize`.
- **CRDS:** the first run on a detector downloads ~2.1 GB of reference
  files (linearity, inverse linearity, refpix, dark, …), ~38 GB for all 18,
  into `CRDS_PATH` (set it in `env.sh` to shared storage). Tasks that fetch
  the same file at once retry after 30 s instead of failing. The
  `--limit 1` test run fills one detector; with the plan's order (one
  exposure's 18 SCAs, then the next) the first wave fetches each detector
  once.
- **Scratch:** one ramp (~0.5 GB) at a time in TMPDIR, removed afterwards
  (`ROMAN_SCRATCH` in `env.sh` moves it).

Without SLURM, the same steps one after another:

```bash
RUN=$ROMAN_PHOT_OUTPUT_ROOT/_runs/l1-test; mkdir -p "$RUN"
N=$(roman-l1-batch plan --manifest "$RUN/manifest.jsonl" --program 1024 --scas 1 --limit 2 | tail -n 1)
for ((i = 0; i < N; i++)); do roman-l1-batch run --manifest "$RUN/manifest.jsonl" --index $i; done
roman-l1-batch report --manifest "$RUN/manifest.jsonl"
```

`roman-l1-batch calibrate FILE_uncal.asdf --out-dir DIR [--skip refpix]`
calibrates one ramp already on disk.

## ePSF library: one task per filter and SCA

`roman-epsf-lib build` makes each filter's 18 SCA ePSFs one after the
other. Each (filter, SCA) takes about half a minute (more with many
exposures to read), so a library of 8 filters takes over an hour. The
pairs don't depend on each other. `submit_epsf_lib.sh` builds each one in
its own array task and writes the library report once they're all done:

```
submit_epsf_lib.sh ─► roman-epsf-lib-batch plan  ─► manifest.jsonl (one line per filter + SCA with star files)
                   ─► sbatch epsf_lib_array.sbatch  (--array=0-N%THROTTLE; CHUNK pairs per task)
                         └─ roman-epsf-lib-batch run --index $SLURM_ARRAY_TASK_ID
                               builds LIB/epsf/FILTER/scaNN.fits, keeps its report rows in the run folder
                   ─► sbatch epsf_lib_report.sbatch (afterany) ─► LIB/report/, epsf_summary.csv, retry.txt
```

```bash
export ROMAN_PHOT_ENV=/shared/roman/env.sh
slurm/submit_epsf_lib.sh /shared/roman/epsf_lib                      # every filter and SCA collected
slurm/submit_epsf_lib.sh /shared/roman/epsf_lib --filters F158 --programs 1043 1062
# submit_epsf_lib.sh: tasks 0-143 -> array 1234, report 1235, run dir .../_runs/epsf-lib-20261006T120000Z
```

- **Options:** the same as `roman-epsf-lib build` (`--filters`, `--scas`,
  `--programs`, `--exclude`, `--since`, `--until`, `--max-stars`,
  `--min-stars`, `--oversampling`). The ePSFs and the report are the same
  files a single `roman-epsf-lib build` writes.
- **After the run:** `LIB/report/` has the zones / exposures / rejected
  CSVs and the ePSF grid PNG of every filter, and `history.csv` one row
  per pair built. `epsf_summary.csv` in the run folder has one row per
  pair: `ok`, `empty` (too few stars), `failed` or `missing` (the task
  never finished), with stars used, seconds and peak memory. Failed and
  missing tasks go to `retry.txt`; `slurm/submit_epsf_lib.sh --retry
  <run dir>` reruns them and writes the report again.
- **Sizing:** each task asks for 1 CPU, 8 GB and 1 h (`CPUS=`, `MEM=`,
  `TIME=`). A pair took 20–35 s here whatever the number of stars (the
  ePSF build uses at most 200 stars per zone). Peak memory grows with
  the stars collected on that SCA (all stamps are read at once, ~8 kB per
  star): 0.25 GB for 1,650 stars, 0.9 GB for 83,000. `CHUNK=4` puts four
  pairs in a task if the cluster dislikes short jobs. `THROTTLE` (default
  64) caps the tasks running at once; there is no MAST traffic, only reads
  of `LIB/stars/`.
- **Don't run two builds of one library at once:** they would write the
  same `LIB/epsf/` files.

On one machine, `roman-epsf-lib build LIB --workers N` builds N pairs at
once (one process each, same output). The batch steps also run by hand:

```bash
RUN=$ROMAN_PHOT_OUTPUT_ROOT/_runs/epsf-lib-test; mkdir -p "$RUN"
N=$(roman-epsf-lib-batch plan --manifest "$RUN/manifest.jsonl" ~/epsf_lib --filters F158 | tail -n 1)
for ((i = 0; i < N; i++)); do roman-epsf-lib-batch run --manifest "$RUN/manifest.jsonl" --index $i; done
roman-epsf-lib-batch report --manifest "$RUN/manifest.jsonl"
```

## Sizing

Measured on one crowded simulated SCA (about 100k first-pass detections), one
worker per SCA:

| | per SCA |
|---|---|
| peak RSS | ~1.9 GB |
| CPU time | 60–90 s (single-threaded; BLAS pinned to 1 thread) |

Measured 2026-09-28 on real data (devcontainer, one worker per SCA):

| field | per SCA |
|---|---|
| high latitude, 307 s F158 (program 1020, ~1000 pass-1 detections) | ~50 s wall: `bkg_map` ~13 s, streaming ~14 s, ePSF build ~4 s (was ~15 s with 200 stars × 10 iterations) |
| LMC, 60 s F146 (program 1028, ~125k detections) | ~130 s wall (was > 10 min: the bright-star halo profile, fixed) |

The effective-PSF build (`roman_epsf`, on by default) adds ~3–5 s per SCA;
`-- --no-epsf` skips it. The extended-source zoo PNGs (`--no-zoo` to skip)
are cheap to cut but a crowded exposure can fill many 400-object pages; cap
them with `--zoo-max N`. On a small machine (8 GB) the full-resolution
per-SCA overlay renders for 18 SCAs can run out of memory after the
catalogs are written; that is a render-stage limit, not a SLURM one.

`phot_array.sbatch` asks for 18 CPUs and 60 GB, which is one worker per SCA
with ~3 GB each. An exposure then takes roughly as long as its slowest SCA.
With fewer CPUs, workers take SCAs in turn. `--workers` defaults to
`SLURM_CPUS_PER_TASK`, capped so that workers × `--mem-per-worker` (3 GB)
fits in `SLURM_MEM_PER_NODE`.

## Where the time goes

- Per exposure: `{exp_label}_timing.json` has per-SCA stages (`stream.*`,
  `background`, `detect`, `phot_points`, `phot_extended`, `bkg_map`, ...)
  with wall time, CPU time and peak RSS.
- Per run: `timing_report.txt` and `timing_stages.csv` in the run directory
  give p50/p90/max and each stage's share of SCA time.
- Anything else: `roman-phot-batch report --output-root $ROMAN_PHOT_OUTPUT_ROOT`
  covers everything processed so far.
- Function level: add `-- --profile /shared/roman/prof` to get one `.prof`
  per SCA (open with `snakeviz`), or wrap a single run in
  `py-spy record --subprocesses`.
- Job level: `sacct -j <array> --format=JobID,Elapsed,TotalCPU,MaxRSS,State`
  and `seff <jobid>`.

## Known issues (2026-10-01)

- `roman-phot-batch plan` always adds `--gaia` to the roman-phot options,
  so every task makes Gaia queries and draws Gaia on the overlays.
- `roman-phot-batch report` looks for `<output_root>/*/<exp_label>/`, one
  level above where roman-phot writes (`<program>/exposures/<exp_label>/`).
  So `timing_report.txt`, `timing_stages.csv`, `timing_exposures.csv` and
  `run_summary.csv` come out empty. The per-exposure `{exp_label}_timing.json`
  files are fine.
- `plan --snr-threshold X` passes `--snr-threshold X` to roman-phot as a
  single argument, which roman-phot rejects. Pass it after `--` instead:
  `plan ... -- --snr-threshold 5`.
