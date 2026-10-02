# roman-phot on SLURM

Runs `roman-phot` on every exposure as a SLURM job array, on a schedule, and
tells you where the time went.

```
submit.sh ─► roman-phot-batch plan  ─► manifest.jsonl (exposures not yet done)
          ─► sbatch phot_array.sbatch  (--array=0-N%THROTTLE; CHUNK exposures/task)
                └─ roman-phot-batch run --index $SLURM_ARRAY_TASK_ID
                      one spawn pool per task, one worker per SCA; each worker
                      streams its own SCA (MAST or S3) and photometers it
          ─► sbatch phot_report.sbatch (afterany) ─► timing_report.txt, run_summary.csv
```

## One-time setup

1. `pip install -e .[profile]` into the cluster environment (installs `roman-phot-batch`).
2. `cp slurm/env.sh.example /shared/roman/env.sh`, then set the environment
   activation, `ROMAN_PHOT_OUTPUT_ROOT`, the shared cache paths (`CRDS_PATH`,
   `STPSF_PATH`, `ROMAN_APCORR_CACHE_DIR`) and the MAST token file.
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
activate the Python environment (uncomment one of the lines at its top) and
point at the MAST token file.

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
waits for ever; `--no-enumerate-products` skips the MAST check and trusts the
metadata rows. With `-- --scas 1-6` (or `--detector`), only those SCAs need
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
export ROMAN_PHOT_OUTPUT_ROOT=/data/roman/phot    # plus MAST_API_TOKEN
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
