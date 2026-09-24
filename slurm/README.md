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
slurm/submit.sh --program 340 --pass 1            # a MAST query
slurm/submit.sh --days 2                           # "everything recent"
slurm/submit.sh --s3-prefix s3://bucket/roman/l2   # direct S3, no MAST
slurm/submit.sh --days 2 -- --no-stpsf --share-bkg # roman-phot options after --
```

For continuous processing, put the `--days 2` form in `scrontab` (example in
`submit.sh`). Reruns are idempotent:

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

## Sizing

Measured on one crowded simulated SCA (about 100k first-pass detections), one
worker per SCA:

| | per SCA |
|---|---|
| peak RSS | ~1.9 GB |
| CPU time | 60–90 s (single-threaded; BLAS pinned to 1 thread) |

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
