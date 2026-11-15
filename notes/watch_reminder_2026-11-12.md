# Watch reminder run (2026-11-12): --start-date back to --days 2

Follows notes/watch_empty_query_crash_2026-11-11.md and notes/rerun_unfinished_2026-11-11.md.

## What was done
1. Checked the watch: job 45264 `roman-phot-watch` was PENDING (BeginTime), not yet running.
2. Cancelled it: `scancel --name=roman-phot-watch` (no other jobs with that name).
3. Resubmitted from the repo root with the reminder's command (source ~/env.sh, MAST token exported first):

```bash
sbatch --export=ALL,ROMAN_PHOT_ENV=$HOME/env.sh,INTERVAL=3hours \
  --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/_runs/watch-%j.out \
  slurm/watch.sbatch --days 2 --no-dark -- --crowdphot auto \
  --epsf-lib-add /home/mrizzo/roman-mast-tools/s3-nexus/analysis/epsf_lib --gaia
```
Result: job **45388**. The SLURM settings are those in slurm/watch.sbatch (not overridden here).

4. Program 1006 check (new exposures after the fixed-start cutoff 2026-11-10T12:14:39):

```bash
roman-mast --program 1006 --no-dark --start-date 2026-11-10T12:15:00 --quiet
```
Result: 0 rows, 0 products, 0 exposures. No new 1006 data, so no big-memory run is needed. The 1006 rerun
(plan 44112, notes/rerun_unfinished_2026-11-11.md) is unaffected.

## Not verified
- Whether job 45388 starts and completes cleanly; check `_runs/watch-45388.out` on the next cycle.
