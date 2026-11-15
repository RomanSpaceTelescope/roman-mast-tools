# Rerun of unfinished roman-phot exposures, program 1006 (2026-11-11)

**Scope changed: program 1006 only.** The all-program plan (44110) was cancelled before it started;
the all-program lists are kept in `_runs/rerun_20261111/all_programs/` for later. The 1006 run is
plan job **44112**: 31 group-A exposures (f062 7, f106 12, f129 12), 0 group-B.

Follows notes/watch_empty_query_crash_2026-11-11.md. Watch job 44104 is **held**
(`scontrol hold 44104`) so it can't plan the same exposures at 120G; release with
`scontrol release 44104` once arrays A and B are running.

## What was selected
Scan of every `<root>/<program>/exposures/<label>/` (root `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo`):

| group | rule | count | programs |
|---|---|---|---|
| A unfinished | no `<label>_timing.json` (task killed; 1006 logs show `oom_kill` at 120G) | 132 | 1006 (31), 1055 (91), 1041 (4), 1008/1023/1032 (2 each) |
| B lost SCAs | `*_errors.json` with `ModuleNotFoundError: roman_epsf_lib` (2026-10-04/05) and not redone since (timing.json not newer) | 326 | 1055 (296), 1035 (28), 1028 (2) |
| left out | CrowdPhot `SingularException` (1317 SCAs): deterministic, a rerun fails the same way | – | – |
| left out | 36 `v…_stack…` folders without timing.json: roman-fits stacks, not roman-phot | – | – |

Lists: `_runs/rerun_20261111/A_unfinished.txt`, `B_modulenotfound.txt`.

## How it runs

```mermaid
flowchart TD
  L[A/B lists] --> P["plan job (slurm/rerun_20261111.sbatch, mem-med, 2 CPU, 8G)<br/>roman-phot-batch plan --program P --no-dark --reprocess --chunk 1"]
  P --> F[keep only listed labels → A/manifest.jsonl, B/manifest.jsonl<br/>unmatched → not_planned.txt]
  F --> A["array A: phot_array.sbatch<br/>mem-big-st, 360G, 18 CPU, 8 h, %20"]
  F --> B["array B: phot_array.sbatch<br/>cpun-2xlg, 120G, 18 CPU, 4 h, %20"]
  A --> RA[phot_report A]
  B --> RB[phot_report B]
```

Submitted from the repo root:

```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
sbatch --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/_runs/rerun_20261111/plan-%j.out slurm/rerun_20261111.sbatch   # job 44110
```

roman-phot options are the watch's: `--crowdphot auto --epsf-lib-add s3-nexus/analysis/epsf_lib --gaia`.
`--reprocess` is needed for B (already marked done); the manifest's `redo_before` makes `run` redo them.
(44109 was cancelled right after starting: group B lacked `--partition`, default `mem-sm` has 1 CPU.)

## Results
Plan 44112: 31 of 31 planned → array **44118** (mem-big-st, 360G), report 44119. MAST lists **744** 1006 exposures; only 174 had folders, so ~570 were never processed (outage + OOM backlog). Watch 44104 kept on hold pending a decision on those.

_results to be filled in when array 44118 finishes_

## Group C: the 570 never-processed 1006 exposures (exposure start 2026-11-09 14:35 → 11-10 12:13)
Built from the 44112 plan (no second MAST search): every 1006 exposure with no folder, minus A.
Runtime of finished 1006 exposures: ~40 min (f213 ~10). At 360G only 10 fit at once (~33 h,
longer than the 24 h claim window), so C uses 320G on both big partitions (2/node big-st, 3/node bigger-st, ~25 at once, ~14 h):

```bash
C=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/_runs/rerun1006_C_20261111
sbatch --partition=mem-big-st,mem-bigger-st --mem=320G --cpus-per-task=18 --time=08:00:00 \
  --array=0-569%25 --output="$C/logs/%x-%A_%a.out" \
  --export=ALL,MANIFEST="$C/manifest.jsonl",ROMAN_PHOT_ENV="$HOME/env.sh" slurm/phot_array.sbatch   # 44134
sbatch --partition=cpun-2xlg --dependency=afterany:44134 ... slurm/phot_report.sbatch              # 44135
```

Claims: the planner only reads `_runs/*/manifest.jsonl` (one level), so C sits at `_runs/rerun1006_C_20261111/`
and A is linked as `_runs/rerun1006_A_20261111 -> rerun_20261111/A`. Checked: 601 1006 labels claimed (570 + 31).
Watch 44104 then released (`scontrol release 44104`).
