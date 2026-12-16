# PID 1084: full-coverage mosaics, all filters, no crop (2026-12-12)

Goal: mosaics of everything 1084 covers in every filter, made with the same recipe as
`mosaics_deep1deg2_satjump_20261211` (array 88412), without the 1 deg² box.

```mermaid
flowchart LR
  L2[01084/l2: 7290 L2, 405 exp] --> G[grid p01084_20261210.json<br/>89300 x 80276 px, all exposures]
  G --> P[submit_groups.sh plan: 5 groups by filter]
  P --> A[array 90866: one mem-big-st task per filter<br/>16 CPU, 600 GB, 120 h]
  A --> R[report 90867]
```

**No new grid needed.** `roman-grids/p01084_20261210.json` (notes/grid_1084_refresh_2026-12-10.md) was written from
all 7290 L2 files / 405 exposures, and that is still the full content of `01084/l2` (checked 2026-12-12). Its groups
(F184 n108, F158 n213, F129 n48, F106 n24, F087 n12) match the new plan.

Same parameters as the deep run (copied from its manifest `tool_args`). Two things differ: the grid, and
`--max-mpix 7000` (was 2000). The largest per-filter bounding box is 6058 Mpx (F184). Output:
`01084/mosaics_full_satjump_20261212`.

```bash
source ~/env.sh; export ROMAN_PHOT_ENV=$HOME/env.sh MAST_API_TOKEN="$(cat mast_api_token.txt)"
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084; O=$R/mosaics_full_satjump_20261212
PARTITION=mem-big-st CPUS=16 MEM=600G TIME=120:00:00 slurm/submit_groups.sh roman-mosaic --program 1084 --l2-dir $R/l2 \
  --group-by filter --destripe --selfcal --selfcal-mask strong --selfcal-save $O/patterns --sky overlap --sky-anchor plane \
  --saturated-as-jump --no-clean --bin 1 --no-png --max-mpix 7000 --scratch-dir /scratch --workers 8 \
  --grid-from roman-grids/p01084_20261210.json --out-dir $O
# plan → run dir _runs/groups-20261212T045439Z; its own sbatch failed again ("Memory specification can not be
# satisfied", same as 12-11), so submitted by hand on that manifest:
RD=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/_runs/groups-20261212T045439Z
sbatch --partition=mem-big-st --cpus-per-task=16 --mem=600G --time=120:00:00 --job-name=roman-groups --array=0-4%5 \
  --output="$RD/logs/%x-%A_%a.out" --export=ALL,MANIFEST=$RD/manifest.jsonl,ROMAN_PHOT_ENV=$ROMAN_PHOT_ENV,STAGE= \
  slurm/group_array.sbatch                         # → array 90866 (0 F184, 1 F158, 2 F129, 3 F106, 4 F087)
sbatch --partition=mem-big-st --dependency=afterany:90866 --output="$RD/logs/%x-%j.out" \
  --export=ALL,MANIFEST=$RD/manifest.jsonl,ROMAN_PHOT_ENV=$ROMAN_PHOT_ENV slurm/group_report.sbatch   # → report 90867
```

Risks: the canvas is about 6× the deep box, so memory and time are guesses. The deep F158 run took 900 min. /scratch
on r6id.24xlarge is about 5.7 TB NVMe. A memory failure would show in `$RD/logs`. Retry with
`slurm/submit_groups.sh --retry $RD`.

## Results
(to fill: run times, coverage check against the NEXP maps, colour preview)

## Resubmission (same day)
I cancelled the first submission (90856/90857, with the same `/scratch`) before it started, to discuss scratch. Estimate for F158/F184:
canvas ≈ 110 GB + `--sky overlap` ≈ 504 GB (the deep run's log: it depends on the number of inputs, not the canvas) ≈ 620 GB.
`/dev/shm` on mem-big-st (768 GB RAM) is too tight. The S3 folder is NFS (slow for random memmap I/O). Local NVMe `/scratch` (~5.7 TB) worked on the deep run.
Decision: `/scratch`. Re-planned (run dir `groups-20261212T045439Z`) → array **90866**, report **90867**.
Self-cal patterns go to the new `mosaics_full_satjump_20261212/patterns` (checked absent before submitting); the deep run's
`patterns/` is untouched.
