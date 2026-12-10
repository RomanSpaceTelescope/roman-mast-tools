# 1084 full mosaics: old recipe, no `--clean`, all exposures (2026-12-09)

Goal (user): replicate `01084/mosaics_selfcal/` (2026-11-08 run) for science-quality tiles: same recipe but
**without `--clean`** (its desaturate step paints PSF-model pixels into saturated cores; badpix step NaNs
negatives) and with every exposure on disk now. Runs in parallel with the two-pass sky test
(notes/mosaic_1084_remake_plan_2026-12-07.md).

| filter | 2026-11-08 run | now | pointings |
|---|---|---|---|
| F184 | 84 | 108 | 36 |
| F158 | 185 | 213 | 48 |
| F129 | 36 | 48 | 24 |
| F106 | 12 | 24 | 16 |
| F087 | 12 | 12 | 4 (< 5: no selfcal, as before) |

```mermaid
flowchart LR
  L[01084/l2 local, 7290 SCA files] --> P[plan: 5 groups by filter] --> A[array 83992: one task per filter] --> RP[report 83993]
  A --> M[mosaics_selfcal_noclean_20261209/filter_*_nNNN]
```

Differences from the 11-08 run, all on purpose or automatic:
- `--no-clean` (11-08 had `--clean` on: badpix + desaturate, PSF crds).
- Local L2 (`--l2-dir`), all romancal 1.2.0 / CRDS roman_0104 → zp table and L-flat skipped per SCA (the 11-08
  inputs were pre-reprocessing, zp table 2026-11-06), so the flux scale differs (old sky 7.8 % higher on F158).
- GW corner blocks always masked (new default in `stack_dq_classes`); edge-trim 7 as before.

```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"     # PARTITION=cpun-2xlg from env.sh
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084; O=$R/mosaics_selfcal_noclean_20261209
CPUS=4 MEM=64G TIME=48:00:00 slurm/submit_groups.sh roman-mosaic --program 1084 --l2-dir $R/l2 --group-by filter \
  --destripe --selfcal --selfcal-save $O/patterns --no-clean --bin 1 --no-png --max-mpix 2000 \
  --grid-from roman-grids/p01084.json --out-dir $O
# → array 83992 (tasks 0-4 = F184, F158, F129, F106, F087), report 83993,
#   run dir /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/_runs/groups-20261209T042123Z
```

Expected run time (11-08: F158 n185 17.5 h, F184 8 h, F129 3.4 h, F106/F087 1.2 h): F158 ~20 h.
Retry: `slurm/submit_groups.sh --retry <run dir>`.
