# History of roman-mosaic SLURM jobs (as of 2026-11-06)

Sources: `~/.roman-mast-tools/commands.jsonl` (roman-cmdlog), `sacct -u $USER -S 2026-09-01`,
git log, notes/2026-10-29_mosaic_submit_groups.md. Job names: `roman-groups` (array tasks),
`roman-groups-report`, `mosaic-1008` (one direct sbatch).

## Code
- 2026-10-04 `47de7e1` roman-fits --stack / roman-mosaic groups as SLURM arrays (roman-group-batch, submit_groups.sh)
- 2026-10-05 `55af3bd` roman-mosaic `--split`: ref -> part -> merge arrays
- 2026-10-08 `b5645ac` sparse scratch, shared grid, zoom from accumulators
- 2026-10-17 `6645376` HiPS written by default

## Runs by day (`roman-group-batch plan` calls / sacct task states)
| Date | Program(s) | Tasks (done / failed / cancelled) |
|---|---|---|
| 10-08 | 1054 EP3, 1083 EP3 (`--group-by filter`, `--grid-from`, `--zoom`) | 15 / 10 / 7 |
| 10-09 | 1083 EP3, 1054 EP3 reruns | 10 / 3 / 3 |
| 10-11 | 1086 | 2 / 0 / 0 |
| 10-14 | 1054 | 7 / 0 / 0 |
| 10-16 | 1083 EP3 | 0 / 5 / 6 |
| 10-17 | 1083 EP3 reruns | 10 / 5 / 0 |
| 10-22 | 1054 EP3,4,5 | 6 / 0 / 0 |
| 10-23 | 1059 (5 plans) | 8 / 9 / 0 |
| 10-26 | 1008 (+ `mosaic-1008` FAILED) | 8 / 1 / 0 |
| 10-27 | 1061 | 5 / 0 / 5 |
| 10-28 | 1061 | 20 / 0 / 5 |
| 10-29 | 1061 (overlap-anchor, see notes/2026-10-29_mosaic_submit_groups.md) | 10 / 0 / 0 |
| 10-30 | 1061, ~50 plan/submit cycles at 02:55-03:04 all cancelled after < 4 min; real runs 03:01 (~1-2 h each) and 05:12-05:28 (~55 min each), 16 reports | 16 / 0 / 50 |

Typical successful 1061 task: ~1 h, one group per task. Nothing found after 10-30.

## Lessons
- 10-30 burst: ~50 arrays cancelled within seconds-minutes of submission (looks like a submit loop being
  killed); only the 03:01 and 05:12+ submissions finished.
- Retry a failed run: `slurm/submit_groups.sh --retry <RUN_DIR>`; run dirs are `$ROMAN_PHOT_OUTPUT_ROOT/_runs/groups-<stamp>/`.
- For failure causes: `sacct -j <id> -o JobID,State,ExitCode,MaxRSS` and the logs in the run dir (not inspected here).
