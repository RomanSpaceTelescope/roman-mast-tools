# roman-mast-watch: first real runs, three fixes, and the twice-daily SLURM chain (2026-12-16)

Written for: a graduate student who has to keep this watchdog running.

## What happened

```mermaid
flowchart TD
    A["roman-mast-watch --once --days 2<br/>on the login node"] --> B["L3 search: HTTPError, retry"]
    B --> C["'Killed' (no traceback)"]
    C --> D["same command on SLURM (job 94892, 12 GB)<br/>/usr/bin/time -v"]
    D --> E["peak 12.6 GB, 1 oom_kill event"]
    E --> F["fix: canvas 8000 -> 4000 px, one picture at a time"]
    F --> G["job 94900: peak 2.5 GB, exit 0, 81 s"]
    G --> H["job 94938: --days 7 into mast-watch/ inside the repo: OK, ~3 min"]
```

## The three things in the log

| Message | Meaning | Action |
|---|---|---|
| `NoResultsWarning: Query returned no results` | New visits have no L3 tiles yet. Harmless. It comes through astroquery's *logger*, so `warnings.simplefilter` did not hide it. | Logger set to ERROR during the L3 search. |
| `query_criteria failed (HTTPError)` | In job 94938 it printed `HTTPError 429` = MAST rate limit; 4 threads searched at once. The retry (20 s, 40 s, 80 s) succeeds. | Status code now in the message; L3 search pool 4 -> 2 threads. |
| `Killed` | Out of memory: the tool needed 12.6 GB. 4 threads each built merged canvases up to 8000 x 8000 RGBA px, and `reproject_interp` adds float temporaries of the same size. | `MAX_CANVAS_PX` 8000 -> 4000 and a lock so one L3 picture is made at a time. Peak 2.5 GB afterwards. |

## Commands (all from the repo root, `source ~/env.sh` first)

```bash
# memory test, the failing version (job 94892) and the fixed one (job 94900)
sbatch --parsable -J mastwatch_mem -p cpun-2xlg -c 4 --mem=12G -t 60 \
  -o _runs/mastwatch_mem_%j.out --wrap 'source ~/env.sh; cd ~/roman-mast-tools; \
  /usr/bin/time -v roman-mast-watch --out s3-nexus/mast-watch --once --days 2'

# a week into the repo (job 94938)
sbatch --parsable -J mastwatch -p cpun-2xlg -c 4 --mem=12G -t 120 -o _runs/mastwatch_%j.out \
  --wrap 'source ~/env.sh; cd ~/roman-mast-tools; roman-mast-watch --out mast-watch --once --days 7'

# the chain (see slurm/mast_watch.sbatch)
sbatch slurm/mast_watch.sbatch
```

Note: `sbatch -c 4` on the default partition failed ("CPU count per node can
not be satisfied": the default is a 1-CPU node), so name `-p cpun-2xlg`.

## Lessons

- Broken images in the VS Code Markdown preview: the files were fine, but
  `s3-nexus` is a symlink to `/mnt/...`, outside the workspace, and the
  preview refuses images from there. Output now goes to `<repo>/mast-watch/`
  (git-ignored).
- In job 94938 only 2 of 40 groups got L3 pictures (both program 1091). The
  others had no tiles yet or an empty answer after the 429s; they are
  rechecked every `--l3-recheck-hours` (6).
- `sacct` was unreachable at the end (accounting DB down), so use
  `/usr/bin/time -v` inside the job for peak memory.

## The chain

```mermaid
flowchart LR
    S["sbatch slurm/mast_watch.sbatch"] --> J["job runs"]
    J --> Q["1. queue next job:<br/>sbatch --begin=next 11:00 or 23:00 UTC"]
    Q --> P["2. roman-mast-watch --once --quiet --days 3"]
    P --> W["pages in mast-watch/"]
    Q -.-> J2["next job, hours later"]
```

The next job is queued *before* the poll, so a crash does not stop the chain.
`--days 3` covers a missed slot.

## Follow-up: incomplete L3 picture (1091 pass 8)

The 4000 px canvas cap made `merge_cells` drop whole projection cells (state:
`n_pasted 283, n_left_out 153`; straight cut edges). Now a too-large merged
canvas is resampled onto a coarser grid (`MAX_CANVAS_PX`, cells dropped only
if the grid would be > 3.3x coarser, `MIN_MERGE_SCALE`). Job 94949 (state's L3
entries cleared, `--days 7`): `n_pasted 436, n_left_out 0`, peak 3.4 GB.
Only 4 of 16 visits have L3 on MAST yet, so gaps remain.

## L3 picture options tried (1091 pass 8, F087; job 94961)

`scripts/mastwatch/l3_compare.py GROUP FILTER OUTDIR` renders the picture four
ways into `mast-watch/l3_compare/` (`crop_compare.png` = zoom of three).
Command: `sbatch -p cpun-2xlg -c 4 --mem=24G --wrap 'python scripts/mastwatch/l3_compare.py 0109101008001001001 F087 mast-watch/l3_compare'` (peak 4.2 GB).

| Variant | Option | Result |
|---|---|---|
| 0 current | (default) | later tile on top; per-tile stretch gives a patchwork |
| 1 average | `--l3-average` | looks nearly the same; softer overlaps |
| 2 + level matching | `--l3-average --l3-match` | some brightness steps removed, but a washed, ghosted look where different-depth visits overlap |
| 3 + thinning | `--l3-per-pointing 2` (default) | no effect here: only 4 of 16 visits have L3, one per pointing |

Verdict: modest. The off-by-default switches stay; the patchwork is mostly
MAST's per-tile stretch, which only the real data (a coadd's `data` array,
8.8 MB of 44 MB, lz4 in independent 4 MiB chunks) can fix.
