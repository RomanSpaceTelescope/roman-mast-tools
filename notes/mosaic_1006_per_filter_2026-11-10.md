# roman-mosaic on program 1006, one mosaic per filter (2026-11-10)

## What we did, in one picture

```mermaid
flowchart TD
    A[MAST query: program 1006, no darks] --> B[Grid job 12616<br/>roman-mosaic --write-grid]
    A --> C[6 listing jobs 12617-12622<br/>--optical-element F --list]
    B --> D[grid.json: 52205 x 31171 px = 1627 Mpx<br/>shared by every filter]
    C --> E[each filter: 93 exposures, 1674 SCA files]
    B --> F[log reveals 8 filters, not 6:<br/>F146 and F213 were missing from the guess]
    D --> G[submit_groups.sh, once per filter<br/>plan on login node -> 1-task array -> report]
    G --> H[8 tasks on hpc-big-mem-st<br/>memmaps in /dev/shm]
    H --> I[mosaic per filter in<br/>/mnt/roman-science-east-2/mrizzo/01006/mosaics/]
```

Why per filter: the all-filter MAST query for 1006 hits the 5000-row cap and
splits repeatedly. On the login node `--list` ran 18+ minutes with no result
(stopped). The same query on a compute node took ~20 min for the grid job;
per-filter queries take ~10 s (`query_criteria ... done in 8.8s`).

## Commands

All SLURM jobs: `--partition=hpc-big-mem-st` (64 CPUs, ~1 TB RAM, no local disk).
Before submitting: `source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"`.

1. Grid (all filters, one job; 4 CPUs, 16 GB, 2 h):
   ```
   sbatch --partition=hpc-big-mem-st --cpus-per-task=4 --mem=16G --time=02:00:00 \
     --job-name=m1006-grid slurm/run_tool.sbatch roman-mosaic --program 1006 \
     --no-dark --group-by filter --write-grid _runs/1006/grid.json
   ```
   Result: `grid: 52205x31171 px (1627 Mpx)`, inputs reach 1447 Mpx
   (26 GB scratch at most) per filter, under the default `--max-mpix 1500`.
2. Listings, same resources, per F in F062 F087 F106 F129 F158 F184:
   `... roman-mosaic --program 1006 --no-dark --optical-element F --group-by filter --list --groups-json _runs/1006/groups_F.json`
3. Mosaics, per F in F158 F062 F087 F106 F129 F146 F184 F213:
   ```
   PARTITION=hpc-big-mem-st CPUS=8 MEM=80G TIME=12:00:00 ROMAN_SCRATCH=/dev/shm THROTTLE=1 \
   slurm/submit_groups.sh roman-mosaic --program 1006 --no-dark --optical-element F \
     --group-by filter --grid-from _runs/1006/grid.json
   ```
   Arrays: F158 12624, F062 12626, F087 12628, F106 12630, F129 12632,
   F146 12634 (failed, see below; rerun 12640), F184 12636, F213 12638.
   Run dirs: `/mnt/roman-science-east-2/mrizzo/_runs/groups-20261110T21*Z`.

## Memory and scratch

- Accumulators: 18 bytes per grid pixel, memmaps in `TMPDIR` = `/dev/shm/roman-groups-<jobid>` (tmpfs, 496 GB on these nodes; the login node has only 16 GB, 27 GB root disk).
- `/dev/shm` counts against the job's cgroup memory, so `--mem=80G` (26 GB scratch + ~3 GB working set, headroom).
- Eight tasks on one node: 8 x 26 GB = 208 GB of the 496 GB tmpfs.

## Lessons

- **Guessed filter lists miss filters.** 1006 also has F146 and F213; the grid log's group list is the authority.
- **Transient scratch failure.** F146 failed in 45 s with `scratch needs up to 26.0 GB, only 27.7 GB free in /dev/shm` while `/dev/shm` showed 493 GB free minutes later. Eight tasks started within two minutes on one node, probably initialising memmaps at the same time. Fix: `submit_groups.sh --retry <run dir>`. If it recurs, stagger the submissions or lower the number per node.
- **`TMPDIR` was NOT honoured (second round, important).** The task log said
  `TMPDIR=/dev/shm/roman-groups-<job>` but five tasks wrote their memmaps to
  `/tmp/roman_mosaic_*` on the node's 49 GB root disk (92% full, 4 GB left after
  ~30 min) and F184/F213 failed `scratch needs 26.0 GB, only 23.8 GB free in /tmp`.
  That also explains F146's first failure. Cause not found (the F146 retry did land
  in `/dev/shm`). I cancelled 12624/26/28/30/32, deleted the four leftover
  `/tmp/roman_mosaic_*` folders (mine), and resubmitted with an explicit
  `--scratch-dir /dev/shm` (arrays 12644 F158, 12646 F062, 12648 F087, 12650 F106,
  12652 F129, 12654 F184, 12656 F213; F146 stays 12640). Check:
  `srun --jobid=J --overlap df -h / /dev/shm; du -sh /tmp/roman_mosaic_*`: root
  steady at 34 GB, `/dev/shm` growing. **Always pass `--scratch-dir` and look at
  where the memmaps really are in the first minutes.**
- **Queries belong on SLURM.** The wide 1006 query is slow; do not run it on the login node.
