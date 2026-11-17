# L-flat 1006 array (job 48457): concurrency, partitions, CPU use (2026-11-15)

Written for: whoever runs `slurm/lflat1006_phot.sbatch` next and wants it to finish faster.

## Summary

| Question | Answer |
| --- | --- |
| Why was the array slow? | `--array=1-744%7`: only 7 tasks at once, while 6 `cpun-2xlg` nodes sat idle. |
| What was changed? | Throttle raised 7 -> 13 (`scontrol update`). Partition hard-coding removed from the script. |
| Which other partitions could hold a task? | `mem-big-st`, `mem-bigger-st` (and `cpun-2xlg` itself). Nothing else is big enough. |
| Was the partition of the running array changed? | No. The attempt was blocked; it needs the user to name the partitions to use. |
| Are 36 CPUs per task needed? | Not at the moments sampled: one process at ~100% CPU. Memory (about 34 GB resident per process) is the real requirement. |
| What is still unknown? | Peak memory and total CPU per task. `sacct` has timed out all session. |

## Flow of what happened

```
job 48457: 744 tasks, one exposure each, 36 CPUs / 180 GB / 12 h
        |
        v
  %7 throttle, 6 idle nodes  --->  scontrol update ArrayTaskThrottle=13   (applied)
        |
        v
  "use other partitions"     --->  scontrol update Partition=cpun-2xlg,mem-bigger-st,mem-big-st
                                   BLOCKED (not applied)
        |
        v
  script edit: no #SBATCH --partition; pass it at submit time
        |
        v
  sampled running nodes with top: 1 busy core of 36   --->  resource request is probably too big
```

## 1. Commands sent

```bash
# Concurrency: 7 -> 13 tasks at once (applied; stays in cpun-2xlg)
scontrol update JobId=48457 ArrayTaskThrottle=13

# Partition spill-over (BLOCKED, not applied)
scontrol update JobId=48457 Partition=cpun-2xlg,mem-bigger-st,mem-big-st
```

SLURM parameters of the array (from the script): `--array=1-744%7` (now %13),
`--cpus-per-task=36`, `--mem=180G`, `--time=12:00:00`,
`--output=slurm/_runs/sbatch/lf1006_phot_%x_%A_%a.out`.
Env: `IMG=dumo` (the `data` variant is a separate submission).

Script edit: the line `#SBATCH --partition=cpun-2xlg` in `slurm/lflat1006_phot.sbatch` was
replaced by a comment. The partition is now given when submitting:

```bash
IMG=dumo sbatch --partition=cpun-2xlg slurm/lflat1006_phot.sbatch
IMG=dumo sbatch --partition=cpun-2xlg,mem-bigger-st slurm/lflat1006_phot.sbatch   # comma list allowed
```

Without `--partition`, SLURM uses the cluster default. Tasks already running keep the
partition they were submitted with.

## 2. Which partitions fit one task (36 CPUs, 180 GB on one node)

From `sinfo -N`:

| Partition | CPUs/node | Memory/node (MB) | Fits | Note |
| --- | --- | --- | --- | --- |
| `cpun-2xlg` | 36 | 186,777 | yes, barely | one task fills the node |
| `mem-big-st` | 48 | 747,110 | yes | 3 idle~ + 1 mixed |
| `mem-bigger-st` | 64 | 996,147 | yes | 5 idle~ |
| `cpu-lg` | 16 | 62,259 | no | |
| `mem-lg` | 8 | 124,518 | no | |
| `mem-med`, `mem-int`, `mem-sm`, `st-lg` | 1-4 | 7.8-62 GB | no | |

"idle~" is a powered-down cloud node: SLURM must start it, which takes a few minutes.
The `mem-*-st` pools are far larger than the task needs; they are probably meant for
memory-heavy work, and other users may share them.

## 3. The blocked partition change

The auto-mode classifier blocked the partition update as a change to shared resources: it
would move the tasks into shared big-memory pools that the user had not named, on a partial
capacity check. Moving the array there needs the user to name the partitions to use.

## 4. Why 36 CPUs? (not documented)

`roman-phot` runs one worker per SCA, workers = `SLURM_CPUS_PER_TASK`, capped at 18
(`docs/reference/roman-phot.md`). One task is one exposure = 18 SCAs, so 18 CPUs already
gives one worker per SCA. The sbatch header only says "same options as `cp59_phot.sbatch`",
which asks for 8 CPUs. 36 may be 2 per SCA for the Julia CrowdPhot fit, but nothing records this.
Memory per crowded SCA: Julia fit 4-5 GB plus worker up to 13 GB (`docs/reference/crowdphot.md`),
so 18 SCAs at about 10 GB each is about 180 GB: the memory request probably set the node size.

## 5. Measured CPU use (snapshot, ~40 min into three tasks)

`ssh` to the node, then `top -b -n1`, `uptime`, `free -g`, at 05:46 UTC:

| Node | Load avg (1/5/15 min) | roman-phot procs | CPU | RES | Node mem used |
| --- | --- | --- | --- | --- | --- |
| cpun-2xlg-dy-c5n-18xlarge-1 | 1.00 / 1.30 / 3.04 | 1 | ~100% | 34.4 GB | 80 GB |
| cpun-2xlg-dy-c5n-18xlarge-2 | 1.01 / 1.18 / 2.71 | 1 | ~100% | 34.6 GB | 76 GB |
| cpun-2xlg-dy-c5n-18xlarge-3 | 1.08 / 1.19 / 2.68 | 1 | ~94% | 34.5 GB | 72 GB |

About 1 of 36 cores busy now, about 3 over the last 15 min. Earlier stages did show several
worker PIDs at once (task 210's log), so parallelism exists but is brief.

Caveats: one snapshot, tasks at different stages, peak memory unknown.
`sacct` and `sstat` (the accounting database at `ip-10-30-13-225:6839`) time out, so
`TotalCPU`/`MaxRSS` of finished tasks could not be read.

## 6. What to do next

1. When `sacct` works: `sacct -j 48457 -X --format=JobID,State,AllocCPUS,Elapsed,TotalCPU,MaxRSS`
   on 3-4 finished tasks. CPU efficiency = TotalCPU / (AllocCPUS x Elapsed).
2. If efficiency is low and MaxRSS is below about 80 GB, resubmit the rest with something like
   `--cpus-per-task=12 --mem=90G` so two tasks share a node. This doubles throughput without new nodes.
3. To use `mem-big-st` / `mem-bigger-st`: the user names the partitions, then the
   partition update is retried.

## 7. Proposal: spread the array over more nodes (2026-11-15, later)

State checked with `squeue`/`sinfo`: all 15 `cpun-2xlg` nodes are busy (13 lf1006 tasks + 1 other user),
so raising the throttle further does nothing there. Free capacity: `cpu-lg` 25 nodes (16 CPU / 62 GB),
`mem-lg` 21 idle (8 CPU / 124 GB), `mem-big-st` 4 idle (48 / 747 GB), `mem-bigger-st` 5 idle (64 / 996 GB).

```
one task = 1 exposure x 18 SCAs, 36 CPU / 180 GB   -> fits only cpun-2xlg (15 nodes) + mem-*-st
          |
          +-- A. shrink request (after sacct)      -> 2 tasks per cpun node; 4-5 per mem-big(ger)-st node
          +-- B. split per SCA (--detector)        -> 1 task = 1 SCA, ~2-4 CPU / ~20 GB -> cpu-lg, mem-lg too
          +-- C. comma partition list at submit    -> SLURM fills whichever pool has room
```

- **A (no code change):** once `MaxRSS` is known, resubmit remaining rows with e.g. `--cpus-per-task=12 --mem=90G`.
- **B (most nodes):** array over exposure x SCA (744 x 18 = 13,392 tasks, `%100`), passing `--detector $SCA`.
  Needs a check first that roman-phot with `--detector` writes into the same `<exp_label>/` folder without
  clobbering other SCAs' outputs or the per-exposure summary, and that the L-flat fit reads per-SCA files.
- **C:** `--partition=cpun-2xlg,cpu-lg,mem-lg` (for B) or `cpun-2xlg,mem-big-st,mem-bigger-st` (for A) — needs the user's OK for the shared `mem-*-st` pools.
