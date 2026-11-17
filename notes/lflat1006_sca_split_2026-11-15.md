# L-flat 1006: one SCA per SLURM task, to use small nodes (2026-11-15)

Follows notes/lflat1006_resources_and_partitions_2026-11-15.md (section 7, option B).

## Summary

| Question | Answer |
| --- | --- |
| Can a task be one SCA? | Yes: `roman-phot --scas N --workers 1`, each SCA to its own output root, then a merge step. |
| Is the photometry the same? | Yes, bit-identical: SCA01 226,379 and SCA07 173,931 sources, flux ratio exactly 1 (exposure 0100601001001001001_0001_f213). |
| What does one SCA need? | 2 CPUs, 26 GB (worker peak p99 17.6 GB + Julia <= 6.6 GB), < 1 h. Fits `cpu-lg` (2/node) and `mem-lg` (4/node). |
| Faster per SCA? | Yes. SCA01 alone: 456 s; inside the full run: 1149 s (CrowdPhot slot waits). |
| Why is the whole-exposure task wasteful? | Median slot occupancy is 0.44: the node idles while the slowest SCA and the 5.5 min combined CSV write finish (figure). |

![timing](figures/lflat1006_sca_split_timing.png)

Left: wall time of one SCA (blue) vs whole exposure (orange) over the 216 finished exposures. Right: sum of SCA wall
times / (18 x exposure wall) = how much of the 18 worker slots are busy. Median 0.44.

## Flow

```
slurm/lists/lflat1006_vids.txt (744 exposures)
        |
        |  18 arrays, one per SCA:  SCA=N sbatch --array=1-744%K slurm/lflat1006_phot_sca.sbatch
        v
<root>/_sca/scaNN/01006/exposures/<label>/      (roman-phot --scas N --workers 1)
        |   skips: exposure done by the full run, or this SCA done
        v
python slurm/lflat1006_merge_sca.py <root>        (any time; merges only exposures with all 18 SCAs)
        v
<root>/01006/exposures/<label>/  {label}_point_sources.csv, _sources.csv, _summary.csv (concat),
                                 _metadata.csv, _nea.csv (from SCA 1), sca??_epsf.fits, overlays/,
                                 _timing.json written last (= "done" marker roman-lflat expects)
```

Not rebuilt by the merge: focal-plane PNG mosaics, `mosaic_data.npz`, zoo; `roman-lflat` doesn't need them.

## Commands sent

```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
T=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/lflat_1006_cp59_scatest/dumo
for s in 1 7; do IMG=dumo SCA=$s ROOT_OVERRIDE=$T sbatch --partition=cpu-lg --array=1 slurm/lflat1006_phot_sca.sbatch; done
#   jobs 48682/48683: failed, the list file was being rewritten at 06:00:57 UTC by another process -> added a retry loop
#   jobs 48694/48695: OK, both on one cpu-lg node (c7i.8xlarge), ~8 min each
python slurm/lflat1006_merge_sca.py $T --scas 1,7      # test merge: 400,310 rows, summary rows sca 1, 7
```

SLURM parameters (script header): `--cpus-per-task=2 --mem=26G --time=02:00:00 --array=1-744%20`,
`--output=slurm/_runs/sbatch/lf1006_sca_%x_%A_%a.out`; partition given at submit.

## Traps

- MaxArraySize = 1001, so a flat exposure x SCA array (13,392) is impossible: one array per SCA instead.
- `shutil.copy2` fails on the S3 mount (setxattr, errno 524): use `shutil.copy`.
- The visit list was rewritten while tasks started: the script retries the read for 60 s.
- Not done: production submission. Exposures 230-744 are still pending in job 48457; running both would duplicate work.

## Proposed cut-over (estimate)

Remaining: 515 exposures x 18 = 9,270 SCA tasks. Slots: `cpu-lg` 25 x 2 + `mem-lg` 25 x 4 = ~150, plus ~7 per `cpun-2xlg`
node as job 48457's tasks finish. At ~15 min/SCA: ~40 exposures/h vs ~15/h now -> ~13 h instead of ~34 h
(other users share `cpu-lg`/`mem-lg`, so fewer slots in practice).

```bash
scontrol hold 48457_[230-744]          # stop starting new whole-exposure tasks; the 13 running finish
for s in $(seq 1 18); do IMG=dumo SCA=$s sbatch --partition=cpu-lg,mem-lg,cpun-2xlg --array=230-744%10 slurm/lflat1006_phot_sca.sbatch; done
python slurm/lflat1006_merge_sca.py /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/lflat_1006_cp59/dumo   # rerun as SCAs finish
```
