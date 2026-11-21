# 1089 EP5 mosaic, --sky-anchor plane (2026-11-21)

The first submission on `hpc-big-mem-st` stayed pending with "Nodes required for job are DOWN, DRAINED or reserved". `sinfo` showed all 10 hpc-big-mem-st nodes down. I resubmitted on `hpc-huge` (5 nodes, idle~, 747 GB / 192 CPU), with scratch on the S3 NFS mount.

```mermaid
flowchart LR
 A[submit_groups.sh plan: 9 filter groups] --> B[array 13049, hpc-huge, 300G]
 B --> C[memmaps in OUT/tmp/roman-groups-JOBID, removed at exit]
 B --> D[registration: rejected SCAs borrow exposure median, cap 1 px]
 B --> E[report 13050]
```

Command (after `source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"`):
```
OUT=/mnt/roman-science-east-2/mrizzo/01089/mosaics/sky_anchor_plane; mkdir -p $OUT/tmp
ROMAN_PHOT_ENV=~/env.sh MEM=300G PARTITION=hpc-huge ROMAN_SCRATCH=$OUT/tmp slurm/submit_groups.sh roman-mosaic \
  --program 1089 --execution-plan 5 --group-by filter --destripe --bin 1 --sky overlap --sky-anchor plane \
  --near 55.5022750 -47.2230389 --radius 10 --out-dir $OUT
```
Defaults: CPUS 4, TIME 08:00:00, THROTTLE 6. Run dir: `/mnt/roman-science-east-2/mrizzo/_runs/groups-20261121T043929Z`. Array 13049 (9 tasks; F062 = task 4, 5 exp / 90 SCA files), report 13050.

F062 / registration: the run uses the uncommitted `roman_mosaic.py` borrow-correction fix (notes/1083_F062_hole_patch_2026-11-18.md). On 1083 (`mosaics_patch_F062_borrowcap2`) it rescued 002002 exp2 SCA3 (0.15 px left) and exp1 SCA12 (0.00 px left). After the run, check task 4's `mosaic_inputs.csv` for "borrowed" / "left out" notes.

Note: the S3 mount is NFS (s3 file gateway), so memmap writes go over the network. They are slower than /scratch but don't fill the node disk (see notes/job12346_sigbus_2026-11-06.md).
