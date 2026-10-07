# Workflow: from L1 ramps to L2 files, and the detector checks on them

Some commissioning programs have no L2 files on MAST. For example, program
1024 (lamp-on/lamp-off, 16-resultant ramps) has only L1. This workflow makes
L2 files from the ramps with romancal on a SLURM cluster. It then runs the
usual tools on them with `--l2-dir`, and fits count-rate non-linearity with
`roman-lolo`. Real program 1024, checked on 2026-10-07. Reference:
[calibration-and-ops.md](../reference/calibration-and-ops.md).

```
roman-l1-batch plan / slurm/submit_l1.sh   → <root>/01024/l2/<exp_label>/*_cal.asdf
roman-mast / roman-phot / roman-mosaic --l2-dir <root>/01024/l2
roman-lolo list / run / report             → lamp-on/lamp-off CRNL per SCA
```

## 1. What would be calibrated?

```bash
roman-l1-batch plan --manifest /tmp/l1/manifest.jsonl --output-root /tmp/l1 --program 1024
```

This is a MAST query only (15 s), and nothing is submitted:

```
[l1-batch]   0102405027001016001_0001_f106  WFI_LOLO      98.0s  18 to do
[l1-batch]   0102405027001017001_0001_f062  WFI_IMAGE    145.5s  18 to do
...
[l1-batch] 828 L1 SCA file(s) in 46 exposure(s): 828 to calibrate, 0 already done, 0 with an L2 on MAST → 828 task(s)
```

SCA files that already have an L2 on MAST, or a finished local `_cal`, are
left out.

## 2. Calibrate on SLURM

```bash
slurm/submit_l1.sh --program 1024 --limit 1          # one SCA file first: size memory and time
MEM=24G slurm/submit_l1.sh --program 1024            # the rest (done files are skipped)
slurm/submit_l1.sh --retry $ROMAN_PHOT_OUTPUT_ROOT/_runs/l1-<time>   # what failed
```

Each task downloads one ramp, runs romancal's `ExposurePipeline`, and moves
`_cal/_wcs/_cat/_segm` to `<root>/01024/l2/<exp_label>/`. The report writes
`l1_summary.csv` (state, time, peak memory per file) and `cal_files.txt`.

**Not yet run end to end.** On the 7 GB development machine romancal ran out
of memory in its first step on a 1024 ramp. Size the cluster jobs from the
`--limit 1` run.

## 3. Use the L2 files like MAST data

```bash
L2=$ROMAN_PHOT_OUTPUT_ROOT/01024/l2
roman-mast   --l2-dir $L2                                # list the local exposures
roman-phot   --l2-dir $L2 --filter F158 --exposure 1     # photometry, no MAST
roman-mosaic --l2-dir $L2 --filter F158                  # a mosaic per dither group
roman-color  --l2-dir $L2 --program 1024 --gray F158 --exposure 1 --sca 1
```

`--l2-dir` takes a folder (searched recursively), a `cal_files.txt`, or
files. The usual filters pick among them, and no token is needed. On
14 local SCA-1 files from pass 27, `roman-mast --l2-dir` listed 14 exposures
in 1.6 s. RA/Dec columns are empty: they come from the headers per SCA, so
the tools use the V1 pointing instead.

## 4. Count-rate non-linearity from lamp-on / lamp-off

```bash
roman-lolo list $L2
roman-lolo run $L2 --out-dir lolo --scas 1 --filter F106
roman-lolo report lolo
```

`list` finds the sets, each one lamp-off observation plus the lamp-on
observations after it in the same pass and filter:

```
0102405027001012001_f106  F106  off 001012001  on 001013001(led 3, counts 60) 001014001(led 3, counts 600) 001015001(led 3, counts 300) 001016001(led 3, counts 1200)  SCAs 1
0102405027001008001_f158  F158  off 001008001  on 001009001(led 5, counts 300)  SCAs 1
```

`run` on the F106 set, SCA 1, took 32 s:

```
pedestal 6.43 / 30.7 / 60.9 / 122 DN/s for LED counts 60 / 300 / 600 / 1200
pixel alpha = 0.99988 ± 0.00004 (joint)      star alpha = 0.99921 ± 0.00007 (joint)
```

α = 1 means a linear response. `lolo_summary.csv` has α per level and
method; `sca_01_lolo.png` shows the fit. Two estimators are used. The pixel
one picks up any change of the image between lamp-off and lamp-on
(pointing, PSF width), so per level it scatters between 0.996 and 1.003.
The star one (Δ flux summed over each isolated star) is immune to that, so
trust it first.

**These files are a stand-in.** They came from a simplified calibration
without reference-pixel correction or jump detection (PR #111), because no
romancal L2 of 1024 existed yet. The numbers test the tool, not the
detector.

## Things to know

- The full CRDS reference set is ~2.1 GB per detector (~38 GB for all 18).
  Put `CRDS_PATH` on shared storage.
- 1024's headers say 17 resultants; the data has 16.
- `roman-lolo` needs about 35–40 s and 1.8 GB per (set, SCA). The whole of
  pass 27 is 126 units; on SLURM use one array task per unit
  (`--slurm-array`, see the reference page).
