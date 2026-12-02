# 1043 deep mosaic: --sky-anchor plane + L-flat + zp table, adjusted for ice (2026-11-28)

**Goal.** One deep mosaic per filter of the 1043 ice-characterization field, made from every
1043 exposure (EP1–EP5, 2026-09-20 → 11-18, 620 exposures). It uses `--sky overlap --sky-anchor plane`
and the repo's own L-flat (`calib/lflat`, 1006) and WFI zp table (`calib/wfi_zp_correction_2026-11-06.ecsv`),
and both are **adjusted for the ice** on the detectors at the time of each exposure.

## 1. Why an ice adjustment is needed, and what it is

The zp table × L-flat make a 1006 exposure photometrically flat: the L-flat is fitted on
zp-corrected 1006 magnitudes, so k × L absorbs the throughput, including the ice, **at the
1006 epoch** (2026-11-09 11:58 → 11-10 12:13 UTC). A 1043 exposure taken at another time sees a
different ice film (it grows, and decontaminations reset it), so its throughput differs by

    P(t_exp) / P(t_ref)

where P(sca, x, y, t) is the car-190 public ice model's response (observed / true flux; flat
F_nu SED: `factor_flat_sed` = ice × gray). The fix multiplies each input SCA's data (and err)
by **P(t_ref) / P(t_exp)**, with t_ref = **2026-11-10T00:00:00 UTC** (median of 1006).

```mermaid
flowchart LR
  A[L2 cal SCA, DN/s] --> B[x PHOTMJSR x k zp table]
  B --> C[x ice: P t_ref / P t_exp<br/>32x32 cells per SCA, bilinear]
  C --> D[x L-flat 1006]
  D --> E[destripe, resample]
  E --> F[--sky overlap + --sky-anchor plane]
  F --> G[deep mosaic per filter]
  M[(car-190 v4 h5)] --> C
```

(In the code the L-flat is applied when the SCA streams, before the PHOTMJSR/k/ice step. They are all
multiplicative, so the order doesn't matter.)

## 2. Code change: `roman-mosaic --ice-correction VERSION --ice-ref-time UTC`

- `roman_ice_public.sca_map(m, core, sca, filt, t, n=32)`: the model's flat-F_nu factor on an
  n × n grid of one SCA (32 × 32 cells = 128 px; the model's superpixels are 16 px, the ice
  thickness varies on far larger scales).
- `roman_mosaic.IceCorrection`: loads the release, caches the maps per (SCA, filter, time), and
  returns the full-resolution factor for an input (bilinear, `scipy.ndimage.map_coordinates`).
  Exposure time = start + exptime / 2.
- In `_prepare`, right after × PHOTMJSR × k: data × g, var × g², weight / g², and a log line
  `ice factor P(ref)/P(exp) median … (range …)` per SCA.
- Off by default; needs the zp correction on; `--ice-ref-time` is required (no silent default).
- The convention was checked: `roman_ice_public apply` divides catalog fluxes by the factor, so the
  factor is observed/true.

Unit check (mock input, v3, SCA 10 F158, t_ref 10-05 vs t 11-05): factor 0.988 (0.986–0.989),
same as the model map directly.

## 3. Which release: v4 (asked the user)

v3 (repo default) ends at 2026-10-29 15:03. 231 of the 620 1043 exposures are later, so v3 would only be
forecasting there. v4 (released 2026-11-28 00:46 by eswitzer) runs to 11-18 21:29 and covers all of 1043.
The user chose v4. The check below compares v4 with v3 because nobody has checked v4 by hand yet.

Script: `scripts/ice1043_mosaic/ice_factor_curves.py` (login node, ~5 min):

    python scripts/ice1043_mosaic/ice_factor_curves.py _scratch/ice1043/exp_1043.csv notes/figures/mosaic1043_ice

![ice factor](figures/mosaic1043_ice/ice_factor_v3_v4.png)

- The factor applied swings by **−4 … +8 %** (F087), −2 … +4 % (F158), −4 … +1.5 % (F213) across
  1043. The saw-tooth follows the decon cycles. Without it, the deep stack averages epochs that
  differ by several percent, differently per SCA.
- v4 − v3: ≤ 2e-3 in F158 before 11-10, ≤ 9e-3 (F087, F213) at worst. As expected, the largest
  differences are after v3's last epoch. v4 agrees with v3 where both are fitted.

## 4. Exposure lists

From MAST (`roman_mast.list_data(program=P, sca_only=True).exposures`), saved to
`_scratch/ice1043/exp_1043.csv`, `exp_1006.csv`:

| program | exposures | first | last |
|---|---|---|---|
| 1043 | 620 (F062 88, others 76) | 2026-09-20 09:52 | 2026-11-18 20:23 |
| 1006 | 744 (93 per filter) | 2026-11-09 11:58 | 2026-11-10 12:13 |

## 5. SLURM submission

```
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
OUT=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01043/mosaics/deep_ice_v4; mkdir -p $OUT/tmp
ROMAN_PHOT_ENV=~/env.sh MEM=200G CPUS=8 TIME=24:00:00 PARTITION=mem-big-st THROTTLE=8 ROMAN_SCRATCH=$OUT/tmp \
  slurm/submit_groups.sh roman-mosaic --program 1043 --group-by filter --destripe --bin 1 \
  --sky overlap --sky-anchor plane --ice-correction v4 --ice-ref-time 2026-11-10T00:00:00 --out-dir $OUT
```
The plan step wrote the manifest (8 groups, run dir `_runs/groups-20261128T043800Z`), but sbatch
failed with "Memory specification can not be satisfied". **Trap:** `~/env.sh` exports
`PARTITION=cpun-2xlg` and `submit_groups.sh` sources it, which overrides the `PARTITION=` given on
the command line. cpun-2xlg nodes have 186 GB, less than the 200 G requested. I resubmitted from the same manifest:

```
echo 0-7 > $R/retry.txt     # R = the run dir above
ROMAN_PHOT_ENV=~/env.sh MEM=170G CPUS=8 TIME=24:00:00 THROTTLE=8 ROMAN_SCRATCH=$OUT/tmp \
  slurm/submit_groups.sh --retry $R
```
→ array **63931** (tasks 0–7: F062 F106 F129 F158 F184 F146 F087 F213; partition cpun-2xlg,
8 CPU, 170 G, 24 h), report **63939**. L-flat and zp: defaults (`calib/lflat/lflat_<F>.json`,
newest zp table, per-SCA k since the L-flat is fitted on zp-corrected magnitudes).

**Second trap:** all 8 tasks of 63931 failed after ~16 min (≈7–9 min of it the MAST search
each task redoes). The grid across all epochs and rolls (dPA up to −48°) is 54251 × 43967 px =
2385 Mpx, and the inputs reach 2373 Mpx, above the default `--max-mpix 1500` (43 GB of memmap scratch).
I added `--max-mpix 3000` to the manifest header's `tool_args` (original kept as
`manifest.orig.jsonl`) and resubmitted with `--retry` (retry.txt `0,1,2,3,4,5,6,7`, same
resources) → array **64187**, report **64188**.

**Third trap (my bug):** 64187 failed at the first SCA with `operands could not be broadcast
together with shapes (4088,4088) (3905,4097)`. The input `weight` is one scalar per SCA
(1 / median variance, `roman_stack`); I had divided it by the full factor map, which turned it
into an array. Fixed: weight / median(g)². Re-tested `_prepare` on a mock 4088² input (weight
stays a float). 64187 was cancelled and the run resubmitted the same way → array **64324**, report **64325**.

## 6. Results

Status 2026-11-28 ~06:50 UTC: all 8 tasks are accumulating (exposure 2 of 76/88), with no errors.
The first exposure's ice factors are as the curves predict, e.g. F158 EP1 SCA 03 1.012, SCA 18
1.038. Speed is ~15–20 s per SCA, so ~6–8 h per filter plus the overlap solve.

Outputs: `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01043/mosaics/deep_ice_v4/filter_<F>_n76/` (F062 n88).
Report: `_runs/groups-20261128T043800Z/logs/roman-groups-report-64325.out`.

To do when done: money plots (deep F158 image; an ice-on vs ice-off mosaic difference of one
filter, which needs a `--no`-ice twin run; per-SCA ice factors from mosaic_inputs.csv / logs).
