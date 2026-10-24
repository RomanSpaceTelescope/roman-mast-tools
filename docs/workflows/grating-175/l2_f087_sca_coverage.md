# 1028 F087 (local L2): 11 UMi on every SCA, angles fitted per file

Run examined: `s3-nexus/01028/analysis/grating175_l2/f087_ring` (`--min-sat 20000 --angles 60.7,240.7,0,180 --no-fit-angles`).

## What was wrong
1. **Missing SCAs.** `--min-sat 20000` kept only the long exposures (visits 006/007, ~31–34k saturated px) and visit 022/023 on SCA 10 (~20k). Elsewhere 11 UMi is centred (x, y ≈ 2045) with 10–12k saturated px, so those were dropped.
   Largest saturated group per file (`scripts/satscan.py`):

   | SCA | visits (11 UMi centred) | n_sat |
   |---|---|---|
   | 16 | 002, 003, 004 (001: 3.8k) | 11.4k, 17.5k (004) |
   | 03 | 010, 011 (009: 5.2k) | 12.1k |
   | 09 | 014, 015 (013: 5.3k) | 11.4k |
   | 07 | 018, 019 | 10.2k |
   | 10 | 022, 023 (+ off-centre star at 476,1690 in 005–007) | 20k |
   | 18 | 005, 006, 007 | 11k, 34k |

   Visits 012/016/017/020/021 are not in `l2/`.
2. **Clocking.** One fixed angle set doesn't fit every SCA. It fits SCA 10. On SCA 18 the A streak sits at d ≈ −4 px at r ≈ 340 (≈ −0.7°) and B at d ≈ +10 px at r ≈ 530 (≈ +1.1°), outside the ±5 px strip. A and B rotate by different amounts, so a single rotation offset can't fix it either.

## Re-run
`f087_ring_fit6` (work dir `~/grating175/work_l2_fit6`, SLURM 34613/34614): `--scas 3,7,9,10,16,18 --min-sat 9000`, per-file angle fit (default, ±4° on the symmetrised stack), the rest as before.

Result: all six SCAs found (31 files: SCA 03 ×4, 07 ×4, 09 ×4, 10 ×9, 16 ×5, 18 ×5). **But the per-file angle fit did nothing.** It runs on the stack stamp (`STAMP_HALF = 300`), and in F087 the outer streaks sit at r ≈ 290–390 (A) and 460–590 (B). `angle_profile` cuts r1 at H − 2 and returns None, so the nominal angles stay in place without any warning.

## Per-SCA angles on a large stamp
`~/grating175/scripts/big_angles.py`: ±650 px stamp, bad DQ + SATURATED masked, the module's `_ring_residual` + `_symmetrised` + `angle_profile` (0.05° steps, band radii ±10 px), S/N profiles summed per SCA → `angles.json`. Each file agrees with its SCA's value to ≤ 0.02°.

| SCA | A1 (°) | S/N | B1 (°) | S/N |
|---|---|---|---|---|
| 03 | 61.45 | 144 | −0.20 | 307 |
| 07 | 60.41 | 245 | −0.68 | 109 |
| 09 | 61.41 | 88 | −1.10 | 140 |
| 10 | 60.50 | 274 | +0.35 | 163 |
| 16 | 59.72 | 100 | +0.68 | 134 |
| 18 | 60.07 | 112 | +1.17 | 21 |

A and B don't rotate together: 60° − (A − B) ranges from −1.8° (SCA 09, 16) to −0.6° (SCA 03, 18). On SCA 10 the off-centre star (476, 1690; visits 005–007) gives B 0.36–0.43° and the centred one 0.33°, so the angle hardly moves within an SCA.

## Final run: `f087_ring_scaang`
`--angles-file angles.json` (copy in the run folder), SLURM 34787/34788, work dir `~/grating175/work_l2_scaang`. Median strength / S/N per SCA, fixed angles (fit6) → per-SCA angles:

| SCA | strength_A | strength_B before → after | snr_B before → after |
|---|---|---|---|
| 03 | 27.0 | 5.13 → 5.29 | 354 → 368 |
| 07 | 24.5 | 2.14 → 5.08 | 164 → 394 |
| 09 | 29.6 | 0.54 → 5.82 | 39 → 418 |
| 10 | 18.8 | 4.40 → 4.48 | 206 → 220 |
| 16 | 32.2 | 2.89 → 6.48 | 182 → 431 |
| 18 | 24.2 | 0.37 → 3.84 | 4 → 45 |

The check plots (`f087_ring_scaang/check/`) show every arm at d = 0. k: A 375.6, B 596.7 px/µm.

## Lessons
- `roman-psf-grating`'s per-file angle fit (and `--fit-sca-angles`, on the same stacks) can't reach streaks beyond r ≈ 298 px and falls back to nominal angles without saying so. For #175 outer streaks, pass per-SCA angles via `--angles-file`. Follow-up: build the angle stack out to the band's radii, and log when the fit is skipped.
- `--min-sat` should follow the star's actual saturation (10–12k px in the 1028 F087 short exposures), not the long-exposure value.
