# #175 final: joint A+B wavelength calibration and edges per SCA (1028 F087, 11 UMi)

Supersedes the per-feature fits in [s3_1028_wavecal_F087.md](s3_1028_wavecal_F087.md).
- **Inputs:** roman-grating-spec optimal-extraction traces (`f087_ring_scaang/spec/`), with visit 005 dropped (halo 3× off).
- **Script:** `scripts/wavecal_joint.py SPEC TEMPLATE OUT --drop 0102814018001005001 --fov FOV_CSV` → `f087_ring_scaang/wavecal_joint_v3/wavecal_joint_F087{.csv,.png,_edges.png}` (SLURM job 35094; the first version, in `wavecal/`, is kept for comparison).

## Method
1. **Edges:** the half-level radii of A and B, measured from the star centre (roman-psf-grating's `edges`: half of the in-band median, walking out from the peak).
2. **One λ scale per SCA:** k_B = q · k_A, with q fitted to r_B = q·r_A over both edges. The two features then share their blue and red edges in λ, to the ≤ 1.3 nm left over because the blue and red edge ratios differ slightly.
3. **k_A from the absorption lines of A and B together:** one parameter, r = kλ through the origin. The model is IRTF K4 III (HD 207991) × the SCA throughput, blurred to each feature's trace σ, × a cubic per feature, fitted over 0.818–0.968 µm. The window is cut in r with the k being fitted (r/k inside the window), redone until k stops moving, so every SCA and both features cover the same λ range.
4. **Errors:** 1.4826·MAD over 100 bootstraps of the traces, with edges, q and k redone together. The plain std is 2.0–5.4 px/µm, because a few draws jump to a neighbouring χ² minimum; it's in the CSV as `k_A_err_std`.

![all SCAs](s4_1028_wavecal_joint_F087.png)
![edges](s4_1028_wavecal_joint_F087_edges.png)

## Final table
r is the distance from the star (PSF) centre along the arm, in px. λ blue/red are the common half-level edges of A and B on the joint scale.

| SCA | star (x, y) | V2, V3 (″) | angle A / B det (°) | k_A (px/µm) | k_B (px/µm) | k_B/k_A | λ blue (µm) | λ red (µm) | A blue r (px) | A red r (px) | B blue r (px) | B red r (px) | throughput half-max (µm) | A−B blue/red (nm) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 03 | 2044, 2044 | 2318, -1659 | 61.45 / -0.20 | 388.2 ± 0.6 | 599.1 ± 1.1 | 1.5433 ± 0.0020 | 0.7594 ± 0.0014 | 0.9797 ± 0.0017 | 294.8 ± 0.4 | 380.3 ± 0.5 | 454.9 ± 0.0 | 587.0 ± 0.1 | 0.762–0.981 | +0.2 / -0.2 |
| 07 | 2041, 2042 | 681, -1843 | 60.41 / -0.68 | 370.3 ± 0.7 | 597.0 ± 1.1 | 1.6123 ± 0.0011 | 0.7573 ± 0.0012 | 0.9769 ± 0.0015 | 280.5 ± 0.1 | 361.7 ± 0.2 | 452.1 ± 0.4 | 583.3 ± 0.4 | 0.759–0.979 | +0.2 / -0.2 |
| 09 | 2042, 2049 | 1540, -2342 | 61.41 / -1.10 | 379.8 ± 0.7 | 604.6 ± 1.2 | 1.5918 ± 0.0024 | 0.7572 ± 0.0014 | 0.9779 ± 0.0016 | 287.6 ± 0.5 | 371.3 ± 0.4 | 457.7 ± 0.4 | 591.3 ± 0.9 | 0.759–0.979 | +0.4 / -0.3 |
| 10 | 2043, 2046 | 1698, -740 | 60.54 / +0.33 | 375.4 ± 0.8 | 589.4 ± 1.1 | 1.5702 ± 0.0032 | 0.7611 ± 0.0016 | 0.9823 ± 0.0018 | 285.8 ± 0.6 | 368.6 ± 0.7 | 448.4 ± 0.0 | 579.1 ± 0.1 | 0.764–0.983 | +0.7 / -0.6 |
| 16 | 2047, 2045 | 1893, 272 | 59.71 / +0.68 | 377.4 ± 1.2 | 596.6 ± 0.5 | 1.5808 ± 0.0041 | 0.7581 ± 0.0012 | 0.9780 ± 0.0015 | 286.1 ± 0.8 | 369.1 ± 0.9 | 452.3 ± 0.7 | 583.5 ± 1.0 | 0.759–0.979 | +0.1 / -0.0 |
| 18 | 2043, 2047 | 2758, -219 | 60.06 / +1.17 | 393.3 ± 1.2 | 605.3 ± 1.6 | 1.5391 ± 0.0026 | 0.7562 ± 0.0023 | 0.9783 ± 0.0028 | 297.7 ± 0.3 | 384.5 ± 0.9 | 457.3 ± 0.3 | 592.5 ± 0.1 | 0.759–0.979 | +1.4 / -1.1 |

Machine-readable: [s4_1028_wavecal_joint_F087.csv](s4_1028_wavecal_joint_F087.csv).

## What it shows
- **A and B agree.** They line up on one λ scale per SCA: in-band structure as well as the edges (`_edges.png`).
- **The edges sit 1–3 nm inside the throughput.** The common edges are 0.757–0.761 (blue) and 0.977–0.983 µm (red), 1.6–3.2 nm bluer than each SCA's throughput half-maximum. That is expected: the grating's half level has the star's F_λ·λ^−1 slope, the ~3 nm trace blur and the efficiency law in it, so it doesn't need to fall exactly at the throughput half-max.
- **The dispersion depends on the SCA.** k_A 370 (SCA 07) → 393 px/µm (SCA 18), k_B 589 → 605. The ratio k_B/k_A runs 1.539 → 1.612, so A and B change differently across the field.
- **SCA 18 is the weakest calibration** (k_A ± 1.2, was ± 4.3 with the window bug below): the long exposures saturate out to r ≈ 104 px, and B sits on a sloping baseline.

## Lessons learned (2026-10-23)
- **Cut a λ window with the k you fit, not the starting k.** The first version cut 0.818–0.968 µm in r with roman-grating-spec's k (≈ 375 / 590 px/µm for every SCA) and plotted at r / k_fitted. Each SCA then covered [0.818, 0.968]·k0/k: A on SCA 18 (k 393) stopped at 0.923 µm, and on SCA 07 (k 370) it ran past the red band edge. Iterating the window changed k by ≤ 0.3 px/µm, but the SCA 18 bootstrap error went from 4.3 to 1.2 px/µm.
- **Smooth in λ, not in points.** "÷ smoothed model" used a 12-point Gaussian. Points are 1 px apart, i.e. 1/k in λ, so that was 0.032 µm for A but 0.020 µm for B, and A and B curves weren't comparable. It also gave a false upturn where the window crossed the band edge (edge padding). Now one 0.02 µm FWHM for both. The black curves still differ a little because they should: B is blurred less in λ (same σ in px, larger k) and each feature has its own cubic.
