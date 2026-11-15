# #175 final: joint A+B wavelength calibration and edges per SCA (1028 F087, 11 UMi)

Supersedes the per-feature fits in [s3_1028_wavecal_F087.md](s3_1028_wavecal_F087.md).
- **Inputs:** roman-grating-spec optimal-extraction traces with `--bg-mode template --mask-dark-rows` (`f087_ring_scaang/spec_v5/`), with visit 005 dropped (halo 3× off). The side-strip extraction is in `spec/`.
- **Script:** `scripts/wavecal_joint.py SPEC TEMPLATE OUT --drop 0102814018001005001 --fov FOV_CSV --edge-baseline step` → `f087_ring_scaang/wavecal_joint_v5/wavecal_joint_F087{.csv,.png,_edges.png}` (SLURM job 36202, 2026-10-27; figures and nm/px columns redrawn with `--reuse-errors`, job 36203, identical numbers). v4 (job 36194: side strips, local-baseline edges), v3 (job 35094: edges at half the in-band median) and the first version (`wavecal/`) are kept for comparison; what changed and why: [s5_1028_sca18B_background.md](s5_1028_sca18B_background.md).

## Method
1. **Edges:** the A and B band edges, measured from the star centre (roman-psf-grating's `edges`, `baseline='step'`): per side, an error-function step from a flat outside level to a sloped inside line, fitted ±40 nm around the edge; the edge is the step's 50 % point. Earlier versions used one half level (half the in-band median), which a pedestal outside the band (SCA 18 B) and the spectrum's slope across the band (1.25 → 0.8: both edges read 1–2.5 nm bluer) bias.
2. **One λ scale per SCA:** k_B = q · k_A, with q fitted to r_B = q·r_A over both edges. The two features then share their blue and red edges in λ, to the ≤ 0.5 nm left over because the blue and red edge ratios differ slightly.
3. **k_A from the absorption lines of A and B together:** one parameter, r = kλ through the origin. The model is IRTF K4 III (HD 207991) × the SCA throughput, blurred to each feature's trace σ, × a cubic per feature, fitted over 0.818–0.968 µm. The window is cut in r with the k being fitted (r/k inside the window), redone until k stops moving, so every SCA and both features cover the same λ range.
4. **Errors:** 1.4826·MAD over 100 bootstraps (noise only: a lower limit, see [s5](s5_1028_sca18B_background.md#errors-what-the-bootstrap-covers)) of the traces, with edges, q and k redone together. The plain std is 2.0–5.4 px/µm, because a few draws jump to a neighbouring χ² minimum; it's in the CSV as `k_A_err_std`.

![all SCAs](s4_1028_wavecal_joint_F087.png)
![edges](s4_1028_wavecal_joint_F087_edges.png)

## Final table
r is the distance from the star (PSF) centre along the arm, in px. Dispersion = 1/k, the wavelength step per pixel along the arm (r = kλ, so it is the same at every λ). It is not the resolution: one resolution element is the trace blur, FWHM ≈ 3.1 px for A and 3.8 px for B, i.e. Δλ ≈ 8 / 6.3 nm and R = λ/Δλ ≈ 105 / 140 at 0.87 µm. λ blue/red are the common half-level edges of A and B on the joint scale. "edge − throughput" = that common edge minus the SCA's throughput half-maximum.

| SCA | star (x, y) | V2, V3 (″) | angle A / B det (°) | dispersion A (nm/px) | dispersion B (nm/px) | k_A (px/µm) | k_B (px/µm) | k_B/k_A | λ blue (µm) | λ red (µm) | A blue r (px) | A red r (px) | B blue r (px) | B red r (px) | throughput half-max (µm) | edge − throughput blue/red (nm) | A−B blue/red (nm) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 03 | 2044, 2044 | 2318, -1659 | 61.45 / -0.20 | 2.575 ± 0.006 | 1.670 ± 0.004 | 388.3 ± 1.0 | 598.8 ± 1.3 | 1.5421 ± 0.0023 | 0.7610 ± 0.0015 | 0.9814 ± 0.0022 | 295.5 ± 0.4 | 381.1 ± 0.6 | 455.7 ± 0.0 | 587.7 ± 0.2 | 0.762–0.981 | -1.0 / +0.4 | +0.1 / -0.1 |
| 07 | 2041, 2042 | 681, -1843 | 60.41 / -0.68 | 2.698 ± 0.005 | 1.676 ± 0.003 | 370.6 ± 0.6 | 596.7 ± 1.0 | 1.6102 ± 0.0018 | 0.7589 ± 0.0013 | 0.9782 ± 0.0013 | 281.3 ± 0.1 | 362.5 ± 0.2 | 452.7 ± 0.4 | 583.9 ± 0.5 | 0.759–0.979 | -0.1 / -0.8 | +0.5 / -0.4 |
| 09 | 2042, 2049 | 1540, -2342 | 61.41 / -1.10 | 2.630 ± 0.005 | 1.653 ± 0.004 | 380.3 ± 0.8 | 604.9 ± 1.4 | 1.5907 ± 0.0025 | 0.7584 ± 0.0015 | 0.9787 ± 0.0018 | 288.5 ± 0.5 | 372.1 ± 0.5 | 458.6 ± 0.6 | 592.0 ± 1.1 | 0.759–0.979 | -0.6 / -0.3 | +0.4 / -0.3 |
| 10 | 2043, 2046 | 1698, -740 | 60.54 / +0.33 | 2.665 ± 0.007 | 1.698 ± 0.003 | 375.3 ± 1.0 | 589.1 ± 1.2 | 1.5699 ± 0.0032 | 0.7632 ± 0.0015 | 0.9844 ± 0.0020 | 286.5 ± 0.5 | 369.4 ± 0.7 | 449.5 ± 0.1 | 580.0 ± 0.1 | 0.764–0.983 | -0.8 / +1.4 | +0.4 / -0.3 |
| 16 | 2047, 2045 | 1893, 272 | 59.71 / +0.68 | 2.647 ± 0.008 | 1.676 ± 0.001 | 377.7 ± 1.2 | 596.5 ± 0.5 | 1.5792 ± 0.0043 | 0.7592 ± 0.0010 | 0.9794 ± 0.0014 | 286.8 ± 0.9 | 370.0 ± 1.1 | 452.9 ± 0.6 | 584.2 ± 0.9 | 0.759–0.979 | +0.2 / +0.4 | -0.0 / +0.0 |
| 18 | 2043, 2047 | 2758, -219 | 60.06 / +1.17 | 2.539 ± 0.005 | 1.652 ± 0.002 | 393.8 ± 0.8 | 605.3 ± 0.7 | 1.5370 ± 0.0028 | 0.7584 ± 0.0010 | 0.9784 ± 0.0013 | 298.7 ± 0.3 | 385.3 ± 1.0 | 459.0 ± 0.1 | 592.3 ± 0.2 | 0.759–0.979 | -0.6 / -0.6 | +0.2 / -0.2 |

Machine-readable: [s4_1028_wavecal_joint_F087.csv](s4_1028_wavecal_joint_F087.csv).

## What it shows
- **A and B agree.** They line up on one λ scale per SCA: in-band structure as well as the edges (`_edges.png`).
- **The edges sit on the throughput.** The common edges are 0.758–0.763 (blue) and 0.978–0.984 µm (red), within −1.0…+0.2 nm (blue) and −0.8…+1.4 nm (red) of each SCA's throughput half-maximum. Until v4 they read 0.7–2.5 nm bluer: that came from the edge estimator (one half level on a sloped spectrum), not from the grating.
- **The dispersion depends on the SCA.** A: 2.698 nm/px (SCA 07) → 2.539 nm/px (SCA 18), i.e. k_A 371 → 394 px/µm; B: 1.698 (SCA 10) → 1.652 nm/px (SCA 18), k_B 589 → 605. The ratio k_B/k_A runs 1.537 → 1.610, so A and B change differently across the field.
- **SCA 18 was the weakest calibration**: the long exposures saturate out to r ≈ 104 px, and B sat on a pedestal (rows that go dark only under the star light, plus a broad optical band under the trace; [s5_1028_sca18B_background.md](s5_1028_sca18B_background.md)). With the template background and the dark-row mask its k_A error is ± 0.8 px/µm (± 1.4 in v4) and A−B is +0.2 / −0.2 nm (+1.4 / −1.1 in v3).

## Lessons learned (2026-10-23)
- **Cut a λ window with the k you fit, not the starting k.** The first version cut 0.818–0.968 µm in r with roman-grating-spec's k (≈ 375 / 590 px/µm for every SCA) and plotted at r / k_fitted. Each SCA then covered [0.818, 0.968]·k0/k: A on SCA 18 (k 393) stopped at 0.923 µm, and on SCA 07 (k 370) it ran past the red band edge. Iterating the window changed k by ≤ 0.3 px/µm, but the SCA 18 bootstrap error went from 4.3 to 1.2 px/µm.
- **Smooth in λ, not in points.** "÷ smoothed model" used a 12-point Gaussian. Points are 1 px apart, i.e. 1/k in λ, so that was 0.032 µm for A but 0.020 µm for B, and A and B curves weren't comparable. It also gave a false upturn where the window crossed the band edge (edge padding). Now one 0.02 µm FWHM for both. The black curves still differ a little because they should: B is blurred less in λ (same σ in px, larger k) and each feature has its own cubic.

## Exported spectra (2026-11-02)
The `_edges.png` curves are the median, over traces, of the `spec_v5/*_traces.npz` arm traces (A1+A2, B1+B2; visit 005 dropped), each trace divided by its own median over λ_blue+0.01 … λ_red−0.01 µm, with λ = r / k_A or r / k_B from `wavecal_joint_F087.csv` (last block of `wavecal_joint.py`). `scripts/export_edges_spectra.py` does the same calculation and writes them to `wavecal_joint_v5/grating_edges_spectra_F087.ecsv`: one row per SCA × feature × radius (`sca, feature, r_px, lam_um, flux_norm, err, n`; err = 1.25·1.4826·MAD/√n over the 8 traces), with each SCA's k, edges, throughput half-max and traces used stored in the meta. It also draws `_check.png` from the file it wrote, and that plot matches the original figure.
```
python docs/workflows/grating-175/scripts/export_edges_spectra.py $B/spec_v5 $B/wavecal_joint_v5/wavecal_joint_F087.csv $B/wavecal_joint_v5 --drop 0102814018001005001
# reader
from export_edges_spectra import read_edges_spectra, spectrum
t, cal = read_edges_spectra('.../grating_edges_spectra_F087.ecsv'); lam, f, e, n = spectrum(t, 18, 'B')
```
