# #175: absolute wavelength calibration of the outer grating streaks from 11 UMi's absorption lines (1028 F087)

**Inputs:**
- **Data:** run `s3-nexus/01028/analysis/grating175_l2/f087_ring_scaang`.
- **Spectra:** `roman-grating-spec --sca N --irtf K4-III_HD207991 --r-min 200 --width 5 --l2-dir …` → `spec/`. These are optimal extractions along the fitted trace, 4–5 exposures × 2 arms per SCA.
- **Calibration:** `scripts/wavecal.py SPEC_DIR TEMPLATE OUT` → `wavecal/`.
- **Template:** 11 UMi is K4 III, so the IRTF SpeX K4 III spectrum of HD 207991 (vacuum wavelengths, starts at 0.8126 µm).

**Tool fix:** roman-grating-spec now uses the run's per-SCA angles (`angles_by_sca`, from `--angles-file`). Before, it used the nominal angles, which miss the streaks by up to 10 px on SCA 09/18.

## Method
- **Model:** template F_λ · λ^(1+p) (p = −2) × the SCA's own WFI throughput, blurred by the measured trace σ (1.35 px A, 1.75 px B), times a 3rd-order polynomial in r (continuum, efficiency, residual throughput; fitted linearly).
- **Mapping:** λ = r/k.
- **Window:** 0.818–0.968 µm, away from the band edges. So the fit is driven by the absorption lines: Ca II 8498+8542 (blended at this resolution, ~2.7 nm/px for A), Ca II 8662, and the 0.92–0.94 µm depression, which is in the space data too, so it is stellar (CN), not telluric.
- **Errors:** k is fitted with r0 = 0; ±1σ bootstrap over the traces.
- **Why r0 = 0:** fitting k and r0 together is degenerate (bootstrap correlation −1), because the lines cover only 55 px (A) / 90 px (B). A grating's order position is r = kλ with no offset, so r0 = 0 is the natural model.

![SCA09 A](s3_1028_wavecal_F087_sca09_A.png)
![SCA16 B](s3_1028_wavecal_F087_sca16_B.png)

## Results
- **k from lines:** px/µm, r0 = 0.
- **k_edges, r0_edges:** a straight line through the spectrum's half-level edges and the SCA's own throughput half-maximum wavelengths.
- **λ edges from lines:** where the measured edges fall on the line-calibrated λ scale.
- **k_red (FOV report):** r_red/0.980 with the WFI01 band.
- **shift at nominal k:** r0 fitted at k = 375.6 / 596.7.

| SCA | feat | k from lines | χ²r | k_edges | r0_edges (px) | throughput half-max (µm) | λ edges from lines (µm) | k_red (FOV report) | shift at nominal k (px) |
|---|---|---|---|---|---|---|---|---|---|
| 03 | A | 387.6 ± 1.4 | 3.0 | 389.9 | -2.2 | 0.7620–0.9810 | 0.7608–0.9811 | 387.7 | +5.5 |
| 03 | B | 599.2 ± 1.5 | 5.0 | 602.7 | -4.3 | 0.7620–0.9810 | 0.7592–0.9795 | 598.8 | +2.1 |
| 07 | A | 370.4 ± 0.6 | 1.9 | 369.6 | -0.1 | 0.7590–0.9790 | 0.7572–0.9767 | 369.3 | -5.1 |
| 07 | B | 596.5 ± 1.6 | 3.5 | 596.4 | -0.6 | 0.7590–0.9790 | 0.7579–0.9779 | 595.2 | -0.2 |
| 09 | A | 380.3 ± 1.9 | 2.1 | 380.2 | -0.9 | 0.7590–0.9790 | 0.7566–0.9765 | 378.8 | +4.2 |
| 09 | B | 604.4 ± 2.0 | 3.2 | 607.1 | -3.1 | 0.7590–0.9790 | 0.7572–0.9782 | 603.6 | +6.6 |
| 10 | A | 374.9 ± 1.1 | 6.1 | 378.1 | -3.0 | 0.7640–0.9830 | 0.7624–0.9833 | 376.2 | -0.6 |
| 10 | B | 589.6 ± 1.6 | 3.3 | 597.4 | -8.0 | 0.7640–0.9830 | 0.7605–0.9824 | 591.7 | +1.6 |
| 16 | A | 377.3 ± 1.0 | 3.7 | 377.1 | -0.1 | 0.7590–0.9790 | 0.7584–0.9783 | 376.6 | +1.5 |
| 16 | B | 596.6 ± 0.5 | 3.2 | 596.5 | -0.5 | 0.7590–0.9790 | 0.7581–0.9780 | 596.1 | -0.1 |
| 18 | A | 393.2 ± 1.2 | 1.2 | 393.8 | -1.4 | 0.7590–0.9790 | 0.7567–0.9771 | 392.9 | -2.8 |
| 18 | B | 604.7 ± 4.0 | 2.2 | 613.1 | -7.9 | 0.7590–0.9790 | 0.7565–0.9796 | 606.8 | -2.1 |

Full table (with the free-r0 fit, bootstrap and Jacobian errors): [s3_1028_wavecal_F087.csv](s3_1028_wavecal_F087.csv).

## What it shows
- **The lines confirm r = kλ through the origin, with k per SCA.** The line-only k agrees with the band-edge k (made with the SCA's own throughput) to 0–1 px/µm on SCA 07, 09, 16, 18 (A) and SCA 07, 16 (B). On the rest it agrees to 2–3 px/µm (A) or 3–8 px/µm (B), with B's edges reading high.
- **The band edges land where the throughput says.** On the line-calibrated scale the measured half-level edges are within 0–3 nm of each SCA's throughput half-maximum (blue 0.757–0.762 vs 0.759–0.764 µm; red 0.977–0.983 vs 0.979–0.983 µm).
- **The intercept in the FOV report was an artefact.** The −18 to −40 px intercepts in [s2_1028_fov_F087.md](s2_1028_fov_F087.md) came from the blue edge of the 0.01-µm WFI01 table: 0.770 µm against 0.759–0.764 µm in the per-SCA throughputs. k_red (red edge ÷ 0.980) is unaffected and matches the line k to ≤ 2 px/µm. So the field dependence there stands: A 370 → 393 px/µm (SCA 07 → 18), B 590 → 605.
- **One k per feature is not enough.** At the run's single k the lines are off by up to ±5–7 px (≈ ±15 nm for A, ±11 nm for B) depending on the SCA.
- **Calibration accuracy:** λ = r / k_lines, good to 0.15–0.5 % (A) and 0.1–0.7 % (B), i.e. ±1.5–5 nm at 0.9 µm, from the bootstrap. χ²r is 1.2–6: the model isn't perfect (template star, efficiency law), so these are lower limits.

## Caveats
- **Lines at this resolution:** the Ca II triplet is the only strong one. Ca 8498/8542 blend; 8662 is separate. The rest is broad (CN, Fe/Ti blends). The template has nothing blueward of 0.8126 µm, so 0.76–0.81 µm is constrained only by the polynomial.
- **Template:** a different K4 III star (HD 207991), not 11 UMi itself. Small differences in line strength change χ², not the centroids.
- **Errors:** the bootstrap is over 8–10 traces of the same star, which share the same pixels and hot pixels, so it is noise only.
- **Off-centre star:** SCA 10's off-centre star (visits 005–007) was not calibrated separately. roman-grating-spec's `--star-at` takes the centred one.
