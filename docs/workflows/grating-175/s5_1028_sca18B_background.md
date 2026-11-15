# #175: SCA 18's B background and the band edges (1028 F087, 11 UMi)

Follow-up to [s4_1028_wavecal_joint_F087.md](s4_1028_wavecal_joint_F087.md), 2026-10-27. In `_edges.png`, SCA 18's B profile sits on a pedestal: ≈ 0.24 of the in-band level blueward of the blue edge, ≈ 0.12 redward of the red edge. Where does it come from, does it bias the edges, and how to fix it.

## What is under SCA 18's B line
- **Traces** ([s5_sca18B_traces.png](s5_sca18B_traces.png)): every SCA has positive flux on the B line blueward of the band (r 200–450, decaying). SCA 18 alone keeps ≈ 0.2–0.3 out to the blue edge and 0.05–0.3 redward, and the red-side level differs between exposures. Visit 005 (already dropped) is pure noise there.
- **Cross-strip profiles** ([s5_sca18B_xprof.png](s5_sca18B_xprof.png); raw / halo, median over exposures, r bins on both sides of the band), two contaminants:
  1. **A dark line fixed on the detector.** It sits at detector y ≈ 2071 (B1 side, x 2660–2740) and y ≈ 2014 (B2 side, x 1340–1420), the same row to ±1 px while the star moves from y 2049 (visit 006) to 2044 (007) (`scripts/dipmap.py`). It is ≈ 4 px wide and its depth scales with the halo light (barely visible in the fainter visit 005), so it behaves like a flat-field/QE defect. It runs through the +8…+12 px side strip from r ≈ 450 outward ([s5_sca18B_strips.png](s5_sca18B_strips.png)).
  2. **A flat-topped band of light, about 23 px wide, that moves with the star.** It spans d ≈ −18 … +5 px across the trace, has sharp edges and sits mostly blueward of the B band. Its right edge stays at d = +2…+3 px in both arms and in every exposure (`scripts/boxedge.py`), so it is optical (point-symmetric about the star like the streaks), not a detector feature. SCA 16 shows a weaker, symmetric version at r < 380.
- The current background (median of the side strips at 8–12 px, running median over 15 radii) has one strip on top of the band and the other in or below the dark line, so it reads low. The background on SCA 18 is also ≈ 3× higher than on SCA 16 relative to the streak (longer exposures).

## Effect on the edges
`g.edges` puts the edge where the profile falls to half the in-band median. A positive pedestal outside the band pushes that crossing outward: B's blue edge reads bluer and its red edge redder. That is the sign of s4's SCA 18 A−B mismatch (+1.4 / −1.1 nm).

## What was tried (`scripts/bgtest.py`, SLURM job 36192; [s5_bg_edges_all.png](s5_bg_edges_all.png), [s5_bg_edges_all.csv](s5_bg_edges_all.csv))
Re-extraction with the same traces, templates and k as s4 (visit 005 dropped), edges on the joint scale:

| background / edges | SCA 18 B pedestal blue / red | SCA 18 A−B blue / red (nm) | other SCAs A−B (nm) |
|---|---|---|---|
| side 8–12 (current), half of in-band median | +0.24 / +0.12 | +1.4 / −1.0 | ≤ 0.7 |
| clipped line in d over 6–25 px (also 10–25, quadratic) | +0.18–0.22 / +0.09–0.13 | not better | — |
| narrow template + Gaussian σ 6 px + line, per radius | +0.19 / −0.02 | +1.8 / +1.3 | ≤ 0.8 |
| **side 8–12, local-baseline edges** | (unchanged) | **+0.6 / −0.1** | ≤ 0.8 |

- A wider clipped fit rejects the dark line but can't see the band under the trace.
- The broad-Gaussian fit removes the red pedestal but not the blue one (the band is flat-topped and off-centre, not a Gaussian at d = 0). On SCA 18 it also lowers B's in-band level at 0.93–0.98 µm by ~10 %, i.e. it eats into the streak. Rejected.
- **Local-baseline edges** put each edge at half-way between the in-band median and the level 12–35 nm outside that side's nominal half-max edge (median of the smoothed profile). SCA 18 B moves +1.4 nm (blue) and −1.2 nm (red), to 0.7569 / 0.9776 µm, on top of A (0.7576 / 0.9775). Elsewhere the edges move by ≤ 0.6 nm, mostly blue edges a few tenths of a nm redward (A's own small blue pedestals, 0.02–0.05).
- **k barely changes.** q = k_B/k_A comes from both edges, and the blue and red shifts nearly cancel: SCA 18 q 1.5390 → 1.5386 (k_B −0.15 px/µm, error ± 1.6), other SCAs ≤ 0.0005. So the calibration in s4 stands; what changes is the common λ edges (by ≤ 1 nm) and the A−B agreement on SCA 18.

## Efficiency power p: does it matter? (jobs 36189–36191)
`wavecal_joint.py --power 0 / −2 / −4`: k_A changes by ≤ 0.04 px/µm on every SCA (SCA 18: 393.24 / 393.26 / 393.27), χ²r by < 0.05. Over 0.818–0.968 µm λ^(1+p) is smooth and the cubic absorbs it, so the line calibration doesn't depend on the efficiency law.

## Fix (done 2026-10-27) and v4 result
- `roman_psf_grating.edges(..., baseline='local')`: half = (in-band median + outside level) / 2 per side, outside level = median of the smoothed profile `EDGE_BASELINE_UM` = 12–35 nm × k0 outside **that side's plain half-level edge**. The default (`'zero'`) is unchanged, so roman-psf-grating's outputs are identical. `wavecal_joint.py --edge-baseline local` passes it through.
- First try (job 36193) put the windows at the band's nominal edges in λ = r/k0. On the first pass k0 is roman-grating-spec's single k (≈ 375 / 590), 3.5 % below SCA 03's k_A (388), so its red window fell inside the band: q jumped 1.5433 → 1.5582 and A−B to +7.4 / −5.8 nm. Anchoring the windows on the plain edges makes them insensitive to k0 (synthetic test with k0 ± 4 %: edges exact).
- **v4** (job 36194, `f087_ring_scaang/wavecal_joint_v4/`, now the s4 table): SCA 18 A−B +0.1 / −0.1 nm (was +1.4 / −1.1); its edges 0.7571 / 0.9775 µm (was 0.7562 / 0.9783). Other SCAs: edges move ≤ 0.4 nm, A−B ≤ 0.6 nm. k_A and k_B change by ≤ 0.1 px/µm on every SCA (errors 0.5–1.6), q by ≤ 0.0006.
- Kept the side-strip background. On SCA 18, B's in-band shape at 0.93–0.98 µm stays uncertain at the ~10 % level (it depends on the background model); the line fit uses B's cubic, so this changes χ², not k.
- Optional: mask the dark line in the DQ (a fixed-pattern mask for SCA 18 rows ≈ 2014 / 2071) rather than relying on the median.

## Lessons learned
- **Look at the cross-strip profile before trusting a side-strip background.** A detector defect (fixed in pixels) and an optical band (fixed to the star) can both sit in the side strips. Telling them apart takes two visits where the star moves a few px.
- **Half of the in-band level is biased by any pedestal outside the band.** Measure an edge between the local outside level and the in-band level instead.
- **Anchor windows on what you measured, not on a nominal scale.** A k that is a few % off moves a 'just outside the band' window by 25–35 nm, into the band.
- `/tmp` is not shared with the SLURM nodes: keep ad-hoc scripts under `~/grating175/`.

## Edge estimator: the in-band slope (2026-10-27, `scripts/edgefit.py`, job 36195; [s5_edge_estimators.png](s5_edge_estimators.png), [s5_edge_estimators.csv](s5_edge_estimators.csv))
The in-band profile falls from ≈ 1.25 at the blue edge to ≈ 0.8 at the red edge. A single half level (half the in-band median, ≈ 0.5) sits low on the blue step (local half ≈ 0.62) and high on the red one (≈ 0.4), so **both edges read bluer**. That is an estimator bias, not physics. Tried on the v4 profiles (k from v4) and on the forward model (template × λ^−1 × SCA throughput, blurred to the trace σ), all four estimators:
- **local step fit**: an error-function step between a flat outside level and a sloped inside line, fitted ±40 nm around each edge; edge = the step's 50 % point.
- **global tilted top-hat**: quadratic top × two erf edges + one outside level per side.

| edge − SCA throughput half-max (nm), data | blue | red |
|---|---|---|
| half of the in-band median (v3) | −0.8 … −3.4 | −0.1 … −2.2 |
| local baseline (v4) | −0.7 … −2.8 | −0.5 … −2.3 |
| local step fit | −1.4 … +1.0 | −0.9 … +1.2 |
| global tilted top-hat | −1.5 … +0.6 | −0.5 … +1.2 |

- Fitting the step removes the systematic 1–2.5 nm blueward offset in s4: the edges land on the throughput half-max to ±1.5 nm. The local and global fits agree to ≲ 0.5 nm; the local one doesn't need the in-band shape (bump at 0.77 µm, curvature) to be quadratic.
- The forward model with the same estimators: data − model is ±1–2 nm (A blue edge +0.8…+1.8 nm). The model is no better than ~1 nm here: the IRTF template stops at 0.8126 µm (held flat below), and the data are steeper in band than F_λ·λ^−1 (the extra power law found at F129).
- With these edges, A−B at the v4 k is +0.4…+1.3 nm on both edges, so q has to be refit with them: B reads ≈ 0.9 nm bluer, i.e. q ≈ −0.12 %, k_B ≈ −0.7 px/µm (within its ± 0.5–1.6 error); not done yet.

## Why the edge-plot model is the wrong shape (job 36196, `scripts/modelslope.py`; [s5_model_slope.png](s5_model_slope.png), [s5_model_slope.csv](s5_model_slope.csv))
In `s5_edge_estimators.png` the black model (template × λ^−1 × throughput, blurred, no cubic) is low at the blue end (≈ 1.05 vs 1.2) and high at the red end. Data and model are both divided by their in-band median, so this is a slope, not a scale. Fitting data/model ∝ λ^p over 0.82–0.965 µm (where the IRTF template exists):

| | extra p (A) | extra p (B) | data/model 5–20 nm inside blue edge | inside red edge | in-band rms |
|---|---|---|---|---|---|
| η ∝ λ^−2 | — | — | 1.11–1.27 | 0.88–0.98 | 3.1–7.4 % |
| × λ^p | −0.61 … −1.26 | −0.43 … −1.40 | 0.98–1.07 | 0.97–1.07 | 1.7–3.6 % |

- The efficiency falls faster than λ^−2: total λ^−2.6…−3.3 (A), λ^−2.4…−3.4 (B), different per SCA. Same sign as at F129 (extra −0.55 A, −1.45 B).
- Fitted only above 0.82 µm, the power law also brings 0.76–0.81 µm into line (where the template is held flat), so the missing template blueward of 0.8126 µm is a small effect next to the efficiency law.
- The line calibration is unaffected (its cubic takes this up; k changes ≤ 0.04 px/µm for p = 0…−4). The "data − model" edge offsets above used the λ^−2 model and should be redone with the fitted p before reading anything into them.

## Removing SCA 18 B's background (jobs 36197-36199, `scripts/defectmap.py`, `scripts/bandfit.py`)
**The dark line is not a QE defect.** The median of the 24 SCA 18 F087 frames without 11 UMi centred, each ÷ a 41-px running median along y, is flat to ±1 % at those rows; in the four star frames the same rows (y ≈ 2072, 2014) dip by 35 % in both visits ([s5_sca18_darkline_map.png](s5_sca18_darkline_map.png)). It is tied to the detector but only appears under the star's light, so it can't be calibrated from sky frames: it is masked instead (median of the star frames ÷ the same running median < 0.85, row-like connected pieces > 30 px long, grown 2 px; 5550 px on SCA 18).

**The optical band gets its own template.** Per arm: the cross-strip profile (median over exposures) at r 380-445 (blueward of B, λ 0.63-0.74) and at r 610-700 (redward, 1.01-1.16), each minus a line through its outer part. Per radius (after a 15-radius running median per d column): fit streak template + both band templates + a + b·d over ±25 px, clipped at 3σ; subtract all but the streak; optimal extraction as before.

| SCA 18 B | pedestal blue / red | B/A rms 0.775-0.965 µm | B/A at > 0.94 µm |
|---|---|---|---|
| side strips (current) | 0.24 / 0.12 | 2.5 % | 1.00 |
| side strips + dark-line mask | 0.24 / 0.06 | 3.8 % | 0.91 |
| mask + blue template | 0.03 / 0.07 | 2.8 % | 1.02 |
| **mask + blue and red templates** | **0.03 / 0.03** | **2.5 %** | **1.02** |

- SCA 18 B's pedestals come down to A's level (A: ≈ 0.04 / 0.02) and its in-band shape stays on A's. Masking alone makes the red part of the band worse: the dark line had been pulling one side strip down and partly cancelling the band's excess on the other.
- SCA 10's blue pedestal (0.12, from the same kind of band) goes to 0.006. SCA 16 (no band, no dark line in the strips) is unchanged: the fit doesn't distort a clean profile.
- Left over on SCA 18: B/A ≈ 1.04 at 0.905-0.915 µm. A has a smaller bump there too.
- Edges (local baseline) don't move: they were already insensitive to the pedestal.

## v5: template background + step edges in the tools (2026-10-27)
- **roman-grating-spec** `--bg-mode template` (per radius: line + two out-of-band templates of the broad light along the arm, fitted with the streak profile; windows at λ = blue edge − 0.13…−0.02 and red edge + 0.03…+0.18 µm, so A works too) and `--mask-dark-rows` (dark rows in the median of the star frames). Re-extracted all six SCAs into `f087_ring_scaang/spec_v5/` (job 36201; masks 330–9000 px per SCA). The model residual rms of B drops on every SCA (SCA 18 0.078 → 0.062, SCA 09 0.071 → 0.063); A is unchanged.
- **`roman_psf_grating.edges(..., baseline='step')`** (the local step fit above; falls back to 'local') and `wavecal_joint.py --edge-baseline step`. Synthetic sloped profile (1.25 → 0.8) on 0.2 / 0.1 pedestals with k0 3 % off: exact; 'zero' and 'local' are off by 0.7–1.8 px.
- **v5** (job 36202, `wavecal_joint_v5/`, now the s4 table), vs v4:
  - edges vs throughput half-max: −1.0…+0.2 nm (blue), −0.8…+1.4 nm (red); v4 read 0.7–2.5 nm bluer on both edges.
  - A−B ≤ 0.5 nm on every SCA (SCA 18 +0.2 / −0.2).
  - k_A −0.03…+0.54 px/µm, k_B −0.40…+0.28 px/µm, q −0.1 % (predicted from the step-fit A−B above): all within the errors. χ²r lower on 5 of 6 SCAs.
  - SCA 18: k_A error ± 0.8 px/µm (± 1.4 in v4).
- Left over: SCA 18 B still has a ≈ 0.05 tail redward of 1.0 µm; A dips to ≈ −0.03 blueward of the band on SCA 03 / 09 (the blue template slightly oversubtracts there).

## Errors: what the bootstrap covers
Per SCA, the A and B traces (one per arm per exposure: 8, 10 on SCA 16) are resampled with replacement, and the whole chain is redone on each draw (median, edges, q, k_A with the window re-cut), 100 times; the error is 1.4826·MAD of the draws (a few jump to a neighbouring χ² minimum, `k_A_err_std`). It uses the real trace-to-trace scatter, not the quoted errors (χ²r 2.3–4.2). It is a lower limit:
- 4–5 independent exposures; the two arms of one exposure share halo level and pointing but are drawn independently. With N = 8 the bootstrap spread is ~ (N−1)/N low.
- Undithered: hot pixels, the dark rows and flat-field errors are at the same radii in every trace, so no draw removes them.
- Template star, efficiency law, throughput, window, background and edge method are the same in every draw. From this note: the edge method moved edges by 1–2.5 nm, the background by ~ 1 nm on SCA 18 B; the efficiency power moves k by ≤ 0.04 px/µm.
- Next: leave-one-exposure-out jackknife, plus a systematic term from the spread over background (side / template), edge method, window and template.
