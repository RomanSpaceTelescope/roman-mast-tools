# Gain from flats: formalism (2026-11-04)

Why: the per-SCA residual of the CALSPEC standards follows −2.5 log10(CRDS gain) with slope ≈ 1
(`absflux_standards_plan_2026-11-03.md`, "Own zeropoints"), and CRDS photom = v8 effective area × CRDS gain × 0.909.
Goal: measure g (e⁻/DN) per SCA, per readout channel and on a superpixel grid from flight flats, independently
of CRDS, and predict the zeropoint error 2.5 log10(g_CRDS / g_true) per SCA.

## 1. Data needed
- **L1 ramps (uncal)**, not L2: L2 is a slope, its `var_poisson` was computed *with* the CRDS gain.
- Flat illumination (RCS LED, or a sky-dominated field), **two exposures per level with the same MA table**
  (differencing them removes the fixed pattern: flat field, PRNU, IPC-free structure, dark).
- Several levels (or one ramp with many resultants: each resultant is a level), up to ≳ 30 ke⁻ but below
  saturation / strong non-linearity. Darks for the read-noise term (or take it from the ramp, §3).
- Candidates: 1024 (LOLO, 16-resultant ramps, L1 only), 1051 (RCS tuning flats). roman-l1-batch already fetches L1.

## 2. Ramp model
Frame k is read at t_k = k t_f (k = 1…N). Resultant i is the mean of the n_i frames in S_i, mean time t̄_i.
In a pixel with photocurrent f (e⁻/s), collected charge Q(t) is Poisson, so Cov(Q(t), Q(t')) = f min(t, t').
Read noise σ_r (DN per frame, white). In DN:

    R_i = Q̄_i / g + read_i,      E[R_i] = (f/g) t̄_i + bias
    Var(R_i)      = (f/g²) τ_i + σ_r²/n_i,      τ_i = n_i⁻² Σ_{j,k ∈ S_i} min(t_j, t_k)
    Cov(R_i, R_j) = (f/g²) t̄_i                  (i < j, disjoint groups, all of S_i before S_j)

Difference of consecutive resultants, D_i = R_{i+1} − R_i:

    E[D_i]   = (f/g) Δ_i,                        Δ_i = t̄_{i+1} − t̄_i
    Var(D_i) = (f/g²) (τ_{i+1} + τ_i − 2 t̄_i) + σ_r² (1/n_i + 1/n_{i+1})
    Cov(D_i, D_{i+1}) = (f/g²)(t̄_{i+1} − τ_{i+1}) − σ_r²/n_{i+1}   (≤ 0: use it as a check, or fit the full covariance)

For single-frame resultants τ_i = t̄_i = t_i and Var(D) = f t_f/g² + 2σ_r² (the classical photon-transfer form).
Define the Poisson weight w_i = (τ_{i+1} + τ_i − 2 t̄_i)/Δ_i. Then per pixel

    Var(D_i) = w_i E[D_i] / g + σ_r²(1/n_i + 1/n_{i+1}),    so   g = w_i E[D_i] / (Var(D_i) − read term).

## 3. Estimator (per exposure pair A, B, per resultant pair i)
1. Per pixel: D_i^A, D_i^B (after reference-pixel / row correction, CRDS linearity on or off: §5).
   Mean signal μ_i = ½ (D_i^A + D_i^B); fixed pattern cancels in δ_i = D_i^A − D_i^B.
2. Over a region (superpixel 32×32, channel 128×4088, SCA), robust statistics on good pixels
   (no DQ bad bits, no jump in either ramp — flag CRs as |δ| > 5σ, iterate):
   m_i = mean(μ_i), v_i = ½ var(δ_i) (clipped variance, corrected for the clipping; or 1.4826 MAD with a check that it is
   Gaussian), plus the region's own variation of the illumination (a gradient in the flat doesn't enter δ).
3. Read term from the darks the same way (v_i at f = 0), or as the intercept of v_i vs m_i.
4. Fit v_i − r_i = (w_i/g) m_i (1 − β m_i) over i and levels: g at zero signal + β (brighter-fatter / non-linearity
   lower the variance as the pixel fills). Report g(0) and g at the standards' typical signal.
5. Errors: bootstrap over superpixels; per region the statistical error of a variance of M pixels is v √(2/M)
   (1024² px region → 0.14 % per pair and level).

## 4. IPC and correlations (the big systematic)
Interpixel capacitance spreads charge after collection with kernel K (centre 1 − 4α, 4 neighbours α, ~1–2 %).
It keeps the mean and shrinks the variance: Var_meas = Var_true Σ K², so a naive photon-transfer gain is high by
1/Σ K² ≈ 1 + 8α (**+8–16 % for α = 1–2 %**: the size of the 0.909 we found). Correction from the same δ images:

    C(Δx, Δy) = cov(δ(x, y), δ(x+Δx, y+Δy)) / 2,     g_true = g_naive · Σ K²,  K from C (C(1,0)/C(0,0) ≈ 2α at low signal)

Better: g_true = w m / Σ_{Δ} C(Δ) (the sum of the covariance over a 5×5 neighbourhood conserves charge, so it
removes IPC *and* BFE to first order — the Astier et al. 2019 approach). Report both g_naive and g_corr, and say
which one CRDS's gain is (if CRDS gain is uncorrected and photom built from it, that is a candidate for the 10 %).
Also: read-noise correlations between neighbouring pixels (alternating column noise, 1/f row noise) bias C: subtract
the dark's C(Δ), and use reference-pixel / row correction first.

## 5. Non-linearity
Classical non-linearity makes E[D_i] fall along the ramp at fixed f. Either apply the CRDS linearity first
(then g is the gain of the linearised DN, which is what the pipeline uses: photom acts on linearised DN/s) or stay
below ~20 % of full well and fit β. Do both: the difference shows how much the linearity reference matters.
Note the gain we want is the pipeline's: e⁻ per *linearised* DN.

## 6. From gain to zeropoint
romancal's L2 is linearised DN/s; photmjsr (MJy/sr per DN/s) = (effective-area MJy/sr per e⁻/s) × g_CRDS × 0.909.
With the true gain the flux scale per SCA is wrong by g_true/g_CRDS, i.e. a magnitude error

    Δzp_SCA = 2.5 log10(g_CRDS / g_true)    (> 0: Roman reads too bright)

Test: Δzp_SCA against the standards' per-SCA residual (expect slope 1, the per-SCA rms 0.07–0.085 mag → ≲ 0.04).
Also per channel: the CRDS gain varies by channel; the standards cover every SCA ~uniformly so a channel term should
show in the within-SCA scatter (13.7 mmag back-to-back, part unexplained).

## 7. Cross-check without L1 (science data on disk)
For sky-dominated pixels in two back-to-back undithered exposures (1043), ½ var(L2_A − L2_B) vs the L2 `var_poisson`
+ `var_rnoise` per pixel: since romancal derives var_poisson = rate / (g_CRDS t_eff), the ratio
measured/quoted ≈ g_CRDS/g_true × Σ K² factor. Cheap, uses existing data, but includes IPC on the same footing,
so it checks the SCA-to-SCA *pattern* rather than the absolute level.

## Plan for the code (after a program is picked)
`roman-gain` (or notes script first): list/download L1 pairs (roman-l1-batch's MAST query), per SCA per pair:
reference correction, optional linearity, D_i, δ_i, superpixel stats (m, v, C(Δ) to ±2), write `gain_sca_NN.csv`,
fit per region, maps + per-SCA table vs CRDS gain, then §6 against `analysis/absflux/effarea_standards_sca_v8.csv`.
SLURM: one task per SCA file pair (~2 × 4096² × n_res int16 ramps ≈ 0.5 GB each for 16 resultants).

## Program 1027, latest pass (pass 18, 2026-11-01) — data
- Visit 01027010180: obs 001–002 = 20 darks (WFI_IM_DARK, 54 single-frame reads, 170.8 s); obs 003–014 = 12 flat
  observations × 5 exposures (WFI_FLAT, element DARK, IM_DIAGNOSTIC: 19 stored single-frame reads, t_f = 3.16247 s, 60 s).
  RCS bank 1, electronics A, counts 400; LED seen so far: obs 003 = LED 1, 008 = LED 3, 014 = LED 6 (others not read yet).
  Single-frame resultants: τ_i = t̄_i and Var(D) = f t_f/g² + 2σ_r² — the simplest case of §2. 5 repeats → 10 A − B pairs per level.
- All passes on MAST: `notes/work_gain/1027_wfi01_uncal.csv` (passes 001–003 darks only; 011–018 same 20 darks + 60 flats).
- Downloaded (WFI01 only): obs 001 exp 1, obs 003/008/014 exp 1+2 → `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01027/l1/`
  (0.68 GB per flat, 1.6 GB per dark). Scripts `notes/work_gain/{list_1027,dl,show_meta,ptc_quick}.py`.

## First look (naive PTC, WFI01, rows 1024–3072, per channel; job log in `01027/analysis/gain/`)
`ptc_quick.py`: S_k = R_k − R_0, ½ var(S^A − S^B) vs mean, no linearity, no IPC, no reference pixels.
| LED | signal at read 19 (DN) | g linear fit | g quadratic, at 0 | channel sd |
|---|---|---|---|---|
| 1 | 10 400 | 2.29 | 2.03 | 0.033 |
| 3 | 12 000 | 2.42 | 2.13 | 0.026 |
| 6 | 12 600 | 2.43 | 2.14 | 0.026 |
- The flats reach 10–12.6 kDN (~25 ke⁻) in 60 s: the variance curves down strongly (BFE + non-linearity), so the linear fit is useless;
  the zero-signal gain needs the linearity correction and a fit at low signal (the first reads), or §4's covariance sum.
- Quadratic g(0) 2.03–2.14 vs CRDS 2.10 (WFI01 median) before any IPC correction. IPC lowers it by Σ K² (≈ 0.9 for α ≈ 1.2 %) →
  ~1.9, near the 1.91 that photom implies. Not a conclusion yet: the fitted read term (190–230 DN² for S_k − S_0) is too big for
  a pure read-noise term and is soaking up the curvature.
- Next: (1) all 18 SCAs; (2) reference-pixel correction + CRDS linearity; (3) C(Δ) for IPC/BFE; (4) the read term from the darks;
  (5) per-SCA g vs the standards' pattern (Δzp = 2.5 log g_CRDS/g_true).

## Result: all 18 SCAs (2026-11-04)
Jobs 40858 (SCA 1) + 40861 (array 2–18): `notes/work_gain/gain_sca.py` (per SCA: dark pair obs 001 exp 2/3 + 24 flat pairs,
obs 003–014 × exp (2,3),(4,5), LEDs 1–6 in pairs of observations, 18 reads; files streamed through TMPDIR, ~90 s per pair, 45 min per SCA),
then `notes/work_gain/gain_report.py` (job log `logs/report-*.out`). Outputs in `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01027/analysis/gain/`:
`sca_NN/stats.npz`, `gain_sca.csv`, `gain_regions.csv` (channel × 1024-row band), `gain_vs_crds.png`, `gain_curves.png`, `gain_maps.png`,
`gain_vs_standards.{csv,png}`. Fit: self-calibrated linearity (cubic of the region's mean ramp), covariance sum over 5×5 minus the dark's,
straight line in signal over 300–6000 DN, intercept; median over pairs and regions.

- **Measured (IPC/BFE-corrected) gain = 0.908 × CRDS gain (median; 0.857–0.964 per SCA)**: e.g. SCA 1 1.921 vs 2.096, SCA 17 1.393 vs 1.625.
  The naive gain (C00 only) = 1.04 × CRDS. So the CRDS gain refs (0037–0054) are IPC-uncorrected photon-transfer gains, and
  **photom's 0.909 (see absflux note) is the IPC correction**: photom = v8 effective area × (true gain). The overall 10 % is accounted for.
- IPC α = 1.7 % (x) / 1.6 % (y) median (0.9–2.3 %), Σ K² factor 0.875 (0.83–0.92). The covariance-sum gain is flat with signal
  (300–15 000 DN, `gain_curves.png`): BFE is taken out; the naive one rises ~3 % over the ramp.
- Within an SCA, channel/band rms of measured/CRDS 1.8–7.7 % (median 3.6 %): part noise (24 pairs), part real (maps).
- **LED dependence (not understood):** LED 1 gives 5–9 % lower gain than LEDs 2–6 in every SCA (SCA 1: 1.82 vs 1.93). Lower signal (10.4 vs 12–13 kDN)
  doesn't explain it with a flat g(S). Suspects: LED 1 intensity/pattern instability within the 60 s ramp (extra variance), or colour-dependent
  IPC/charge diffusion (LED 1 = bluest band: shallow absorption). The SCA values above use all LEDs; LED 2–6 only would be ~2 % higher.
- **Standards:** the measured gain's deviation from 0.909 × CRDS does *not* explain the per-SCA pattern (corr −0.40; rms 0.073 → 0.091 if used).
  The pattern tracks the gain itself (CRDS +0.87; vs −2.5 log g_measured: slope 0.68, rms 0.073 → 0.049 mag).
  So the gain ref isn't wrong SCA to SCA; what reads bright is the high-gain SCAs. Hypothesis: the v8 per-SCA effective area carries
  the DCL QE, and if the DCL QE was computed with a common/nominal gain, QE_DCL ∝ QE_true / g, so A_v8 ∝ 1/g and Roman reads bright ∝ g.
  Supporting: the DCL QE (1–2 µm mean, 0.85–0.93) anti-correlates with the measured gain (r = −0.46), and the standards with −2.5 log QE_DCL (r = −0.50).
  To check: how the DCL QE was normalised (gain used), and the flight QE (QE2a) per-SCA level vs gain.

## Results: 1027 pass 18, all 18 SCAs (2026-11-04)
Pipeline: `notes/work_gain/gain_sca.py` (per SCA: 12 flat pairs, 1 dark pair, 19 single-frame reads, 1024-row × 128-column
regions, covariance sum over |dy|,|dx| ≤ 2 minus the dark's) → `notes/work_gain/gain_report.py` (per region: linear fit of
g_k vs linearised signal below 6000 DN; SCA = median over regions and pairs). Outputs on the bucket:
`01027/analysis/gain/` (`sca_NN/stats.npz`, `gain_sca.csv`, `gain_regions.csv`, `gain_curves.png`, `gain_maps.png`,
`gain_vs_crds.png`, `gain_vs_standards.csv/.png`). Job logs in `01027/analysis/gain/logs/`.

Corrections applied: none beyond the covariance sum (no reference-pixel correction, no CRDS linearity yet; the
linearised-signal axis is the raw read difference, so the fit range is approximate).

| SCA | gain (cov. sum) | ± | naive | CRDS | meas/CRDS | IPC factor | standards resid (mag) |
|---|---|---|---|---|---|---|---|
| 1 | 1.921 | 0.006 | 2.148 | 2.096 | 0.916 | 0.892 | −0.127 |
| 2 | 1.785 | 0.014 | 1.937 | 1.852 | 0.964 | 0.919 | −0.009 |
| 3 | 1.672 | 0.012 | 1.912 | 1.836 | 0.911 | 0.877 | −0.061 |
| 4 | 1.720 | 0.004 | 1.913 | 1.842 | 0.934 | 0.902 | +0.019 |
| 5 | 1.681 | 0.058 | 1.947 | 1.866 | 0.901 | 0.852 | +0.007 |
| 6 | 1.529 | 0.005 | 1.750 | 1.706 | 0.897 | 0.875 | +0.051 |
| 7 | 1.844 | 0.014 | 2.114 | 2.028 | 0.910 | 0.875 | −0.051 |
| 8 | 1.662 | 0.008 | 1.834 | 1.769 | 0.939 | 0.912 | +0.047 |
| 9 | 1.604 | 0.009 | 1.872 | 1.804 | 0.889 | 0.847 | +0.004 |
| 10 | 1.788 | 0.005 | 2.063 | 1.973 | 0.906 | 0.863 | −0.013 |
| 11 | 1.736 | 0.011 | 1.982 | 1.906 | 0.911 | 0.879 | −0.028 |
| 12 | 1.573 | 0.010 | 1.835 | 1.784 | 0.882 | 0.851 | +0.016 |
| 13 | 1.731 | 0.004 | 2.030 | 1.945 | 0.890 | 0.850 | −0.020 |
| 14 | 1.706 | 0.009 | 1.924 | 1.854 | 0.920 | 0.889 | +0.004 |
| 15 | 1.644 | 0.011 | 1.947 | 1.878 | 0.875 | 0.848 | −0.081 |
| 16 | 1.741 | 0.008 | 1.941 | 1.863 | 0.935 | 0.885 | +0.039 |
| 17 | 1.393 | 0.005 | 1.691 | 1.625 | 0.857 | 0.826 | +0.189 |
| 18 | 1.409 | 0.007 | 1.683 | 1.642 | 0.858 | 0.831 | +0.154 |

### Findings
1. **CRDS gain is high by 8–9 % in every SCA.** Median meas/CRDS = 0.908 (range 0.857–0.964), which matches the 0.909
   factor that photom carries relative to the v8 effective areas. So the photom normalisation, not the per-SCA gain
   values, is the main gain-related offset: a single 0.909 correction would remove the common part.
2. **The naive photon transfer (no IPC correction) gives 1.04 × CRDS; the covariance sum gives 0.91.** The IPC factor
   is 0.83–0.92 (α_x ≈ 1.7 %, α_y ≈ 1.6 % median). Without the covariance correction the gain would look correct
   in the mean but would have the wrong per-SCA pattern (IPC factor varies 0.83–0.92).
3. **Per-SCA gain does not explain the standards pattern.** Correlation of the standards residual with the CRDS gain is
   +0.87 (CRDS gain makes the per-SCA residual pattern), but with the measured gain it is −0.40 — the wrong sign for SCAs 17/18
   (lowest gain, largest standards residual +0.15–0.19). The per-SCA rms of the standards residual is 0.073 mag;
   removing −2.5 log10(measured gain) makes it 0.091 mag, i.e. worse.
4. **Gain depends on LED level by 0.05–0.14 e⁻/DN per SCA** (spread across LEDs 1–6, `led_spread` in gain_sca.csv):
   the LED-1 lowest (1.82 in SCA 1) and SCA 17/18 spread 0.11–0.14. This is larger than the statistical error and
   needs the linearity correction before it means anything.
5. **Channel-to-channel scatter** of the gain is 2–8 % per SCA (median 3.6 %), so the per-SCA number is an average
   over 32 channels × 4 bands; channel means are in `gain_regions.csv`.
6. **SCA 5** has a large error (0.058): one flat pair with a bad fit; check before using.

### Not yet done / caveats
- Reference-pixel correction and CRDS linearity are not applied; the fit is on raw read differences up to 6000 DN.
  Expect the gain levels and the LED spread to move.
- Single program, single pass, one visit: the standards comparison uses the 2026-10 exposures, and the CALSPEC
  standards are observed at different epochs than these flats.
- The QE cross-check (per-SCA throughput from the QE table vs the standards residual) was not run.

### Next
- Apply reference-pixel + CRDS linearity; refit; check the LED spread disappears.
- Repeat on a second pass (different date) to test whether the gains are stable (ice, temperature).
- Decide whether the 0.909 normalisation or the per-SCA standards pattern should drive the zeropoint fix (they disagree).

## Where we stand on the standards pattern (2026-11-04, later)
Two separate statements, both from `gain_vs_standards.csv`:
- The standards' per-SCA residual **does** correlate with the gain, measured or CRDS (high-gain SCAs read bright).
  The CRDS and measured gains have the same SCA-to-SCA pattern (measured = 0.86–0.96 × CRDS).
- What does **not** work is the correction Δzp = 2.5 log10(g_CRDS/g_meas). It uses only the *ratio*, which is nearly flat
  (0.908 ± ~0.03), and it anti-correlates with the residual (r = −0.40). Using it makes the rms worse (0.073 → 0.091 mag).
- So the gain refs are right relative to each other (to ~3 %). The pattern is ∝ g itself, i.e. something *else* scales like 1/g.
  The candidate is the v8 effective area (DCL QE normalised with a nominal gain?). Still to check.

## LED 1 = quantum yield (2026-11-04)
Re-read of the saved `stats.npz` (no new data): at the **same linearised signal** (SCA 1: 1–10 kDN), LED 1 gives
g_sum 1.79–1.83 against 1.91–1.95 for LEDs 2–6. The naive gain is lower too (2.09 vs 2.16–2.20). So it isn't non-linearity
or signal level: LED 1 has extra variance per DN, and the covariance-sum part is too. LEDs 2–6 (853–1670 nm) agree with each other to ~1 %.
LED1/median(LED2–6) per SCA: 0.897–0.953, median **0.926**.
LED 1 is at 624 nm (`roman_telem_ice.RCS_LED_BANDS`). A photon at 2.0 eV is > 3× the HgCdTe band gap (~0.5 eV, 2.5 µm cutoff),
so it can make more than one electron (quantum yield η > 1, known for H2RGs below ~1 µm). Each photon then gives η electrons:
mean ∝ ηN, variance ∝ η²N, so photon transfer reads g/η. η ≈ 1.08 at 624 nm fits this.
- Consequence: use LEDs 2–6 only for the gain (≈ +1.5 % on every SCA vs the all-LED values in the table above; the pattern is unchanged).
- For F062 photometry the flux scale isn't affected (η is part of the QE that the effective area holds), but any F062
  "gain from the sky" check (§7) would read low by η.
- To check: LED 2 (853 nm) should already have η a bit above 1; compare against the 1043 per-band ice LED data? Not needed for the gain.

## Focal-plane view of the discrepancy (2026-11-04)
`notes/work_gain/plot_fp_discrepancy.py` → `01027/analysis/gain/gain_standards_focalplane.png` (standards residual, measured gain from
LEDs 2–6, residual after the best fit −0.70 × 2.5 log10 g: rms 73 → 40 mmag).
- The raw pattern is dominated by SCAs 17/18 (+189/+154 mmag, lowest gain 1.41/1.42) and SCA 1 (−127, highest gain 1.93).
- What's left after the gain term: 16/17 still +50–64, bottom row 15/12/3 −40…−96: a smooth gradient from left/top to bottom-centre, 
  more like a field-dependent throughput term (optics/filter) than a detector term. Needs checking against the standards' field coverage.
- Gain test vs DCL QE / v8 area: the v8 area ∝ g^−0.31 (r −0.85), the DCL QE ∝ g^−0.12; a joint fit gives the area weight 0.09: the area adds nothing beyond g.
  The "DCL QE normalised with one gain" idea would mean true QE 0.71 (SCA 18) to 0.97: not plausible. Flat-normalisation check: job 40887 (`flat_check/`).

## The per-SCA pattern is the CRDS flat's level (2026-11-04) — main result
Job 40887, `notes/work_gain/flat_vs_gain.py` → `01027/analysis/gain/flat_check/flat_vs_gain_F158.csv` (CRDS best refs for 2026-10-15, F158).
- The CRDS F158 flats are **not normalised to 1 per SCA**: median 0.918 (SCA 15), 0.924 (1) … 1.110 (18), 1.186 (17).
  L2 = raw / flat, so an SCA reads 2.5 log10(flat level) fainter.
- Standards residual vs 2.5 log10(flat median): **r = 0.97, slope 1.13; rms 73 → 20 mmag** with slope 1 and no free parameter.
  Joint with the gain: flat 0.91, gain −0.22, rms 12 mmag. The gain correlation (r −0.73 between log flat and log g) was a stand-in for the flat level.
- So photom (v8 area × gain × 0.909) does not account for the flats' per-SCA levels: either the flats should be normalised per SCA, or photom
  should carry them. Not a gain problem: the gain refs are fine to ~3 % SCA to SCA.
- PAM: roman-phot does not apply the pixel-area map (`need_arrays=False`; `--no-pam` has no effect, docs/reference/roman-phot.md). For point
  sources on a detector-response flat that's right (counts don't depend on pixel area). It isn't the cause: the flat level explains the pattern.
- Matches the 1059 L-flat (docs/reference/lflat.md): SCA 1 +13 %, 15 +9 %, 17/18 −15/−14 % — the same SCAs, measured from dithered stars.
- To do: other filters' flats (the residual is averaged over filters); is the flat level filter-dependent?; within-SCA, does the
  flat's large-scale shape (not just its median) match the L-flat?

## All 8 filters: flat level vs standards, and the corrected standards plots (2026-11-04)
Jobs 40887 (F158) + 40888 (array: F062 F087 F106 F129 F146 F184 F213), `notes/work_gain/flat_vs_gain.{py,sbatch}`: per SCA the
CRDS best `flat` + `photom` for 2026-10-15 (operational context), median/mean of the flat on DQ = 0 science pixels, photmjsr, CRDS gain.
→ `01027/analysis/gain/flat_check/flat_vs_gain_F*.csv`. Then:
- `notes/work_gain/flat_vs_standards.py FLAT_DIR analysis/absflux/effarea_standards_sca_v8.csv` → `flat_check/flat_vs_standards.{csv,png}`
  (per filter: standards per-SCA `dmag_old_median` vs 2.5 log10 flat median).
- `notes/work_absflux/plot_flatcorr.py analysis/absflux/standards_detections.csv FLAT_DIR OUT [dmag_model|dmag_model_dumo] [FILTERS]`
  → `analysis/absflux/flatcorr/standards_ratio_flatcorr{,_dumo}_{F062…F213,grid}.png`, `_summary.csv`, `_detections.csv`
  (same style as `plot_ratio_all.py`: Roman/CALSPEC count-rate ratio per WFI, colour = standard, red bar = SCA median;
  top/left = as delivered, bottom/right = dmag − 2.5 log10(flat median[filter, SCA]); grey squares on the per-filter plots = the flat level).
  Selection as `plot_ratio_all.py`: exposures ≥ 2026-10-01, matched (`table != none`), |dmag| < 0.6.

### Flat levels (median of the CRDS flat per SCA)
| SCA | F062 | F087 | F106 | F129 | F146 = F158 | F184 = F213 |
|---|---|---|---|---|---|---|
| 1 | 0.905 | 0.884 | 0.931 | 0.946 | 0.924 | 0.914 |
| 2 | 0.986 | 1.019 | 1.015 | 1.010 | 1.012 | 1.013 |
| 3 | 0.960 | 0.971 | 0.959 | 0.963 | 0.967 | 0.967 |
| 4 | 0.972 | 0.991 | 1.015 | 1.016 | 1.013 | 1.013 |
| 5 | 1.012 | 1.007 | 1.020 | 1.025 | 1.020 | 1.017 |
| 6 | 1.045 | 1.044 | 1.009 | 1.005 | 1.011 | 1.013 |
| 7 | 0.973 | 0.944 | 0.967 | 0.973 | 0.964 | 0.960 |
| 8 | 1.068 | 1.060 | 1.045 | 1.048 | 1.049 | 1.049 |
| 9 | 0.989 | 0.994 | 1.001 | 1.004 | 1.005 | 1.005 |
| 10 | 1.023 | 0.995 | 1.007 | 1.009 | 1.001 | 0.997 |
| 11 | 0.986 | 0.989 | 0.980 | 0.984 | 0.984 | 0.983 |
| 12 | 0.997 | 0.981 | 1.011 | 1.013 | 1.005 | 1.002 |
| 13 | 1.015 | 1.021 | 0.998 | 0.993 | 0.997 | 1.000 |
| 14 | 0.955 | 1.000 | 0.996 | 0.995 | 0.999 | 1.002 |
| 15 | 0.959 | 0.943 | 0.910 | 0.913 | 0.918 | 0.920 |
| 16 | 1.091 | 1.060 | 1.037 | 1.036 | 1.041 | 1.045 |
| 17 | 1.222 | 1.218 | 1.191 | 1.188 | 1.186 | 1.187 |
| 18 | 1.046 | 1.033 | 1.100 | 1.133 | 1.110 | 1.098 |
- Spread 6.2–6.9 % rms per filter; mostly the same pattern in every filter (17 high, 1/15 low), some colour dependence (SCA 18: 1.03 at F087, 1.13 at F129; SCA 14 0.955 at F062).
- **The F146 flats are the F158 flats and the F213 flats are the F184 flats**: median and mean identical to float precision on all 18 SCAs,
  under different file names (F146 0188/0192/0201…, F213 0186/0189/0193…). Placeholders copied from a neighbouring filter?
  Worth asking the calibration team; fits the F213 correction working worst (below).

### Standards vs flat level, per filter (`flat_vs_standards.csv`, `standards_ratio_flatcorr_summary.csv`)
| filter | corr | slope | SCA rms before (mmag) | after × flat median | median ratio before → after |
|---|---|---|---|---|---|
| F062 | 0.93 | 1.10 | 82 | 32 | 1.078 → 1.069 |
| F087 | 0.95 | 1.04 | 75 | 23 | 1.075 → 1.093 |
| F106 | 0.94 | 1.11 | 74 | 26 | 1.101 → 1.117 |
| F129 | 0.95 | 1.16 | 78 | 27 | 1.149 → 1.157 |
| F146 | 0.95 | 1.13 | 73 | 23 | 1.121 → 1.131 |
| F158 | 0.95 | 1.08 | 71 | 22 | 1.136 → 1.145 |
| F184 | 0.91 | 1.15 | 79 | 33 | 1.146 → 1.143 |
| F213 | 0.88 | 1.18 | 85 | 42 | 1.120 → 1.109 |
(rms = std over SCAs of 2.5 log10 of the per-SCA median ratio; data + dumo (`_dumo` files) the same within 1–3 mmag.)
- **Every filter: the per-SCA pattern is the flat's level** (r 0.88–0.95, slope 1.04–1.18, no free parameter in the correction): rms 71–85 → 22–42 mmag.
- Slope slightly > 1 everywhere: the flat median slightly under-predicts (or the standards' per-SCA medians carry something else that
  correlates, e.g. a gain-like term: F158 joint fit flat 0.91 / gain −0.22, rms 12 mmag).
- The overall Roman/CALSPEC level (1.07–1.16) is not touched: that is the separate absolute-zeropoint question (absflux note).
- What's left after the correction (grid, right column): SCA 18 low by 3–7 % in F106–F213 (also after the correction), SCA 6 low ~4 %
  in F106–F213, SCA 1 high ~3–6 % in F087/F184/F213, SCA 10 high in F184/F213 (≈ +5 %): F184/F213 worst, consistent with F213 using
  F184's flat. F062 also noisier (32 mmag; SNAP-2 scatters most, red star at the bluest band).

### What it means
L2 = raw / flat, and MJy/sr = L2 × photmjsr, so an SCA's response is photmjsr ÷ (the flat's level). photom (v8 area × gain × 0.909)
already holds the SCA-to-SCA level (v8 includes each SCA's QE). The flats also hold a level (normalised over the focal plane, not
per SCA), so it is applied twice. Which file is "wrong" can't be told from the data; the fix is per SCA and filter:
photmjsr × flat median (equivalently L2 × flat median, or zp_ab − 2.5 log10 flat median in roman-phot).
Effects: per-SCA zeropoints off by −0.11…+0.22 mag (F062, SCA 1 / 17) in all MJy/sr L2 and everything built on it (roman-phot, MAST L4
catalogs, mosaics: SCA-edge steps, the 1059 roman-lflat SCA steps, sky levels). Relative work on one SCA (trends, ice, repeatability) is not affected.

### Caveats / not done
- One flat per SCA and filter (best ref for 2026-10-15). The standards' L2 were made with whatever flat was operational at their
  processing time: check the flat names in their L2 headers (`meta.ref_file.flat`) match (if not, the correction needs the files actually used).
- Median of the whole SCA, not the flat at the standard's position: a within-SCA flat shape (L-flat) is not corrected here.
- Ice: the standards span 2026-10-01 → (see absflux note); ice changes the throughput with time and per SCA/colour. Not included here. Next.
- Standards per SCA: 2–6 stars × a few exposures; the remaining 22–42 mmag includes their statistics.

## The grey level is still open (2026-11-04)
After the flat-level correction every filter still reads bright: Roman/CALSPEC median 1.069 (F062), 1.093 (F087), 1.117 (F106),
1.157 (F129), 1.131 (F146), 1.145 (F158), 1.143 (F184), 1.109 (F213). That is a separate term. What is ruled out:
- **Gain**: photom = v8 area × CRDS gain × 0.909, and the measured (IPC-corrected) gain is 0.908 × CRDS. So photom already uses the
  true gain. Using the CRDS (naive photon-transfer) gain would make Roman read another 10 % brighter, not fix it.
- **Flat level**: the correction moves the median by ≤ 2 %. The flats average about 1 over the focal plane.
- **Ice**: makes stars fainter with time, so removing it raises the ratio further.
- **IPC/BFE**: they conserve flux in an aperture.
What would do it: photmjsr too large by ~14 %, i.e. (a) the real throughput is ~7–16 % above v8 (telescope/filter/QE better than
the pre-launch budget), or (b) the aperture correction (1/EE(3.75 px) from STPSF) too large: the real PSF holds more light inside
3.75 px than STPSF, or STPSF's normalisation (total within its computed field) misses light that the aperture correction then double-counts.
The ratio rises from F062 to F129 and then stays flat or falls slightly to F213: the same for WDs and G stars (absflux note), so not a colour term in the standards.
Decisive test (not run): curve of growth on the standards themselves (bright, isolated) out to R ≥ 30–50 px with a far sky annulus:
total flux vs 3.75 px × ap_corr. If total/aperture < ap_corr by ~14 %, it's (b); if not, it's the throughput (a).
`roman-cog` does the per-exposure aperture ratios (≤ 15 px) and can be pointed at the standards' exposure folders.

## Grey level: v8 = end-of-life throughput; BOL CBE and ice (2026-11-04)
Input from the user (2026-11-04): Current Best Estimate observatory throughput incl. QE, photons from the sky to detected electrons,
× π(2.37/2)² = 4.412 m². BOL: F062 0.46, F087 0.59, F106 0.63, F129 0.61, F146 0.64, F158 0.63, F184 0.60, F213 0.57;
EOL: 0.42, 0.54, 0.58, 0.56, 0.59, 0.58, 0.55, 0.53 (requirement F129–F184 0.49/0.52/0.50/0.485, EOL margin 13–16 %).
- **v8 = EOL.** v8 in-band mean (where A > ½ peak, mean over SCAs) / 4.412 m²: 0.409, 0.537, 0.571, 0.564, 0.582, 0.578, 0.542, 0.553
  → v8/EOL = 0.97–1.01 (F213 1.04); BOL/v8 = 1.12, 1.10, 1.10, 1.08, 1.10, 1.09, 1.11, 1.03. photom (v8 × true gain) carries EOL throughput,
  so at the start of the mission Roman reads bright by ~BOL/EOL: most of the 7–16 % grey offset.
- Plots: `notes/work_absflux/plot_bol.py` → `analysis/absflux/flatcorr/standards_bol_{grid,levels}.png`, `_summary.csv`
  (stages: as delivered | × flat median | × flat median ÷ BOL/v8 [| ÷ ice]).
- Ice: `notes/work_absflux/standards_ice.py` (job 40896, release v3, flat-F_nu SED, at each standard's superpixel and exposure start)
  → `flatcorr/standards_ice_v3.csv`; plots with the ice stage `flatcorr/standards_bol_ice_{grid,levels}.png`.
  Ice can raise or lower the response (thin film on the A/R coating), here at d ≈ 110 nm: P = 0.998 (F062), 1.012 (F087), 1.000 (F106),
  **1.031 (F129)**, 1.002 (F146), 0.999 (F158), **0.976 (F184)**, 0.983 (F213); gray term 1.0005–1.0008. 320 of 2754 detections
  (2026-10-31) are after the release's last epoch (2026-10-29): extrapolated.

| filter | ÷ flat ÷ BOL/v8 | … ÷ ice (v3) |
|---|---|---|
| F062 | 0.951 | 0.950 |
| F087 | 0.994 | 0.981 |
| F106 | 1.012 | 1.013 |
| F129 | 1.070 | 1.036 |
| F146 | 1.029 | 1.028 |
| F158 | 1.051 | 1.053 |
| F184 | 1.032 | 1.057 |
| F213 | 1.076 | 1.101 |
| mean / filter-to-filter rms | 1.027 / 4.0 % | 1.027 / 4.6 % |
- **Ice doesn't explain the residual.** It brings F129 in (1.070 → 1.036) but pushes F184/F213 out (→ 1.057/1.101); the filter-to-filter
  scatter goes up (4.0 → 4.6 %), the mean is unchanged (1.027), the per-SCA rms barely moves.
- What's left after flat level + BOL: ~+3 % mean, a rise with wavelength (F062 −5 % → F213 +8 %). Candidates: the aperture correction
  (STPSF EE at 3.75 px; would grow with PSF size, i.e. to the red: matches the trend), the BOL CBE's own accuracy per band, the band
  averaging (in-band mean vs the CBE's definition: 1–6 % depending on mean vs peak). Next: standards' own curve of growth
  (`notes/work_absflux/standards_cog.py`, ready; test task job 40895 was stopped by the user before the result was read).
- Caveat on the ice amount: v3 gives ~110 nm at the standards' epochs; the 1043 star fit with roman-ice gave ~430 nm at EP3 P1 (different model, d0 poorly constrained).

## Correction chain and curve of growth (2026-11-04)
Applied to a Roman flux (wording fixed: the flat step *multiplies*, the earlier "÷ flat level" labels were wrong; plots redrawn):
1. × CRDS flat median (SCA, filter): undoes the flat's per-SCA level (L2 = raw / flat). 2. ÷ (BOL CBE / v8 in-band mean) (filter).
3. ÷ P_ice (star, time; v3). 4. × COG factor = total / (3.75 px × STPSF ap_corr): being measured.
Steps 1–2 stand in for a photom built on a BOL area and the flats' own per-SCA levels: to be fixed at the source by the calibration team.

Curve of growth on the standards: `notes/work_absflux/standards_cog.{py,sbatch}` (array job 40898, 200 tasks × ~14 SCA files, 8–10 s
each + ~60 s MAST login) → `analysis/absflux/cog/parts/`, then `--merge` → `standards_cog.csv`, `_summary.csv`, `standards_cog.png`.
Fixes after the test tasks (40895, 40897): L2 streamed in DN/s → × photcal to MJy/sr (the 3.75 px flux then reproduces roman-phot's
flux_bkgsub to 0.1 %); bad pixels within 6 px of the star filled from the point-symmetric pixel (else 9 of 14 lost to one flagged core
pixel: bits 2, 10, 11, 13, 16, 18, 20, 24); neighbours masked only > 8 px away (closer = the star's own rows); merge keeps
n_core_filled ≤ 3 and sky-level error < 1 % of the 50 px flux (more filled pixels → 33–64 mmag off roman-phot).
Test (14 detections): 1/[F(3.75)/F(50)] = 1.16–1.29 vs STPSF ap_corr 1.16–1.30, agreement 1–3 %: the aperture correction looks unlikely
to be the +3–8 % red residual. Large-aperture mags scatter ±0.05 mag per detection (sky, neighbours; NGC 2506 is a cluster).

### Curve of growth: result (job 40898, merged)
`analysis/absflux/cog/standards_cog{.csv,_summary.csv,.png}`. 910 of 2767 detections kept: 203 dropped for > 3 filled core pixels,
1852 for a sky-level error ≥ 1 % of the 50 px flux (the strict cut; the fainter standards / shorter exposures), none at the edge.
cog = F(3.75)/F(50) × STPSF ap_corr (> 1: ap_corr over-corrects to 50 px, Roman reads that much bright):

| filter | n | ap_corr | measured 1/[F(3.75)/F(50)] | cog | × flat ÷ BOL/v8 | … ÷ cog | … ÷ ice ÷ cog |
|---|---|---|---|---|---|---|---|
| F062 | 79 | 1.137 | 1.132 | 1.005 | 0.951 | 0.946 | 0.946 |
| F087 | 107 | 1.162 | 1.153 | 1.008 | 0.994 | 0.987 | 0.974 |
| F106 | 159 | 1.183 | 1.170 | 1.012 | 1.012 | 1.001 | 1.001 |
| F129 | 189 | 1.205 | 1.187 | 1.015 | 1.070 | 1.054 | 1.021 |
| F146 | 132 | 1.209 | 1.188 | 1.017 | 1.029 | 1.012 | 1.011 |
| F158 | 145 | 1.230 | 1.203 | 1.022 | 1.051 | 1.028 | 1.030 |
| F184 | 62 | 1.282 | 1.263 | 1.015 | 1.032 | 1.017 | 1.042 |
| F213 | 37 | 1.295 | 1.319 | 0.982 | 1.076 | 1.096 | 1.121 |
| mean / filter rms | | | | | 1.027 / 4.0 % | 1.018 / 4.4 % | 1.018 / 5.1 % |
- STPSF's ap_corr is right to 0.5–2.2 % out to 50 px (F213: 1.8 % too small). Taking it out lowers the mean residual by ~1 % (1.027 → 1.018),
  but doesn't flatten the filter dependence: F062 still −5 %, F129 +5 %, F213 +10 %.
- Light beyond 50 px isn't counted; if it is a few %, cog moves toward 1 (and the residual back up).
- Own 3.75 px × ap_corr vs roman-phot mag_aper: −0.6 … −2.7 mmag (sanity check of the measurement).
- So: COG is a ~1–2 % term, not the explanation. What's left is filter-dependent at ±5 %: most likely the BOL CBE per band (and how its
  band average compares to v8's in-band mean: 1–6 %), or a colour term in the standards' models. Ice (v3) doesn't help either.

### Focal-plane view of each step (2026-11-04)
`notes/work_absflux/plot_fp_steps.py ICE_CSV BOL_SUMMARY COG_SUMMARY OUT` → `analysis/absflux/flatcorr/standards_fp_steps.png`
(rows = filters, columns = as delivered | × flat median | ÷ BOL/v8 | ÷ ice v3 | ÷ cog; per-SCA median Roman/CALSPEC − 1 in %).
Per-SCA rms: 7.3–8.4 % → 2.3–4.3 % after the flat step, then unchanged by the grey steps (ice adds ≤ 0.3 %).
Structure left after all steps:
- SCA 18 (bottom left) low in every filter: −12 % F062, −6…−8 % F087/F106, −2…−6 % redder (its flat level is the most colour-dependent, 1.03–1.13).
- F184/F213: the central SCAs read high (+9…+20 %) and the outer ones near 0…+5 %: a centre-to-edge gradient of ~10 %, much weaker in
  F106–F158 (≈ 3–5 %), absent in F062/F087. F146 = F158 flat and F213 = F184 flat copies: the red pattern could be flat shape, or a
  field-dependent ap_corr (STPSF ap_corr is evaluated at one position), or a pixel-area term if the flats hold one. To check: CRDS area maps
  per SCA, and the flats' large-scale shape vs the 1059 roman-lflat.

## Correction table for users (option 2, 2026-11-04)
`notes/work_absflux/make_zp_table.py` → `analysis/absflux/zp_correction/wfi_zp_correction_2026-11-04.ecsv` (144 rows: filter × SCA).
Columns: flat_median, grey_emp (measured from the standards after the flat step), bol_over_v8, k_emp / dmag_emp (recommended),
k_bol / dmag_bol, n_det / n_standards, ratio_before / ratio_after_emp (that SCA's standards), flat_file / photom_file (pinned refs).
Use: flux × k, or mag + dmag (dmag = −2.5 log10 k). dmag_emp spans −0.15 … +0.26 mag (SCA 17 the largest). grey_emp: F062 1.069,
F087 1.093, F106 1.117, F129 1.157, F146 1.131, F158 1.145, F184 1.143, F213 1.109. Per-SCA rms of the standards after k_emp: 2.1–4.0 %.
Not matched against the standards' L2 meta.ref_file (user's call: not needed). No ice term.

## What the remaining per-SCA pattern is not (2026-11-04)
Job 41105, `notes/work_absflux/standards_flatshape.{py,sbatch}` → `analysis/absflux/flatshape/standards_flatshape{,_summary}.csv`
(residual = after × flat median ÷ BOL/v8 ÷ ice ÷ cog; per detection: CRDS flat in a 33 px box ÷ SCA median, CRDS AREA map there).
- **CRDS pixel-area maps are flat**: SCA medians 0.9990–0.9997, rms 0.01 % at the stars. They carry no distortion area signal (placeholders?),
  so the pipeline's PAM couldn't do anything either. Not the cause.
- **Local flat shape** at the stars: rms 0.8–1.0 %; corr with the residual −0.2…−0.3 in F106–F158 (slope ≈ −1: the flat's own shape there
  is also slightly spurious), ~0 in F062/F087/F184/F213. Worth ≤ 1 mmag. The standards all sit at the SCA centres (x, y ≈ 2044), so the
  within-SCA flat shape is barely sampled; the F184/F213 centre-to-edge pattern is between SCAs.
- **Per-SCA aperture correction**: STPSF ap_corr per SCA (F184 1.263–1.307, F213 1.274–1.319) and the measured cog to 30 px per SCA:
  correcting by the measured per-SCA cog leaves the per-SCA rms at 2.2 / 2.4 / 3.4 / 3.9 % (F106/F158/F184/F213; before 2.1 / 2.2 / 3.3 / 4.2).
- **Per-SCA flight QE** (QE2a vs DCL, the v8qe zeropoints): term 9–21 mmag rms, corr −0.24…+0.27 with the residual; removing it makes every
  filter worse (e.g. F158 24 → 29 mmag, F213 46 → 52).
So after the flat level, nothing tested explains the 2–4 % per-SCA residual or the red centre-to-edge pattern. The best remaining lead is the
F184/F213 flats themselves (one file for both; F213's flat-level slope vs the standards is 1.18, the highest): a real F213 flat, or a flat
level measured on sky in F213, would test it.
- 2026-11-04 (user): empirical path removed from the table. Columns now: filter, sca, flat_median, bol_over_v8, **k = flat_median / bol_over_v8**,
  **dmag = −2.5 log10 k**, n_det, n_standards, ratio_before, ratio_after, flat_file, photom_file. The header states the BOL grey's accuracy
  (Roman/CALSPEC after k: 0.95–1.08 by filter; per-SCA rms 2.2–4.3 %).
  Wording (user): not a "grey" term: BOL/v8 is a separate throughput ratio for each filter (1.03–1.12). "Grey" in the earlier sections of this
  note means "the overall level of a filter", not one factor shared by all filters.
- roman-phot implementation: plan for another session in `notes/zp_correction_roman_phot_plan_2026-11-04.md`; table copied to
  `calib/wfi_zp_correction_2026-11-04.ecsv` (repo).
