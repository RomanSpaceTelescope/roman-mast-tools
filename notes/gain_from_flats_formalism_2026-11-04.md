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
