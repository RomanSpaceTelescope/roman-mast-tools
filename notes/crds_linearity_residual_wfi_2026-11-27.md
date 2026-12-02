# How well does the CRDS classical linearity correction work in WFI? (2026-11-27)

**Question.** After romancal applies the CRDS `linearity` reference (a 10-coefficient polynomial per pixel), is a uniformly
illuminated pixel's count rate constant along the ramp? Report the largest leftover fractional error per superpixel over the
whole focal plane, out to ~6×10⁴ DN (near full well).

**Answer.** Yes, to better than 1 %. The raw rate falls by **14–22 %** between 1.5×10⁴ and 5.5×10⁴ DN. After the correction
the largest residual anywhere along the ramp is **0.30–0.71 %** (median superpixel per SCA), with 95 % of superpixels
below **0.42–0.99 %**. What is left is a **±0.3 % ripple with a period of ≈ 17×10³ DN**, the same on every SCA
(most likely the 10-term polynomial ringing). SCA 5 is the worst (median 0.71 %, p95 0.99 %).

Follows [lolo_consecutive_diffs_2026-11-23.md](lolo_consecutive_diffs_2026-11-23.md) steps 5–5b, which covered SCA 1 only, to 1.3×10⁴ DN.

## Data

| set | exposure | rate | reads | charge reached | use |
|---|---|---|---|---|---|
| **PID 1011** (persistence program, RCS flats) | visit 001, obs 001, exp 1 (`r0101101001001001001_0001_wfiNN`) | 760–1080 DN/s | 29 single-frame reads, 3.16 s apart (92 s) | **6.0–6.7×10⁴ DN** | main result, near full well |
| PID 1027 pass 18 | visit 01027010180, obs 014, exp 1 (RCS LED 6) | 220–290 DN/s | 19 single-frame reads (57 s) | 1.3–1.7×10⁴ DN | low-charge check, finer sampling |

1011 is ideal: every visit is 12 RCS flat observations × 5 exposures of the same 30-read IM_DIAGNOSTIC ramp. Two SCA 1
ramps measured by hand first: obs 001 ends at 5.8×10⁴ DN raw (63.7k raw counts), obs 012 saturates in its last read.
Each SCA has its own reference: `roman_wfi_linearity_0055`–`0072` (CRDS context of `roman-l1-batch`).

## Method

```mermaid
flowchart TD
  A["L1 uncal ramp, one per SCA<br/>(roman-asdf)"] --> B["romancal via roman-l1-batch calibrate --save-diffs<br/>dq_init → saturation → refpix → dark_decay → wfi18_transient → linearity"]
  A --> R["raw differences R_i+1 − R_i / dt<br/>(no correction at all)"]
  B --> C["corrected consecutive differences r_i (DN/s)"]
  C --> D["32×32 superpixels of 128×128 px<br/>median over good pixels, per difference"]
  R --> D
  D --> E["ε_i = r_i / mean(r_3..r_end) − 1"]
  E --> F["map: max over i ≥ 3 of |ε_i|"]
  D --> G["raw curvature: 1 − r(Q=55k)/r(Q=15k)"]
```

- **Masks.** Excluded: the 4 px reference border; pixels flagged in the linearity reference's DQ; DO_NOT_USE in any difference.
  SATURATED is masked **per difference**, so a pixel counts until it saturates. A superpixel-difference with < 50 % good
  pixels is dropped. For the per-SCA median curves, a difference is shown only if ≥ 50 % of the SCA's superpixels have it.
- **Charge Q** = accumulated corrected median charge at mid-difference (`scripts/lolo34/diffs_pixels.accumulated`).
- **Differences 1–2 are excluded** from the metric. They carry the first-read effect (+0.2–0.35 %, see the LOLO note), which is not linearity.
- **What the metric cannot see.** ε is relative to the ramp's own mean rate. A constant gain-like scale error goes into the flat field
  and is invisible here. The metric measures **shape**, i.e. the curvature left in the ramp.
- **Noise floor.** One difference has ≈ 2.3–3×10³ DN per pixel (1011). The median of ~16k pixels has ≈ 0.02 % noise, so the max over
  26 differences is ≈ 0.05 %. The measured residuals are 6–10× above that, so they are real structure.

## Commands

```bash
cd ~/roman-mast-tools; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
# Inventory: astroquery MastMissions(mission='roman').query_criteria(program='1011', detector='WFI01')
#   -> visits 001..011: obs 001-012 WFI_FLAT (5 exp, 30 resultants, 92 s), obs 013 WFI_IM_DARK

# PID 1011: one task per SCA = download L1 + romancal --save-diffs + superpixel curves
#   SBATCH: --partition=mem-med --cpus-per-task=2 --mem=40G --time=02:00:00
sbatch --array=1    _runs/lin1011/run.sbatch     # test, job 63397: 8.2 min, 12.4 GB peak RSS
sbatch --array=2-18 _runs/lin1011/run.sbatch     # job 63410
# PID 1027: same wrapper (diffs reused if present); jobs 63370 (SCA 1), 63371 (2-18), 63411 (rerun with per-diff masking)
sbatch --array=1-18 _runs/lin1027/run.sbatch
#   each task ends with: python scripts/lin1027/superpix_resid.py UNCAL DIFFS CAL s3-nexus/<pid>/lin_resid/scaNN.npz 128

# Figures (login node, ~1 min each)
Q1=15000 Q2=55000 RAWMAX=25 python scripts/lin1027/plot_resid.py s3-nexus/01011/lin_resid notes/figures/lin1011 1 \
    "PID 1011 RCS flat, visit 001 obs 001 exp 1" s3-nexus/01027/lin_resid
Q1=3000 Q2=12000 RAWMAX=5 python scripts/lin1027/plot_resid.py s3-nexus/01027/lin_resid notes/figures/lin1027 1
```
Outputs: `s3-nexus/01011/l2_diffs/`, `s3-nexus/01011/lin_resid/sca??.npz` (rates, Q, ε per superpixel and difference),
`notes/figures/lin10{11,27}/lin_resid_summary.json`.

## Money plot 1: per-superpixel map of the max fractional residual (PID 1011, to ~6×10⁴ DN)

![fpa](figures/lin1011/lin_resid_fpa.png)

Left: raw rate drop between 1.5×10⁴ and 5.5×10⁴ DN (what the correction must remove). Right: largest |ε| over the whole
ramp after the correction. Labels = SCA median.

## Money plot 2: how the calibration removes the curvature (SCA 1, a typical superpixel)

![example](figures/lin1011/lin_resid_example_sca01.png)

(a) Raw ramp (red) bends away from a straight line by ~10 % by 85 s; the corrected ramp (blue) stays on it. (b) Rate per difference:
raw +15 % → −18 % around its mean over 0–6.3×10⁴ DN; corrected flat. (c) Zoom on the corrected residual: ±0.4 % ripple, the
same in all 1024 superpixels of the SCA (95 % band).

## Per SCA: residual vs charge, and distribution

![per sca](figures/lin1011/lin_resid_per_sca.png)

Grey thin lines in (a) = PID 1027 (220–290 DN/s), each normalised to its own mean. Below 1.2×10⁴ DN they follow the
1011 curves (minimum at ≈ 3×10³ DN, maximum at ≈ 8.5×10³ DN). That is 3–4× apart in rate, so the residual depends on charge, not on rate.

| SCA | lin ref | rate (DN/s) | Q end (DN) | raw drop 15k→55k (%) | max\|ε\| median (%) | p95 (%) | max (%) |
|---|---|---|---|---|---|---|---|
| 1 | 0072 | 761 | 64 773 | 17.2 | 0.39 | 0.48 | 0.66 |
| 2 | 0065 | 910 | 64 932 | 17.7 | 0.46 | 0.55 | 0.64 |
| 3 | 0066 | 892 | 61 953 | 17.9 | 0.38 | 0.54 | 0.70 |
| 4 | 0060 | 859 | 61 902 | 16.8 | 0.46 | 0.64 | 0.81 |
| **5** | 0055 | 884 | 63 579 | 19.4 | **0.71** | **0.99** | 1.21 |
| 6 | 0059 | 1005 | 62 288 | 16.2 | 0.57 | 0.67 | 0.78 |
| 7 | 0057 | 822 | 63 960 | 19.3 | 0.47 | 0.57 | 1.18 |
| 8 | 0058 | 944 | 64 842 | 19.9 | 0.34 | 0.43 | 15.2 ¹ |
| 9 | 0063 | 902 | 67 437 | 16.7 | 0.37 | 0.45 | 0.50 |
| 10 | 0061 | 870 | 64 688 | 19.1 | 0.40 | 0.50 | 0.64 |
| 11 | 0062 | 884 | 62 989 | 18.4 | 0.49 | 0.66 | 2.26 ¹ |
| 12 | 0064 | 906 | 61 548 | 17.3 | 0.61 | 0.72 | 0.81 |
| 13 | 0069 | 915 | 63 617 | 18.5 | 0.42 | 0.55 | 6.87 ¹ |
| 14 | 0071 | 887 | 64 216 | 18.2 | 0.40 | 0.53 | 0.72 |
| 15 | 0070 | 880 | 62 406 | 21.6 | 0.45 | 0.54 | 0.61 |
| 16 | 0056 | 982 | 62 357 | 19.5 | 0.39 | 0.47 | 0.55 |
| 17 | 0067 | 1084 | 60 184 | 13.7 | 0.30 | 0.42 | 0.54 |
| 18 | 0068 | 886 | 62 596 | 13.7 | 0.57 | 0.68 | 0.78 |

¹ A few edge/corner superpixels (bright spots in the map: SCA 8 right edge, SCA 13 top-right corner); not the bulk.

PID 1027 (to 1.3–1.7×10⁴ DN): raw drop 3→12k DN 3.1–4.8 %; corrected max|ε| median 0.34–0.58 %, p95 0.45–0.77 %
(`notes/figures/lin1027/`). Most of that is the low-Q dip at 3×10³ DN.

## Findings

- **The correction removes 97–98 % of the curvature.** Raw: 14–22 % rate loss over 1.5→5.5×10⁴ DN. Corrected: ≤ 0.7 % peak deviation
  (median superpixel) on every SCA, out to 6–6.7×10⁴ DN.
- **The residual is a ripple, not a trend.** ±0.2–0.4 %, minima at ≈ 3k, 16k, 34k, 50k DN and maxima at ≈ 8.5k, 26k, 42k, 60k DN, the same phase on all 18 SCAs
  and all superpixels (95 % band ≈ ±0.1 %). A smooth physical non-linearity would not oscillate. A high-order polynomial fit to noisy
  calibration ramps does, so this is most likely a property of how the references were fitted. The 1027 ramps show the same first cycle,
  so it is not specific to one exposure.
- **SCA 5 is the worst.** Its map has large patches at 0.8–1.2 %, and its ripple is bigger above 4×10⁴ DN (−0.45 % at 46k, +0.8 % at 62k).
  SCAs 12, 6 and 18 come next (0.57–0.61 %).
- **Above ~5.5×10⁴ DN the residual grows** on several SCAs (+0.3–0.6 % at 58–62k on SCAs 5, 6, 12). That is the last ~10 % before saturation.
- Consistent with the LOLO note: uniform light shows no roll-off. The −4…−7 % star-core loss at high Q there is brighter-fatter, not this.

## Caveats

- One exposure per SCA per program. Repeat exposures (1011 has 5 per obs × 12 obs × 11 visits) would confirm the ripple
  repeats and give an error bar per superpixel.
- The raw curve has no refpix correction (raw counts). Per-read offsets of a few DN are < 0.2 % of a 2.5k DN difference, and they make the red curve in
  panel (b) slightly jagged.
- Superpixel medians average over pixel-to-pixel coefficient errors. This measures the **systematic** residual, not per-pixel scatter.

## Possible follow-ups

- Same analysis on several 1011 exposures/visits → per-superpixel error bars, and whether SCA 5's patches are stable.
- Fit the ripple as a common ε(Q) table per SCA (or for the whole WFI) and test whether a residual correction gets everything below 0.1 %.
- Per-pixel version (not superpixel medians) to measure the coefficient scatter.

Scripts: [scripts/lin1027/superpix_resid.py](../scripts/lin1027/superpix_resid.py), [scripts/lin1027/plot_resid.py](../scripts/lin1027/plot_resid.py);
wrappers `_runs/lin1011/run.sbatch`, `_runs/lin1027/run.sbatch`.
