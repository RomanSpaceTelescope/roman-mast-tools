# LOLO pass 27: consecutive differences of the linearity-corrected ramp (2026-11-23)

Follows [lolo_panel_c_diagnosis_2026-11-23.md](lolo_panel_c_diagnosis_2026-11-23.md). There, cutting the ramp from
145 s to 70 s moved the pass 27 "CRNL" at LED 300 / 600 by −3.1 / −1.8 % per 4.4 dex. So the signal depends on
the ramp length or on accumulated charge, not only on count rate. A colleague's idea: measure it from
**consecutive differences** of the ramp instead of from the fitted slope. Each difference (R[i+1] − R[i]) / Δt is the
rate during one 9.5 s interval. You can then follow the rate of every pixel as charge builds up, at every lamp
level, without a ramp fitter in between.

This note covers **step 1**: produce those differences for pass 27, from romancal with the linearity correction
applied, saved just before the ramp fit.

## What was implemented

New option `roman-l1-batch calibrate --save-diffs` ([roman_l1_batch.py](../roman_l1_batch.py), `_save_diffs_before_rampfit`).

In romancal 1.2.0 the per-exposure order is
`dq_init → saturation → refpix → dark_decay → wfi18_transient → linearity → rampfit → dark_current → assign_wcs → photom → flatfield`.
The option wraps `RampFitStep.process` in this Python process. When the pipeline reaches the ramp fit, the wrapper writes the
differences of the ramp it receives and then runs the normal fit. One run gives both the usual L2 and the differences.

```mermaid
flowchart TD
  U["uncal ramp, 16 resultants<br/>(pass 27: 1 read each, 9.5 s apart)"] --> A[dq_init, saturation]
  A --> B[refpix, dark_decay, wfi18_transient]
  B --> L[linearity]
  L --> H{"wrapped RampFitStep"}
  H -->|"save first"| D["*_diffs.asdf<br/>diff = (R[i+1]-R[i]) / (t[i+1]-t[i])  DN/s<br/>dq = groupdq[i] OR groupdq[i+1]"]
  H -->|"then fit as usual"| R[ramp fit + jump detection]
  R --> K[dark_current] --> W[assign_wcs, photom, flatfield] --> C["*_cal.asdf (unchanged)"]
```

What is **in** the differences: reference-pixel, dark-decay, WFI18-transient and **classic linearity** correction.
What is **not** in them:
- **dark**: romancal 1.2.0 subtracts the dark from the fitted slope *after* the fit, so it isn't in the
  ramp. It is a constant rate, so it cancels in lamp-on − lamp-off.
- **flat**: it is applied to the L2 rate.
- **jump flags**: jumps are found inside the ramp fit, so `dq` only has DO_NOT_USE / SATURATED. Cosmic rays
  must be clipped downstream, e.g. as an outlier among the 15 differences of a pixel.

File content (`asdf`, lz4):

| key | shape / type | what it means |
|---|---|---|
| `diff` | (15, 4096, 4096) float32 | rate in each interval, DN/s (4096² includes the 4-px reference border) |
| `dq` | (15, 4096, 4096) uint8 | groupdq of both resultants, OR-ed (1 = DO_NOT_USE, 2 = SATURATED) |
| `pixeldq` | (4096, 4096) uint32 | pixel DQ from the ramp |
| `t_mid`, `t_diff` | (16,), (15,) | mean read time of each resultant; midpoint of each difference (s) |
| `read_pattern`, `frame_time` | | as in the L1 meta |
| `meta` | | file name, exposure type, start time, detector, filter, cal_step, units |

## Commands

```bash
cd ~/roman-mast-tools; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
# 180 F106 ramps of pass 27 visits 012–016 (lamp off, LED 60/600/300/1200, 2 exposures × 18 SCAs), same list as keep-8
cp _runs/l1_p27_keep8/files.txt _runs/l1_p27_diffs/files.txt
# _runs/l1_p27_diffs/l1_diffs.sbatch = the keep-8 wrapper with --save-diffs instead of --keep-resultants 8
#   SBATCH: --partition=mem-med --cpus-per-task=2 --mem=30G --time=02:00:00 --requeue
#   runs: roman-l1-batch calibrate $f --out-dir $tmp/out --save-diffs --info-json ...
#   -> s3-nexus/01024/l2_p27_diffs/<visit>_<exp>_f106/{*_cal,*_diffs,*_wcs,*_segm,*_cat,*_l1.json}
sbatch --array=0 _runs/l1_p27_diffs/l1_diffs.sbatch          # test, job 60458: 6.9 min, 7.0 GB peak RSS
sbatch --array=1-179%60 _runs/l1_p27_diffs/l1_diffs.sbatch   # job 60462
# check (mem-med, 2 CPU, 24 GB, 30 min): jobs 60460, 60461
sbatch _runs/l1_p27_diffs/check.sbatch DIFFS.asdf CAL.asdf notes/figures/lolo27_diffs/check_wfi01.png RC120_CAL.asdf
```

## Checks (SCA 1, lamp-off exposure 1, `r0102405027001012001_0001_wfi01`)

1. **The L2 is unchanged.** `_cal.asdf` from this run vs the earlier full-ramp romancal 1.2.0 run (`l2_p27_rc120`):
   max |Δ| = 0 in `data` and in `dumo`.
2. **The differences add up to the L2.** The mean of the 15 differences is the slope with uniform weights. The L2 has
   dark subtracted and flat divided out, so the comparison is mean(diff) vs (data + dumo) × flat + dark_slope
   (the same CRDS flat and dark as the run):

   | L2 rate bin (DN/s) | pixels | mean(diff) / L2 | mean(diff) / (L2 × flat + dark) |
   |---|---|---|---|
   | 0.5–2 | 656 472 | 0.925 | **0.9989** |
   | 2–20 | 179 793 | 0.929 | **1.0003** |
   | 20–200 | 13 678 | 0.922 | **0.9994** |
   | 200–2000 | 65 | 0.929 | **0.9984** |

   The raw 0.925 is fully explained by the flat and dark: with them put back, the agreement is 0.1 %.

![check](figures/lolo27_diffs/check_wfi01.png)

Left: mean(diff) / (L2 × flat + dark) per pixel; it converges to 1 at high rate. Right: summed rate of all clean pixels in a
rate bin, per difference, normalised to its ramp mean. First impressions (one lamp-off exposure, **not yet a result**):
- The faint bins jump by ±2–6 % from one difference to the next, together. That looks like a common offset per read
  (1/f / reference-pixel residual), which is a large signal at 1 DN/s. A per-difference, per-channel offset from
  source-free pixels will be needed before using faint pixels.
- The 20–200 DN/s star pixels rise by ≈ 3 % from the first to the last difference. This is the kind of
  charge-dependent trend the method is meant to measure. It has to be compared with lamp-on and with the
  bright bin before reading anything into it.

## Things to know

- 1.0 GB per SCA file (180 GB for the 180 ramps), 6.9 min and 7 GB per task.
- The wrapper only works in the process that runs the pipeline (it is a monkeypatch). If saving fails, it logs a warning,
  stores `diffs_error` in `*_l1.json`, and still makes the L2.
- `t_mid` = mean read number × frame_time (romancal's convention). For pass 27 each resultant is one read, so Δt = 9.49 s.

## Next steps

1. Done: job 60462 finished with 180 `_diffs.asdf` + 180 `_cal.asdf`, no failures; 219 GB in `l2_p27_diffs/`.
2. Analysis script: for each isolated star (positions from the `lolo27_full120` stamps / stars.csv), sum the 3-px aperture in every
   difference, for lamp-off and each lamp level. Subtract a per-difference sky offset (annulus or source-free pixels) and clip cosmic
   rays among the 15 differences. Then plot rate(t) / mean rate against accumulated charge, on vs off.
   CRNL predicts a rate offset between on and off that is constant in time; a charge effect predicts a slope in t
   that scales with the star's total signal (lamp + star).
3. Compare the LED 300 visit (the one with the dip) with 600 / 1200 difference by difference: does the dip appear from the first
   difference (a response change of the visit) or does it build up over the ramp (charge)?

---

## Step 2: star photometry in every difference (2026-11-23)

Script [scripts/lolo34/diffs_stars.py](../scripts/lolo34/diffs_stars.py) (`extract` per SCA, then `plot`).

```mermaid
flowchart TD
  L2["lamp-off exp 1 L2 (per SCA)"] --> S["isolated stars: brightest within 12 px,<br/>no neighbour peak > 5 %, clean 7x7 DQ"]
  S --> C["25x25 cutouts of the 15 differences,<br/>all 10 exposures (same pixel positions)"]
  C --> CR["cosmic rays: pixel > median + 5 sigma_MAD over the 15 diffs -> median"]
  CR --> A["A_i = 3 px aperture - npix x median(8-12 px annulus)<br/>(annulus removes lamp, dark, per-read offset)"]
  A --> M["saturated / DO_NOT_USE diff -> NaN (earlier diffs kept)"]
  M --> P["plots: D1 rate(t), D2 on/off vs F per time window,<br/>D3 bright-faint on/off per diff, D4 per SCA, D5 vs sky"]
```

**Trap found on the way:** the LED 1200 visit (016) has a different read pattern: every 2nd read, so 6.3 s
differences and 98 s in total, against every 3rd read, 9.5 s and 145 s, for the others. On/off is therefore compared
at the **same time in the ramp**: lamp-off is interpolated to each lamp-on difference time, not matched by difference number.

```bash
cd ~/roman-mast-tools; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; R=s3-nexus/01024
# extract: one task per SCA (task id = SCA), mem-med, 2 CPU, 24 GB, 1 h: job 60647 (~4 min/SCA)
sbatch --array=1-18 scripts/lolo34/diffs_stars.sbatch extract $R/lolo27_full120/lolo_files.csv $R/l2_p27_diffs $R/lolo27_diffs_stars
# plots D1-D3 + summary.json, same resources: job 60648
sbatch --dependency=afterok:60647 scripts/lolo34/diffs_stars.sbatch plot $R/lolo27_diffs_stars notes/figures/lolo27_diffs/stars
# D4 (per SCA) and D5 (star vs sky): short inline python on the 18 small npz files (see the session; ~10 s)
```
(Failed tries before that: 60643 `conda activate` fails under `set -e` in batch, the wrapper now calls the env's python;
60645 uint32 DQ mask overflow; 60646 OK but used one exposure's times for all, superseded.)

56 236 isolated stars on 18 SCAs (≈ 3100 per SCA); ≈ 10 cosmic-ray pixels clipped per star per exposure.

### Money plot: the star rate drifts within every exposure, the same way on all 18 SCAs

![D4](figures/lolo27_diffs/stars/D4_drift_per_sca.png)

Summed rate of stars with F = 100–1000 DN/s in each difference, divided by its ramp mean; grey = one SCA, black = median.

| exposure | peak-to-peak of the common curve | SCA-to-SCA rms around it | median correlation SCA vs median |
|---|---|---|---|
| off e1 / e2 | 0.53 / 0.97 % | 0.10 / 0.11 % | 0.83 / 0.94 |
| LED 60 e1 / e2 | 0.89 / 1.15 % | 0.11 % | 0.94 / 0.96 |
| LED 600 e1 / e2 | 1.20 / 1.15 % | 0.17 % | 0.94 / 0.92 |
| LED 300 e1 / e2 | 0.96 / 0.98 % | 0.14 % | 0.94 |
| LED 1200 e1 / e2 | 1.43 / 1.45 % | 0.30 % | 0.91 |

- **The measured star flux is not constant during an exposure.** It changes by 0.5–1.5 % over the ramp.
- **The change is common to the whole focal plane** (r ≈ 0.94). That points to the telescope / pointing / PSF,
  not to individual detectors.
- **Both exposures of a visit have the same shape, and each visit has its own:** off and LED 60 start high and settle in ≈ 40 s;
  LED 600 dips at 20 s, peaks at 80 s and falls; LED 300 dips at 30 s and rises to the end; LED 1200 peaks at 45 s.
- **The shape is the same for all star fluxes** (D1, 30 to 3000 DN/s), so it is multiplicative (aperture flux of a point
  source), not an additive sky error.
- **It is not the lamp** (confirmed by the RCS photodiodes below, which see the lamp flat to 0.01 %). The annulus sky (lamp + dark) changes by ≈ 1 % within an exposure as well, but that is a detector effect (next section), with a different shape
  (correlation with the star curve −0.4 … +0.7, mostly negative; [D5](figures/lolo27_diffs/stars/D5_star_vs_sky.png)).
  Lamp off also drifts.

This is the earlier "point-source response changes between visits" (panel c note) seen **inside** each exposure.
The response changes over tens of seconds, the change repeats within a visit, and it differs between visits. A
visit-averaged slope only sees its ramp-weighted mean. That is why the "CRNL" depended on ramp length (the keep-8 test):
cutting the ramp changes which part of the curve is averaged.

### On/off per difference (D2, D3)

![D3](figures/lolo27_diffs/stars/D3_bright_minus_faint_vs_time.png)

![D2](figures/lolo27_diffs/stars/D2_onoff_vs_flux_by_window.png)

- Bright (100–3000) minus faint (10–100) on/off, averaged over the ramp: **+0.42 (LED 60), +0.32 (600), +0.47 (300), +0.70 (1200) %**.
  All are positive (bright stars read relatively brighter with the lamp on) and change little with lamp level (60 vs 1200 = 20× the lamp).
- But **within the ramp it moves by ±0.5–1 %** (e.g. LED 600: +1.2 % at 35 s → −0.5 % at 110 s). That is the size of the
  drift above, because the on and off visits drift differently. The bright/faint split does not cancel it fully: in D1
  the 1000–3000 DN/s stars drift less than the 30–300 ones in lamp off and LED 60.
- D2: the shape vs F changes sign between time windows (LED 600: +0.85 % at 0–47 s, −0.62 % at 95–145 s for F ≈ 1700).
  So **a single CRNL number per visit is not well defined in these data**. It depends on which seconds of the ramp you use.

### What this means

1. Consecutive differences work as intended: 56 k stars give a 0.1–0.3 % measurement per 6–9 s difference.
2. They show that the main systematic in the pass 27 LOLO star measurement is a **time-dependent point-source response
   during each exposure**: common to all SCAs, repeatable within a visit, ≈ 1 %. It is larger than the CRNL signal being looked for.
3. The LED 300 dip and the LED 600 bright-end rise (panel c note) are the ramp-averages of these curves.

### Next steps

- Cause of the drift: compare with FAC guiding telemetry **per difference** (5 Hz `WFIF_FAC_*`, `roman_nea.query_fac`, binned on
  each difference's read times). The NEA per exposure was all the same, but a slow drift of the mean pointing or a change of jitter
  during the ramp would not show in an exposure-wide std. Also split the aperture into core (r ≤ 1 px) and wing (1–3 px):
  a PSF width change moves them in opposite directions, a throughput change moves both the same way.
- CRNL that is free of this: per difference, normalise each SCA's stars by the **common curve from the faint stars of all SCAs**
  (or fit flux = common(t) × f(F, lamp)). Then fit CRNL on what is left. Only a dependence on F × lamp level remains, and that is the CRNL.
- Pass 34 the same way (47 s ramps: is the drift there too, and on the same time scale?).

---

## Step 3: is the lamp drifting? RCS photodiodes over the pass 27 F106 exposures (2026-11-23)

**Correction to step 2:** the ≈ 1 % change of the detector's lamp level within an exposure is **not** the lamp.
The photodiodes see the lamp constant to 0.01 %. The detector change follows the accumulated charge in the pixel, so it is a linearity-correction residual.

```bash
cd ~/roman-mast-tools; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
D=notes/figures/lolo27_diffs/rcs_telem
# EDB, 1 Hz, 08:25-09:00 UTC (login node, one small query, ~20 s; 2102 rows)
roman-telem -m WFI_MCE_SRCS_PD1_V WFI_MCE_SRCS_PD2_V WFI_MCE_SRCS_PD1_I WFI_MCE_SRCS_PD2_I WFI_MCE_SRCS_PD1_GAIN \
  WFI_MCE_SRCS_PD2_GAIN WFI_MCE_SRCS_BANK2_LED_I WFI_MCE_SRCS_BANK2_LED_V WFI_MCE_SRCS_BANK2_LEDCTRL_V WFI_MCE_SRCS_BANK1_LED_I \
  -s 2026-10-03T08:25:00 -e 2026-10-03T09:00:00 --output $D/rcs_p27_f106.csv --plot-output $D/roman_telem_default.png
# PD binned on each difference interval vs detector sky and star flux (login node, ~10 s)
python scripts/lolo34/rcs_pd_vs_diffs.py $D/rcs_p27_f106.csv s3-nexus/01024/lolo27_full120/lolo_files.csv \
  s3-nexus/01024/lolo27_diffs_stars $D/pd_vs_diffs.png
# sky vs accumulated signal: short inline python on the star npz files (sky_vs_charge.png)
```

```mermaid
flowchart LR
  E["EDB: SRCS PD1/PD2 V, 1 Hz"] --> B["mean over each difference interval<br/>start + t_mid[i] .. t_mid[i+1]"]
  B --> C{"PD flat?"}
  N["detector annulus sky per difference<br/>(18 SCAs, step 2)"] --> C
  C -->|"PD 0.01 %, detector 1 %"| L["not the lamp"]
  N --> Q["sky vs accumulated DN = rate x t"] --> R["LED 300/600/1200 on one curve:<br/>linearity residual"]
```

### Photodiodes: the lamp is flat

![PD vs diffs](figures/lolo27_diffs/rcs_telem/pd_vs_diffs.png)

| exposure | PD1 (V) | PD1 − dark p2p over ramp | PD2 − dark p2p | detector sky p2p | star flux p2p |
|---|---|---|---|---|---|
| LED 60 e1/e2 | 0.124 | 0.011 / 0.010 % | 0.24 / 0.19 % | 1.19 / 1.14 % | 0.89 / 1.15 % |
| LED 600 e1/e2 | 0.223 | 0.014 / 0.012 % | 0.04 % | 1.00 / 1.11 % | 1.20 / 1.15 % |
| LED 300 e1/e2 | 0.168 | 0.019 % | 0.06 / 0.07 % | 1.37 / 1.42 % | 0.96 / 0.98 % |
| LED 1200 e1/e2 | 0.335 | 0.007 % | 0.03 / 0.01 % | 0.75 / 0.77 % | 1.43 / 1.45 % |

(dark = lamp-off PD1 0.1121 V, PD2 0.1164 V; p2p of the per-difference means of PD − dark.) The PD values are live, not held:
in LED 600 e1, 140 samples have 66 (PD1) and 99 (PD2) distinct values; rms 0.003 % / 0.008 %. The LED drive current (`BANK2_LED_I`)
is constant (256 counts). Correlations of PD1 with the detector sky or the star curve are random (−0.66 … +0.53, sign changes between
the two exposures of a visit). PD2 at LED 60 (0.2 %) is the noise of a small signal above the dark.

**The lamp light reaching the photodiodes is constant to ≈ 0.01 % within every exposure**, 100× less than the detector effect.

### The detector's lamp level follows accumulated charge: linearity residual

![sky vs charge](figures/lolo27_diffs/rcs_telem/sky_vs_charge.png)

Right panel: the detector rate per difference (annulus median, 18 SCAs) against the signal accumulated by then (mean rate × t).
**LED 300, 600 and 1200, which have different rates and exposure lengths, fall on one curve:** ≈ +1 % at 250 DN, −0.3 % at
2000–4000 DN, +0.2 % at 10⁴ DN. LED 60 (50–900 DN) roughly follows it. Lamp off (< 50 DN) is noise.
A constant illumination whose measured rate depends on the charge already in the pixel is a residual of the classic
**linearity correction** (or of the ramp corrections before it), at the ±1 % level in rate. Note: this is rate vs DN in the raw
(not flat-fielded) ramp. Pixel-to-pixel gain differences smear the DN axis by a few %, which doesn't matter on a log axis.

**Per SCA** ([sky_vs_charge_per_sca.png](figures/lolo27_diffs/rcs_telem/sky_vs_charge_per_sca.png), LED 300/600/1200
interpolated on 12 Q points from 300 to 1.1×10⁴ DN): the same shape on all 18 SCAs (correlation with the median 0.97–0.99,
rms around it 0.10 %), amplitude 0.7–1.7 % peak to peak (SCA 17 smallest). Common to all SCAs points to how the
linearity references were made, not to random per-pixel coefficient errors.

### What this changes in step 2

The star drift (D4) is probably the same thing. A star pixel holds star + lamp charge, so it moves along this curve
at its own speed. That speed differs per visit because the lamp level differs, which would explain why the curve shape
**repeats in both exposures of a visit but differs between visits**. It is common to all SCAs if the
linearity residual is similar on all of them (r ≈ 0.94 in D4 suggests so). So it is most likely **not** a telescope / pointing effect.
**Hypothesis, to test:** model every star pixel's rate per difference as true rate × (1 + ε(Q)), with ε(Q) from the
sky curve above (or fitted jointly), and check that it removes D4. If it does, the pass 27 "CRNL" and its dependence
on ramp length (keep-8 test) are mostly a linearity-correction residual, and the consecutive differences measure ε(Q) directly.

---

## Step 4: star pixels: do they follow the same rate error vs charge, ε(Q)? (2026-11-23)

Step 3 used lamp-only pixels (the 8–12 px annulus). Here the **star pixels themselves** are used: the 7×7 core of the 56 k
isolated stars, total rate (star + lamp + dark; no sky subtraction, because a classical non-linearity acts on the total
charge), per difference. Q = charge accumulated by the middle of each difference.

Script [scripts/lolo34/diffs_pixels.py](../scripts/lolo34/diffs_pixels.py).
Model: rate_i = r_p × (1 + ε(Q_i)), r_p free per pixel, ε piecewise constant in 28 log-Q bins (30 DN – 1e5 DN), solved by
alternating (r_p = mean of rate/(1+ε); ε = median of rate/r_p − 1 per bin). ε is defined up to a constant, so every curve is
shifted to match the lamp-only curve where they overlap. Pixel groups: peak, 4 side neighbours, 4 corners (brighter-fatter
moves charge from the peak to the neighbours, so it would push them in opposite directions; a classical non-linearity
moves all of them the same way).

```mermaid
flowchart LR
  P["7x7 cores, 56k stars, 10 exposures, 15 diffs<br/>CR clipped, saturated diffs masked"] --> Q["Q_i = d0 t0 + sum d_j dt_j + d_i dt_i/2"]
  Q --> F["fit rate = r_p (1 + eps(Q))<br/>per group: peak / side / corner,<br/>per lamp level, per peak rate"]
  F --> C["compare with lamp-only eps(Q) (step 3)"]
```

```bash
cd ~/roman-mast-tools; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; R=s3-nexus/01024
# mem-med, 2 CPU, 24 GB, 1 h; extract one task per SCA: job 60684; fit + plot: job 60685
sbatch --array=1-18 scripts/lolo34/diffs_pixels.sbatch extract $R/lolo27_full120/lolo_files.csv $R/l2_p27_diffs \
  $R/lolo27_diffs_stars $R/lolo27_diffs_pixels
sbatch --dependency=afterok:60684 scripts/lolo34/diffs_pixels.sbatch plot $R/lolo27_diffs_pixels $R/lolo27_diffs_stars \
  notes/figures/lolo27_diffs/pixels
```

**Money plot** (panel a alone, bins below 100 DN left out; `python scripts/lolo34/diffs_pixels_money.py
notes/figures/lolo27_diffs/pixels/eps_summary.json notes/figures/lolo27_diffs/pixels/P1a_money.png`, login node, 2 s):

![money](figures/lolo27_diffs/pixels/P1a_money.png)

All three panels:

![eps vs Q](figures/lolo27_diffs/pixels/P1_eps_vs_Q.png)

ε(Q) in % (from `eps_summary.json`; the constant is arbitrary, the shape is what counts):

| Q (DN) | 154 | 487 | 1155 | 2738 | 6494 | 11548 | 20535 | 27384 | 36517 | 48697 | 64938 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| lamp-only pixels | +0.73 | +0.21 | −0.41 | −0.88 | −0.34 | −0.58 | – | – | – | – | – |
| star peak, all | +0.74 | +0.52 | +0.15 | −0.32 | +0.08 | −0.06 | −1.13 | −1.95 | **−3.78** | **−6.38** | **−9.89** |
| star side, all | +0.57 | +0.35 | −0.11 | −0.54 | −0.02 | +0.12 | +0.16 | −0.60 | −2.66 | −5.23 | −8.41 |
| star corner, all | +0.58 | +0.32 | −0.20 | −0.63 | −0.14 | −0.01 | +0.40 | +0.02 | −1.64 | −3.81 | – |
| peak, lamp off | −0.45 | +0.01 | +0.16 | +0.30 | +1.00 | +0.77 | −0.45 | −1.48 | −3.51 | −6.56 | −10.55 |
| peak, LED 1200 | – | – | −0.03 | −0.72 | −0.41 | −0.45 | −1.50 | −2.25 | −4.01 | −6.21 | – |

### Results

1. **From ≈ 200 to 1.5×10⁴ DN, star pixels follow the lamp-only curve** within ≈ 0.3 %: same shape (high at low Q, a minimum
   near 3000 DN, back up near 10⁴ DN), for peak, side and corner pixels and for every lamp-on level (b). That supports
   step 3: a ±1 % rate error that depends on charge, i.e. a classical non-linearity residual, seen by stars and lamp alike.
2. **New: above ≈ 1.5–2×10⁴ DN the rate falls steeply:** −2 % at 2.7×10⁴, −4 % at 3.7×10⁴, −6 % at 4.9×10⁴, −10 % at 6.5×10⁴ DN.
   This was out of reach for the lamp-only pixels (≤ 1.2×10⁴ DN). It is the **same at every lamp level, lamp off included** (b),
   and for stars of different rate (c, 200–2000 DN/s). So it depends on charge, not rate: the linearity correction
   **under-corrects as pixels approach full well**, well before the saturation flag stops the ramp.
3. **Peak pixels fall faster than their neighbours at the same Q** (at 3.65×10⁴ DN: peak −3.8 %, side −2.7 %, corner −1.6 %).
   That ordering is what brighter-fatter adds on top (charge leaving the peak). The side/corner curves are also built from
   brighter stars, so the split isn't clean yet.
4. **Not consistent with a pure ε(Q):** lamp-off peak pixels below 5000 DN go the other way (−0.5 % → +1 %) from the lamp-on ones
   (+0.7 % → −0.9 %). At the same Q, a lamp-off pixel has a much lower rate. That is either a rate-dependent term
   (the CRNL we are after) or a bias of the median estimator for low-count pixels. Unresolved.
5. Artefacts: the lowest-Q bin of each curve (−4 … −30 %) holds only first differences of the faintest pixels of the group,
   where the median of a noisy ratio is biased low. Ignore it.

### What it means for the LOLO star measurement

A star's peak pixel at 300 DN/s reaches 4.4×10⁴ DN by the end of a 145 s ramp, so its last differences read ≈ 5 % low and its
fitted slope is low. The lamp adds charge to every pixel, so with the lamp on a star's core reaches the roll-off sooner.
Bright stars then lose flux with the lamp on, by an amount that depends on lamp level × ramp length. In a power-law fit that
looks like CRNL, and it changes with the ramp length (keep-8 test) and between passes (pass 34 has 47 s ramps). The sign
and size still need a forward model (apply ε(Q) to every pixel of a star, ramp by ramp, and compare with the measured
on/off ratio) before any of the pass 27 "CRNL" can be attributed to it.

### Next steps

- Forward model: simulate each star's ramp with the measured ε(Q), refit with romancal's ramp fitter (or a uniform slope),
  and predict the on/off ratio vs F per lamp level. Compare with panel (c) of the panel-c note and the keep-8 numbers.
- Check where the CRDS saturation threshold sits (per SCA, in DN) relative to the roll-off, and the range of DN the
  linearity reference was fitted over.
- Per SCA: does the roll-off have the same shape everywhere (as the low-Q curve does, r ≥ 0.97)?
- Settle point 4: refit with a mean (not a median) estimator, or use only pixels with > 50 DN per difference.

---

## Check: was the linearity correction really applied to the saved differences? (2026-11-23)

**Yes.** Two independent checks:

1. **Metadata at save time:** all 180 `_diffs.asdf` files record `linearity: COMPLETE` (also dq_init, saturation, refpix,
   dark_decay; ramp_fit, dark, flat not yet run). The L2 run used CRDS `roman_0078.pmap`, linearity reference
   `roman_wfi_linearity_0072.asdf` (10 polynomial coefficients per pixel) for SCA 1.
2. **Numbers:** one ramp (SCA 1, LED 600 exp 1, `r0102405027001013001_0001_wfi01`). Raw uncal differences vs the saved ones,
   and the CRDS linearity polynomial applied **by hand** (Σ c_k raw^k) to the raw ramp. Pixels clean in all diffs, grouped by
   their raw total signal.

```bash
cd ~/roman-mast-tools; source ~/env.sh; B=r0102405027001013001_0001_wfi01_f106; E=s3-nexus/01024/l2_p27_diffs/0102405027001013001_0001_f106
# mem-med, 2 CPU, 30 GB, 30 min: job 60736 (~3 min)
sbatch _runs/l1_p27_diffs/lincheck.sbatch s3-nexus/01024/l1/${B}_uncal.asdf $E/${B}_diffs.asdf $E/${B}_cal.asdf \
  notes/figures/lolo27_diffs/lincheck_led600_wfi01.png       # scripts/lolo34/check_linearity_applied.py
```

![lincheck](figures/lolo27_diffs/lincheck_led600_wfi01.png)

| raw total signal (DN) | pixels | first / last diff, **raw** | first / last, **saved** | first / last, linearity **by hand** | saved / by hand |
|---|---|---|---|---|---|
| 1.5–3×10⁴ | 2 440 | 1.151 | 1.038 | 1.048 | 1.006 (rms 0.5 % over diffs) |
| 3–5×10⁴ | 721 | **1.357** | **1.127** | **1.127** | 1.006 (rms 0.3 %) |
| 5×10³–1.5×10⁴ | 15 014 | 1.008 | 0.989 | 1.006 | 1.004 |
| 2–5×10³ | 20 000 | 0.953 | 0.992 | 0.986 | 0.990 |

- In the raw ramp the brightest pixels lose **26 %** of their rate from the first to the last difference (classic non-linearity).
  In the saved differences that is down to 11 %, and the CRDS polynomial applied by hand gives **the same** 11 % (1.127 vs 1.127).
  So the correction is applied, and it is the CRDS one.
- **The high-Q roll-off of step 4 is therefore in the linearity reference itself:** applying `roman_wfi_linearity_0072`
  to the raw ramp leaves an ≈ 11 % rate drop over a 3–5×10⁴ DN ramp. Either the polynomial under-corrects near full well,
  or something else (brighter-fatter in star cores; these bright pixels are star pixels) adds to it.
- The saved and by-hand differences agree to ≈ 0.5 % (scale) with 0.3–0.5 % scatter for bright pixels. The by-hand version has no
  refpix / dark_decay correction, which is why the faint groups differ more (1–2.5 % early in the ramp, additive per read).
- The jagged pattern common to all curves (dip at 93 s, spike at 55 s) is in the raw data too: a per-read feature, not the correction.

---

## Step 5: the same formalism on PID 1027 RCS flats (2026-11-23)

Idea: if the rate error vs charge is a **classical** non-linearity residual, it must also be in uniform flats. A flat has no
stars, no PSF, so no brighter-fatter at PSF scale, and no lamp-on − lamp-off.

Data: PID 1027 pass 18 (visit 01027010180), SCA 1, obs 003 / 008 / 014 (RCS bank 1, counts 400; LED 1 / 3 / 6), exposures 1 and 2,
already on disk from the gain note (`s3-nexus/01027/l1/`, file names say `dark` but `exposure_type` = WFI_FLAT). Each ramp
= 19 single-frame resultants 3.16 s apart (18 differences, ≈ 57 s), 181 / 212 / 222 DN/s, Q at the end 1.06–1.30×10⁴ DN.

```bash
cd ~/roman-mast-tools; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
ls $PWD/s3-nexus/01027/l1/r01027010180010{03,08,14}001_000?_wfi01_*_uncal.asdf > _runs/l1_1027_diffs/files.txt   # 6 ramps
# roman-l1-batch calibrate --save-diffs per ramp; mem-med, 2 CPU, 40 GB, 2 h; job 60763 (5–6 min, 8.2 GB, 1.2 GB diffs each)
sbatch --array=0-5 _runs/l1_1027_diffs/l1_diffs.sbatch          # -> s3-nexus/01027/l2_diffs/<name>/
# eps(Q): 300k normal pixels per ramp (rate within 20 % of the median), >= 5000 points per bin; mem-med, 2 CPU, 30 GB
sbatch _runs/l1_1027_diffs/flat_eps.sbatch notes/figures/lolo27_diffs/flats1027/flat_eps_sca01.png \
  notes/figures/lolo27_diffs/pixels/eps_summary.json s3-nexus/01027/l2_diffs/*/*_diffs.asdf    # jobs 60769 → 60772
```
(60769: all pixels, junk bins from dead / hot pixels, the only ones reaching very low or high Q in a flat; 60770: normal pixels
only, but the alignment mixed fraction and %: a constant −58 % offset (also behind the −4 % in 60769); fixed in 60771; 60772 = title fix.)

![flats](figures/lolo27_diffs/flats1027/flat_eps_sca01.png)

| Q (DN) | 1540 | 2054 | 2738 | 3652 | 4870 | 6494 | 8660 | 11548 | 15399 |
|---|---|---|---|---|---|---|---|---|---|
| **PID 1027 flats, SCA 1** | −0.68 | −0.87 | **−0.89** | −0.82 | −0.57 | −0.30 | **−0.25** | −0.44 | −0.88 |
| pass 27 lamp-only, 18 SCAs | −0.66 | −0.85 | **−0.93** | −0.88 | −0.71 | −0.47 | **−0.34** | −0.41 | −0.58 |
| pass 27 star peak, 18 SCAs | −0.08 | −0.24 | −0.32 | −0.28 | −0.12 | +0.08 | +0.15 | −0.06 | −0.65 |

(% ; constant per curve arbitrary, flats aligned to the lamp-only curve.)

- **The flats show the same ε(Q):** from 1.5×10³ to 1.2×10⁴ DN they follow the pass 27 lamp-only curve to ≈ 0.1 %, with the minimum
  at ≈ 2.7×10³ DN and the bump at ≈ 8.7×10³ DN, then a turn down towards 1.5×10⁴ DN, where the star peak pixels start their roll-off.
- **Charge, not time:** a flat pixel at 200 DN/s reaches 2.7×10³ DN after ≈ 13 s; a pass 27 LED 300 pixel (30 DN/s) after ≈ 90 s.
  Same ε at the same Q, 7× apart in time and rate. A time effect (dark decay, settling) or a rate effect can't do that.
- **Same at every LED wavelength** (right panel: LED 1 / 3 / 6, both exposures) to ≈ 0.3 %. The 1/3/6 split (obs 014 ≈ +0.3 %
  above obs 003 at 6–9×10³ DN) is at the level of the alignment constant. The three rates are only 20 % apart, so the flats alone
  can't separate rate from charge; together with LOLO they do.
- The two lowest bins (866, 1155 DN = the first two differences of every flat pixel) jump by ±2–3 %: in a flat, one Q bin = one
  difference, so first-read effects land there in full. Ignore.
- **Not tested by these flats:** the roll-off above 2×10⁴ DN. They end at 1.3×10⁴ DN. Brighter or longer flats are needed
  (e.g. other 1027 obs, or 1051 RCS tuning flats).

**Conclusion so far:** the ±1 % wiggle in the rate per difference up to 1.5×10⁴ DN is a **classical non-linearity residual** of
the linearity-corrected ramp (`roman_wfi_linearity_0072` for SCA 1). It is the same in LOLO lamp pixels, LOLO star pixels and
RCS flats, at rates from 30 to 220 DN/s. Whether the high-Q roll-off is the same residual or brighter-fatter in star cores is
open until a flat reaches 3–6×10⁴ DN.

### Step 5b: model-free check: superpixel median per difference (2026-11-23)

Question: without any ε(Q) fit, does the plain median count rate per difference show the wiggle?
Per ramp, 225 superpixels of 256×256 px (15×15 grid, 4 px edge cut); in each, the median rate of the clean pixels
(no SATURATED / DO_NOT_USE in any difference) for each difference, divided by its mean over differences 3…18, minus 1.
Q = accumulated median charge at mid-difference (`diffs_pixels.accumulated`).

```bash
cd ~/roman-mast-tools; source ~/env.sh
# mem-med, 2 CPU, 30 GB, 1 h; job 60813 (60812 crashed: t_mid = resultant times, n_diff + 1)
sbatch _runs/l1_1027_diffs/flat_spx.sbatch notes/figures/lolo27_diffs/flats1027/flat_superpix_sca01.png \
  s3-nexus/01027/l2_diffs/*/*_diffs.asdf          # scripts/lolo34/flat_superpix.py
```

![superpix](figures/lolo27_diffs/flats1027/flat_superpix_sca01.png)

```mermaid
flowchart LR
  A[6 SCA 1 flat ramps, 18 diffs each] --> B[225 superpixels 256x256]
  B --> C[median rate per diff]
  C --> D[÷ mean of diffs 3..18]
  D --> E[plot vs Q and vs time]
```

- **Yes, the plain median shows it.** Dip −0.4 % at Q ≈ 2.5–3.5×10³ DN, bump +0.25–0.30 % at 7–9×10³ DN, falling to −0.1…−0.2 % by
  1.3×10⁴ DN. Peak to peak ≈ 0.7 %, same as the fitted ε(Q) (−0.89 → −0.25 = 0.64 %). This shape is in the data and not produced by the fit.
- Superpixel-to-superpixel scatter is 0.04–0.09 % per difference: the wiggle is the same over the whole SCA, not a few regions.
- vs Q the 3 LED rates (181 / 212 / 222 DN/s) line up; vs time the 212/222 ramps reach the dip and the bump ~1 difference
  earlier than the 181 ones. Small lever (20 % in rate), but it is in the direction expected if charge, not time, drives the effect.
- The first difference is +0.2…+0.35 % high (first-read effect, as before).

---

## Step 6: is the star-peak roll-off brighter-fatter or a linearity residual? Flux conservation (2026-11-23)

Two explanations for the peak pixels' rate drop above 2×10⁴ DN (step 4), and how to tell them apart:

```mermaid
flowchart TD
  A[peak-pixel rate drops at high Q] --> B{does the 7x7 total drop?}
  B -- yes --> C[charge is lost: linearity reference under-corrects near full well]
  B -- no, neighbours gain what the peak loses --> D[charge is moved: brighter-fatter]
```

Method (`scripts/lolo34/bfe_conservation.py`): step 4 star stamps (`s3-nexus/01024/lolo27_diffs_pixels/pix_??.npz`, 7×7 × 15 differences,
1830 stars/SCA, 18 SCAs), lamp counts 0 and 60 only (lamp-off + faintest lamp, 224 757 star-exposures). Per difference:
background = median of the 24 border pixels, subtracted; components = peak, 4 sides, 4 corners, 5×5−3×3 ring, 3×3 sum, 7×7 sum;
each normalised to its own mean over differences 3…15; binned by the **peak pixel's** accumulated Q.

```bash
cd ~/roman-mast-tools; source ~/env.sh
# login node, 19 s (18 npz files, already extracted)
python scripts/lolo34/bfe_conservation.py notes/figures/lolo27_diffs/bfe/bfe_conservation_off.png \
  s3-nexus/01024/lolo27_diffs_pixels 0,60
```

![bfe](figures/lolo27_diffs/bfe/bfe_conservation_off.png)

| peak Q (DN) | 8.7×10³ | 1.5×10⁴ | 2.7×10⁴ | 3.7×10⁴ | 4.9×10⁴ | 6.5×10⁴ |
|---|---|---|---|---|---|---|
| peak pixel | +0.65 | +0.09 | −0.23 | −1.42 | −3.43 | **−6.59** |
| 4 sides | −0.17 | −0.05 | +0.14 | +0.38 | +1.05 | **+2.32** |
| 4 corners | −0.42 | −0.35 | +0.19 | +0.78 | +1.95 | **+3.52** |
| ring 5×5−3×3 | −0.28 | −0.31 | +0.09 | +0.62 | +1.31 | +2.13 |
| 3×3 box | +0.05 | −0.04 | +0.06 | −0.09 | −0.18 | −0.32 |
| **7×7 box** | +0.02 | −0.07 | +0.07 | +0.02 | +0.03 | **+0.02** |
| star-diffs in bin | 97 990 | 70 041 | 42 622 | 28 715 | 15 307 | 2 053 |

(% ; errors on the medians ≤ 0.1 % except the last bin.)

- **Charge is conserved:** the 7×7 total is constant to ±0.07 % while the peak loses 6.6 %. If the linearity reference lost
  the charge, the 7×7 total would drop by (peak share of the 7×7 flux) × 6.6 % ≈ 1 %. It doesn't.
  **The high-Q roll-off is brighter-fatter**: as the peak fills, new charge is pushed into the sides, corners and even the 5×5 ring.
- It is a charge effect, not image motion: below 2×10⁴ DN the peak and its neighbours are flat to ≈ 0.5 %. A pointing drift would
  move flux at every brightness.
- The 3×3 box loses −0.3 % at 6.5×10⁴: some charge goes beyond the 3×3, consistent with the ring gaining +2 %.
- This also explains the linearity check: the bright pixels that kept an 11 % drop after the CRDS polynomial were star cores.
  A flat-field linearity reference can't remove brighter-fatter.
- **For photometry:** apertures of 3×3 or larger lose ≤ 0.3 %, and r ≥ 3 px apertures lose nothing. A PSF fit with a fixed
  (faint-star) PSF sees a core that is too wide for the brightest stars (peak 4×10⁴–6.5×10⁴ DN by the end of the ramp).
  Ramp fitting also changes: the peak's slope decreases along the ramp, so it is not a linear ramp.
- The 1051 bright flats (step 7, running) will check independently that uniform illumination has no roll-off to ≈ 4×10⁴ DN.

---

## Step 7: bright RCS flats, PID 1051 (counts 5284, ≈ 2.8×10³ DN/s), SCA 1: no roll-off to 3.3×10⁴ DN (2026-11-23)

Independent check of step 6 with **uniform** light: no gradient, so no brighter-fatter. Data: PID 1051 visit 01051010010010,
obs 005/007/009/011/013/017/019/023 exposure 1 (IM_DIAGNOSTIC, 5 resultants, 12.6 s, LED 1–6, banks 1/2). Obs 003/015/021/025 have no
SCA 1 L1 on MAST ("1 not on MAST"). The saved diffs have 3 usable differences per ramp, at Q ≈ 1.3, 2.2, 3.1×10⁴ DN (mid-difference).

```bash
cd ~/roman-mast-tools; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
# download (roman-asdf --visit-id 0105101001001<obs>001 --exposure 1 --detector 1 --kinds uncal --product-type any --enumerate-products)
# + roman-l1-batch calibrate --save-diffs; mem-med, 2 CPU, 30 GB, 1 h; job 60817 (8 ok, 4 not on MAST)
sbatch --array=0-11 _runs/l1_1051_diffs/get_and_diff.sbatch      # -> s3-nexus/01051/l2_diffs/<name>/
# superpixel medians, normalised to differences 2..end (NORM=1); mem-med, 2 CPU, 30 GB; job 60829
NORM=1 YLIM=-8,4 sbatch --export=ALL _runs/l1_1027_diffs/flat_spx.sbatch \
  notes/figures/lolo27_diffs/flats1051/flat_superpix_1051_sca01.png s3-nexus/01051/l2_diffs/*/*_diffs.asdf
```

![1051](figures/lolo27_diffs/flats1051/flat_superpix_1051_sca01.png)

| ramp | rate (DN/s) | Q (DN) | rate change (%) | superpixel σ (%) |
|---|---|---|---|---|
| 8 ramps | 2560–2970 | 1.3 / 2.2 / 3.1×10⁴ | −0.03 / +0.02…+0.09 / −0.09…+0.04 | 0.02–0.03 |

- **Flat to ±0.1 % from 1.3×10⁴ to 3.3×10⁴ DN.** Over the same Q range, the star-peak pixels lose ≈ 1.5 %
  (step 6: +0.09 → −1.42 % from 1.5×10⁴ to 3.7×10⁴). With uniform light, the linearity-corrected rate does not roll off,
  so the star-peak roll-off is **brighter-fatter**, as the flux-conservation test showed.
- Caveat: these flats stop at 3.3×10⁴ DN, so the 4.9–6.5×10⁴ DN range is tested only by flux conservation (step 6).
- At ~3000 DN/s, a 3.2 s difference holds ≈ 9×10³ DN, so the ±0.3 % wiggle below 1.2×10⁴ DN (step 5) falls inside the first difference
  here and can't be seen.

### Conclusion of steps 5–7

```mermaid
flowchart LR
  A["±0.5 % wiggle, Q < 1.5e4 DN"] -->|"in flats 1027, lamp pixels, star pixels; charge not time"| B[classical linearity residual of roman_wfi_linearity_0072]
  C["star peak −4…−7 % at 3.7–6.5e4 DN"] -->|"7x7 total conserved ±0.07 %; uniform 1051 flats flat to 3.3e4"| D[brighter-fatter]
```
