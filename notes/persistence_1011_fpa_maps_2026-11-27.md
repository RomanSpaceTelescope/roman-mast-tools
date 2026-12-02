# PID 1011 persistence: focal-plane summary maps of the excess at 10 min (2026-11-27)

**Input**: tpal's per-SCA power-law fits
`/mnt/smdc-rom-com-ops/rrn-ops/tpal/01011/fitted_fits_files_readpairs_exp1-1_plus_L2_linear/WFI{NN}/fit{A,B}_wfiNN.fits`
(visit r0101101001001013001, made by `CAR143_fit_superpixel_powerlaw_readpairs.py`).
Each SCA holds A and B of the model excess(t) = A·t^-B (DN/s, t in s after illumination), fitted to box medians
on 64×64 px boxes. The samples run from 13 s (read pairs of exposure 1) to 1862 s (L2 of exposures 2–10), so
t = 600 s is **inside** the sampled range (interpolation, not extrapolation).

## What was done

```mermaid
flowchart LR
  F[fitA/fitB per SCA<br>4088² float64, 64 px boxes] --> U[undo fit-script flip<br>rows 3,6,..,18: x; others: y]
  U --> S[sample one value per box<br>64×64 grid]
  S --> M[mask A≤0, B≤0, B>5, NaN]
  M --> P["P = A·600^-B  (DN/s)"]
  M --> Q["Q = ∫ from 600 to 739 s of A t^-B dt  (DN)"]
  M --> T["t(0.01) = (A/0.01)^(1/B)  (s)"]
  P & Q & T & M --> FPA[WFI focal-plane layout<br>roman_phot._WFI_SCA_LAYOUT] --> PNG[maps + per-SCA stats]
```

Script: `scripts/pers1011/persistence_fpa.py` (options `--t 600 --texp 139 --thresh 0.01`). Command:

```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
sbatch --partition=cpu-lg --cpus-per-task=2 --mem=16G --time=00:30:00 --job-name=pers1011 \
  --wrap "cd $PWD && python scripts/pers1011/persistence_fpa.py \
    /mnt/smdc-rom-com-ops/rrn-ops/tpal/01011/fitted_fits_files_readpairs_exp1-1_plus_L2_linear \
    /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01011/persistence_fpa"      # job 63300, < 1 min
```

Outputs: `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01011/persistence_fpa/` (copied to `notes/figures/pers1011/`).

## Proposed summary maps

| map | quantity | why it is useful |
|---|---|---|
| `fpa_excess_rate_t600.png` | P(600 s) = A·600^-B [DN/s] | the direct "excess after 10 min" number, compare to sky (~0.1–1 DN/s) |
| `fpa_excess_charge_t600_texp139.png` | DN collected by a 139 s exposure starting at 600 s | what a following science exposure actually accumulates |
| `fpa_time_to_0.01.png` | time until excess < 0.01 DN/s | how long to wait; sets a scheduling rule |
| `fpa_decay_index_B.png` | B | where the decay is slow (persistence lingers) |
| `per_sca_excess_t600.png` | per-SCA median/16–84 %/99 % of P(600), median decay curves | one-glance ranking of SCAs |

Money plot: `fpa_persistence_summary_t600.png` (all four maps).

![summary](figures/pers1011/fpa_persistence_summary_t600.png)
![per SCA](figures/pers1011/per_sca_excess_t600.png)

## Results (excess rate at 600 s)

- Typical box: 0.02–0.04 DN/s; median over SCAs ≈ 0.028 DN/s. In a 139 s exposure: 2–9 DN.
- Highest: SCA 4 (median 0.068, 84 % 0.13 DN/s, bright upper-right region), SCA 12 (0.055), SCA 18 (0.046),
  SCA 8 (blob, 99 % 0.16). Lowest: SCA 1 (0.016), SCA 7 (0.019).
- SCA 10 has a 99 % of 0.38 DN/s from small bright corner/edge patches.
- B ≈ 0.78–0.96 (median per SCA); SCA 17 decays fastest (0.96), SCA 15/18 slowest (~0.78).
- Getting below 0.01 DN/s takes ~10³–10⁴ s; the hot regions of SCA 4/8/10 need > 10⁴ s, which is extrapolated past the last sample (1862 s).
- Per-SCA numbers: `figures/pers1011/per_sca_stats_t600.json`.

## Caveats
- Orientation checked by eye against tpal's `fitA_FPA.png` (SCA 4, 8, 18 features match).
- Box medians: single hot pixels (the ones that matter most for science) are not in these maps; a pixel-level fit or a percentile-per-box map would be the next step.
- t = 0 is the time origin the fit used (READ_TIME_OFFSETS[1] = 9.8 s for the first read pair); compare with the real illumination end before quoting absolute times.
- The fits are unweighted, and neighbouring read differences share a read (see the FITS HISTORY).

## Electron units (follow-up, same day)

`scripts/pers1011/persistence_fpa_electrons.py` multiplies P(600 s) by the CRDS gain (e/DN).
`roman_flat.gain_map` gets the best gain reference for each SCA (`roman_wfi_gain_0037`–`0054`), with the
lookup date set to the exposure-1 start, 2026-09-20T12:43. Each box uses the median gain over its own
64×64 pixels; both maps are in raw detector orientation. The SCA labels of the bottom row (3, 6, 9, 12,
15, 18) go under their tiles, because the labels above them sat on the row above.

```bash
sbatch --partition=cpu-lg --cpus-per-task=2 --mem=16G --time=00:30:00 --job-name=pers1011e \
  --wrap "cd $PWD && python scripts/pers1011/persistence_fpa_electrons.py <FIT_DIR> /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01011/persistence_fpa"   # job 63318
```

![e/s](figures/pers1011/fpa_excess_rate_t600_electrons.png)

- Gains: 1.63 (SCA 17) – 2.10 (SCA 1) e/DN. Focal-plane median at 600 s: **0.052 e⁻/pix/s**.
- Per-SCA medians: 0.033 (SCA 1) to 0.126 (SCA 4) e⁻/pix/s; SCA 12 0.099, SCA 18 0.075.
- 99th-percentile box: SCA 10 0.76, SCA 4 0.33, SCAs 7/8 0.27 e⁻/pix/s.
- Numbers: `figures/pers1011/per_sca_stats_t600_electrons.json`.

### Companion: decay curves in e⁻/pix/s

The same script also writes `decay_curves_electrons.png` (job 63322). At each time t it takes the median
over boxes of A·g·t^-B (g = box gain), instead of plugging in one median A and one median B.
Left panel: one curve per SCA. Right panel: the whole focal plane, with median, 16–84 % and 1–99 % bands.
The 600 s point (0.052 e⁻/pix/s) is marked. Grey = sampled times, so the curve beyond 1862 s is extrapolated.

![decay](figures/pers1011/decay_curves_electrons.png)

- Focal plane: ~1.7 e⁻/pix/s at 10 s → 0.052 at 600 s → ~0.005 at 10⁴ s (extrapolated).
- At 600 s, the 1–99 % range of boxes is ~0.02–0.25 e⁻/pix/s.
- SCA 4 sits highest at every time and SCA 1 lowest. SCA 12 starts like the others but decays more
  slowly, so it ends up second highest.

### Publication figure (jobs 63328, 63331, 63333)

`persistence_t600_mosaic_decay.{pdf,png}` (300 dpi), written by `combined_plot()` in the same script.
(a) is the e⁻/pix/s mosaic at 600 s, with a horizontal colorbar and plain tick labels. (b) is the
focal-plane decay (median, 16–84 % and 1–99 % bands, with the extrapolated part shaded). No titles,
serif fonts, ticks pointing in. The axes are placed explicitly, because the first try with
gridspec + equal aspect put the colorbar on top of panel (b).

![pub](figures/pers1011/persistence_t600_mosaic_decay.png)

## How overexposed was the stimulus? (2026-11-28)

**Question.** Can we tell how far past saturation the signal was just before t = 0?

**Not from the decay curves alone.** A·t^-B gives the amplitude of the persistence, not the charge that caused it.
To go backwards we would need a persistence-versus-fluence calibration (for example TVAC), and above full well
that curve flattens, so the inversion is poorly constrained. **The archive answers it directly**, though: obs 13
(the darks) is the end of visit r0101101001001, and obs 1–12 of the same visit are the stimulus.

```mermaid
flowchart LR
  F["obs 1–12: 60 RCS flats<br>WFI_FLAT, 29 reads, 92 s each<br>10:51–12:43 UTC"] --> G["≈ 18 s gap"] --> D["obs 13: 10 darks<br>12:43:33 onward<br>(the persistence data)"]
```

Measured from the L1 `uncal` ramps (no L2 on MAST for the flats). The script takes the median over the central
3000² px. The slope comes from reads 1–6 (raw counts; that underestimates the true rate by a few %). Q_lin =
slope × 88.5 s is the charge a linear, unbounded detector would have collected. Q_end is what was actually recorded.

```bash
sbatch --partition=cpu-lg --cpus-per-task=2 --mem=24G --time=01:00:00 --job-name=pers1011s \
  --wrap "cd $PWD && python scripts/pers1011/flat_stimulus.py 1,4,8,12"   # job 63700, 10.5 min
```

| SCA | obs | rate (DN/s) | Q_lin (DN) | Q_end (DN) | Q_lin / Q_end | pixels saturated |
|---|---|---|---|---|---|---|
| 1 | 1 | 747 | 66 k | 58.0 k | 1.14 | 10 % |
| 1 | 6 | 820 | 73 k | 58.4 k | 1.24 | 96 % |
| 1 | 12 | 871 | 77 k | 58.3 k | 1.32 | 99.9 % |
| 4 | 1 / 6 / 12 | 825 / 907 / 913 | 73 / 80 / 81 k | 56.1–56.3 k | 1.30 / 1.43 / 1.44 | > 99 % |
| 8 | 1 / 6 / 12 | 917 / 1008 / 982 | 81 / 89 / 87 k | 55.8–56.1 k | 1.45 / 1.60 / 1.56 | > 99.9 % |
| 12 | 1 / 6 / 12 | 874 / 962 / 908 | 77 / 85 / 80 k | 56.1–56.4 k | 1.37 / 1.52 / 1.43 | > 99.9 % |

- Every flat fills the well. The rate is ~10 % higher in obs 6 than in obs 1. **This is not a drift: the RCS was stepped on purpose (see the telemetry check below).** In the **last flat** before
  t = 0 the signal was **1.3–1.6× full well** (SCA 1 → SCA 8). That is mild overexposure, not a heavily
  saturated star.
- The well reaches ~56–58 k DN (raw, above the first read). It saturates after ~60–65 s, so the pixels sat
  saturated for the last ~25–30 s of each 92 s ramp.
- The stimulus is cumulative: 60 ramps in a row over 1 h 52 min, each one at or above full well.
  The traps had time to fill, so the obs-13 curves describe persistence after a long, repeated stimulus, not after one exposure.
- Over these 4 SCAs, the 600 s excess does not simply follow the overexposure. SCA 8 is the most overexposed
  (1.56) but has a mid-range median (0.058 e⁻/s), while SCA 4 (1.44) is the highest (0.126). The detector-to-detector
  trap density dominates.
- The time origin: the last flat ends at ≈ 12:43:15 and obs 13 starts at 12:43:33.5. An uncertainty of 10–20 s
  in t₀ changes P(600 s) by only ≈ B·Δt/t ≈ 2–3 %.

### Telemetry check of the RCS lamp (2026-11-28)

**Question from the user:** the lamp should not have brightened. Is that true?

**Answer:** the lamp did not drift. It is **flat to < 0.01 % inside each pair of observations**. The program
**stepped it on purpose**: two LEDs × three current levels, each level held for two observations (10 flats).

```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"      # login node, EDB queries only
roman-telem -m WFI_MCE_SRCS_PD1_V WFI_MCE_SRCS_PD2_V WFI_MCE_SRCS_BANK1_LED_I WFI_MCE_SRCS_BANK2_LED_I \
  WFI_MCE_SRCS_BANK1_LEDCTRL_V WFI_MCE_SRCS_BANK2_LEDCTRL_V WFI_MCE_SRCS_SPHERE_T_K \
  -s 2026-09-20T10:45:00 -e 2026-09-20T12:50:00 --output _runs/pers1011/rcs_1011_v001.csv --quiet
roman-telem -m WFI_MCE_SRCS_BANK{1,2}SEL_LED{1..6} -s 2026-09-20T10:45:00 -e 2026-09-20T12:50:00 \
  --output _runs/pers1011/rcs_1011_ledsel.csv --quiet
python scripts/pers1011/rcs_lamp_check.py _runs/pers1011/rcs_1011_v001.csv _runs/pers1011/flat_starts.json notes/figures/pers1011
```

Each flat's mean is taken from 5 s after its MAST start time to 2 s before its end (start + 92 s).

```mermaid
flowchart LR
  E[EDB 1 Hz: PD1, PD2, LED current, LED select] --> W[cut to each flat window<br>MAST start + 5 s … + 90 s] --> M[mean per flat] --> C[compare with the<br>L1 detector rates, job 63700]
```

| obs | LED on (bank 1) | band (nm) | LED current (DN) | PD1 (V) | PD2 (V) | PD1 / obs 1 |
|---|---|---|---|---|---|---|
| 1–2 | LED 6 | F184, 1670 | 3017 | 0.3871 | 0.3599 | 1.000 |
| 3–4 | LED 6 | | 3172 (+5.1 %) | 0.4014 | 0.3725 | 1.037 |
| 5–6 | LED 6 | | 3327 (+10.3 %) | 0.4157 | 0.3852 | 1.074 |
| 7–8 | LED 1 | F062, 624 | 1608 | 0.4083 | 0.3973 | 1.055 |
| 9–10 | LED 1 | | 1692 (+5.2 %) | 0.4242 | 0.4124 | 1.096 |
| 11–12 | LED 1 | | 1776 (+10.4 %) | 0.4401 | 0.4275 | 1.137 |

![rcs](figures/pers1011/rcs_lamp_check_1011.png)

- The two observations at each setting agree to 2–5×10⁻⁵ in PD. The sphere stays at 200.037 ± 0.001 K.
- Obs 6 vs obs 1 (same LED 6): the detectors see **+9.9 to +10.0 %** on all four SCAs. The PDs see +7.4 % (PD1)
  and +7.0 % (PD2), and the commanded current went up +10.3 %. The detector tracks the LED current more closely than the PDs do.
- Obs 12 is a different LED (624 nm instead of 1670 nm), so the detector-to-detector ratios split: SCA 1 +17 %,
  SCA 4 +11 %, SCA 8 +7 %, SCA 12 +4 % relative to obs 1. That is a colour effect: per-SCA QE and the
  illumination pattern differ between the two LEDs. It is not drift.
- **For the persistence:** the overexposure numbers above stand (1.3–1.6× full well in the last flat). Only the
  word "brightened" was wrong. The stimulus is a planned 3-level × 2-colour ladder, and t = 0 follows the brightest LED 1 setting.
