# Why the colour correction "failed" in F146/F158, and the fix (2026-11-11)

Follow-up to [sed_blind_figures_2026-11-10.md](sed_blind_figures_2026-11-10.md). Two questions
about `figures/1_headline.png`: why is there no blue bar in F129, and why does the colour correction make
F158 worse?

## Answers

1. **F129 had no blue bar because its value was 0.00 mmag** (CAR-201 stars, worst pass). A bar of
   height 0 can't be drawn on a log axis. Fix: bars below the axis are drawn hatched at the floor.
2. **"Worse in F158" came from the metric.** The bars showed the worst-pass |median| only.
   - Without a colour correction, the F158 median is about 0 because errors cancel: blue and red stars err
     in opposite directions (scatter 0.79 mmag on Oct 18).
   - The old colour term halved that scatter but shifted all stars by −0.43 mmag.
   - Fix: plot the total error √(median² + scatter²), with the median as a tick.
3. **The real bug was the shift.** The model colour term was fitted *through the origin*
   (`dm = b1 c + b2 c²`), on the assumption that colour c = 0 means error 0.
   - That holds for a flat-F_nu source. But a star whose neighbour colour is 0 (e.g. F146 − F184 = 0) is
     not flat *inside* the band: the H⁻ opacity bump near 1.6 µm makes stars curved there.
   - So the model's error at c = 0 is not 0 in F146/F158/F184, and the forced fit misses it.

```mermaid
flowchart LR
  A[80 library spectra<br/>through v3 ice] --> B{fit dm vs neighbour colour}
  B -- old: through origin --> C[misses dm at c=0<br/>F146 +1, F158 -0.7 mmag]
  B -- new: free offset b0 --> D[follows the data<br/>F146 0.95→0.15, F158 0.55→0.13]
  C --> E[bias in every star]
```

## Evidence

The diagnostic `notebooks/ice_public/diag_colour_offset.py` (job 43991, `sbatch _runs/diag_colour_offset.sh`
with `-J sb-diag -p mem-lg -c 2 --mem=60G -t 00:30:00`) plots the data error against the colour on Oct 18,
with the model curve on top: `figures/diag_colour_offset.png`.
- F129: the data lie on the model curve, and both pass through (0, 0). The model works.
- F146, F158, F184: at c = 0 the data sit at about +1, −0.7 and +0.7 mmag. The curve forced through the
  origin can't follow them.

![diag](../s3-nexus/01043/analysis/ice_public/sed_blind_v3_tcal20261027/figures/diag_colour_offset.png)

## Change and runs

- `sed_blind_pipeline.py`, `model`: an extra fit with an intercept, `dm = b0 + b1 c + b2 c²`, on the
  **library only**. New columns `b0_o b1_o b2_o rms_o`; the old variants are unchanged.
  `modelapply` adds the variant `+ model colour term, quadratic + offset (per SCA)`.
- `sed_blind_figures.py`:
  - figure 1 shows the total error (values in `figures/1_headline_values_*.csv`) with median ticks and
    a log floor;
  - the "best" variant is now quadratic + offset;
  - captions are updated.
- The old model outputs are backed up in `model_parts_nooffset_backup/`. The old-style PNGs that
  `modelapply` re-wrote were moved to `old/`.

| job | command | SLURM |
|---|---|---|
| 43992/43993 | submitted by mistake after a failed syntax check; cancelled before starting | — |
| 44011 | `sbatch _runs/sedblind.sh model` | `-J sb-model --array=1-18 -p cpu-lg -c 1 --mem=30G -t 02:00:00` |
| 44012 | `sbatch _runs/sedblind.sh modelapply` | `-J sb-mapply -d afterok:44011 -p mem-lg -c 2 --mem=100G -t 01:30:00` |
| 44030, 44031 | `sbatch _runs/sedblind_figs.sh [--skip-parts]` | `-p mem-lg -c 2 --mem=60G -t 00:45:00` / `-p cpu-lg -c 1 --mem=8G -t 00:15:00` |

## Results: worst-pass total error [mmag], CAR-201 / all S/N ≥ 10

| filter | none | old best (through origin) | quadratic + offset |
|---|---|---|---|
| F062 | 14.4 / 17.6 | 7.44 / 9.98 | 7.43 / 9.97 |
| F087 | 2.07 / 4.31 | 0.88 / 1.86 | 0.88 / 1.87 |
| F106 | 0.73 / 1.19 | 0.18 / 0.41 | 0.17 / 0.41 |
| F129 | 0.94 / 1.01 | 0.08 / 0.12 | 0.08 / 0.12 |
| F146 | 1.21 / 1.43 | 0.95 / 1.04 | **0.15 / 0.24** |
| F158 | 0.79 / 0.71 | 0.55 / 0.83 | **0.13 / 0.29** |
| F184 | 0.84 / 0.99 | 0.16 / 0.43 | 0.17 / 0.39 |
| F213 | 0.19 / 0.12 | 0.06 / 0.08 | 0.06 / 0.05 |

![headline](../s3-nexus/01043/analysis/ice_public/sed_blind_v3_tcal20261027/figures/1_headline.png)

## Is the offset cheating? No, with caveats

- The offset is fitted to the 80 library spectra, never to the photometry. It is the model's own error for
  a typical star with c = 0. It is the same as using a typical star, not a flat spectrum, as the
  pipeline's reference spectrum.
- One variant is used for all filters (not the best per filter), and the S/N ≥ 10 sample agrees with
  CAR-201.
- The "truth" is the v3 model fed each star's fitted spectrum, so this is a model-vs-model test. A field
  with a different mix of stars (very red, hot) may need a different library.
- The median library colour differs from the field's by about 0.12 mag in F146/F158. A better-matched
  library may help further.

## Added: "the model does not yet fit the data" panel (figure 1, bottom)

The top panels of figure 1 compare two model corrections with each other. The "truth" there is v3 fed each
star's fitted spectrum, so a small SED-blind error says nothing about whether v3 itself is right. The new
bottom panel shows **real photometry** from the 3-way scorecard
(`money/paterson_car201recipe_p7_aper_dumo_cog10/scorecard_3way/scorecard_summary.csv`; roman-trend with
the aperture-ratio correction, all passes; see [car201_recipe_correction_2026-11-10.md](car201_recipe_correction_2026-11-10.md)).
For each filter it uses the full-spectrum correction with the smallest worst-pass field bias. Values are
in `figures/1_headline_real_residuals.csv`, % converted to mmag with 2.5e3·log10(1 + p/100).

| filter | best so far | raw bias | best bias | detector scatter | noise | SED-blind (CAR-201) |
|---|---|---|---|---|---|---|
| F062 | bundle, their recipe | 26 | 5.1 | 3.3 | 1.4 | 7.4 |
| F087 | v3 | 50 | 2.5 | 1.8 | 0.42 | 0.88 |
| F106 | bundle, our recipe | 11 | 2.5 | 1.8 | 0.36 | 0.17 |
| F129 | bundle, our recipe | 43 | 1.8 | 1.6 | 0.35 | 0.08 |
| F146 | v3 | 10 | 2.4 | 2.1 | 0.25 | 0.15 |
| F158 | v3 | 22 | 2.9 | 2.0 | 0.33 | 0.13 |
| F184 | v3 | 25 | 1.2 | 1.8 | 0.41 | 0.17 |
| F213 | v3 | 34 | 5.0 | 3.7 | 0.53 | 0.06 |

(mmag. "Noise" = median statistical error of one detector average, `sca_err_med_pct`.)

- The best correction leaves 1–5 mmag, 3–10× the noise. **The model does not yet fit the data.**
- Except in F062, that residual is 3× (F087) to 90× (F213) the SED-blind error. So not knowing the star's
  spectrum is a small problem next to the model error. In F062 the two are about the same size.
- Caveat: the bars are a field bias over passes, and the blue dots a star-by-star total error. They are
  different statistics, so only compare orders of magnitude.
- Figure jobs 44033, 44034, 44035: `sbatch _runs/sedblind_figs.sh --skip-parts`
  (`-J sb-figs -p cpu-lg -c 1 --mem=8G -t 00:15:00`).
