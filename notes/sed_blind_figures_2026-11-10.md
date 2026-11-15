# Shareable figures for the SED-blind ice-correction study (2026-11-10)

**Goal.** The plots in `s3-nexus/01043/analysis/ice_public/sed_blind_v3_tcal20261027/` were hard to
explain. There were nine PNGs with no reading order, older and newer versions side by side, internal
jargon (`pipeline − truth`, `t_cal`, `d − d_cal`, β), a grey "v3 error" fill that swamped most panels,
and five overlapping curves. They were replaced by a numbered set of figures with a README.
Method: [ice_sed_blind_formalism_2026-11-10.md](ice_sed_blind_formalism_2026-11-10.md).

## What was done

```mermaid
flowchart LR
  P[parts/sca*.parquet<br/>13.4 M reportable detections] --> F2[2a, 2b, 3]
  B[colour_term_filter_day_sca.csv] --> F4[4]
  W[model_colour_worst_*.csv] --> F1[1 headline]
  S[model_colour_summary_*.csv<br/>model_colour_nstars_*.csv] --> F5[5 car201 / allsnr10]
  F1 & F2 & F4 & F5 --> R[figures/README.md]
```

- New script `notebooks/ice_public/sed_blind_figures.py`. It only reads existing outputs and doesn't
  recompute anything. It imports constants (v3 floor, decontamination date, colours) from
  `sed_blind_pipeline.py`, so the numbers stay identical. The pipeline script itself was not changed.
- Wrapper `_runs/sedblind_figs.sh` (`--skip-parts` redraws only figures 1, 4 and 5, with no parquet read).
- The old PNGs were moved to `.../sed_blind_v3_tcal20261027/old/` (not deleted). Note: re-running
  `sed_blind_pipeline.py summary|colourterm|modelapply` writes its old-style PNGs back to the top level.

| job | command | SLURM |
|---|---|---|
| 43979 | `sbatch _runs/sedblind_figs.sh` (all figures) | `-J sb-figs -p mem-lg -c 2 --mem=60G -t 00:45:00` |
| 43980, 43981 | `sbatch _runs/sedblind_figs.sh --skip-parts` (caption fixes) | `-J sb-figs -p cpu-lg -c 1 --mem=8G -t 00:15:00` |

## Design changes

| before | after |
|---|---|
| 9 unordered PNGs | `figures/1_…5_…`, reading order = the story (answer → problem → why → size → fix) |
| no summary figure | **1_headline**: worst-pass median error per filter, bars, log y, both samples, with scatter diamonds |
| grey ±v3 fill | thin dashed ±v3 "floor" lines |
| alphabetical panels, hidden y-ranges | panels sorted by error size; titles say "error up to X mmag (above/below the v3 floor)" |
| 5 curves in the money plot | 3 curves (none / best / F062−F158 only); band only on the best |
| jargon axis labels | "error left in the star's magnitude [mmag] (> 0: star looks too faint)", "change in ice thickness since the zeropoint date [nm]" |
| colour-term scatter in one colour | coloured by pass, triangles = before the decontamination |
| no captions | 2–3 line "how to read" footer on every figure |

## What the numbers say (checked before writing the titles)

From `model_colour_worst_*.csv`, worst-pass median error in mmag, CAR-201 / all S/N ≥ 10 (v3 floor in brackets):

- Without a colour correction, only **F062** (11.5 / 11.9 [10.4]) and **F087** (1.6 / 3.5 [1.7])
  reach or go above the floor. The other six are ≤ 1.4 mmag.
- With the best colour correction: F062 1.4 / 1.0, F087 0.21 / 0.29.
- Caveats are on the plots, not hidden. The star-to-star scatter in F062 stays at about 7–10 mmag. In
  F158 the correction makes the median slightly *worse* (0.07 → 0.43 mmag, still far below the floor).
  **Superseded 2026-11-11**: that was a fit forced through the origin plus a median-only metric; fixed with a
  free offset, see [sed_blind_colour_offset_2026-11-11.md](sed_blind_colour_offset_2026-11-11.md).
  In F146 it hardly helps (1.15 → 0.88).
- My first caption for figure 4 was wrong. It said large ice changes happen only before the
  decontamination, but Nov 06 (after) also reaches +90 nm, because the ice grew back. Fixed.

![headline](../s3-nexus/01043/analysis/ice_public/sed_blind_v3_tcal20261027/figures/1_headline.png)
![fix](../s3-nexus/01043/analysis/ice_public/sed_blind_v3_tcal20261027/figures/5_correction_vs_time_car201.png)
