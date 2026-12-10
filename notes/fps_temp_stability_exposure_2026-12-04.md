# FPS temperature stability over a typical WFI exposure (2026-12-04)

**Question:** how much do the focal-plane (FPS) temperatures change during one exposure?
**Answer:** the MPA control sensor (WTSF00) changes by a median **0.5 mK** peak-to-peak
(95th percentile 1.3 mK) over a 70 s exposure, i.e. 1–5 readout steps of ≈0.25 mK. The SCEA
control sensor (WTSF02) does not change in 82 % of exposures (median 0, p95 0.56 mK = one step).
In practice the FPS is stable to ~1 mK per exposure; the whole day spans only 2.8 mK (MPA).

## Flow

```mermaid
flowchart LR
  A[roman-telem: temp_fps + temp_mpa_area + temp_offs_ctrl<br/>2026-11-14, 1 day] --> C
  B[MAST list_data WFI04, kinds=all<br/>SLURM job 74001] --> B2[pick busiest day:<br/>2026-11-14, 467 exp, PID 1007] --> C
  C[fps_temp_per_exposure.py<br/>SLURM job 74004] --> D[per exposure x sensor:<br/>N, peak-to-peak, linear drift, rms]
  D --> E[CSV + histograms + example trace]
```

## Commands

```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
# 1. telemetry (login node, light EDB query)
roman-telem --plot-groups tlm_groups.yaml --select-groups temp_fps,temp_mpa_area,temp_offs_ctrl \
  -s 2026-11-14T00:00:00 -e 2026-11-15T00:00:00 \
  -o _scratch/fps_temp/d20261114/fps.parquet --plot-output _scratch/fps_temp/d20261114/fps_day.png -q
# 2. exposures per day on MAST (all WFI04 rows) -> chose 2026-11-14
sbatch -p $PARTITION -c 2 --mem=16G -t 01:00:00 -J fpsdays --wrap \
  "python scripts/fps_temp/exposure_day_counts.py _scratch/fps_temp/all_exposures.csv"      # job 74001
# 3. per-exposure statistics (exposures.csv = all_exposures.csv cut to the day)
sbatch -p $PARTITION -c 2 --mem=16G -t 00:30:00 -J fpstemp --wrap \
  "python scripts/fps_temp/fps_temp_per_exposure.py _scratch/fps_temp/d20261114/fps.parquet \
   _scratch/fps_temp/d20261114 2026-11-14T00:00:00 2026-11-15T00:00:00"                    # job 74004
```
(`PARTITION=cpun-2xlg` from `~/env.sh`; python = `~/.conda/envs/roman-mast-tools/bin/python`,
because `conda run` fails on the compute nodes.)

First try was 2026-12-01: only 5 exposures on MAST (PID 1013, 600 s darks), so not "typical".
For the record those 600 s exposures gave MPA p2p 1.8 mK, SCEA 1.1 mK.

## Results (2026-11-14, 467 exposures of PID 1007, median 70 s)

| sensor | cadence | readout step | median p2p | p95 p2p | median abs linear drift | whole day p2p |
|---|---|---|---|---|---|---|
| MPA ctrl (WTSF00) | 3.1 s | ≈0.25 mK | 0.51 mK | 1.27 mK | 0.38 mK | 2.8 mK |
| SCEA ctrl (WTSF02) | 3.1 s | ≈0.56 mK | 0 | 0.56 mK | 0 | 1.2 mK |
| Offset/CPR ctrl (WTSF04) | 3.1 s | ≈11 mK (big toggles) | 0.27 mK | 11.4 mK | 0.05 mK | 24 mK |
| COBA near EWA | 1 s | 10 mK | 40 mK | 50 mK | 2.7 mK | 230 mK |
| EWA motor | 1 s | 21 mK | 62 mK | 83 mK | 15 mK | 520 mK |
| MCU-B board | 3.1 s | 19 m°C | 0 | 19 m°C | 0 | 114 m°C |

(The "quant_step" column in `fps_temp_summary.csv` is the smallest non-zero difference, which for
the spline-converted MPA/SCEA sensors is a tiny conversion artefact; the true steps above are read
from the histograms.)

- MPA/SCEA p2p values sit on the readout steps: the sensors are at their resolution. The
  MPA linear drift (median 0.38 mK/exposure) is a real slow wander (see example trace), but at
  ≤ 1 mK it is far below anything that matters for dark current or gain.
- COBA and EWA motor p2p is ADC noise (1–4 steps); their linear drift is ≤ 1 step.
- WTSF04 / WTSF02 show occasional one-step toggles (11 mK / 0.56 mK), not real swings.

## Figures

Money plot: per-exposure peak-to-peak and drift, by sensor:
![hist](figures/fps_temp/fps_temp_within_exposure_hist.png)

Example exposure of median length (1007…001001, 70 s shaded) with ±5 min context:
![example](figures/fps_temp/fps_temp_example_exposure.png)

MPA control sensor over the day, exposures in orange:
![day](figures/fps_temp/fps_mpa_day_context.png)

roman-telem's own day plot: `figures/fps_temp/fps_day.png`.

## Caveats
- One day, one program (1007, 70 s exposures). Long exposures (600 s darks, 12-01) see ~2 mK.
- Control sensors, not the SCAs themselves; per-SCA temperatures are not in `tlm_groups.yaml`.
- Exposure windows come from MAST WFI04 rows (start/end times).

## Spot check: long exposures (added 2026-12-04)

The longest exposure from each of the 4 programs with exposures > 300 s (168 such exposures on MAST).
Each window was queried with roman-telem (exposure ± 10 min, groups temp_mpa_ctrl, temp_scea_ctrl,
temp_offs_ctrl) inside one SLURM job:

```bash
sbatch -p $PARTITION -c 2 --mem=8G -t 00:30:00 -J fpslong --wrap \
 "export PATH=~/.conda/envs/roman-mast-tools/bin:\$PATH && python scripts/fps_temp/fps_temp_long_spotcheck.py \
  _scratch/fps_temp/all_exposures.csv _scratch/fps_temp/long \
  0101201002001019004 0101301001001018002 0100903050001005001 0101002001001006001"   # job 74150
```
(Visit IDs have 19 digits with a leading 0; the script takes the longest exposure of each visit.)

| PID | exposure start | length | MPA p2p / drift | SCEA p2p / drift | WTSF04 p2p / drift |
|---|---|---|---|---|---|
| 1012 | 2026-10-30 16:06 | 303 s | 0.51 / −0.04 mK | 0 / 0 | 0 / 0 |
| 1013 | 2026-11-08 09:01 | 607 s | 1.77 / −0.09 mK | 0.56 / −0.04 | 22 / −0.8 |
| 1009 | 2026-10-31 14:52 | 753 s | 2.78 / −0.05 mK | 1.13 / −0.03 | 22 / −2.9 |
| 1010 | 2026-09-20 23:39 | 949 s | 0.76 / −0.17 mK | 0.58 / −0.11 | 12 / −2.5 |

- Over 5–16 min the net drift is tiny: MPA ≤ 0.17 mK and SCEA ≤ 0.11 mK, smaller than the
  steady wander seen in the 70 s exposures.
- The larger MPA p2p (1.8–2.8 mK) comes from one damped ±1–1.5 mK swing lasting ~100–150 s,
  which starts right at the beginning of the exposure in PID 1013 and 1009 (and at ~+700 s in
  the 1012 window, likely the next exposure starting). This looks like the MPA heater loop
  reacting to something at exposure start (e.g. a filter move or detector reset). **Not checked yet**:
  compare with the EWA position telemetry and the exposure boundaries.
- SCEA and WTSF04 p2p values are single-sample one-step spikes/toggles (0.56 mK, 11 mK), not real
  changes. PID 1010 (Sept) shows denser WTSF04 toggling than later dates.

![long](figures/fps_temp/fps_temp_long_spotcheck.png)
