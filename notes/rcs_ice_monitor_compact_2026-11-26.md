# RCS photodiode trend since 2026-10-01: compact figure (2026-11-26)

Goal: a compact, publication-quality plot of the RCS photodiode (PD1/PD2) trend
from `roman-telem --ice-monitor`, from 2026-10-01 on.

```mermaid
flowchart LR
  A[MAST: 1039+1063 exposures] --> B[roman-telem --ice-monitor<br/>SLURM job 62062]
  B --> C[ice_pd.csv: per-pass, per-LED-band<br/>dark-subtracted PD medians]
  B --> D[ice_pd.png/.pdf: default 7-panel plot]
  C --> E[scripts/ice_monitor/rcs_trend_compact.py<br/>split at pass 71, re-reference]
  E --> F[rcs_trend_compact.pdf/png]
```

## Commands

```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
OUT=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/ice_monitor/rcs_since_2026-10-01
sbatch --job-name=ice-mon --partition=cpu-lg --cpus-per-task=4 --mem=8G --time=01:00:00 \
  -o _runs/ice_mon_%j.out --export=ALL --wrap "cd $PWD && \
  roman-telem --ice-monitor -s 2026-10-01 --ice-cache-dir ~/.cache/roman_ice \
     -o $OUT/ice_pd.csv --plot-output $OUT/ice_pd.pdf --ice-no-title && \
  roman-telem --ice-monitor -s 2026-10-01 --ice-cache-dir ~/.cache/roman_ice \
     --plot-output $OUT/ice_pd.png"                       # job 62062, ~2 min
python scripts/ice_monitor/rcs_trend_compact.py $OUT/ice_pd.csv \
  $OUT/rcs_trend_compact.pdf $OUT/rcs_trend_compact.png   # login node, seconds
```

(`slurm/run_tool.sbatch` does not accept `roman-telem`, so `--wrap` was used.)

## Why a custom script

The default plot (`figures/ice_monitor/ice_pd.png`) is 7 panels and is dominated
by the **2026-10-06 11:58 RCS step** at 1039 pass 71 (PD1 band 1 −10 %, band 3
+5 %). `--ice-reset-after 11 57` (the doc example) fails with `-s 2026-10-01`
because pass 11 is outside the window. The script splits at pass 71 itself and
references each segment to its own first pass (LED bands: dark-subtracted
signal; dark: raw dark voltage). Serif fonts, 3.5 × 3.6 in (one column).

## Money plot

![compact RCS trend](figures/ice_monitor/rcs_trend_compact.png)

Results (90 passes, 2026-10-01 → 11-18; 1039 passes 58–70 have no data):
- After the step, the long bands climb: 1270 and 1481 nm +0.7–0.8 %,
  1670 nm +0.3 %; mostly by ~Nov 3, then flat.
- 624 nm drops −0.25 %; 853 / 1039 nm and the dark stay within 0.07 %.
- PD1 and PD2 agree to ≲0.05 %, so it is the LED output, not one diode.
- One-pass spike at 1481 nm on ~Nov 3 (+0.2 %) in both PDs.
- Statistical errors ≤ 0.003 %.

## Update: start at the MCE side-B switch (what happened on 2026-10-06)

From `car_summary.csv` (UTC):

| time | CAR | what |
|---|---|---|
| 10-06 04:05 | CAR-190.57 | RCS Daily Monitor, 1039 pass 70 (last one on side A) |
| 05:05 | CAR-177 | **WFI MCE swap to B-side** |
| 05:39 | CAR-178 | MCE-B functional test |
| 08:51–11:55 | CAR-182.2 | **sRCS charge-up (B-side)** |
| 11:45 | CAR-190.58 | RCS Daily Monitor = **pass 71, first side-B pass** (12:07) |
| 12:15 | CAR-180 | sRCS-B functional test |
| 12:50–16:00 | CAR-206 | RCS side-B tuning check (APT 1051) |
| 22:53 | CAR-190.59 | pass 72 |

```mermaid
flowchart LR
  A[Side A<br/>passes ..70] -->|CAR-177 MCE swap| B[MCE-B]
  B -->|CAR-182.2 sRCS-B charge-up| C[pass 71<br/>reference]
  C -->|CAR-180, CAR-206 tuning| D[passes 72+]
```

So the −10 % / +5 % "step" is not ice. It is the change from the A-side to the
B-side RCS electronics. Different drive electronics give each LED a different
current, and the photodiodes are read through the other MCE side, so each band
and each PD changes by a different amount. The dark changes too (+0.9 % PD1,
−1.7 % PD2), which can only be the readout side. Side A and side B values
can't be put on one scale, so the figure starts at pass 71 and uses it as the
reference.

Notes:
- Pass 71 was taken a few minutes after the charge-up ended and before the
  side-B tuning check. Some of the pass 71 → 72 jump (+0.09 % at 1481 nm,
  −0.07 % at 1270 nm) may come from the LEDs warming up or from CAR-206.
  Using pass 72 as the reference would remove that.
- No non-monitor CAR falls near the early-November spike. It is a single 1063
  pass (0106305023, 11-03 05:43), present in both PDs, so the LED (not a PD)
  made it.

```bash
python scripts/ice_monitor/rcs_trend_compact.py $OUT/ice_pd.csv \
  $OUT/rcs_trend_sideB.pdf $OUT/rcs_trend_sideB.png    # --start-pass 0103903071 (default)
```

![side-B trend](figures/ice_monitor/rcs_trend_sideB.png)

## Update: PD2 only, with WFI decon and PFAC events

```bash
python scripts/ice_monitor/rcs_trend_compact.py $OUT/ice_pd.csv \
  $OUT/rcs_trend_PD2_events.pdf $OUT/rcs_trend_PD2_events.png \
  --pd PD2 --car-csv car_summary.csv
```

The CAR spans come from `car_summary.csv` (start + Duration; each span is drawn
at least 6 h wide so it can be seen):
- WFI decon, CAR-176.1–.3: 2026-10-20 04:45 → detector restart 18:55.
- PFAC Deep Field (APT 1084), CAR-917.4–.7: Oct 6, 10, 12, 14 (4–6 h each).

![PD2 with events](figures/ice_monitor/rcs_trend_PD2_events.png)

What it shows:
- The decon leaves no clear step: by eye, ≲0.04 % at 624 and 853 nm, and the long bands keep rising at the same rate. The PD trend is
  unchanged across it.
- The PFAC visits don't line up with the fast early rise either. The rise runs
  smoothly through them.
- The biggest 1270 nm jumps (Oct 17–19) come just after the TEMP events
  OAR-1730/1617/1761 (SCEA 155 K, BCR enclosure setpoints 143). Those heater
  changes could be the cause. They are not drawn; check them with telemetry.

## Update: PD2, start Oct 7 (pass 73 = reference), decon only

```bash
python scripts/ice_monitor/rcs_trend_compact.py $OUT/ice_pd.csv \
  $OUT/rcs_trend_PD2_decon.pdf $OUT/rcs_trend_PD2_decon.png \
  --pd PD2 --car-csv car_summary.csv --start-pass 0103903073
```

The PFAC spans were dropped from the script. Pass 73 (10-07 12:14) leaves out
pass 71 (taken right after the sRCS-B charge-up) and pass 72.

![PD2 from Oct 7 with decon](figures/ice_monitor/rcs_trend_PD2_decon.png)

On this scale the decon is clearer than in the previous section, and that
section's "no step" reading was too strong. In the ~2 days after the decon,
1270 nm rises +0.15 % (0.53 → 0.68 %) and 1481 nm +0.07 %, faster than before
it. 624 nm drops −0.04 %. Then the slow trend goes on. From Oct 7 to Nov 18,
PD2 changes by +0.90 % at 1270 nm, +0.61 % at 1481 nm, +0.27 % at 1670 nm,
−0.13 % at 624 nm, and ≤0.04 % at 853/1039 nm and the dark.
