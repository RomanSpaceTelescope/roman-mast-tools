# 1084 F158 crop: the two horizontal dark streaks (2026-12-09)

Seen in the strong-mask crop (`01084/skytest_crop/F158/overlap_plane_selfcal_strong`), part of
notes/mosaic_1084_remake_plan_2026-12-07.md. **Answer: whole-row dark offsets next to bright
saturated stars, in the few exposures that put the star on that SCA, repeated on the same sky by the
repeated dither.** Not made by selfcal or the sky solve; `--destripe` (old recipe) removes most of it.

```mermaid
flowchart LR
  S[bright star saturates on SCA 2 / SCA 3] --> R[whole detector rows through the star read 3–6 % low]
  R --> D[same dither repeated in 6–11 visits → same sky every time]
  D --> M[mosaic: band −0.3…−0.4 % of sky along the star's row, > 3500 px long]
  R -.->|other dithers: different rows| OK[averaged away]
```

## Steps (all SLURM, mem-big-st)

| job | script | what |
|---|---|---|
| 83934 | `scripts/sky1084/zoom_bin8.py` | hard-stretch bin-8 view → streaks at mosaic y ≈ 3980 (A) and y ≈ 1670 (B) |
| — | `scripts/sky1084/streak_zoom.py` | zooms + row profiles for keep / strong / old n185 |
| 83939 | `scripts/sky1084/streak_inputs.py` | every input SCA covering 6 probe points (gwcs), band depth per input |
| — | `scripts/sky1084/sca_row_profiles.py` | detector rows 0–400 of all 189 SCA 2 and SCA 3 inputs + selfcal pattern |

```bash
sbatch --partition=mem-big-st --ntasks=1 --cpus-per-task=16 --mem=120G --time=01:00:00 \
  --wrap "python scripts/sky1084/streak_inputs.py <crop bin1> <mosaic_inputs.csv> 01084/l2 notes/figures/sky1084/streaks"
```

## Results

![zoom A](figures/sky1084/streaks/zoom_A_y4000.png)
![zoom B](figures/sky1084/streaks/zoom_B_y1750.png)

- A: double band at mosaic y 3965 + 3995, −0.45 % of sky, in `keep` and strong alike; old n185 −0.15 %.
  B: one band at y 1670, −0.3 % (old −0.1 %).
- A comes from **SCA 2, exposure 4 of plan-2 visits 003001–006001** (2026-10-01), detector rows y 70–115;
  B from **SCA 3, exposure 1 of plan-4 visits 003001–011001** (2026-10-05), rows y 255–285. Band along
  detector x (≤ 0.6° from mosaic x). Band depth 2–4 % of sky per input; the other 180 inputs of each SCA: 0 ± 0.5 %.

![SCA 2/3 bottom rows](figures/sky1084/streaks/sca23_bottom_rows.png)

- Not a static detector feature: the selfcal pattern and the median input are flat there.
- In the dark exposures, a bright star saturates on those rows: SCA 2 a 410-px saturated core at
  detector (118, 93) — the double band is the rows above and below it; SCA 3 a 1466-px core at
  (1662, 268). Mosaic stars at (8600, 4000) and (4300, 1650) sit on the streaks.
  Full-row median (all 4088 columns) reads −4.5 % / −4.4 % of sky at those rows, far from the star.
- Why it survives: exposures 1/4 of those visits use the same dither, so 6–11 exposures put the same dark rows on the
  same sky, and with ~20–25 exposures there the mean drops by 0.3–0.5 %.
- Why selfcal can't remove it: the pattern is the median over pointings; only ≤ 11 of 189 inputs have it.
- Why the old mosaic is better: `--destripe` (per-SCA row offsets on the detector grid) removes it; `--clean` also
  NaNs pixels well below sky.

## Fix

Add `--destripe` to the full re-make recipe (it already exists, 513-px window in the old run). Check on the crop
that it removes the bands and doesn't hurt the scores; alternative = mask rows ± N px around big saturated cores.
