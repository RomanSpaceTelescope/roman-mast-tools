# PID 1084: filter overlap, gaps, and where to point next (2026-11-26)

Question: where do the filters overlap and where are the gaps? With more time available, which
pointings would best fill in the other filters where F158 and F184 are already deep?

## Method

```
mosaic NEXP HDUs (F087_n12, F106_n12, F129_n36, F158_n185, F184_n84; all share one 48775×36960 grid, 0.11"/px)
  │  nexp_bin_all.py, SLURM array 61889 (mem-int, 2 CPU, 28G, 5 tasks, ~17 s each): 24×24 mean → 2.64" px
  ▼
<F>_nexp_bin24.npy
  │  coverage.py, SLURM job 61894 (mem-int, 2 CPU, 16G, ~1 min)
  │   good = NEXP(F158) ≥ 20 AND NEXP(F184) ≥ 8           (--n158/--n184)
  │   per filter F087/F106/F129, greedy ×8:
  │     gain(centre) = (good AND not yet covered) ⊛ WFI 18-SCA mask   (FFT, rolls 0/+28.2/+53.5°, the PAs 1084 used)
  │     take the best centre, mark its footprint as covered, repeat
  ▼
coverage_1084.json → plots.py (login node) → notes/figures/cov1084/*.png
```
Commands: `source ~/env.sh; sbatch scripts/cov1084/nexp_bin_all.sbatch; sbatch scripts/cov1084/coverage.sbatch; python scripts/cov1084/plots.py`.
The WFI mask is the first F158 exposure's SCA outline (`mosaic_footprint.csv`), moved and rotated.

## Results

| filter | exposures | area (arcmin²) | % of good F158&F184 area | median NEXP there |
|---|---|---|---|---|
| F087 | 12 | 1435 | 79 % | 6 |
| F106 | 12 | 1435 | 68 % | 9 |
| F129 | 36 | 1904 | 95 % | 18 |
| F158 | 185 | 5400 | 100 % | 87 |
| F184 | 84 | 2298 | 100 % | 42 |

Good F158&F184 area: 1793 arcmin². All 5 filters: 1009 arcmin².

![](figures/cov1084/nexp_per_filter.png)
![](figures/cov1084/overlap_gaps.png)

### Money plot: what each extra pointing buys
![](figures/cov1084/money_next_pointings.png)

| priority | filter | centre (ICRS) | roll offset | new good area | cumulative |
|---|---|---|---|---|---|
| 1 | F106 | 17h36m13s +73°09′38″ | 0° | 311 arcmin² | 86 % |
| 2 | F087 | 17h34m45s +72°55′34″ | 0° | 243 | 93 % |
| 3 | F106 | 17h39m57s +73°09′02″ | +53.5° | 127 | 93 % |
| 4 | F106 | 17h32m15s +73°07′39″ | +53.5° | 79 | 97 % |
| 5 | F087 | 17h36m54s +73°08′31″ | +28.2° | 73 | 97 % |
| 6 | F129 | 17h38m51s +72°50′59″ | 0° | 54 | 98 % |
| 7 | F087 | 17h40m12s +72°58′45″ | 0° | 38 | 99 % |

(Roll offset is relative to the first F158 exposure. Later pointings per filter are in the JSON.)

## Caveats
- Coverage means NEXP ≥ 1. Each new pointing needs dithers (the existing F087/F106 visits use 12 exposures, 294 s each) to reach the existing depth and fill chip gaps.
- Greedy is not globally optimal. Centres are on the 2.64″ grid. Actual rolls depend on the schedule window; rerun with `--angles`.
- The analysis uses only exposures already in the mosaics (as of the mosaic builds). Newer MAST data are not included.
