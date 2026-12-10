# WFI04 "noodle" figure remake (PID 1027 RCS flat), 2026-12-04

Goal: remake the paper's Figure 17 (noodle in `r0102701011001003001_0001_wfi04_dark_cal`) with readable fonts.

![noodle](figures/noodle/noodle_wfi04_1027.png)

```mermaid
flowchart LR
  A[MAST L1 uncal<br/>roman-asdf --kinds uncal --product-type any --enumerate-products] --> B[romancal ExposurePipeline<br/>CRDS_CONTEXT=roman_0093.pmap, --no-prefetch]
  B --> C[_cal.asdf in 01027/l2_0093/]
  C --> D[ratio = data / 31px median filter]
  D --> E[pixels with ratio < 0.8 -> connected blobs]
  E --> F[pick big, thin, elongated blob -> 3-panel figure]
```

## Why the L1 → L2 step
MAST has only L1 for this visit (no `cal` rows). I calibrated it myself with the **older context roman_0093**
because the new default context has known problems (see notes/crds_conversion_change_1043_2026-12-03.md).
A first job on the default context (73874) was cancelled.

## Commands
```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
sbatch _runs/noodle/run.sbatch     # job 73876: -p cpun-2xlg -c 2 --mem=40G -t 02:00:00
# inside: export CRDS_CONTEXT=roman_0093.pmap
#   roman-asdf --visit-id 0102701011001003001 --exposures 1 --scas 4 --kinds uncal --product-type any --enumerate-products
#   roman-l1-batch calibrate <uncal> --out-dir $R/01027/l2_0093 --no-prefetch     (WFI_FLAT, 19 resultants, 261 s)
#   python scripts/noodle/noodle_figure.py <cal> notes/figures/noodle/noodle_wfi04_1027.png
```

## Result
- Detected noodle: 1148 px, min −86 %, median −29.8 %, elongation 5.4. The original figure says 1557 px, median −27.3 %.
- The faint, wider lower tail (y < 1500) falls outside the < 80 % cut, so it is not in the mask. That explains most of the pixel-count difference.
- Most pixels are between −20 % and −50 %. Only a handful reach the LOW_QE line (< 20 % of local), so DQ flagging misses the feature.
- Figure style: serif fonts, 12–16 pt, labelled axes, legend for the cut, the LOW_QE limit and the median.

## Version 2: grown mask (more noodle pixels)

![noodle grow](figures/noodle/noodle_wfi04_1027_grow.png)

```bash
sbatch -J noodle-fig -p cpun-2xlg -c 2 --mem=16G -t 00:30:00 -o _runs/noodle/%j.out \
  --wrap "python scripts/noodle/noodle_figure.py <cal> notes/figures/noodle/noodle_wfi04_1027_grow.png --box 61 --grow 0.92"   # job 73908
```
- Hysteresis: seeds < 80 % of the local median (61 px box), grown into connected pixels < 92 %, kept within 15 px of the seed blob.
- 1987 px (v1 1148, original figure 1557), median −23.1 %, min −86 %, elongation 5.6. The whole tail to (1010, 1475) is now in the mask.
- The histogram stops sharply at the −8 % grow cut. The noodle's soft edges continue below that level, so any pixel count depends on where the cut is placed.

## Paper version (2 panels, no titles)

![paper](figures/noodle/noodle_wfi04_1027_paper.png)

Panels: full SCA (red box) + zoom with mask outline (no histogram; first try with zoom + histogram, job 73940, was the wrong pair). Same command as v2 plus `--paper notes/figures/noodle/noodle_wfi04_1027_paper.pdf` (job 74123).
7.1 in × 3.4 in, all text 9 pt serif, so include at `width=\textwidth` (two-column page) without rescaling. Writes PDF (vector) + 300 dpi PNG.
