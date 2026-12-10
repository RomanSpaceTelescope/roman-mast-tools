# PID 1084 deep 1 deg² mosaics: (1) roman-mosaic + outlier rejection, (2) romancal drizzle on our corrected L2 (2026-12-10)

Follows notes/handoff_1084_deep_mosaic_2026-12-10.md. Box: 60′ × 60′ at RA 264.15836 Dec +73.12373, 0° rotation,
grid `roman-grids/p01084_20261210_deep1deg2.json` (32730², 0.11″).

```mermaid
flowchart TD
  L2[01084/l2: local L2, romancal 1.2.0 / roman_0104] --> P1
  subgraph P1 [Part 1: roman-mosaic per filter, one mem-big-st node each]
    S[--selfcal strong mask → patterns/filter_*] --> A[stream, --destripe, resample 0.11″ bilinear]
    A --> O[--sky overlap --sky-anchor plane]
    O --> R[NEW --outlier-reject: leave-one-out test on every saved input]
    R --> W[tiles, bin1/bin8, outliers_bin8.fits, mosaic_inputs.csv]
  end
  W -->|patterns + sky offset/gain per input| P2
  subgraph P2 [Part 2: romancal MosaicPipeline, one node per 3x3 skycell block]
    C[correct L2 onto local NVMe: −pattern, destripe, g·d − o, GW corners + edge DO_NOT_USE] --> M[outlier_detection + drizzle pixfrac 0.7, 0.055″ skycells, skymatch skipped]
    M --> K[coadds → S3]
  end
```

## Why a new outlier step (selfcal does not do it)

Selfcal measures one pattern per detector as the **median over pointings in detector coordinates**. The median
makes the *pattern* insensitive to a cosmic ray in one exposure, but nothing is flagged in the inputs: the CR is
still in that exposure after the pattern is subtracted, and goes into the mosaic at full weight. Example: the F184
streak at 17:42:07.861 +73:07:43.25 is in the selfcal'd noclean mosaic, one input (0108406001001002001 #8 SCA09,
4505 MJy/sr, DQ=2 SATURATED, which roman-mosaic keeps at full weight on purpose for star cores).

## Part 1: `roman-mosaic --outlier-reject` (code, 2026-12-10)

Every input's resampled contribution (A = value·B, B = weight, C = variance) is already kept on scratch by
`--sky overlap`; `--outlier-reject` also keeps C and does not delete the files after the sky solve. Then:

```mermaid
flowchart LR
  I[saved input i: A,B,C, w, sky g,o] --> REF["leave-one-out reference<br/>ref = (ΣwA − w·A)/(ΣwB − w·B)"]
  REF --> T["|v − ref| > snr·√(C + var_ref) + scale·|∇mosaic|<br/>core (5, 1.2); 3x3 neighbours (4, 0.7)"]
  T --> SUB[subtract flagged pixels' w·A, w·B, w²BC, NEXP from the sums]
  SUB -->|passes: high, high, two-sided| I
```

- Leave-one-out: the input's own contribution is taken out of the reference, so an outlier cannot hide itself.
- The gradient term (romancal's `scale`) protects star cores and edges from sub-pixel misregistration.
- Two **high-only** passes first: a CR of 10³ × sky in one input lifts all *other* inputs' leave-one-out
  references at that pixel; a two-sided test would reject the good inputs. The last pass is two-sided (dead/low pixels).
- In one pass, all masks are measured on the same sums, then applied (order-independent). Threads: `--outlier-workers`.
- Outputs: `<label>_outliers_bin8.fits` (rejected input pixels per 8×8), `<label>_outliers.json`,
  `n_outlier_px` column in mosaic_inputs.csv. NEXP counts the inputs left after rejection.
- Not with `--clean` or `--split-stage` (needs all inputs in one job). Scratch: 12 bytes/input px (run on
  mem-big-st `/scratch`, 4.9 TB NVMe).
- Synthetic test `tests/test_roman_mosaic_outlier.py`: CR (4500) and a −50σ pixel removed, jittered star core
  untouched, < 0.1 % false rejections in noise.

Also fixed: `--selfcal-save DIR` with several groups wrote all filters' `pattern_scaNN.fits` into one folder (the
noclean run's `patterns/` holds only the last filter). Now each group saves into `DIR/<label>/`.

### Test on a 6′ F184 crop around the streak (jobs 85707 base, 85708 + outlier)

```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084; T=$R/outlier_test_f184
COMMON="--program 1084 --l2-dir $R/l2 --filter F184 --group-by filter --near 265.53275 73.12868 --box 6 6 \
  --destripe --selfcal --selfcal-mask strong --sky overlap --sky-anchor plane --no-clean --bin 1 --no-png \
  --scratch-dir /scratch --workers 8"
RUN="--partition=mem-big-st --ntasks=1 --cpus-per-task=16 --mem=120G --time=06:00:00"
sbatch $RUN -J ot1084_base    --wrap "roman-mosaic $COMMON --out-dir $T/base"                                      # 85707
sbatch $RUN -J ot1084_outlier --wrap "roman-mosaic $COMMON --outlier-reject --outlier-workers 16 --out-dir $T/outlier"  # 85708
```

Results (comparison job 87936: `sbatch -J ot1084_cmp -p mem-med --ntasks=1 -c 2 --mem=16G -t 00:30:00 --wrap "python scripts/outlier1084/compare.py notes/figures/outlier1084"`):

```mermaid
flowchart LR
  A[base bin1] --> C[compare.py]
  B[outlier bin1] --> C
  C --> D[sky sigma, B-O >10 sigma features, r=4 px star fluxes]
  C --> E[streak_stamp.png, compare_money.png]
```

| metric | baseline | --outlier-reject |
|---|---|---|
| sky σ (MAD, sources masked) | 2.189e-3 | 2.189e-3 |
| sky median | 0.14168 | 0.14168 |
| rejected input px | – | 135 483 (0.024 %; passes 78k/12k/45k) |
| B − O > 10σ features | 672 (9 047 px) | – |
| O − B > 10σ px | – | 4 165 |
| 1843 stars, r = 4 px flux B/O | median 1.0000000, bright-20 % MAD 1e-7 | |

- The SATURATED CR streak is removed completely (`streak_stamp.png`); the sky noise and level are unchanged.
- Most of the > 10σ differences, and most rejected pixels, sit on bright stars (cores, spikes, rings), see
  `compare_money.png`. Rejection does work there, but r = 4 px fluxes do not move: bright-star median 1.0000;
  a handful of stars change by 0.3 % and one at 4e4 by 2 %; faint ones (F < 10) by up to ±4 %, which are
  likely objects sitting on rejected artifacts. Worth a look before the full run: the bright-star cases.
- ![](figures/outlier1084/streak_stamp.png) ![](figures/outlier1084/compare_money.png)

## Part 2: romancal drizzle on our corrected L2

Scripts `scripts/rc1084deep/`: `plan_cells.py` (skycells touching the box, their inputs via romancal
`find_skycell_matches`, grouped into 3×3 blocks), `run_block.py` (one node: correct each needed L2 once onto
local NVMe, run the block's cells side by side, copy coadds to S3), `run_cell.py` (MosaicPipeline on one cell).

Why blocks: one input touches 4–6 skycells, and the 12-09 single-cell run spent most of its 3.4 h on S3 I/O
(`on_disk` temp files on S3). A block reads each raw L2 once from S3 and keeps all temp files on NVMe.

(pending: pilot, full run)
