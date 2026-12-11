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

### Which stars change, and why (job 87939, `python scripts/outlier1084/star_stamps.py base outlier notes/figures/outlier1084`)

Stars with |ΔF| > 0.2 % (r = 4 px), stamps base / outlier / (base − outlier)/σ:
![](figures/outlier1084/stars_base_vs_outlier.png)

| case | example (x, y, F) | r4 base/outlier | r2 | what it is |
|---|---|---|---|---|
| CR on a star | (1979, 2860, 44387), (886, 2425, 109) | 1.021, 0.877 | 1.028 | one hot input pixel/blob next to the core; rejection is right |
| PSF ring of bright unsaturated stars | (1484, 574, 1209), (2013, 977, 1167), (458, 2530, 452) | 0.997 | 0.91–0.98 | ± pattern on the first ring (r ≈ 3–4 px): pixels clipped both ways, the undersampled PSF differs between dithers more than SNR·σ + SCALE·gradient allows; **rejection is wrong here** |
| galaxy / nebulous structure, footprint edge | F ≈ 5–12, nexp 21–30 | 0.78–1.01 | | sharp extended structure near the crop edge (few inputs) |

So: the cosmic rays go, but the leave-one-out test also eats the PSF ring of every star with F ≳ 400; 0.3 % at r = 4 px, up to
9 % in r = 2 px. Before the full run the star-ring clipping has to be fixed (larger NEAR gradient slack, or skip the two-sided
third pass, or protect pixels within a few px of a detected star).

### Why the 11-08 mosaics had no such streaks
The 11-08 run (`01084/mosaics_selfcal/filter_F184_n84`) used `--clean`; the 12-09 noclean run (and these tests) don't.
Same input (0108406001001002001 #8 SCA09) in `mosaic_inputs.csv`:

| run | clean_bad | clean_psf | clean_plateau | clean_filled | zp_k |
|---|---|---|---|---|---|
| 11-08 (`--clean`) | 9687 | 31 | 0 | 638 | 0.883 |
| 12-09 (`--no-clean`) | – | – | – | – | 1.0 |

`roman_clean` desaturate treats every SATURATED group with a bright ring as a star: it fills the core and re-flags the pixels
JUMP_DET, and roman-mosaic gives JUMP_DET weight 1e-10, so any other exposure wins. A CR flagged SATURATED was therefore
down-weighted to nothing as a side effect. Without `--clean`, SATURATED pixels keep full weight (`roman_fits.STACK_BAD_BITS`) and
the CR goes straight into the mosaic. (zp_k = 1.0 in the new run: the zp table is skipped for romancal ≥ 1.2.0 inputs.)

### `--saturated-as-jump` (code, 2026-12-10; uncommitted)
User choice: clean CRs in one streaming pass. `roman_fits.SATURATED_AS_JUMP` (set by roman-mosaic `--saturated-as-jump`) adds DQ 2
to the jump class in `stack_dq_classes` → weight `STACK_JUMP_WEIGHT` (1e-10). A SATURATED CR loses to any other exposure; a star
core saturated in every exposure is still filled (tie-break among saturated values, as before). Pre-edit copy:
/tmp/roman_fits.before_satjump.py.

```mermaid
flowchart LR
  L[L2 SCA] --> Q{DQ}
  Q -->|bad bits| Z[weight 0]
  Q -->|JUMP_DET or SATURATED*| J[weight 1e-10: tie-break]
  Q -->|clean| W[weight 1/median err²]
  J & W --> M[mosaic pixel]
```
(* SATURATED only with `--saturated-as-jump`.)

Test (job 87943, same COMMON as above): `sbatch --partition=mem-big-st --ntasks=1 --cpus-per-task=16 --mem=120G --time=06:00:00 -J ot1084_satjump --wrap "roman-mosaic $COMMON --saturated-as-jump --out-dir $T/satjump"`.

### data + dumo (jobs 87937 `--dumo`, 87938 `--dumo --outlier-reject`; comparisons 87946/87947 with
`python scripts/outlier1084/compare.py A B notes/figures/outlier1084 && python scripts/outlier1084/star_stamps.py A B ...`)

| | base | dumo | dumo + outlier |
|---|---|---|---|
| sky σ | 2.189e-3 | 2.244e-3 (+2.5 %) | 2.243e-3 |
| streak (SATURATED CR) | present | **present** (dumo = 0 on DQ 2 by design) | removed |
| star r4 flux vs base | – | base/dumo median 1.0003 (bright), MAD 6e-4 | – |
| vs dumo: rejected px, >10σ features | | | 136 480; 676 (same as outlier vs base) |

- dumo does nothing for the artifacts; it adds 2.5 % sky noise (uniform-weight ramp fit) and 0.03 % / 0.06 % flux shift/scatter.
- dumo + outlier behaves like outlier on data: same CRs removed, same PSF-ring clipping (stars 1484/2013 again).
- ![](figures/outlier1084/streak_base_vs_dumo.png) ![](figures/outlier1084/money_base_vs_dumo.png)

### `--saturated-as-jump` result (job 87943, 1h18m; comparison job: compare.py base satjump, star_stamps.py base satjump, compare.py satjump outlier)

| | base | satjump | outlier |
|---|---|---|---|
| sky σ | 2.1897e-3 | 2.1891e-3 | 2.1889e-3 |
| streak | present | **removed** | removed |
| base − X > 10σ features | – | 411 (1 625 px) | 672 (9 047 px) |
| star r4 flux, bright-20 % median / MAD | – | 1.0000 / 4e-5 | 1.0000 / 1e-7 |
| stars with |ΔF| > 0.2 % | – | 37 | 22 |

![](figures/outlier1084/streak_base_vs_satjump.png) ![](figures/outlier1084/stars_base_vs_satjump.png)

- One streaming pass, same run time as base, sky unchanged, streak gone; no PSF-ring clipping on unsaturated stars.
- What changes: stars whose core saturates in some exposures (F ≳ 4000, peak ≳ 550). Their core pixels now come only from the
  exposures where they did not saturate: r4 flux changes −3 … +15 % (star at 1192, 2885: base/satjump 0.85), cores look a bit
  blotchy (fewer, differently dithered inputs per pixel). Neither version is a measurement of those cores (SATURATED pixel values
  keep 1–2 resultants); don't do photometry of saturated stars on a mosaic either way.
- satjump vs outlier: outlier is lower than satjump by > 10σ at 863 places. These are hits romancal flagged neither SATURATED nor JUMP_DET, plus the PSF-ring clipping. Not inspected yet.

## Decision and full 1° × 1° run (2026-12-11)

User decision: **`--saturated-as-jump` only** (no `--outlier-reject`). Reasons: it removes the SATURATED CR streaks in one
streaming pass, sky σ unchanged, no PSF-ring clipping on unsaturated stars; the 863 satjump-vs-outlier differences were
not inspected (left open). Code committed: 7babbb7.

```mermaid
flowchart LR
  G[plan: 5 groups by filter, deep1deg2 grid] --> A[array: one mem-big-st task per filter]
  A --> S[selfcal strong → patterns/filter_*] --> M[stream, destripe, SATURATED→jump weight, sky overlap + plane anchor]
  M --> T[tiles, bin1, mosaic_inputs.csv] --> RP[report job]
```

```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084; O=$R/mosaics_deep1deg2_satjump_20261211
PARTITION=mem-big-st CPUS=16 MEM=200G TIME=72:00:00 slurm/submit_groups.sh roman-mosaic --program 1084 --l2-dir $R/l2 \
  --group-by filter --destripe --selfcal --selfcal-mask strong --selfcal-save $O/patterns --sky overlap --sky-anchor plane \
  --saturated-as-jump --no-clean --bin 1 --no-png --max-mpix 2000 --scratch-dir /scratch --workers 8 \
  --grid-from roman-grids/p01084_20261210_deep1deg2.json --out-dir $O
```
- PARTITION set on the command line after `source ~/env.sh` (env.sh exports cpun-2xlg); `--sky overlap` needs /scratch NVMe
  (mem-big-st, ~12 B per input px ≈ a few hundred GB/filter).
- Plan: 5 groups (F184 108 exp / 1944 SCA files, F158 213 / 3834, F129 48 / 864, F106 24 / 432, F087 12 / 216),
  run dir `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/_runs/groups-20261211T032233Z`.
- The script's own sbatch failed ("Memory specification can not be satisfied"), although
  `sbatch --test-only -p mem-big-st -c 16 --mem=200G` succeeds; cause not found. Submitted by hand on the same manifest:
  ```bash
  RD=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/_runs/groups-20261211T032233Z
  sbatch --partition=mem-big-st --cpus-per-task=16 --mem=200G --time=72:00:00 --job-name=roman-groups --array=0-4%5 \
    --output="$RD/logs/%x-%A_%a.out" --export=ALL,MANIFEST=$RD/manifest.jsonl,ROMAN_PHOT_ENV=$ROMAN_PHOT_ENV,STAGE= \
    slurm/group_array.sbatch                                                     # → array 88412 (0 F184 … 4 F087)
  sbatch --partition=mem-big-st --dependency=afterany:88412 --output="$RD/logs/%x-%j.out" \
    --export=ALL,MANIFEST=$RD/manifest.jsonl,ROMAN_PHOT_ENV=$ROMAN_PHOT_ENV slurm/group_report.sbatch   # → report 88413
  ```
- Expected: F158 longest (12-09 noclean F158 ~17–20 h; `--sky overlap` adds the overlap solve).
