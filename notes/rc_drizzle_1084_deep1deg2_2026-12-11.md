# PID 1084 deep 1° × 1°: romancal drizzle mosaics on our corrected L2 (started 2026-12-11)

Why: the one-skycell test (notes/romancal_skycell_1084_2026-12-09.md) showed that romancal's MosaicPipeline,
fed with our corrected L2 (selfcal pattern, destripe, overlap sky offsets), gives a 6 % smaller EE50 (0.330″ vs 0.352″)
at 0.055″/px with the same sky quality as our 0.11″ mosaic. This note runs it over the whole deep box, all 5 filters,
using the corrections of the finished satjump run (notes/deep1deg2_1084_qa_2026-12-11.md).

```mermaid
flowchart TD
  SJ[satjump run 88412: mosaic_inputs.csv<br/>sky offset o, gain g per input SCA] --> PL
  SC[selfcal patterns per filter<br/>patterns/filter_*] --> RB
  PL[plan_cells.py: skycells touching the 60'x60' box,<br/>inputs via find_skycell_matches, 3x3 cell blocks] --> RB
  RB[run_block.py, one node per block:<br/>correct each L2 once onto NVMe:<br/>g·destripe(d − pattern) − o/PHOTMJSR] --> RC
  RC[run_cell.py per cell: MosaicPipeline<br/>skymatch skipped, outlier_detection + drizzle pixfrac 0.7,<br/>0.055″ skycell, no source_catalog] --> OUT[rc_deep1deg2/F*/cells/*_coadd.asdf]
```
Work folder: `R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084`, `W=$R/rc_deep1deg2`.

## Step 0: a bug found on the way, lost selfcal patterns
The satjump run saved selfcal patterns with `--selfcal-save $O/patterns`. roman-group-batch runs each filter as its own
one-group roman-mosaic, and roman-mosaic adds a per-group sub-folder only when one call holds several groups. So all
5 filters wrote `patterns/pattern_scaNN.fits` (no filter in the name or header) and the last one to finish won.
- Survivor = **F158** (SCA01 rms 0.0042029 DN/s, NFILES 209 = F158's `mosaic_selfcal.csv`). Moved to `patterns/filter_F158_n213/`.
- F087 never had patterns (4 pointings < 5, "too few pointings"), so its drizzle inputs get no pattern, the same as its mosaic.
- The mosaics are **not** affected: patterns are applied in memory before saving.
- **Fix** (`roman_group_batch.py run`): for roman-mosaic with > 1 planned group, each task gets
  `--selfcal-save <DIR>/<out_name>` (and `--selfcal-from <DIR>/<out_name>` if that folder exists).
- Rebuilt F184 / F129 / F106 with the same recipe, patterns only (cpun-2xlg, 16 CPU, 120 GB, 6 h):
```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
P=$R/mosaics_deep1deg2_satjump_20261211/patterns
sbatch --partition=cpun-2xlg --ntasks=1 --cpus-per-task=16 --mem=120G --time=6:00:00 --wrap "roman-mosaic --program 1084 \
  --l2-dir $R/l2 --group-by filter --groups 1 --destripe --selfcal --selfcal-mask strong --selfcal-only \
  --selfcal-save $P/filter_F184_n108 --saturated-as-jump --no-clean --workers 8 \
  --grid-from roman-grids/p01084_20261210_deep1deg2.json --out-dir $R/mosaics_deep1deg2_satjump_20261211/_selfcal_only"
# → 90423 (F184, --groups 1), 90424 (F129, --groups 3), 90425 (F106, --groups 4)
```

## Step 1: skycell plans (job 90426, array 0–4 = F087 F106 F129 F158 F184)
```bash
sbatch --partition=cpun-2xlg --array=0-4 --ntasks=1 --cpus-per-task=16 --mem=48G --time=2:00:00 \
  scripts/rc1084deep/plan_array.sh
# = python scripts/rc1084deep/plan_cells.py $M/<label>/mosaic_inputs.csv $R/l2 <F> 264.15836 73.12373 60 60 $W/plan_<F>.json --block 3
```

Result:

| filter | skycells | blocks | inputs per cell (median / max) | unique inputs per block (median) |
|---|---|---|---|---|
| F087 | 111 | 19 | 18 / 36 | 30 |
| F106 | 205 | 28 | 10 / 44 | 36 |
| F129 | 201 | 26 | 19 / 115 | 54 |
| F158 | 219 | 29 | 81 / 489 | 229 |
| F184 | 206 | 29 | 50 / 255 | 95 |

(F087 covers less sky, hence fewer cells.)

## Step 2: pilot, F158 block 11 (worst case), job 90441
Block 11 holds the 12-09 test cell 261p72x37y67 (481 inputs, so it can be compared directly) plus its 8 neighbours:
9 cells, 407–483 inputs each, 1239 unique L2. Exclusive mem-big-st node, 3 cells at a time:
```bash
sbatch --partition=mem-big-st --exclusive --ntasks=1 --cpus-per-task=48 --mem=0 --time=24:00:00 --job-name=rc-F158-b11 \
  --wrap "python -u scripts/rc1084deep/run_block.py $W/plan_F158.json 11 $M/filter_F158_n213/mosaic_inputs.csv \
          $M/patterns/filter_F158_n213 $W/F158 --par 3 --workers 24 --scratch /scratch"
```
To check: correction time, minutes and max RSS per cell (`$W/F158/_block_011.json`), and 261p72x37y67 vs the 12-09 `rc_ours`
(the only differences are the satjump-run offsets and destripe, which the 12-09 rc_ours did not have).
Then size the full arrays: 131 blocks over the 5 filters.

### Status (2026-12-11 evening)
- Pattern rebuilds done: F106 (90425, 33.7 min), F129 (90424, 56.2 min), F184 (90423, 107.3 min), 18 patterns each in
  `patterns/filter_<label>/`. All filters except F087 (none by design) now have their own patterns.
- Pilot 90441: 1239 L2 corrected onto NVMe in **4.6 min** (the 12-09 run spent most of its 3.4 h on S3 I/O); MosaicPipeline on the
  9 cells (3 at a time) is running, no cell finished after 1 h 44 min.
