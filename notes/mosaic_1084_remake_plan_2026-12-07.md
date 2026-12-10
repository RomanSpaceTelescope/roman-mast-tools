# Plan: re-make the 1084 (PFAC deep field) composites — 2026-12-07

Proposal only; nothing submitted. Based on notes/hips_color_match_1060_1061_2026-12-05.md
(§8 sky test, §10 v120 fits, §11 banding, §13 focal-plane dome) and the earlier 1084 runs
(notes/mosaic_1084_rerun_2026-11-08.md, notes/mosaic_background_patches.md,
notes/gw_corner_blocks_1084_f129_2026-12-01.md).

## Why not `--selfcal` again

`--selfcal` builds, per SCA, the median over pointings of each input on the detector grid,
then subtracts it. It is the right *idea* (§13: the background structure is fixed to the
focal plane), but done with the program's own data:

- 1084 dithers move each SCA by ≤ ~1 SCA width, so anything larger than the dither
  (sky gradient, faint extended light) is the same in every pointing and goes into the
  pattern: the large-scale part of the pattern is degenerate with the sky.
- Masking is weak (3σ above a first median, grow 2 px): galaxy halos survive and print
  dark holes (mosaic_background_patches.md).
- It mixes the pattern with whatever per-SCA pedestals `--sky` later solves.

The 1060/1061 work says instead: `--sky overlap --sky-anchor plane` (best of 5 variants),
`--destripe` optional, and remove the focal-plane dome **per exposure with a template
measured on other, sparse fields**.

## Plan

```mermaid
flowchart TD
  A[0. inventory: 1084 L2 per filter, romancal/CRDS version] --> B[1. baseline: overlap+plane mosaics, no selfcal]
  A --> C[2. sky templates per filter+SCA from sparse programs]
  C --> D[3. --sky-template in roman-mosaic]
  B --> E[4. compare: selfcal vs baseline vs template]
  D --> E
  E --> F[5. full re-make all filters + per-filter HiPS]
  F --> G[6. colour file + composite figures]
```

0. **Inventory** (login node): `roman-mosaic --program 1084 --group-by filter --list`;
   check every filter is on romancal ≥ 1.2.0 / CRDS ≥ roman_0104 (zp + L-flat then
   skipped per SCA automatically). Don't mix pre/post reprocessing (crds_conversion_change note).
1. **Baseline**, one filter first (F158, the deepest): `--sky overlap --sky-anchor plane
   --bin 1 --no-png`, no `--selfcal`, same grid `roman-grids/p01084.json`;
   `sbatch --ntasks=1 --cpus-per-task=<node> --exclusive` (not plain `--exclusive`, §7 trap),
   ≤ 3 jobs at once. Then `band_check.py` for the dome/stripe map in % of sky.
2. **Templates** (the §13 proposal, new script): 64×64 block medians per SCA of
   source-masked L2, minus each input's clipped sky, median over exposures *and programs*.
   1084 needs F087, F106, F129, F158, F184 — 1060/1061 do not cover F087/F129/F184, so find
   sparse programs that do. 1084 itself is sparse and has many exposures; build a
   1084-only template too, but use it only as a cross-check (same degeneracy as selfcal).
   Test additive vs multiplicative via programs with different sky levels.
3. **`roman-mosaic --sky-template FILE`** (default off): subtract a·T_sca per input before
   the sky solve; log `skytpl_a` in `mosaic_inputs.csv`.
4. **Decide on a crop** (like §8, 20′, F158 + F184): score selfcal (old), baseline, template
   with `score_variant.py` (sky rms, residual plane) + per-filter band maps + a faint-galaxy
   profile check (template must not eat halos). Money plot: 3 variants side by side at a hard stretch.
5. **Full re-make** of all five filters with the winner, each with its per-filter HiPS
   (the user combines them in Pixel Clarity / roman-zoom, §12). Also handle the GW
   corner blocks (gw_corner_blocks note) — mask them in `--clean`.
6. **Composite**: no pro reference for 1084, so reuse the §10 log-stretch form with
   hand-set lo/hi per filter; display-only deg-2 sky subtraction (§12) only if step 4 leaves a dome.

## Cost
Template build ≈ 1 h per filter per program on cpun-2xlg; F158 (185 exp) mosaic was 7.5 h
with 119 exposures, so budget ~12 h; others 1–4 h.

## Log

User decisions (2026-12-07): no other fields; build a sky template (step 2) only if the
baseline isn't enough; download all 1084 L2 to disk for fast prototyping.

### Step 0: inventory + download (done)

```mermaid
flowchart LR
  A[job 79496: --list + roman-asdf --no-dark] -->|'!= DARK' search ReadTimeout| X[cancelled]
  B[job 79497: roman-asdf per --filter] -->|fallback per --execution-plan, not needed| L[01084/l2/  7290 _cal.asdf]
```

```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
sbatch _runs/dl1084/dl2.sbatch    # job 79497: cpu-lg, 1 task, 8 CPU, 24G, 24h; 1 h 25 min
# inside, for F in F158 F184 F129 F106 F087:
roman-asdf --program 1084 --filter $F --kinds cal --sca-only --workers 8 \
  --output-root /mnt/smdc-rom-com-ops/rrn-ops/mrizzo
```

- The first attempt (job 79496, one search with `--no-dark`) hung: the `optical_element != DARK`
  search timed out at MAST. **One search per filter works** (each < 1 min).
- ~215 MB per SCA file, ~80 files/min with 8 workers. 3 files got a 403 (pre-signed URL
  expired, `X-Amz-Expires=0/1`) and succeeded on retry.
- All sampled F158 files: romancal 1.2.0, CRDS roman_0104 → zp table and L-flat skipped per SCA.

| filter | exposures | pointings | SCA files |
|---|---|---|---|
| F184 | 108 | 32 | 1944 |
| F158 | 213 | 48 | 3834 |
| F129 | 48 | 20 | 864 |
| F106 | 24 | 16 | 432 |
| F087 | 12 | 4 | 216 |

Plan 13 is rotated by ≈ −25° and spread up to ≈ 30′ from the plan-2 reference: that is
where the detector-vs-sky diversity comes from. F087 has 4 pointings (< 5 needed by `--selfcal`).

### Step 1: F158 crop test (done)

20′ box around the plan-2 reference (RA 264.3505, Dec 73.1844), local L2.

```bash
sbatch --partition=cpun-2xlg _runs/crop1084/crop.sbatch   # job 79599, array 0-3, 1 task, 16 CPU, 150G, 8h
scontrol update jobid=79599 partition=mem-big-st          # cpun-2xlg was full
# task i: roman-mosaic --program 1084 --l2-dir 01084/l2 --group-by filter --filter F158 \
#   --grid-from roman-grids/p01084.json --near 264.3505 73.1844 --radius 10 --bin 1 --no-png \
#   --max-mpix 1000 --out-dir 01084/skytest_crop/F158/<variant> <flags> [--selfcal-save <out>/patterns]
```

| task | variant | flags |
|---|---|---|
| 0 | selfcal_old | `--destripe --selfcal` (old 1084 recipe, sky = match) |
| 1 | overlap_plane | `--sky overlap --sky-anchor plane` |
| 2 | overlap_plane_selfcal | 1 + `--selfcal` |
| 3 | keep | `--sky keep` |

**Trap:** tasks 1–2 (`--sky overlap`) failed after 1 min: the 20′ F158 crop still needs
**342 GB scratch** (213 exposures, every input kept on disk) vs 86 GB `/tmp`. Re-run with scratch
on the S3 bucket (user's choice; job 79932 with `/dev/shm` was cancelled before it started):

```bash
sbatch --export=ALL,SCRATCH=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/tmp/crop1084 --array=1-2 \
  --partition=mem-big-st --ntasks=1 --cpus-per-task=16 --mem=150G _runs/crop1084/crop.sbatch   # job 79935 (adds --scratch-dir)
```
Full-field F158 with `--sky overlap` will need far more (plan: `--split` is not allowed with overlap; check bytes/px).

Run times (1790 input SCAs, 10911² px): keep 4.2 h, selfcal_old 5.4 h, overlap_plane 6.4 h,
overlap_plane_selfcal 6.9 h (overlap ones with scratch on S3; scratch cleaned up by roman-mosaic).

### Step 1 results: scoring (no pro image for 1084, so flatness only)

```bash
sbatch --partition=cpu-lg --ntasks=1 --cpus-per-task=4 --mem=48G --time=01:00:00 --job-name=score1084 \
  --wrap "python scripts/sky1084/score_crop.py 01084/skytest_crop/F158 notes/figures/sky1084/crop_f158"   # job 80357
```

```mermaid
flowchart LR
  M[4 crop mosaics] --> B16[16-px block medians] --> P[clipped plane fit] --> R[residual rms, plane amplitude]
  M --> B64[64-px blocks] --> R
  M --> N[pixel MAD in sky blocks = noise]
  M --> D[variant − keep, 64-px] --> G[what each method removed]
```

Sky level 0.118 MJy/sr. Numbers in 1e-3 MJy/sr (% of sky in brackets):

| variant | residual rms 16 px | rms 64 px | plane across crop | pixel noise |
|---|---|---|---|---|
| keep | 0.22 (0.19 %) | 0.20 | 0.12 | 0.86 |
| selfcal_old (`--destripe --selfcal`, sky match) | 0.14 | 0.12 | 0.49 | 0.77 |
| overlap + plane | 0.18 | 0.16 | **3.2 (2.7 %)** | 0.84 |
| **overlap + plane + selfcal** | **0.12 (0.10 %)** | **0.09** | 0.14 | **0.76** |

![crop money plot](figures/sky1084/crop_f158/crop_money.png)
![variant minus keep](figures/sky1084/crop_f158/crop_diff_vs_keep.png)
![selfcal patterns](figures/sky1084/crop_f158/patterns_overlap_plane_selfcal.png)

- **Overlap + plane + selfcal wins on every number.** Leftover sky structure is half of
  `keep`'s, and pixel noise is 11 % lower. Selfcal removes a fixed detector pattern that
  otherwise adds noise at the pixel scale too.
- **1084 is different from 1060/1061.** Selfcal works here because plan 13 is rotated by 25° and
  spread 30′, so each SCA sees different sky (8–22 pointings per SCA even in the crop). The
  patterns are the focal-plane dome of §13 (smooth top-to-bottom gradients, ±0.005–0.01 DN/s,
  rms 0.002) measured from the program itself. **No external template (step 2) is needed.**
- **Overlap + plane alone is worst on the plane** (2.7 % of sky across 20′). Without
  selfcal, the dome is a sky-fixed pattern that the overlap chain spreads into a ramp
  (diff map: large SCA-shaped blocks). Selfcal removes the dome first, so the overlap solve is clean.
- **Old selfcal (sky match)** is close (0.14) but leaves a 0.5e-3 plane and subtracts per-SCA
  medians, which eats extended light on a crowded SCA.
- `keep` shows SCA-shaped patches (top-left panel); every method removes them.
- **Pattern leaks:** WFI08 (bright star with spikes, bottom right) and WFI07/WFI09 (round
  galaxy-sized blobs) get sources into the pattern, because the source mask (3σ over a first
  median, grow 2 px) misses extended wings. In the mosaic each leak is a faint dark copy wherever
  that SCA lands (≈0.01 DN/s ≈ 1 % of sky). It should get smaller on the full field (more pointings per SCA).

### Step 1b: stronger selfcal source mask (user: fix masking before the full run)

New in `roman_mosaic.py` (opt-in, default unchanged):

| option | what it means |
|---|---|
| `--selfcal-mask basic` | old behaviour: 3σ over the first median, grown 2 px |
| `--selfcal-mask strong` | 3σ grown 2 px, ≥5σ grown 4 px; a ±64-px box around every ≥ 1000σ core (star wings, spikes); 16-px blocks of extended light above 3σ of the block-median spread masked (+1 block); then a **second pass** with the residual taken about the first pattern, so leaked sources no longer hide in the reference |
| `--selfcal-only` | measure and save the patterns (`--selfcal-save`), no mosaic; apply later with `--selfcal-from` (minutes, not hours, to iterate on the mask) |

```mermaid
flowchart TD
  S[per-pointing means of one SCA] --> F[first median over pointings]
  F --> R1[r = mean − reference]
  R1 --> P[point sources: local 3σ, grow 4 px]
  R1 --> B[≥1000σ cores → ±64 px box]
  R1 --> E[16-px block medians > 3σ → extended mask]
  P & B & E --> M[NaN in the pointing mean]
  M --> MED[median over pointings = pattern]
  MED -->|pass 2: reference = pattern| R1
  MED --> OUT[pattern_scaNN.fits]
```

Synthetic check (one 4088² SCA, σ = 0.01 noise, a bright power-law star and a 60-px
Gaussian blob at 0.4σ per pixel): basic leaves 0.017 in the star wing (r = 30–150 px) and 0.003
in the blob; strong leaves nothing in either (13 % of pixels masked in this extreme case).

Crop test (same 20′ box), patterns then mosaic:

```bash
COM="--program 1084 --l2-dir 01084/l2 --group-by filter --filter F158 --grid-from roman-grids/p01084.json \
     --near 264.3505 73.1844 --radius 10 --bin 1 --no-png --max-mpix 1000"
S=--scratch-dir /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/tmp/crop1084
O=01084/skytest_crop/F158/overlap_plane_selfcal_strong
# job 80391: mem-big-st, 1 task, 16 CPU, 150G, 3h
sbatch ... --wrap "roman-mosaic $COM --selfcal --selfcal-mask strong --selfcal-only --selfcal-save $O/patterns --out-dir $O $S"
# job 80392 (afterok:80391): mem-big-st, 1 task, 16 CPU, 150G, 10h
sbatch ... --wrap "roman-mosaic $COM --sky overlap --sky-anchor plane --selfcal-from $O/patterns --out-dir $O $S"
```

#### Strong mask: v1–v3 failed, v4 works (patterns-only tests on WFI07/08/09/12, `--scas 7,8,9,12 --selfcal-only`)

| version | rule that broke | measured (WFI07/08/09/12) |
|---|---|---|
| v1 (job 80391, all SCAs) | 16-px "extended" blocks vs their own (tiny) noise: the dome itself was masked | 0.1–11 % |
| v2 (job 80496) | ±64-px boxes around ≥ 30σ cores: per-pointing means are so deep that every galaxy is ≥ 30σ | 1–27 % |
| v3 (job 80524) | boxes at ≥ 1000σ still set off by single hot pixels / CR residues (17–20 % of every SCA); extended blocks run away in pass 2 | 0–99.6 % |
| **v4 (job 80580)** | pass 1 = basic; pass 2 on a 3×3-median + 9×9-boxcar smoothed residual about pass-1 pattern: > 3σ grown 4 px, ±64-px box at > 300σ | **88.5 / 99.3 / 99.1 / 99.6 %** |

v4 pass-2 masks 7–12 % (bright boxes 0.3–0.8 %). Pattern rms basic → strong: WFI07 0.0018 → 0.0014,
WFI08 0.0033 → 0.0022, WFI09 0.0020 → 0.0017, WFI12 0.0019 → 0.0019 (unchanged: the dome is kept).
The "basic − strong" column is exactly the WFI08 star + spikes and the WFI07/09 halos:

![basic vs strong v4](figures/sky1084/crop_f158/patterns_basic_vs_strong_v4.png)

Full crop with v4 (all 18 SCAs): job 80627 (`--selfcal-only --selfcal-mask strong`, mem-big-st 16 CPU 150G 3h)
→ job 80628 (afterok; `--sky overlap --sky-anchor plane --selfcal-from`, mem-big-st 16 CPU 150G 10h).

### L3 route (user, 2026-12-07: "make a mosaic just using L3 products in parallel")

L3 tile = one visit × one filter × one skycell (5000² px, 0.055″/px, romancal 1.2.0, sky kept:
skymatch levels measured, `subtracted = False`; `weight` = inverse variance). 1084 tiles:
F158 5021, F184 1331, F129 771, F106 565, F087 111, mostly projection cell 261p72 (+270p72, 259p76).

```bash
# downloads, one job per filter: cpu-lg, 1 task, 8 CPU, 16G, 6h (jobs 80511–80515)
roman-asdf --program 1084 --filter $F --kinds coadd --workers 8 --output-root /mnt/smdc-rom-com-ops/rrn-ops/mrizzo
# deep combine: index (login) → tile array (cpu-lg, 2 CPU 8G per task) → merge per filter (mem-big-st, 4 CPU 200G)
scripts/l3mosaic/run_l3deep.sh F087 10          # tile 80542, merge 80543
scripts/l3mosaic/run_l3deep.sh F106,F129 40     # tile 80583, merge 80584/80585
```

```mermaid
flowchart LR
  I[index: tiles by filter + skycell] --> T[tile task: per skycell, Σw·d, Σw, Σw·(d − visit sky) at bin 2]
  T --> M[merge: paste on 261p72 grid, reproject other cells]
  M --> K[_keep.fits]
  M --> S[_tilesky.fits]
```

F087 (1 visit, 111 skycells): 40 s per tile task, 7 min merge, 34300 × 27100 px at 0.11″/px.
Block-median spread (16-px blocks): keep 2.2 % of sky, tilesky 1.2 % (L2 + selfcal crop: 0.10 %).
**L3 tiles keep the per-SCA sky steps** (skymatch not subtracted), so a tile-level combine can't
remove them; tilesky removes the footprint gradient but adds skycell-square steps.

![F087 L3](figures/sky1084/l3deep/ql_F087.png)

#### 2026-12-08: S3 scratch lost a file

- Strong-mask patterns, all 18 SCAs (job 80627): done in 1 h 10 min.
- Crop mosaic with them (job 80628, scratch on S3): **failed after 6 h 31 min** in the last step:
  `FileNotFoundError: .../tmp/crop1084/roman_mosaic_*/overlap/00673.npy`. The S3 mount lost a
  saved input window. Earlier windows may have been missed silently, so **S3 is not safe as
  `--sky overlap` scratch**; the first two overlap crops (79935) finished, but treat them with care.
- Re-run with RAM scratch on a whole node:

```bash
sbatch --partition=mem-big-st --exclusive --ntasks=1 --cpus-per-task=48 --mem=0 --time=12:00:00 \
  --wrap "roman-mosaic $COM --scratch-dir /dev/shm --sky overlap --sky-anchor plane --selfcal-from $O/patterns --out-dir $O"   # job 81889
```

L3: F158 downloaded (5021 tiles, 1.72 TB, 93 min); re-merges with the canvas fix done
(F087 9 min, F106 43 min, F129 44 min, F184 40 min). F158: `run_l3deep.sh F158 100` (tile 81890, merge 81990).

#### L3 route dropped (user, 2026-12-08)

Cancelled F158 tile/merge (81890, 81990) and the F184 quick look (81991). Lesson: MAST L3 visit coadds
keep per-SCA sky steps (skymatch measured, not subtracted), so any tile-level combine sits at
≈ 1 % of sky (F087/F106/F129: tilesky 1.15–1.2 %, keep 1.7–2.7 %) vs 0.10 % for L2 + selfcal + overlap.
More visits do not fix it. Fast (10–45 min per filter once on disk), good only as a quick look.
Code kept in `scripts/l3mosaic/` (l3_deep.py, run_l3deep.sh, quicklook.py); L3 files in 01084/l3 (2.7 TB)
and products in 01084/l3deep can be deleted.

#### 2026-12-09: strong-mask crop done

Job 81889 (RAM scratch, whole mem-big-st node) **completed** in 4 h 40 min (load 230 min, then overlap
solve over 381 739 SCA pairs, mosaic + HiPS): 10911² px, 1790 inputs, 0 left out →
`01084/skytest_crop/F158/overlap_plane_selfcal_strong/`. RAM scratch works where S3 scratch failed.
Re-scoring all variants (incl. this one):

```bash
sbatch --partition=cpu-lg --ntasks=1 --cpus-per-task=4 --mem=48G --time=01:00:00 --job-name=score1084 \
  -o _runs/crop1084/score_%j.out \
  --wrap "python scripts/sky1084/score_crop.py 01084/skytest_crop/F158 notes/figures/sky1084/crop_f158"   # job 83895
```

#### 2026-12-09: guide-window corner blocks now always bad (user decision)

`roman_fits.stack_dq_classes` (the DQ step shared by roman-stack, roman-mosaic and `--selfcal`) now
marks `roman_clean.GW_CORNER_BOXES` bad on every full 4088² SCA, with or without `--clean`:
2016 px per SCA (0.012 %), filled by other dithers. Before, only `--clean` masked them, and no
crop run here used `--clean`, so all crop mosaics and patterns so far contain the junk block.
Checked: synthetic SCA → 2016 bad px at both corners, none elsewhere; 25 stack/clean/mosaic tests pass.

```mermaid
flowchart LR
  L[L2 SCA] --> D[stack_dq_classes: DQ bad bits + NaN + GW corner boxes] --> W[weight 0] --> M[mosaic / selfcal pattern]
```

#### 2026-12-09: strong mask scored (job 83918, mem-big-st 4 CPU 64G, 1 min 40 s)

`score_crop.py` now scores whichever variants exist and adds `crop_basic_vs_strong.png`
(job 83895 had the old fixed list and skipped the new one). Same units as above (1e-3 MJy/sr, sky 0.118):

| variant | rms 16 px | rms 64 px | plane across crop | pixel noise |
|---|---|---|---|---|
| overlap + plane + selfcal (basic) | 0.117 (0.099 %) | 0.094 | 0.14 | 0.762 |
| **overlap + plane + selfcal (strong v4)** | **0.087 (0.074 %)** | **0.074** | 0.28 | **0.754** |

![basic vs strong](figures/sky1084/crop_f158/crop_basic_vs_strong.png)

- Strong mask: **−25 % sky structure** at 16 px, −21 % at 64 px, −1 % pixel noise. Best on all but the plane.
- The plane across 20′ doubles (0.14 → 0.28e-3 = 0.24 % of sky); still 11× smaller than overlap + plane alone.
- basic − strong (right panel) = 0.115 % of sky rms: the leaked galaxy halos/star (dark blobs where
  basic over-subtracted) plus a large-scale ±0.3 % component, i.e. strong also keeps more of the large-scale
  pattern difference that the plane fit then absorbs.
- **Winner for the full re-make: overlap + plane + selfcal with `--selfcal-mask strong`** (plus the new
  always-on GW corner mask; patterns must be re-made since 80627 predates it).

#### 2026-12-09: dark horizontal streaks → notes/mosaic_1084_remake_plan_2026-12-09_streaks.md (bright-star row offsets; fix = --destripe)

#### 2026-12-09: vs the old full-field `mosaics_selfcal/filter_F158_n185` (2026-11-08 run)

Old = 185 exposures, pre-reprocessing L2, `--selfcal` (basic, ≥5 pointings) `--destripe` `--sky match`
`--clean badpix+desaturate`, zp table 2026-11-06 (header MOS* keys). Same p01084 grid and CRVAL, so cut
to the crop at x0 = 17172, y0 = 11558 (`scripts/sky1084/cut_old.py`), then scored with the rest:

```bash
sbatch --partition=mem-big-st --ntasks=1 --cpus-per-task=4 --mem=64G --time=01:00:00 --job-name=score1084 \
  --wrap "python scripts/sky1084/cut_old.py <old bin1> <strong bin1> 01084/skytest_crop/F158/old_mosaics_selfcal_n185 \
          && python scripts/sky1084/score_crop.py 01084/skytest_crop/F158 notes/figures/sky1084/crop_f158"   # job 83925, 1 min 36 s
```

Old sky is 7.8 % higher (0.1269 vs 0.1183 MJy/sr: old CRDS + old zp table), so compare in % of each one's sky:

| | sky structure 16 px | 64 px | plane across 20′ | pixel noise |
|---|---|---|---|---|
| old n185 (11-08) | 0.116 % | 0.105 % | 0.47 % | 0.647 % |
| new strong (n213) | **0.074 %** | **0.062 %** | **0.24 %** | **0.637 %** |

![money plot, 6 variants](figures/sky1084/crop_f158/crop_money.png)

- New is **36 % flatter** at 16 px, 41 % at 64 px, and has half the plane.
- Pixel noise only −1.5 % although new has 15 % more exposures (√ → −7 % expected): the old `--clean`
  and `--destripe` lower the noise; part of the gain from more data is spent elsewhere. Not a like-for-like noise test.
- The money-plot stretch is set by `keep`'s sky σ, so the old panel looks darker only because its sky is higher.

#### 2026-12-09: two-pass sky (user: try it; science-quality tiles, so no `--clean`)

Why: `--sky overlap` scratch = 8 bytes per input pixel (342 GB for the 20′ crop; the full field would be
several TB), but the solve uses only 8×8 block values. New in `roman_mosaic.py`:

```mermaid
flowchart LR
  subgraph P1[pass 1: --sky overlap --sky-solve-only]
    S1[stream + resample] --> V[8x8 block values only] --> SO[pair fits → offsets o, gains g] --> CSV[mosaic_inputs.csv]
  end
  subgraph P2[pass 2: --sky keep --sky-offsets CSV]
    S2[stream] --> AP[g·data − o per input] --> R[resample + accumulate] --> MOS[mosaic, splittable]
  end
  CSV --> AP
```

Unit tests (tests/test_roman_mosaic_twopass.py): no files in pass 1; m·(g·d − o) = one-pass apply to 2e-6 with a
fractional mask; CSV loading. Real-data check on the crop, same flags as job 81889, both passes on an ordinary
node (cpun-2xlg, 8 CPU, 48 GB, default 3 workers):

```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
J1=$(sbatch --parsable --job-name=twopass1 --export=ALL,PASS=1 _runs/crop1084/twopass.sbatch)   # 83948 (cancelled, --workers 3: 9 s/input) → 83957 with --workers 8
sbatch --job-name=twopass2 --dependency=afterok:$J1 --export=ALL,PASS=2 _runs/crop1084/twopass.sbatch   # 83949 → 83958
# PASS=1: roman-mosaic $COM --sky overlap --sky-anchor plane --sky-solve-only --out-dir skytest_crop/F158/twopass_solve
# PASS=2: roman-mosaic $COM --sky keep --sky-offsets skytest_crop/F158/twopass_solve --out-dir skytest_crop/F158/twopass_strong
# COM = crop flags above + --selfcal-from overlap_plane_selfcal_strong/patterns
```

Expected: offsets ≈ job 81889's `sky_offset` and the mosaic ≈ 81889's, except in the GW corner blocks (now always
masked; 81889 predates that). Two-pass does **not** fix the bright-star row streaks (those are in the inputs).
