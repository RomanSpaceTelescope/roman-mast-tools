# Workflow: mosaics from MAST's L3 visit coadds, next to our own

MAST serves every imaging visit, per filter, as an **L3 visit coadd**. It is
romancal's own mosaic of the visit's L2 files: flux, sky matching, outlier
(cosmic-ray) detection and drizzle. It comes as ~100 *skycell* tiles of
5000 × 5000 px at 0.055″/px. `roman-mosaic --l3` puts those tiles on a
roman-mosaic grid. Several visits become one mosaic, in the same folder
layout as a mosaic made from the L2 files. With `--grid-from` both land on the
**same pixels**, so they compare pixel by pixel.

This page:
1. makes an L3 mosaic of 6 visits of a deep field (1084);
2. puts the L3 coadd of one visit side by side with `roman-mosaic` on the
   same visit's L2 files, in a deep field (1084) and in the core of M13 (1055);
3. lists what differs, with numbers.

Run on 2026-11-21 in an 8 GB container (10 cores, no SLURM), with
`.venv-scratch` and production MAST. Every command was run as shown.
Reference: [stacks-and-mosaics.md](../reference/stacks-and-mosaics.md#mosaics-from-masts-l3-visit-coadds-roman-mosaic---l3).

<p align="center"><img src="../img/l3_vs_l2_1084_panels.jpg" width="900" alt="L3 coadd vs roman-mosaic on the same grid, 1084 F158"></p>

*The money plot. One visit of 1084 (pass 2, F158, 12 exposures at 4
pointings), 3′ × 3′, north up, on one grid. Left: MAST's L3 visit coadd
through `roman-mosaic --l3`. Middle: `roman-mosaic` on the 12 L2 exposures.
Right: L3 − ours, each minus its own sky. Circles: ≥ 30σ detections found
only in our mosaic (403, mostly one-pixel cosmic rays and hot pixels that
romancal's outlier detection removed). Squares: found only in L3 (43).
Bottom: the yellow box enlarged. The white dots in the middle panel are the
spikes. Stars agree to 2 % in flux and 4 mas in position.*

```mermaid
flowchart LR
    L["roman-mosaic --l3 ... --list<br/>(visit coadds, tiles, groups)"] --> G["roman-mosaic --l3 ... --near --radius<br/>--write-grid grid.json<br/>(nothing streamed)"]
    G --> M3["roman-mosaic --l3 --grid-from grid.json<br/>(L3 tiles → mosaic folder)"]
    G --> M2["roman-mosaic --grid-from grid.json<br/>(L2 SCAs → mosaic folder)"]
    M3 --> C["scripts/docs/compare_l3_mosaic.py<br/>panels, star fluxes, centroids,<br/>one-image-only detections, sky"]
    M2 --> C
    M3 --> H["&lt;label&gt;_hips/ → Pixel Clarity,<br/>--zoom → browser"]
```

## 0. Setup

```bash
cd roman-mast-tools                         # repo root
export MAST_API_TOKEN=$(cat mast_api_token.txt)
OUT=~/runs/l3                               # any folder; ~1 GB here
```

## 1. Which L3 visit coadds cover a position?

```bash
roman-mosaic --l3 --program 1084 --pass 2 --filter F158 \
    --near 264.286 73.050 --radius 1.5 --list
```

```
  #  Visit ID              Prog  EP  Pass  Seg  Obs  Vis  Filter   Tiles          RA         Dec   ExpTime  Start (UTC)
  1  0108402002001001001   1084   2     2    1    1    1  F158       109   264.28838   +73.15212    1787.9  2026-10-01T10:26:43
  2  0108405002001001001   1084   5     2    1    1    1  F158       102   263.84417   +73.08358    1794.5  2026-10-07T04:13:58
  ...
roman-mosaic --l3: 8 visit coadd(s) → 1 mosaic(s) by dither
  1. prog01084_filter_F158_l3field01: 8 visit coadd(s), 60 tile(s) near the position
     - r01084_p_v02002001001001_f158   10 tiles  centre RA 264.2483 Dec +73.0651  ...  2026-10-01T10:26:43
     ...
```

(the list above was for `--radius 4`). Pass 2 of 1084 revisits this field
in 8 visits over six weeks (execution plans 2, 5, 6, 8, 10). The "tiles near
the position" are a first cut on MAST's tile centres. The run keeps only the
tiles that reach the grid.

## 2. One mosaic of six visit coadds

```bash
roman-mosaic --l3 --program 1084 --pass 2 --filter F158 \
    --near 264.286 73.050 --radius 1.5 --out-dir $OUT/six
```

2.2 min, 1.1 GB peak RAM: 6 visit coadds × 2 tiles. The 8 listed visits
became 6, because two had no tile on the 3′ grid. The log shows each tile and
its offset to the visit's other tiles:

```
[1/6] r01084_p_v02002001001001_f158: 2 tile(s) on the grid, centre offset dx=0" dy=0"
  tile 01 261p72x65y63: 1638x673 px on the grid, 1.02 Mpx new, sky 0.11814, W 6.96e+04
  tile 02 261p72x66y63: 1638x1190 px on the grid, 1.66 Mpx new, sky 0.11856, W 1.301e+05, offset -0.00318 to the visit's other tiles (160983 px)
  visit coadd 1/6 done: 2 tile(s) used, sky 0.11856 (subtracted); 0.5 min so far
...
prog01084_filter_F158_l3field01_n06: 1638x1638 px, 12 L3 tile(s) used, covered 3 Mpx, ≥2 visits on 100.0%, 2.2 min
```

<p align="center"><img src="../img/mosaic_l3_1084_6visits.jpg" width="640" alt="roman-mosaic --l3: 6 visit coadds of 1084 F158"></p>

*Six L3 visit coadds of 1084 F158 (2026-10-01 → 11-06) on one 0.11″/px
grid: `<label>_bin1.png` as written. The folder also has the full-resolution
tiles, the NEXP map (5–6 visits per pixel) and a HiPS for Pixel Clarity.*

### Why the tile offsets matter

The first version of this tool put each visit's tiles down as they came. It
showed a sky step along every tile edge: 0.0035 MJy/sr, about 3 % of the
sky, across the whole mosaic. The cause is in MAST's products. **Each
skycell tile is made from the L2 files that touch it, and sky-matched on its
own.** Two neighbouring tiles of visit `0108402002001001001` were built from
18 and 24 L2 files, 12 of them shared. On their shared 200-px margin the pixels
are the same up to a constant:

```
common px 997525, identical 0.000
diff median -0.00360 MJy/sr, MAD 0.00000, sky1 0.13413 sky2 0.13773
weight ratio median 1.0000
members 18 24 shared 12
```

So `roman-mosaic --l3` measures that constant where a tile meets the visit's
tiles already on the grid, and removes it. In the six visits above it was
−0.0032 to +0.0068 MJy/sr (`tile_offset` in `mosaic_inputs.csv`), with a
scatter of ≤ 2e-5 MJy/sr. A stitched view from `roman-fits --coadd --to
mosaic` keeps the steps.

## 3. Side by side: the L3 coadd and our own mosaic of the same visit

Plan one grid from the L3 tiles, then make both mosaics on it. For a fair
comparison of the *mosaic step*, both are made without the WFI flux-scale
correction and the L-flat. L3 has neither, and by default roman-mosaic
applies them to L2 inputs (per SCA) and to L3 (the filter level only).

```bash
V=0108402002001001001
roman-mosaic --l3 --visit-id $V --filter F158 --near 264.286 73.050 --radius 1.5 \
    --write-grid $OUT/A/grid.json                                   # 27 s
roman-mosaic --l3 --visit-id $V --filter F158 --grid-from $OUT/A/grid.json \
    --no-zp-correction --no-hips --out-dir $OUT/A/l3                # 45 s, 1.0 GB
roman-mosaic --visit-id $V --filter F158 --group-by none --grid-from $OUT/A/grid.json \
    --no-zp-correction --no-flat-correction --no-hips --out-dir $OUT/A/l2   # 3.6 min, 1.9 GB
python scripts/docs/compare_l3_mosaic.py $OUT/A/l3/*/ $OUT/A/l2/*/ --out $OUT/cmp --name A_1084
```

The comparison script detects sources (≥ 30σ) in both images and matches
them within 1.5 px. On isolated matched stars fainter than AB 19 (brighter
cores saturate), it measures 0.44″-radius aperture fluxes with a local
annulus sky, and 2-D Gaussian centroids. It also measures the sky in
source-masked 64-px blocks.

<p align="center"><img src="../img/l3_vs_l2_1084_stats.jpg" width="900" alt="star flux ratio, centroid offsets, sky blocks"></p>

*Left: aperture flux L3 / ours against magnitude. Red: brighter than AB 19,
not used. Middle: centroid offsets. Right: the sky in 64-px blocks, minus
the median, in both mosaics. The same pattern is in both: it's on the sky
(faint galaxy halos and the bright stars' wings), not made by either
pipeline.*

### Results

| | 1084, deep field (§ 3) | M13 core (§ 4) |
| --- | --- | --- |
| box, grid | 3′ × 3′, 1639² px at 0.11″ | 2′ × 2′, 1093² px |
| inputs | L3: 2 tiles; ours: 12 exposures (12 SCA files) | L3: 2 tiles; ours: 8 exposures (14 SCA files) |
| run time, peak RAM | L3 45 s, 1.0 GB; ours 3.6 min, 1.9 GB | L3 71 s, 1.0 GB; ours 4.2 min, 2.1 GB |
| tile offset inside the visit | −0.0032 MJy/sr | −0.0090 MJy/sr |
| star flux L3 / ours (isolated, r = 0.44″) | **0.978 ± 0.013** (323 stars, AB 19–25) | **0.958 ± 0.058** (225 stars, AB 17–21) |
| centroid offset L3 − ours (median, MAD) | (+3.6, −3.5) mas, 2.6 mas | (−1.0, −0.5) mas, 11 / 9 mas |
| ≥ 30σ detections in ours only / L3 only | 403 / 43 | 1940 / 415 (crowding: see below) |
| sky (clipped median), L3 / ours | 0.1335 / 0.1579 MJy/sr (0.85) | 2.72 / 2.60 MJy/sr (1.05; cluster light) |
| sky flatness, rms of 64-px blocks | 1.03e-3 / 1.02e-3 MJy/sr | no source-free blocks |

What this shows:

- **Positions agree to a few mas.** L3 is on Gaia through romancal's tweakreg,
  and our mosaic is on the L2 WCS (also Gaia-aligned) plus our own
  registration. A mean offset of (+3.6, −3.5) mas with 2.6 mas scatter is
  0.03 px.
- **L3 stars are 2 % fainter.** This is the same bias PR #132 found by
  running romancal's mosaic pipeline itself. Its default inverse-variance
  weights are per pixel, rebuilt from err² − Poisson variance, so a star's
  brighter pixels get less weight. roman-mosaic gives each input one weight.
- **L3 has no cosmic rays, and our mosaic has hundreds.** romancal's outlier
  detection removes them. roman-mosaic has none (its `--clean` only masks
  known bad pixels). This is roman-mosaic's main weakness in this comparison.
- **The sky level differs; its flatness doesn't.** The L3 sky is 15 % lower.
  romancal's sky matching keeps the lowest input's level, and roman-mosaic's
  `--sky match` keeps the median input. In 64-px blocks the two skies have the
  same rms and the same pattern.
- **L3 pixel noise is lower.** L3 is drizzled at 0.055″ and block-averaged
  ×2 here. Ours is bilinear at 0.11″. Both smooth the noise in different
  ways, so neither pixel σ is the depth. Use aperture noise
  (`roman-stack-depth`) to compare depth.

## 4. A crowded field: the M13 core (1055)

```bash
V=0105501001001003001
roman-mosaic --l3 --visit-id $V --filter F146 --near 250.4235 36.4613 --radius 1.0 \
    --write-grid $OUT/B/grid.json
roman-mosaic --l3 --visit-id $V --filter F146 --grid-from $OUT/B/grid.json \
    --no-zp-correction --no-hips --out-dir $OUT/B/l3
roman-mosaic --visit-id $V --filter F146 --group-by none --grid-from $OUT/B/grid.json \
    --no-zp-correction --no-flat-correction --no-hips --out-dir $OUT/B/l2
python scripts/docs/compare_l3_mosaic.py $OUT/B/l3/*/ $OUT/B/l2/*/ --out $OUT/cmp --name B_m13 --mag-min 17
```

<p align="center"><img src="../img/l3_vs_l2_m13_panels.jpg" width="900" alt="L3 coadd vs roman-mosaic, M13 core F146"></p>

*The M13 core, 2′ × 2′, F146, one visit (8 exposures), the same layout as
the 1084 plot. The L3 coadd (left) has black squares in some bright-star
cores (bottom of the zoom). These are bad pixels that romancal's default DQ
mask keeps, as PR #132 found by running romancal itself. Our mosaic masks
them and fills saturated cores (`--clean`). The difference image is mostly
PSF shape: L3 cores are sharper (red in the middle, blue around), because it
is drizzled at 0.055″ and our mosaic is bilinear at 0.11″.*

L3 took 71 s, ours 4.2 min (2.1 GB peak). The table in § 3 has the
numbers. In a field this crowded:

- The "detections in one image only" are mostly blends that the two
  images split differently (sharper L3 cores make more peaks), not cosmic
  rays. Use them in sparse fields only.
- The flux ratio of isolated stars, 0.958 ± 0.058, is much closer to 1 than
  the 0.747 that PR #132 measured with romancal's default settings on the
  same observation (8 exposures, 1′ box). MAST's production settings evidently differ from romancal's
  defaults, or from the tutorial PR #132 followed. The ratio rises
  above 1 towards AB 17, where cores start to saturate.
- Centroids agree to 1 mas on average.
- No 64-px block is free of stars, so there is no sky-flatness number.

## 5. Look at it in Pixel Clarity or a browser

An L3 mosaic folder is an ordinary roman-mosaic folder:

```bash
# re-render with another stretch, no MAST
roman-mosaic --from-tiles $OUT/six/prog01084_filter_F158_l3field01_n06 --stretch sqrt --hi-pct 99.9
# browser zoom
roman-zoom $OUT/six/prog01084_filter_F158_l3field01_n06
# HiPS (written by default): open <label>/<label>_hips in Pixel Clarity, or serve it for Aladin Lite
python -m http.server -d $OUT/six/prog01084_filter_F158_l3field01_n06/prog01084_filter_F158_l3field01_n06_hips
```

An L3 mosaic and an L2 mosaic on one `--grid-from` grid also work as two
layers in Pixel Clarity, or as channels of `roman-zoom --color-json`.

## Things to know

- **Which to use.** L3 is quicker: 2 tiles instead of ~20 SCA files for a
  3′ box, and 45 s instead of 3.6 min here. It is also free of cosmic rays.
  Its sky is per skycell (fixed here), its star fluxes are ~2 % low, its
  flux scale has no per-SCA correction, and only romancal's choices are
  available. Make your own from L2 when you need photometry at the 1 %
  level, the per-SCA flux-scale correction, the L-flat, `--selfcal`,
  `--destripe` or `--sky overlap` between SCAs.
- **Flux scale.** By default the L3 mosaic gets the filter level of the WFI
  flux-scale correction (×0.884 for F158). The per-SCA steps stay as MAST made
  them: PR #236 found 0.26 mag for SCA 1 in 1084 F158.
- **Saturated stars.** L3 cores are what romancal left. Our L2 mosaic fills
  them with `--clean` (on by default), so bright-star cores differ (the red
  points in the flux plot).
- **Not tested:** visit coadds that straddle two projection cells (the code
  keeps one copy per visit, but no real case was run), `--sky overlap` on real
  L3 data (it needs overlapping visits with different skies; the synthetic
  test passes), and whole-visit mosaics (~100 tiles, ~20 GB to stream; use
  SLURM).
