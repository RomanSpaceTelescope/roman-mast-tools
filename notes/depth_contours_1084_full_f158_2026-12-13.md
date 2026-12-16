# PID 1084 F158 depth contours over the full-coverage mosaic (2026-12-13)

Goal: depth contours for F158 to load as overlays in Pixel Clarity, over `mosaics_full_satjump_20261212` (array 90866).
Change from the 12-11 deep-box set (notes/handoff_1084_depth_contours_2026-12-11.md): depth is modelled from **exposure time**,
not NEXP, so 601 s exposures count as 2.04 short ones (F158 = 189 × 294.11 s + 24 × 600.87 s).

```mermaid
flowchart LR
  T[tiles NEXP + footprints] --> E[exptime_map.py: t per 0.88″ px] --> N[N_eff = t / 294.11 s]
  B[deep-box qa blocks.csv: σ_ap vs N] --> FIT[log σ = a + b log N, b = −0.345] --> D
  N --> D[depth5 = −2.5 log(5σ·Ω·1e6/apcorr/3631)] --> R[fine .reg 0.25 mag / coarse .reg 0.5 mag]
```
```bash
source ~/env.sh; M=$R/mosaics_full_satjump_20261212; Q=$R/mosaics_deep1deg2_satjump_20261211/qa
sbatch -p cpun-2xlg --ntasks=1 --cpus-per-task=4 --mem=64G --time=2:00:00 --wrap "python scripts/depth1084/exptime_map.py $M $M/exptime_maps 8 && \
  python scripts/depth1084/depth_contours_t.py $M/exptime_maps/exptime_filter_F158_n213_bin8.fits $Q/filter_F158_n213_blocks.csv \
  $Q/filter_F158_n213_apcorr.json F158 $M/depth"      # job 91856, ~5 min
```
Outputs in `$M/depth/`: `depth_F158_coarse.reg` (5 levels 26–28, 229 polygons, 0.33 MB, the one to load), `depth_F158.reg`
(9 levels, 1195 polygons, 4.3 MB), `depth5_F158_bin8.fits` (open it and use Pixel Clarity contours), area json, money plot.
Also all-filter exposure-time maps in `$M/exptime_maps/` (F158 max 64 714 s = 18.0 h, 2.05 deg²).

![](figures/rc1084full/depth_F158_money.png)

Area deeper than m (deg²): 26.0: 2.05, 26.5: 1.43, 27.0: 0.63, 27.5: 0.46, 27.75: 0.33, 28.0: 0.093. Deepest 28.11.

Caveats: noise model fitted in the deep box only (slope −0.345, shallower than the QA −0.42 because of √N weights); r = 0.33″ + STPSF-like
apcorr (deep tiles have a broader PSF, notes/phot1084_deep_2026-12-11.md); small rectangles in the shallow part are SCA gaps/footprint edges.

## 2026-12-14: publication figure with filter overlaps (paper Fig. `fig:depthmap`)

```mermaid
flowchart LR
  TL[F158 tiles] --> B8[bin-8 image, NaN-aware mean] --> RP
  DM[depth5_F158_bin8.fits] --> SM[smooth in flux space, σ=36 px ≈ 32″] --> RP[reproject to north-up TAN]
  EX[exptime F106/F129/F184 bin8] --> CL[coverage > 0, closed over gaps, ∩ F158] --> RP
  RP --> FIG[contours 27/27.5/28 + F158 edge + nested filter outlines]
```
```bash
source ~/env.sh; M=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/mosaics_full_satjump_20261212
sbatch -p cpun-2xlg --ntasks=1 --cpus-per-task=4 --mem=64G --time=1:00:00 -o _runs/figdepth_%j.out --wrap \
 "python scripts/paper1084/fig_depth_f158.py $M/filter_F158_n213 $M/depth/depth5_F158_bin8.fits \
  $M/depth/area_deg2_deeper_than_F158.json notes/figures/paper1084/fig_depth_F158 $M/exptime_maps"   # job 93318, ~5 min
```
It also writes `$M/filter_F158_n213/filter_F158_n213_bin8.fits` (first run, job 93315).

![](figures/paper1084/fig_depth_F158.png)

Lessons: (1) the raw depth map gives a 26.5 contour around every SCA gap, so smooth by about 30″ and drop the 26.0/26.5 levels.
The F158 edge stands in for 26. (2) F106/F129/F184 share nearly one footprint (1.40/1.38/1.40 deg²), so draw them nested
(thick grey, medium green, thin dashed purple) instead of with separate dash patterns. Iterations: job 93315 (not north-up),
93316 (north-up), 93317 (dashed overlaps, unreadable), 93318 (final).

## 2026-12-14: area vs depth, all five filters (paper Fig. `fig:deparea`)

```mermaid
flowchart LR
  EX[exptime_filter_F*_bin8.fits] --> DM[depth_contours_t.py per filter, own blocks.csv noise law] --> D5[depth5_F*_bin8.fits]
  D5 --> C[cumulative area A(m5 >= m), sorted pixels x pixel area] --> FIG[fig_depth_area.pdf/png/csv]
```
```bash
source ~/env.sh; M=$R/mosaics_full_satjump_20261212; Q=$R/mosaics_deep1deg2_satjump_20261211/qa
# job 93320: depth_contours_t.py for F087_n12 F106_n24 F129_n48 F184_n108 (chained, ~5 min)
sbatch -p cpun-2xlg --ntasks=1 --cpus-per-task=4 --mem=64G --time=1:00:00 --wrap "python scripts/depth1084/depth_contours_t.py \
  $M/exptime_maps/exptime_filter_<F_n>_bin8.fits $Q/filter_<F_n>_blocks.csv $Q/filter_<F_n>_apcorr.json <F> $M/depth && ..."
# job 93321 (afterok:93320)
sbatch -p cpun-2xlg --ntasks=1 --cpus-per-task=2 --mem=16G --time=0:20:00 --dependency=afterok:93320 \
  --wrap "python scripts/paper1084/fig_depth_area.py $M/depth DeepField1084/figures/fig_depth_area"
```
| filter | ≥26 | ≥26.5 | ≥27 | ≥27.5 | ≥28 | deepest |
|---|---|---|---|---|---|---|
| F087 | 0.40 | 0.40 | 0.19 | 0 | 0 | 27.29 |
| F106 | 1.47 | 0.67 | 0.18 | 0 | 0 | 27.23 |
| F129 | 1.45 | 0.81 | 0.41 | 0.055 | 0 | 27.56 |
| F158 | 2.05 | 1.43 | 0.64 | 0.46 | 0.093 | 28.11 |
| F184 | 0.90 | 0.56 | 0.39 | 0.007 | 0 | 27.53 |

(deg²). Caveat: noise laws are fitted in the deep box only and extrapolated to the shallow outskirts; no smoothing, so steps = NEXP plateaus.
![](figures/paper1084/fig_depth_area.png)

### Update (same day): prism footprints, and a fast two-step figure

MAST lists **16 PRISM exposures in 1084**, all plan 14 (visit 0108414002001001001–008, 2026-12-06 20:44–24:00 UT), 8 pointings × 2 × 699 s.
The paper had said 1084 used no prism, which was wrong, and is now fixed. Footprints come from the per-SCA `s_region` in `*_prism_wcs.asdf`.
The prism WCS has no `meta.wcs`, only `wcs_l1/wcs_l2` + `wcsinfo.s_region`.
```bash
O=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/prism
roman-mast --program 1084 --optical-element PRISM --data-level none --product-type any --csv _scratch/prism1084/prism.csv
sbatch -p cpun-2xlg --ntasks=1 --cpus-per-task=8 --mem=16G --time=1:00:00 --wrap \
 "roman-asdf --program 1084 --optical-element PRISM --exposure 1 --kinds wcs --output-root $O"     # job 93319, 144 files
python scripts/paper1084/prism_footprints.py $O $O/prism_sca_footprints.csv                         # login node, seconds
```
Prism union 0.77 deg², all inside F158, all of m5 ≥ 27.5 covered (0.46 deg²), ≥ 3 pointings over 0.52 deg², max 5.

The figure is now two steps, so the look can be changed without SLURM:
```mermaid
flowchart LR
  A[fig_depth_f158_prep.py<br/>SLURM once, ~10 min] -->|depth/fig_depth_F158_layers.npz 53 MB| B[fig_depth_f158_plot.py<br/>login node, 14 s]
  S[STYLE dict or style.json] --> B --> F[fig_depth_F158.pdf/png]
```
```bash
M=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/mosaics_full_satjump_20261212
sbatch -p cpun-2xlg --ntasks=1 --cpus-per-task=4 --mem=64G --time=1:00:00 --wrap "python scripts/paper1084/fig_depth_f158_prep.py \
  $M/filter_F158_n213 $M/depth/depth5_F158_bin8.fits $M/depth/area_deg2_deeper_than_F158.json $M/depth/fig_depth_F158_layers.npz \
  $M/exptime_maps $O/prism_sca_footprints.csv 2"                                                     # job 93342
python scripts/paper1084/fig_depth_f158_plot.py $M/depth/fig_depth_F158_layers.npz notes/figures/paper1084/fig_depth_F158 [style.json]
```
The npz is north-up at bin 16 (1.76″). The depth smoothing (σ ≈ 32″) and the gap-closing of the masks are fixed in prep, so changing them needs a rerun.

### Update: grism and prism from PID 1088 and 1033

```bash
for p in 1088 1033 1084; do for e in GRISM PRISM; do
  roman-mast --program $p --optical-element $e --data-level 2 --csv _scratch/spec1084/${p}_${e}.csv --quiet; done; done
O=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/spec_overlap
sbatch -p cpun-2xlg --ntasks=1 --cpus-per-task=8 --mem=16G --time=2:00:00 --wrap "for p in 1088 1033; do for e in GRISM PRISM; do \
  roman-asdf --program \$p --optical-element \$e --kinds wcs --output-root $O; done; done; \
  for e in grism prism; do python scripts/paper1084/prism_footprints.py $O $O/\${e}_sca_footprints.csv \$e; done"     # job 93351
# merge the MAST lists with pandas (plain cat breaks the CSV), then add each layer to the npz (login node, seconds each):
python scripts/paper1084/fig_depth_f158_addfoot.py $NPZ p1088_grism $O/grism_sca_footprints.csv --program 1088 --times _scratch/spec1084/all.csv
```
| layer | exposures on F158 | date | area in F158 | on m5 ≥ 27.5 |
|---|---|---|---|---|
| 1088 grism | 45 × 190 s, 1 visit | 2026-10-17 | 0.49 deg² | 0.42 |
| 1088 prism | 12 × 190 s, 1 visit | 2026-10-17 | 0.40 | 0.38 |
| 1033 grism | 4 × 98 s, 4 visits (of 25 in the program) | 2026-11-07 | 0.27 | 0.25 |
| 1033 prism | 4 × 98 s, 4 visits | 2026-11-07 | 0.27 | 0.25 |
| 1084 prism | 16 × 699 s, 8 visits | 2026-12-06 | 0.77 | 0.46 |

1084 has no grism. `fig_depth_f158_addfoot.py` counts only the exposures that touch F158, and takes exposure counts from the MAST list:
the 1084 footprint CSV has one exposure per pointing. Each layer's look is under `STYLE['spec']` in the plot script.
