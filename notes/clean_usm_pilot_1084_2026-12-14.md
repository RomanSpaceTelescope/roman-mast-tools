# 1084 colour image with roman-mosaic --clean + unsharp mask: pilot (2026-12-14)

**Question**: how does the 5-filter colour image (`preview_center_bin1.png`, from
[color_png_1084_f087_footprint_2026-12-14.md](color_png_1084_f087_footprint_2026-12-14.md)) look with the
`--clean` routines of roman-mosaic and an unsharp mask (USM)?

**Pilot area**: 3.5′ × 2.5′ (1911 × 1366 native 0.11″ px) round RA 264.15286, Dec 73.13855, the centre of that image.

```mermaid
flowchart LR
  L2[1084 L2 _cal.asdf] -->|roman-mosaic --clean: badpix + desaturate PSF crds<br/>same recipe and grid as mosaics_full_satjump_20261212| N[5 cleaned pilot mosaics]
  O[mosaics_full_satjump_20261212<br/>--no-clean, bin1 FITS] -->|same-grid slice| C[5 old cut-outs]
  N --> R[render_clean_usm.py<br/>asinh A=0.006, hues 0/60/120/180/240,<br/>saturation 2.5]
  C --> R
  R --> U[USM on luminance<br/>σ 25 px ×1.0, or σ 3 px ×0.7]
  U --> P[PNGs + comparison figures]
```

## Commands
```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
sbatch scripts/color1084/clean_pilot.sbatch          # array 93413: cpun-2xlg, 1 task, 8 CPU, 150 GB, 12 h, --scratch-dir /tmp
                                                     # F087 2.8, F106 8.2, F129 18.3 min; F184/F158 failed (needed 103/195 GB scratch)
sbatch -p mem-big-st --mem=300G --array=1-2 scripts/color1084/clean_pilot_big.sbatch   # 93421, /scratch: F184 44.5, F158 88.4 min
srun -p cpun-2xlg -c 4 --mem=40G -t 30 python scripts/color1084/render_clean_usm.py $R/mosaics_clean_pilot_20261214/render
srun -p cpun-2xlg -c 4 --mem=40G -t 30 python scripts/color1084/clean_diff.py
```
Each roman-mosaic call: `--program 1084 --l2-dir $R/l2 --group-by filter --groups N --destripe --selfcal-from <saved
pattern> (F087: --selfcal --selfcal-mask strong, no saved pattern) --sky overlap --sky-anchor plane --saturated-as-jump
--clean --grid-from roman-grids/p01084_20261210.json --near 264.15286 73.13855 --box 3.5 2.5 --bin 1 --no-png`.
Array 93408 (first try) died at once: cpun-2xlg has no `/scratch`.

## Results
![zoom](figures/color1084/pilot_zoom_stars.png)
![cleaned + USM 25](figures/color1084/pilot_new_usm25_half.png)

- **--clean changes little here.** Pixels changed by > 5σ: 1.7–4.1 k per filter (of 2.6 M), all in saturated star
  cores (F158 brightest star peak 2951 → 2617 MJy/sr). No holes in either version (the `--saturated-as-jump` mosaics
  already have no NaN cores). Under a colour stretch the cores are white either way: by eye the two are the same.
  The clean step's real job (guide-window boxes, GW corner blocks, negative pixels, defect circles) is invisible in this
  patch because the stack already rejects them where dithers overlap (100 % of this box has ≥ 2 exposures).
- **USM σ = 25 px (2.75″), ×1.0**: strongest effect: galaxies and faint sources pop, sky darker; bright stars grow
  large white discs (the boost saturates their halos).
- **USM σ = 3 px, ×0.7**: sharper small galaxies, stars keep their size; subtler overall.
- The renderer is not Pixel Clarity's Auto enhance (that keeps display state the tools don't expose; copying the
  limits gave a much darker picture), so colours differ a little from the earlier PNG.

## Next
Full footprint with --clean = 5 full mosaics again (F158 ≥ 15 h on mem-big-st, /scratch needed for --sky overlap).
Only worth it if the clean step matters on the shallow edges (single-exposure areas keep guide-window and corner blocks).

## Update 2026-12-15: USM σ scan (25, 15, 10 with cores protected, 3)
Same renderer (`scripts/color1084/render_clean_usm.py`, now also `_usm15` and `_usm10p`), cleaned mosaics only:
```bash
srun -p cpun-2xlg -c 4 --mem=40G -t 30 python scripts/color1084/render_clean_usm.py $R/mosaics_clean_pilot_20261214/render
```
"Cores protected" = the blurred base is made from luminance clipped at 0.5, and pixels above 0.5 are left as they are.

![stars](figures/color1084/pilot_zoom_usm.png)
![galaxies](figures/color1084/pilot_zoom_galaxies.png)

- **σ 25**: most punch on faint galaxies; bright stars become big white discs.
- **σ 15**: nearly the same gain on galaxies (edge-on disc, small blue knots), star discs clearly smaller. **Recommended.**
- **σ 10, cores protected**: visible rings/serrated edges where the protection switches on (galaxy cores, star halos). Rejected as written; would need a soft blend at the clip level.
- **σ 3 ×0.7**: crisp but small effect; the sky stays grey-ish.

## Update 2026-12-15b: full F087 footprint, --clean + USM σ 15 (submitted)
F087 footprint on the 12-10 grid (bin-8 exptime map > 0): centre RA 264.16462, Dec 73.10148, 58.1′ × 48.7′;
F106 covers 99.9 %, F129/F158/F184 100 % of it.

```mermaid
flowchart LR
  A[array 93612, mem-big-st<br/>5 × roman-mosaic --clean<br/>--near 264.16462 73.10148 --box 58.4 49.0] --> B[mosaics_clean_f087box_20261215/]
  B -->|afterok| C[job render (after 93612) render_box_usm.py<br/>asinh A=0.006, hues, sat 2.5,<br/>USM σ 15 ×1.0, strips of 2048 rows]
  C --> D[render/color5_clean_usm15_F087box_bin1.png<br/>+ _bin16 preview]
```
```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
sbatch scripts/color1084/clean_f087box.sbatch            # array 93612: mem-big-st, 1 task, 16 CPU, 600 GB, 120 h, /scratch
sbatch --dependency=afterok:93612 scripts/color1084/render_box_usm.sbatch   # render (after 93612): mem-big-st, 8 CPU, 400 GB, 6 h
```
Same roman-mosaic options as the pilot (F087 measures its own self-cal; others `--selfcal-from` the saved patterns),
plus `--max-mpix 7000`. Expected time: F158 like the deep 1 deg² run (~15 h).
Resubmitted 2026-12-15 as array 93612 after 93605/93610 were cancelled; the script now uses /scratch if the node has it, else /dev/shm.
