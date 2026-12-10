# Handoff: PID 1084 deep 1 deg² mosaic (2026-12-10)

Start here in a new session. Details: notes/exptime_map_1084_2026-12-10.md (depth maps, overlays) and
notes/grid_1084_refresh_2026-12-10.md (grid clipping, new grid, `--box`, cutout choice, rotation test).

## State
```mermaid
flowchart LR
  A[mosaics_selfcal_noclean_20261209<br/>5 filters, Oct-17 grid, CLIPPED] --> B[exptime maps + bin8 + overlays ✅]
  B --> C[cutout chosen: 60x60' at 264.15836 +73.12373, 0 deg ✅]
  C --> D[crop noclean mosaics to cutout ⏳ NOT STARTED]
  C --> E[artifact test on small F184 crop ⏳ proposed]
  E --> F[full re-mosaic on deep1deg2 grid ⏳]
```
Base folder: `s3-nexus/01084/mosaics_selfcal_noclean_20261209/` (= /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/...).

### Done
- Exposure-time maps per filter + all-filter sum: `<base>/exptime_maps/` (bin 8, seconds). F158 = 189×294 s + 24×601 s.
- Bin-8 mosaics `<base>/filter_*/filter_*_bin8.fits`; overlay PNGs `notes/figures/exptime1084/overlay_*_bin8.png`.
- Old grid `roman-grids/p01084.json` (Oct 17) clips later visits 0108410002/0108413001 → square HiPS edges.
  New full grid `roman-grids/p01084_20261210.json` (7.2 Gpx, too big); **cutout grid
  `roman-grids/p01084_20261210_deep1deg2.json`** (32730², 1.07 Gpx, ≤ 19 GB scratch/filter).
- User decided: **0° rotation** (±30° gives identical depth; no `--grid-rotation` needed).

### Code change (UNCOMMITTED, in roman_mosaic.py; file also has other prior uncommitted edits not from this session)
- `--near RA DEC --box WIDTH HEIGHT` (arcmin, rectangle along grid axes). `plan_grid` takes
  `near_radius_arcmin` float or (half_x, half_y). Docs updated: docs/reference/stacks-and-mosaics.md, module-notes.md.
  Pre-edit copy: /tmp/roman_mosaic.before_box.py (may vanish). Tested via `--write-grid` (job 85525).

## Next steps
1. **Crop the noclean mosaics to the cutout (user asked, interrupted before starting).** All 5 filters into a new
   folder, e.g. `<base>/../mosaics_selfcal_noclean_20261209_deep1deg2/filter_*/`. The cutout lies inside the old
   grid (same reference exposure 0108402001_0001 → same axes); crop pixel box from the bin1 WCS:
   centre → pixel, ±30′ = ±16365 px. Copy tiles overlapping the box (tile headers have MOSX0/MOSY0, 4096² each)
   and/or write a cropped bin1/bin8 FITS (SCI, ERR, NEXP) with shifted CRPIX; copy the CSVs. Run on SLURM
   (bin1 FITS are 14 GB each). Known: top edge of the box is near the old grid's top (clipped data there).
2. **Artifacts** (user: "many artifacts, e.g. F184 17:42:07.861 +73:07:43.25"). Diagnosed: that streak = one input,
   0108406001001002001 #8 SCA09 det (2694,2024), 4505 MJy/sr, DQ=2 SATURATED (cosmic-ray hit). roman-mosaic keeps
   SATURATED at full weight (roman_fits.STACK_BAD_BITS excludes it on purpose for star cores) and has NO
   cross-exposure outlier rejection; JUMP_DET gets weight 1e-10 (tie-break); NEXP counts jump pixels.
   Proposed (user not yet approved): opt-in flags (a) SATURATED → jump-class weight, (b) second-pass outlier
   rejection (k·σ + gradient slack, σ from inter-exposure scatter if using dumo), (c) `--dumo` (data+dumo,
   dumo=0 on SATURATED; roman_stack `_load` already supports it, roman-mosaic doesn't pass it).
   Test on a small F184 crop (`--near <streak> --box 6 6`), 4 configs: baseline / sat-weight / +outlier / +dumo;
   metrics: >10σ artifacts, sky noise, bright-star flux. Tool: scripts/clean1084/inspect_spot.py (stamp + per-input
   values at a position).
3. **Full re-mosaic** of 5 filters with `--grid-from roman-grids/p01084_20261210_deep1deg2.json` (same recipe as
   the noclean run: `--destripe --selfcal --no-clean --bin 1 --no-png --max-mpix 2000`, plus whatever step 2 decides).
   Previous run: roman-group-batch array 83992, ~17 h/filter.

## Answers given (for reference)
- roman-mosaic weights: one 1/median(err²) per input SCA (not per pixel); ERR = sqrt(ΣW²var)/ΣW.
- roman-mosaic uses plain `data`, not data+dumo.
- romancal drizzle uses fixed 0.055″ skycells (no grid clipping) — notes/romancal_skycell_1084_2026-12-09.md.
- HiPS overlay of depth: reproject_to_hips of exptime FITS (level 9) → Aladin overlay layer, or contour polylines.

## Scripts (this session)
scripts/depth1084/{exptime_map,plot_exptime,bin8_overlay,deep_box,best_box,plot_box}.py, _runs/bin8ov_array.sh,
scripts/clean1084/inspect_spot.py. SLURM: `source ~/env.sh` (PARTITION=cpun-2xlg), `--ntasks=1 --cpus-per-task=4 --mem=32-48G`;
plotting full bin-8 maps OOMs on the login node.
