# Handoff: PID 1084 deep field: depth contour overlays for Pixel Clarity, and the paper photometry prep (2026-12-11)

Start here in a new panel. Goal from the user: "follow what else we would want to put in a paper, gear up for photometry.
Start with a depth contour map that we can overlay on top of the data (ideally a contour file I can load into Pixel Clarity)."
Nothing for the contours has been written or run yet. This note is the plan.

## Context (read first)
- Mosaics (finished, QA'd): `s3-nexus/01084/mosaics_deep1deg2_satjump_20261211/filter_{F087_n12,F106_n24,F129_n48,F158_n213,F184_n108}/`
  (= /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/...). `*_bin1.fits`: HDU0 SCI (MJy/sr), HDU1 NEXP, 32730² at 0.110″,
  rotated TAN WCS (PC matrix, not north-up). No ERR/WHT extension.
- QA note: notes/deep1deg2_1084_qa_2026-12-11.md. QA products in `<mosaics>/qa/`:
  `<label>_bin8.fits` (SCI block mean + NEXP block median, bin-8 WCS), `<label>_blocks.csv` (per 512² block: nexp, ap_sigma,
  depth5_ab), `<label>_apcorr.json` (r=3 px → r=10 px). Scripts: `scripts/deep1084/qa_filter.py`, `plot_qa.py`.
- Measured: σ_ap(r=0.33″) ∝ NEXP^b with b = −0.41…−0.44; apcorr 0.795/0.714/0.683/0.668/0.623 (F087…F184);
  deepest 5σ AB ≈ 27.35 / 27.30 / 27.65 / 28.0 / 27.36.
- The QA block-depth maps have holes in the deep centre (blocks with mixed NEXP were skipped), so a per-pixel model is needed.

## Pixel Clarity (checked 2026-12-11)
- VS Code extension clarity-orbital.pixel-clarity 2.2.2. Its MCP server is now registered at user scope
  (`claude mcp add --scope user pixel-clarity -- <vscode node> ~/.pixel-clarity/mcp.mjs`, "Connected"); a new panel has its tools.
- From `node ~/.pixel-clarity/mcp.mjs guide`: regions are **DS9 region text**, image (from 1) or `fk5; ...` coordinates, e.g.
  `fk5; circle(202.47,47.195,3")`; `regions {"action":"add","reg": ...}` adds them to the open view; `set_view` has a
  `[contours]` option (contours of the displayed image); `export_image` path ending in `.fits` writes values.
- So: deliver **fk5 polygon .reg files** (independent of the colour mosaic's pixel grid) **and** a depth-map FITS (open it, use
  native contours). The user's colour view is the 5-HiPS `.pcmosaic` (F087…F184); it isn't saved on disk.
- Env: no `mocpy`, no `regions`, check `skimage`. Use matplotlib `contour` paths (or skimage `find_contours`) + astropy WCS and
  write the .reg text by hand.

## Plan
```mermaid
flowchart LR
  N[qa/<label>_bin8.fits NEXP] --> D[depth5(N) = model from blocks.csv fit,<br/>apcorr applied]
  B[qa/<label>_blocks.csv] --> FIT[fit log σ_ap = a + b log N per filter] --> D
  D --> SM[light smoothing, σ ≈ 2 bin8 px] --> C[contours every 0.25 mag]
  C --> REG[depth_<F>.reg: fk5 polygons, text=depth, colour per level]
  D --> FITS[depth5_<F>_bin8.fits, same WCS]
  D --> AREA[area deeper than m, per filter: paper figure]
  C --> FIG[contours over the bin8 image: money plot]
```
1. Script `scripts/deep1084/depth_contours.py` (run on SLURM, small: `--cpus-per-task=2 --mem=24G`; `source ~/env.sh` first).
   - Model: fit per filter (weights √count) from blocks.csv; check it against the measured blocks (residual histogram in the note).
   - **F158 caveat**: it mixes 189×294 s and 24×601 s exposures, so NEXP is not exactly depth. Better: an exposure-time map on
     the deep1deg2 grid (`scripts/depth1084/exptime_map.py` made one for the old grid; `mosaic_inputs.csv` has `seconds`?
     check, it was ~6 s = load time, not exposure time) and model σ against Σ t_exp. At least flag it.
   - NaN / NEXP = 0 → no contour; skip polygons with < ~10 vertices; thin vertices (DS9 files with millions of points are slow).
   - Levels: e.g. 26.0 to 28.0 by 0.25 (per filter, inside its range). Write the label as `# text={27.50} color=...`.
2. Load one `.reg` into the user's Pixel Clarity view with the MCP `regions` tool and check by eye that it lines up
   (compare with the NEXP footprint edges).
3. Paper items after that ("gear up for photometry"): area-vs-depth curve; completeness from injected stars/galaxies on the
   mosaics; detection catalogue on F158 (or a χ² stack) plus forced photometry in the other 4 bands (aperture-corrected);
   star/galaxy split; number counts vs the literature; colour figure from the `.pcmosaic`.

## Other jobs still running (from the same session)
- romancal drizzle route: notes/rc_drizzle_1084_deep1deg2_2026-12-11.md. Pilot F158 block 11 = job 90441 (mem-big-st exclusive);
  pattern rebuilds F184/F129/F106 = 90423/90424/90425 (needed before those filters' drizzle blocks).
- `roman_group_batch.py` fix (per-group `--selfcal-save` subfolders): uncommitted, untested.

## Result (2026-12-11, jobs 90501 fine, 90508 coarse)
Script `scripts/deep1084/depth_contours.py QA_DIR OUT_DIR [smooth_bin8px step_mag verts_per_contour suffix]`, run as
`sbatch -p cpun-2xlg --ntasks=1 --cpus-per-task=2 --mem=24G --wrap "python scripts/deep1084/depth_contours.py <mosaics>/qa <mosaics>/qa/depth [8 0.5 60 _coarse]"`
(plain `--cpus-per-task=2` without `-p`/`--ntasks` fails: "CPU count per node can not be satisfied").
Outputs in `<mosaics>/qa/depth/`:
- `depth5_<F>_bin8.fits` (5σ AB depth map, bin-8 WCS; open in Pixel Clarity and use native contours),
- `depth_<F>.reg` (fine: σ=2 px, 0.25 mag, 1.4–3.2 MB) and `depth_<F>_coarse.reg` (σ=8 px, 0.5 mag, ~60 vertices/contour, 60–280 KB), DS9 fk5 polygons, label `text={depth}`; load with Pixel Clarity's region import (not through MCP: too big),
- `depth_contours_money.png` (+`_coarse`), `area_deg2_deeper_than.json`.
Model: log σ_ap = a + b log NEXP fitted on blocks.csv (√N weights): b = −0.41/−0.38/−0.35/−0.35/−0.40 (F087…F184), scatter 0.10–0.14 dex.
Slopes are shallower than the QA −0.42 because the weighting favours low-N blocks; F087 has only NEXP 3/6/9/12 blocks so its fit is extrapolated at low N.
Not done: eyeball overlay on the colour view (user to load a `_coarse.reg`); F158 exposure-time (294 vs 601 s) weighting; the maps show per-exposure footprint edges, so the coarse set is the one to show.
