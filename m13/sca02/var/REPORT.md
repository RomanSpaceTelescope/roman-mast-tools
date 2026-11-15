# M13 SCA02 F146 time series: whole-SCA run, 2026-10-16

## Pipeline (overnight chain 14161 → 14229): all steps completed
- Master list: 884 606 sources from 64 tiles (1027 saturated, 52 875 near_saturated, 87 575 clean+iso at 200–5000 DN/s).
- Positions: 720/720 exposures; affine rms median 0.043 px (max 0.069), worst per-tile residual 0.049 px
  (no exposure > 0.05) → first order is enough.
- Light curves r 2.5: tile zeropoints differ from the SCA one by 0.19 % rms (max 0.8 %); not applied
  (rms per tile already matches the box, see below). `M13_ZP=tile` is still worth a try.
- rms per exposure, clean isolated stars, median over 64 tiles (box numbers in brackets):
  300–700 DN/s 0.54 % (0.57), 700–1500 0.36 % (0.33), 1500–3000 0.25 % (0.24), 3000–5000 0.19 %.
  Worst tiles 0.76 / 0.48 / 0.31 % (core).
- Completeness (dip search, brightest / middle / faintest third): 1 % × 2 h 0.88 / 0.07 / 0.00,
  2 % × 2 h 0.99 / 0.81 / 0.22, 5 % × 2 h 1.00 / 1.00 / 0.95.

## The dip search's "0 candidates" was a veto bug
`summary.txt` reports 0 candidates, but deep, obvious eclipses (#481245 25 %, #582044 35 %, #521876 17 %)
were all rejected by `common_mode` (0.05–0.13 > cut 0.02). The median `common_mode` over all searched stars
is 0.07: on long boxes the in-event error is tiny, so red noise in many stars passes "dip > 3σ".
Fixed in `notebooks/m13_lc_tools.py` `_vet`: a star counts as common mode only if its dip is also ≥ 30 % of
the target's depth. Not re-run yet over the whole search (needs the 32-task search + report, ~same as last night).
With the cut removed, 9 dips pass; 4 real, 1 noise (#265941, dither), 2 unclear (#337177, #88840), 2 neighbours.

## Added searches (this folder)
- `var.py` → `var_stats.csv`: 263 553 stars (> 30 DN/s, unsaturated, > 80 % coverage), spread of the 10
  per-observation medians vs noise. Finds eclipses the dip search's selection misses (faint/split stars).
- `ls.py` (SLURM 14333, 16 tasks, ~6 min) → `ls_all.csv`, Lomb–Scargle 0.3–12 h; `periodic_groups.csv`
  groups detections within 12 px. Peaks at 0.41 h and 0.75–0.95 h in hundreds of stars = dither cadence: dropped.
- `figs/` = `lct.show` pages (SLURM 14332), `variable_candidates.png`, `periodic_candidates.png`,
  `known_variables_lc.png`.

## Candidates: `candidates_final.csv` (22 rows)
- 7 eclipses / eclipsing binaries, none catalogued: #481245, #582044 (P ~16 h), #626764 (P ~9.2 h),
  #521876, #224443, #473599, #586541. All checked on the viewer: follow time, not dither position; isolated
  or the neighbour only picks up the target's light.
- 8 periodic variables not in SIMBAD within 50 px: #325137 (2.79 h ±9 %), #257282 (2.28 h ±8 %),
  #366567 (4.85 h), #448518 (1.56 h), and weaker #137761, #108346, #497858 (0.6–1.3 %).
- Known and recovered: PK 3, PK 2, SAW V37, SAW V55 (SX Phe), [SWL2011] 4.
- Known and NOT measurable: all RR Lyrae (V5, V35, 206, 344, 806, 918) and W Vir (V2, V6, 816), LPV V41:
  saturated in 66 s (7×10⁴–1.5×10⁶ DN/s), no light curve. Their variability shows in neighbours' apertures
  (RRab sawtooth around NGC 6205 206; 9–10 h groups around V5/806 and 918).
- Gaia DR3 RR*/EB* in the field (≈45): flat at our precision (score ≈ 1): spurious crowded-field classifications or mismatches.
- DAL2019 C9/C11, V35: the known ×1.5–3 two-state pointing artifact of bright stars (lesson 2).

## Negative fluxes and GIFs (later the same day)
- Cause: lc.py gives star i every change inside its aperture; a variable neighbour's change can exceed a faint star's own light.
- `deblend.py` (every star an unknown, per-exposure sparse LSQR): rejected, rms ×3 on constant stars (1000–5000 DN/s
  0.71 → 2.2 %); overlapping apertures + near-duplicate master entries make the system near-degenerate.
- `decontam.py` → `phot/lc_r2.5_decontam/` (SLURM 14353, minutes): only 86 variables are unknowns (one per cluster of
  flagged stars; saturated known variables included), fitted per exposure on all apertures within 15 px, their light
  removed from neighbours. Constant stars unchanged. #481244, #496000, #471604, #473598 now flat; saturated RR Lyrae
  NGC 6205 206 gets a light curve from its halo (~25 % slow change). `var/decontam_examples.png`.
- Remaining negatives are noise: 385k of 410k stars that dip below 0 in > 5 exposures have flux_nat < 10 DN/s (mostly
  spurious blank-sky detections). Above 30 DN/s ~10k stars (1.6–5.6 %) remain: not yet investigated.
- GIFs: `var/gifs/lc_r2.5_decontam/*.gif` (28; one frame per visit, 120 frames; L2 data+dumo, minus median, light curve).
  Frames are resampled (bilinear) on a grid centred on each exposure's WCS+affine position (first version cut at integer
  pixels → ±0.5 px jitter). Dipoles left on bright stars in the difference panel = undersampling (pixel phase), static per dither.

## Pass 2: detection rerun on the decontaminated light curves (2026-10-16, evening)
Inputs `phot/lc_r2.5_decontam/`; dip search SLURM 14377 + report 14378, var score 14379, Lomb–Scargle 14411 → `var2/`;
comparison `var2/compare.py` → `var2/ls_all.csv`, `var2/candidates_pass2.csv`.
- Dip search with the fixed `common_mode` veto: **0 vetted candidates** in 73 635 selected stars. Above SNR 10 there are
  fewer dips than brightenings (control) in every magnitude bin (41 vs 186 in total), so no excess of dips.
- rms per tile unchanged vs pass 1 / the box: 0.54 / 0.36 / 0.25 / 0.19 % at 300–700 / 700–1500 / 1500–3000 / 3000–5000 DN/s.
- Completeness (brightest / middle / faintest third): 1 % 2 h boxes 0.88 / 0.07 / 0.00; 2 % 2 h 0.99 / 0.81 / 0.22;
  5 % 30 min 0.99 / 0.92 / 0.69; 5 % 2 h 1.00 / 1.00 / 0.95.
- var score > 10 or LS power > 0.3 (aliases excluded): 77 entries in 41 groups, **all within 12 px of a pass-1 candidate or
  decontam variable: no new variables**, so no second decontam pass (P6 skipped).
- Pass-1 candidates not picked up by the automatic cuts: #337203 (RR Lyrae halo) correctly gone after decontam (score
  5.7 → 2.5, LS power 0.65 → 0.05); #473599, #586541, #630013 (SAW V55, 0.93 h falls in the 0.7–0.95 h alias window), #88840
  have unchanged curves (they are decontam unknowns) and were pass-1 by-eye / SIMBAD finds, below the fixed cuts.
- `candidates_final.csv` is unchanged (22 rows); #337203 there is halo light from the RR Lyrae, not a variable of its own.
