# Trend of photometry change vs epoch, EE + COG corrected (2026-11-03)

Question: a plot of the field photometry change vs epoch with both the EE correction
(`--ee-correct`) and the curve-of-growth correction (`--cog-correct --cog-radius 10`).

Change made: `roman_trend.py` applied only one of the two (`elif`). Now both run and
their factors multiply; each factor table is written (`ee_corr.csv`, `cog_corr.csv`).
Single-correction runs are unchanged. The `--cog-correct` help text was updated.

Run: roman-trend, same settings as `R0_aper_dumo_ee_auto` / `R0_aper_dumo_cog10_auto`
plus both corrections, via `slurm/run_tool.sbatch`:

    roman-trend s3-nexus/01043/catalog_ice --flux aper_dumo --drop-exposures F062:1:EP3 \
      --sources s3-nexus/01043/analysis/ice_public/snapshot/stars.csv --cell 1024 \
      --ee-correct --cog-correct --cog-radius 10 --segments auto \
      --out-dir s3-nexus/01043/analysis/ice_public/trends/R0_aper_dumo_ee_cog10_auto

Output: `analysis/ice_public/trends/R0_aper_dumo_ee_cog10_auto/`, SLURM job 40774.

Plot: `notebooks/ice_public/plot_trend_ee_cog.py TREND.csv OUT.png` (field median, one
panel per filter, vs days since EP3 P1).

## Scoring EE + COG10 vs COG10 alone
- Job 40775: roman-trend on icecorr_v3_factor with --ee-correct --cog-correct --cog-radius 10
  → trends/R1_v3_aper_dumo_ee_cog10_auto (mem-lg, 100G).
- Job 40776 (afterok 40775): roman-ice-public score over every trends/ folder incl. both
  ee_cog10 runs → analysis/ice_public/score/ (rewrites scorecard{,_summary}.csv).
- Compare per-SCA grey scatter with R1_v3_aper_dumo_cog10_auto (0.08/0.11/0.12, rms 0.111).
- 40776 failed (run_tool.sbatch: "unsupported tool: roman-ice-public"); rerun as sbatch --wrap, job 40777, done.
- Result (R1 v3, median per-SCA rms %, f087..f213): cog10 0.21/0.18/0.14/0.15/0.17/0.17/0.30,
  ee+cog10 0.29/0.24/0.18/0.22/0.35/0.24/0.40, ee 0.33/0.18/0.15/0.17/0.25/0.22/0.35.
  EE + COG is worse than COG alone in every filter but F062 (double-counts). Best = COG10 alone.
