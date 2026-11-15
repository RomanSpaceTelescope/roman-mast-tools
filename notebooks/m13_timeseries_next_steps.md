# M13 (program 1055) F146 SCA02 time series: handoff

> All-SCA extension (2026-10-17): plan and progress in `m13_allsca_plan.md`.

Goal (user: Maxime): light curves of the stars in M13 from the small-dither
exposures of 1055, measured with CrowdPhot.jl. Approach agreed with the user:
one master star list from a deep ×4 drizzle → per exposure, CrowdPhot fluxes at
those fixed positions → relative zeropoints from constant stars → light curves.

Read the project `CLAUDE.md` first (the user wants to be asked before reading
files they didn't name; PR description format; update `docs/` when options change).

## Data

- Small-dither set = observations 4–13 (visit IDs `0105501001001004001` and later):
  720 exposures (72 per observation), all within 6.2 native px of the first;
  F146, 66 s each. Leave out observation 3 (`0105501001001003*`, 8 exposures,
  dithers up to ~2600 px): `--exclude-visit-id '0105501001001003*'`.
- The 720 SCA02 `_cal.asdf` files (211 MB each, ~152 GB) are downloaded to
  `$ROMAN_PHOT_OUTPUT_ROOT/01055/l2_mast/F146_wfi02/` (`$ROMAN_PHOT_OUTPUT_ROOT`
  = `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/`, set by `~/env.sh`; `s3-nexus` in the
  repo links to the same place). Read them with `--l2-dir` / `roman_mast.list_local`
  (full gwcs in `dm.meta.wcs`); don't stream from MAST again.
- New drizzle: SLURM job 13354 (`$ROMAN_PHOT_OUTPUT_ROOT/_runs/1055-f146-wfi02-drizzle720/`,
  `job.sbatch`, log `slurm-13354.out`). The download is done, and on 2026-10-15
  the stack was at input 59/720. Expected output:
  `01055/exposures/v0105501001001004001_filter_F146_stack720/` with `sca_02.fits`
  (native stack) and `drizzle_x4/sca_02.fits` (16352², SCI/ERR/DQ/NEXP/WHT,
  `OVERSAMP 4`, `PIXFRAC 0.7`, turbo kernel, SCI in DN/s per native-pixel area),
  on the grid of exposure `0105501001001004001_0001`'s own SCA02 pixels.
  Check the folder name, `stack_members.csv` (720 rows) and `drizzle_inputs.csv`.
  If the job failed in the stack step, rerun only `roman-fits ... --l2-dir` from
  `job.sbatch` (the download step skips existing files).
- Old drizzle (296 exposures: observations 3–7, reference `003001_0001`):
  `01055/exposures/v0105501001001003001_filter_F146_stack296/`. Fine for
  prototyping, but not for the final list.
- Coordinates: drizzle px → reference native px: `x_nat = (x_drz + 0.5)/4 − 0.5`.
  The cluster core on SCA02 is near native (1900, 2000); outskirts box used for
  the PSF tests: x 2800–3312, y 500–1012.

## What is done (branch `stack-depth-selfcal`, pushed)

- `roman_mast.py`: fixed `_query_criteria_paginated` (a capped query took its split
  values from the truncated rows and dropped observations 8–13); added
  `--exclude-visit-id`.
- `julia/crowdphot/run_crowdphot.jl` + `roman_crowdphot.run_psf_job(data, err, bad,
  psf_stamp, oversampling, sources=None, area='', fit=..., jobdir=...)`: CrowdPhot
  with your own pixel-integrated PSF stamp (`oversampling` samples per image px)
  and an optional starting catalog (x, y 0-based, flux). Forced photometry =
  `fit=dict(max_step=0.0, detect_sigma=1e9, prune=False, max_iter=1, min_iter=1, ...)`
  with `sources`. Synthetic test: positions held to 6e-5 px, flux ratio 1.000,
  pulls σ 0.95. The output is Morton-sorted, so match it back to the input
  by position (identical to 1e-4 px).
  For detection runs pass the Roman example's keywords yourself (`_FIT_DEFAULTS`
  in roman_crowdphot: blend_threshold 0.25, blend_threshold_initial 0.5,
  blend_passes 2, min_iter 1, few_sources 100, max_step 1.0); run_psf_job adds none.
  Note: with `max_step = 0` the position columns stay in the Jacobian, so
  `flux_err` may be slightly larger than for a truly fixed-position fit.
- `notebooks/drizzle_epsf_m13_sca02.ipynb`: the CRDS ePSF (`roman_wfi_epsf_0147.asdf`,
  optical PSF sampled every 1/4 native px, NOT pixel-integrated, stamps sum 0.98,
  3×3 grid nodes at science px + 4) turned into a drizzle model:
  optical ⊛ native pixel (4 drz px) ⊛ drop (2.8 drz px) ⊛ output pixel (1 drz px).
  Findings:
  - Too sharp in the core, both on the drizzle and on a single L2 exposure
    (section 7): the best extra Gaussian is σ ≈ 1.5 drz px = 0.375 native px.
    Core residual (Σ|resid|/flux, r ≤ 2 native px) 17 % → 8.7 % on the drizzle
    and 18 % → 14 % on one exposure, with the same three-lobed residual left in
    both. So the mismatch is in the PSF, not the stacking.
  - Wings out to 5 native px agree for the brightest stars. Fainter stars look
    broader only because of neighbours' light (crowding), so don't judge the
    PSF from faint stars or with big boxes.
  - The notebook's `zoom(..., grid_mode=True)` upsampling puts the PSF centre
    1/8 drz px off. Use `map_coordinates` with the centre on a sample (see the
    `upsample` sketch below).
- `notebooks/crowdphot_m13_sca02.ipynb`: CrowdPhot on one exposure (native),
  zoom cell to check that detections are stars, comparison with roman-phot.

## Next steps

1. **Wait for and check job 13354** (above). Use the 720 drizzle from here on.

2. **DONE 2026-10-15** in `notebooks/m13_timeseries_sca02.ipynb` (720 stack folder is
   `v0105501001001004001_prog01055_filter_F146_dither01_stack720`). 1425 stars > 1100 px from
   the core; core residual 10.8 % → 2.6 % (all quadrants 2.3–2.9 %), no lobes left; corrected model
   rescaled to the uncorrected total, aperture (r 5 native px) / model = 0.999 (was 1.070, so fluxes
   +6 %). Above ~3e4 DN/s native the aperture reads up to 10 % below the model (saturated cores?).
   Products in `s3-nexus/01055/analysis/m13_timeseries_sca02/`: `psf_corr_drz.npy` (use
   `corrected(drizzle_model(optical_psf(x, y)), corr)`), `psf_iterations.csv`, `psf_star_fits.csv`.
   Original plan:
   **Drizzle PSF for the master list** (new notebook, e.g.
   `notebooks/m13_timeseries_sca02.ipynb`):
   - Model = CRDS optical PSF interpolated to the region, upsampled to 1/16 native
     px with exact centring:
     `t = arange(-half, half+1)/4 + c; map_coordinates(opt, meshgrid(t, t, indexing='ij'), order=3)`,
     then box kernels of 16, 11.2 and 4 fine samples, plus a Gaussian
     σ = 1.5 × 4 fine samples, normalised to sum = 16 × 0.98 (ImagePSF with
     `oversampling=4` in drizzle px; fitted flux / 16 = native flux).
   - Empirical correction for the three-lobed residual: bright isolated stars
     across the SCA outskirts (find them on the native `sca_02.fits`: peak
     150–20000, no peak > 3 % of theirs within 10 native px, clean DQ), 81×81 drz
     cutouts with `hdul[0].section`, fit each with its local model (photutils
     `PSFPhotometry`, 17×17 box, local sky 30–40 drz px), take the median of
     residual/flux on the 1/4-drz-px grid by sub-pixel offset
     (`binned_statistic_2d`), smooth it slightly, add it to the model and iterate 2–3×.
     Score on the core residual. An alternative is CrowdPhot's own
     `psf/empirical_builder.jl`. This step was about to start when the user
     redirected to the 720 set.
   - Check: the core residual should drop well below 8.7 %, with no lobes in
     the stacked residual.

3. **IN PROGRESS 2026-10-15** (scripts in `s3-nexus/01055/analysis/m13_timeseries_sca02/scripts/`,
   from `~/m13_work/`; not yet a notebook). Box native x 2300–2812, y 1800–2312 →
   `master_box_x2300-2812_y1800-2312.csv` (17 113 sources; 61 `saturated`, 3325 `near_saturated`;
   x_nat/y_nat/flux_nat). Findings:
   - Flux scale of run_psf_job with our stamp: synthetic recovered/injected 1.0000, pos 0.05 drz px.
   - Drizzle ERR (0.02) is ~50x below the crowding/PSF limit: fit errors = sqrt(ERR² + (0.01·(data−sky))² + 0.05²).
   - Stamp must be ±40 native px (`HALF = 160` drz), else square residuals and spike chains.
   - Saturated stars (NEXP/local < 0.5; NEXP drops out to 12–16 drz px): mask NEXP/local < 0.9 (+2 px),
     flux = median of data/model over the bright 25 % of pixels at 16–60 drz px, subtract before CrowdPhot.
   - CRDS outer PSF: halo level right to ~7 % (brightest saturated stars) but the spikes are too thin.
     `psf_drz_full.npy` = step-2 core (< 16 drz px) + median of the 133 brightest saturated stars outside
     24 drz px (smoothstep between). Residual MAD 0.56 → 0.47. Fainter saturated stars overestimate the
     halo (cluster light above the 20th-percentile sky), so don't use them.
   - Spurious faint sources around bright stars remain (CrowdPhot fits the PSF error); the radius veto
     kills 2/3 of real sources here. Instead `near_saturated` = within the radius where the model halo
     > 5 DN/s per drz px (~20 % of the area). Left: spikes of the brightest stars reach beyond 40 native px.
   Original plan:
   **Master list**: `run_psf_job` on a drizzle box with the step-2 stamp. Start with
   512² native = 2048² drz, moderate density (e.g. native x 2300–2812, y 1800–2312),
   then grow. Drizzle-px settings: fit_rad ≈ 8, kernel_rad ≈ 12, bkg_box_size ≈ 100,
   min_separation ≈ 2, detect_sigma 5 (drizzle noise is correlated, so check for
   false detections on blank sky), max_iter 3–4. bad = DQ > 0 | NEXP == 0 | NaN.
   No area map (pass `area=''`). Check by eye with the zoom cell approach (circles
   on data + residual). Convert to reference native px.

4. **PROTOTYPE DONE 2026-10-15** on 11 exposures (004001_0001/0002 + visit 001 exp 1 of obs 5–13),
   `scripts/step4.py`, results in `step4_proto/` (`forced_photometry.csv`: id = row of the master
   box CSV, x/y in the exposure's native px, flux in DN/s × area map). Findings:
   - Astrometry: ref gwcs → sky → exposure gwcs is good to ≤ 0.03 px; affine on ~390 isolated stars
     leaves 0.055 px rms. 0002 is dithered (−0.62, −0.58) px; obs 5–13 visit 1 exp 1 are within 0.04 px of 004001_0001.
   - Native PSF must be built like the drizzle one (CRDS ⊛ native px ⊛ σ 1.5 drz px + step-2 correction,
     16 samples/px, every 4th) + the empirical outer PSF: forced/drizzle flux 0.93 → 0.97–0.99 for
     bright stars, residual MAD 2.4 → 1.6. Extra blur per exposure: best 0.1–0.2 px everywhere (no change).
   - CrowdPhot drops ~14 % of the forced sources (faint ones, median 11 DN/s) even with
     min_separation 0 / prune false: treat as missing.
   - Bright clean stars (300–20000 DN/s): robust scatter per exposure 0.7–0.8 % at best, but 2.7 %
     (obs 4 exp 1), 2.2 % (0002), 1.5 % (obs 5), symmetric (not persistence), not pixel phase (≤ 0.1 %),
     no spatial (≤ 0.3 %) or flux trend; exposure zeropoints 0.988 (obs 4 exp 1) … 1.002.
     CrowdPhot flux_err is 3–5x below the scatter for bright stars. Residual = 8x err in all exposures.
   - ~50 s per exposure (1 julia call each; batch the job folders for the 720).
   Original plan:
   **Per exposure** (local files, `roman_mast.list_local` / asdf open):
   - Position: reference native px → sky with exposure `004001_0001`'s gwcs →
     this exposure's px with its gwcs; then an affine correction fitted to
     ~hundreds of bright isolated master stars (free photutils fit with the
     native model below), applied to all.
   - Native PSF stamp: optical ⊛ 4-sample box + Gaussian σ = 0.375 native px
     (× 4 samples), oversampling 4. Plus the step-2 correction mapped to native
     sampling if it helps. Check σ on exposures from different observations: if
     it changes over time, measure it per observation.
   - Pixel area: multiply data and err by the CRDS area map cutout
     (`rcp.crds_references(det, filt, start, ('area',))`) yourself, because
     `run_psf_job` checks `area` against the full-SCA shape.
   - Forced `run_psf_job` on a cutout = box + ~20 px margin, sources = master stars
     inside it. bad = `dq & rcp.BAD_DQ_BITS`.
   - Prototype on ~10 exposures spread over observations 4–13, then all 720
     (SLURM array, one task per exposure or per chunk; `slurm/run_tool.sbatch`
     shows the env setup).

   **ALL 720 DONE 2026-10-16**: `step4.py` with `M13_ALL=1` (task K of `M13_NTASK` takes files[K::N],
   skips finished ones, one `parts/<exp>.csv` + `_astro.json` per exposure), SLURM array 13876
   (36 tasks × 20 exposures, cpun-2xlg, 4 CPU/16 GB, 11 min each; ~26 s per exposure). Work folder,
   scripts and the sbatch now live in `s3-nexus/01055/analysis/m13_work/` (`step4_all/`, `slurm_forced720/`).
   The scripts still have `/home/mrizzo/m13_work` paths hard-coded: fix before rerunning.

5. **FIRST PASS DONE 2026-10-16** (`m13_work/step5.py` → `step4_all/`: `star_stats.csv`, `exposure_zp.csv`,
   `lightcurves.npz`, `zeropoints.png`, `rms_vs_mag.png`, `lc_examples.png`). Findings:
   - Zeropoints: rms 0.5 %, range 0.976–1.007, no trend over 17.5 h. Bright-star scatter per exposure
     1.4 % median (1.0–4.8 %), about twice the 11-exposure prototype.
   - 14 172 of 17 113 stars in > 80 % of exposures. Floor of the robust rms ~1 % for the brightest clean stars.
   - 2209 stars have χ²r > 5 (vs the per-mag robust scatter), but all of them except one change with the
     **dither position** (visit 001–012 within an observation, the same 12 offsets in all 10 observations)
     more than between observations. Example: #9235/#14531 jump ×5–10 in all 6 exposures of visit 011 of
     every observation (a detector defect under the star at that offset). Bimodal ones (#494, #769) trade
     flux with a neighbour within 3 px that CrowdPhot dropped. The strongest between-observation spreads
     (#12157, #9530, 300–1000 DN/s) scatter by ~100 % per exposure: blends, not variables.
   - No real variable found in this box yet. Next: mask the per-dither systematics (bad/hot pixels not in DQ?
     check the L2 DQ and a dark at those pixels), fit blends jointly instead of dropping sources, then repeat
     with a vetted list, and grow the box (known M13 RR Lyrae / V1 positions to target).
   - **Cause of the excess scatter (2026-10-16, aperture cross-check `m13_work/aper.py`, `aper_compare.py`,
     r 1.5/2.5 px, sky annulus 6–10 px, same refined positions; all 720 via SLURM 13914 → `aper/parts/`):**
     the 72 pointings repeat to 0.03 px in every observation, so same-pointing pairs (obs 4 vs 5) remove all
     static effects. Bright stars still scatter 1.2–1.4 % (ERR predicts 0.25 %), in both methods alike
     (correlation 0.61 at 3000–20000 DN/s), and not spatially coherent (neighbour correlation ≤ 0.05).
     Pixel level (pair `004003_0002` / `005003_0002`, MA table IM_66_6_V2, 6 resultants): (d2−d1)/ERR has σ 1.0–1.1
     for pixels without JUMP_DET at every level up to 1000 DN/s, but 1.6 / 3.9 / 9.0 for JUMP_DET pixels at
     50–150 / 150–400 / 400–1000 DN/s, and 17 for everything above 1000 DN/s (saturated within 66 s).
     JUMP_DET is set on ~12 of 21 core pixels of every star > 3000 DN/s (3.4 at 300–1000), so the L2 slopes
     of star cores are 4–17× noisier than ERR says: false jump detections split the 6-resultant ramps.
     Not fixable in the photometry (flagged pixels are most of each core). Next: refit the L1 ramps
     (romancal, jump detection off or a higher threshold for bright pixels; `roman-l1-batch` has the
     machinery) for a few exposures and redo the pair test.
   - **`dumo` (2026-10-16)**: every L2 file has a `dumo` array (float16; ~0 on unflagged pixels, −480…+90
     DN/s on JUMP_DET pixels) that corrects the false jump splits; use `data + dumo`. Pixel pair test:
     JUMP_DET pixels 4–14× ERR → 1.1–2.6×. Aperture, obs 4 vs 5 same pointings (`aper.py M13_DUMO=1
     M13_OBS=004,005` → `aper_dumo/`), r 1.5: 1000–3000 DN/s 1.44 → 0.46 %, 3000–20000 1.79 → 0.34 % (= ERR).
     CrowdPhot rerun with dumo (`step4.py M13_DUMO=1`, SLURM 13992 → `step4_dumo/`, step 5 run there): bright
     stars only 1.6 → 0.96 %, and **isolated faint stars get worse** (30–100 DN/s 5.3 → 7.6 %): their CrowdPhot
     flux moves by −7.8 % (scatter 7.9 %) while the aperture flux moves 0.01 %, same positions (0.007 px), ERR
     and job.toml. So CrowdPhot's background (`bkg_box_size = 25` native px, every box has bright cores) follows
     the bright-star cores. Next: try bkg_box_size 64/128 or a fixed sky (annulus / smooth map) on obs 4–5.
     The step-4/5 scripts now use the m13_work paths (no more `/home/mrizzo/m13_work`).
   - **Search tool (2026-10-16)**: `notebooks/m13_lc_tools.py` + `notebooks/m13_lightcurves.ipynb` (viewer =
     drizzle cutout + light curve + per-dither plot + neighbours + folded/BLS + L2 difference image; box search
     15–240 min + BLS 0.5–8.75 h, brightening search as the false-alarm control, vetting: common mode, ≥ 3
     pointings, neighbour flux loss, odd/even). On `step4_dumo`: 0 candidates, dips ≤ brightenings above SNR 10;
     injections: 5 % / 2 h boxes ~90 % recovered at mag_inst < −6, 1 % / 2 h ~40 % for the brightest only.
     `positions.npz` + `transit_search.csv` are cached in the work folder.
   Original plan:
   **Light curves**: per exposure zeropoint = clipped median of
   flux/median-flux over bright (SNR > 50) stars; RMS vs magnitude; flag
   variables (χ² vs constant, robust amplitude); a few example curves. M13 has
   known variables (RR Lyrae, Cepheid V1, etc.) to check against.

## Status 2026-10-16 (end of session): switch to aperture photometry, then the full SCA

### Findings this session
- **Positions are fine**: each exposure's own gwcs (includes the sub-pixel dithers) + an affine fit to ~380
  isolated stars; leftover offsets ≤ 0.06 px, rms 0.03 px (`step4_*/parts/*_astro.json`). Not the scatter source.
- **Use `data + dumo`** (L2 `dumo` array, see step 5 above). It fixes the bright-star excess scatter.
- **CrowdPhot forced photometry is not worth it for the light curves**: with dumo bright stars reach only
  ~1 %, faint isolated stars get worse, because its sky (`bkg_box_size = 25`) follows bright cores (step 5).
  It is also ~8× slower than apertures (26 s vs 3.4 s per exposure per box; full SCA ≈ 350 vs ≈ 12 CPU-h).
  **Keep CrowdPhot for the master list on the drizzle** (user's call).
- **No annulus subtraction** (user's suggestion, checked): the crowded 6–10 px annulus median adds
  ~0.36 DN/s/px of noise per star per exposure. Same-pointing pairs (obs 4 vs 5, data + dumo), noise per
  exposure in % of the *star's own* aperture flux, annulus / none: r 1.5: 2.06/1.59 (100–300 DN/s),
  0.91/0.76 (300–1000), 0.46/0.41 (1000–3000), 0.33/0.31 (> 3000); r 2.5 slightly better (0.26 % brightest).
  Raw sum = `f{r} + sky·πr²` from the existing `aper*/parts` tables. Needed instead: an **additive offset per
  exposure** (field sky varies 0.024 DN/s/px rms, 18.63–18.76) fitted with the zeropoint, and depths
  relative to the star's own light (faint isolated stars are ~5 % of their aperture light; neighbours + sky
  are the rest), i.e. master flux × EE(r).
- **Search tool** (`notebooks/m13_lc_tools.py`, `notebooks/m13_lightcurves.ipynb`, runs end to end in ~8 min
  on the box; see step 5). On the CrowdPhot+dumo light curves: 0 candidates. The tool reads any folder
  with `lightcurves.npz` (F, E, mjd, exps) + `parts/*.csv` (id, x, y): `lct.load(folder)`.

### In flight / just written (not yet checked)
- SLURM **14028** (`m13_work/slurm_aper_dumo/job.sbatch`): `aper.py` with `M13_DUMO=1` on all 720 exposures
  → `m13_work/aper_dumo/parts/` (144 obs 4–5 files were already there; the script skips existing ones).
  Check: 720 csv files, no Tracebacks in `slurm_aper_dumo/*.out`.
- `m13_work/aper_lc.py` (**untested**): raw_ij = z_j·T_i + c_j fitted by alternating clipped line fits over
  clean stars 30–20000 DN/s; writes `aper_dumo/lc_r1.5/` and `lc_r2.5/` (`lightcurves.npz` with
  F = S_i + (L_ij − T_i), S_i = flux_nat × EE(r) from `step4/psf_native.npy` (sum 0.974, the prototype
  stamp; the full-run stamp sums 0.986, a ~1 % depth scale), plus zp, sky_offset, star_light, aperture_light;
  `parts` symlink). Times are read from `step4_dumo/parts` (`start` column).

### Plan (in order)
1. When 14028 is done: `python m13_work/aper_lc.py`; check zp/sky_offset vs time, and that the same-pointing
   pair scatter of the output matches the numbers above.
2. Run `m13_lightcurves.ipynb` with `lc = lct.load('<m13_work>/aper_dumo/lc_r2.5')` (and r1.5). Compare
   rms vs mag and completeness (injections) with `step4_dumo`. Notes for the aperture version:
   - `search` works on F/median, which is now relative to the star's light. The `nb_dip_ratio` uses
     median-flux ratios = star-light ratios: fine.
   - A variable neighbour inside the aperture now shows up fully in the target; the neighbour veto + the
     L2 difference image are what separate them. Consider adding a per-star "contamination" column
     (aperture_light − star_light − sky) to the candidate table.
   - The brightening (control) tail had single-exposure outliers; check it again with apertures.
3. Full SCA, aperture only:
   - **Master list**: CrowdPhot on the ×4 drizzle in tiles (current box = 512² native = 2048² drz, step 3
     scripts in `m13_timeseries_sca02/scripts/` and `m13_work/step3*.py`), with ~40 native px overlap,
     keep each source in the tile whose core contains it. Saturated/near-saturated handling as in step 3.
     Try one outskirt tile and one near the core (1900, 2000) by eye first; ask the user before launching all.
   - **Positions per exposure without step 4**: move `refine()` (gwcs + affine on isolated stars, photutils
     free fits with the native PSF) out of step4.py into the aperture script; one affine per exposure over
     the whole SCA (check whether it needs to be per tile / higher order).
   - **Photometry**: aperture sums only (no annulus; drop it or keep `sky` as a diagnostic), whole file read
     once per exposure, SLURM array over exposures; ~1 min per exposure expected.
   - Then `aper_lc.py` + the search per tile (parallelise `search`; ~30 ms/star).
4. Later / optional: CrowdPhot forced photometry only for candidates and crowded areas, after fixing its
   sky (try `bkg_box_size` 64/128 or a fixed sky on obs 4–5).

## Status 2026-10-16 (late): aperture light curves done on the box; instructions for the whole SCA

Work folder `W = s3-nexus/01055/analysis/m13_work` (= `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work`).

### Where things stand on the box (x 2300–2812, y 1800–2312 native)
- Current products: `W/aper_dumo_gw/` (SLURM 14070, `aper.py` with `M13_DUMO=1 M13_OUTDIR=aper_dumo_gw`), then
  `M13_APER=aper_dumo_gw python aper_lc.py` → `aper_dumo_gw/lc_r1.5/`, `lc_r2.5/` (use r 2.5). In `lc_r2.5/`:
  `transit_search.csv` (all stars), `transit_search_clean.csv` + `candidates_clean.csv` (clean selection below),
  `figs/` (cand_*, nonsat_*, clean_cand_* PNGs from `lct.show`). `aper_dumo/` is the older run without the guide-window mask: don't use it.
- Zeropoints rms 0.16 %, sky offset rms 0.043 DN/s/px. Clean isolated unsaturated stars: robust rms per exposure
  0.57 % (300–700 DN/s), 0.33 % (700–1500), 0.24 % (1500–3000), close to ERR.
- **Search result: no real candidates.** Clean selection (7703 stars: `clean`, median flux < 5000 DN/s, > 80 % of
  exposures, no master neighbour > 0.3× within 2 px): SNR > 10 dips 35 vs brightenings (control) 116; `lct.candidates`
  passes one star (#16568, 5 DN/s, depth 8.6 at the last exposure: not real). Completeness (`lct.inject`) not yet
  measured on the aperture light curves.

### Lessons (each one cost a session; check for them on the full SCA)
1. **Guide window**: pixels in the guide-window strip are exactly 0 and carry only `GW_AFFECTED_DATA`, which is not in
   `roman_crowdphot.BAD_DQ_BITS`. Summing them made fluxes negative (#9213, x ≤ 2543). `aper.py` now ORs that bit into
   the bad mask (`BAD_BITS`). Any new photometry code must do the same.
2. **Bright stars (≳ 10 000 DN/s, core saturates within 66 s) jump to a fixed ×1.9** in ~30 % of exposures, tied to
   the pointing (the same visit/exposure in most of the 10 observations), not to time or exposure number. Origin not
   investigated (user's call); likely the L2 slope or `dumo` of saturated cores. Treat stars above ~5000 DN/s as
   unusable for the search. All top raw-search candidates were these.
3. **Dither correction trap**: `LC._dither_terms` divides by the per-pointing median over the 10 observations. Where the
   ×1.9 state is in > 5 observations, normal exposures come out at ~0.53. So 0.5× points on bright stars are artifacts too.
4. **Negative-flux guard in `aper_lc.py`** (`F + 3E < 0 → NaN`) removed 160k points from 2716 faint stars: their real
   scatter (crowding) is far above ERR, so it cuts their low tail only and biases them against dips. Replace it by a
   symmetric outlier rule or by `F < 0` only, and keep the faint/crowded stars out of the search instead.
5. **Faint stars in crowded spots**: aperture light is mostly neighbours + sky (star / aperture light median 0.24 at
   r 2.5), so "depths" > 1 appear. Stars split into two master entries (e.g. #6870/#6869, 1.4 px) trade flux.
   Select by isolation (above) and require depth < 1.
6. **Viewer**: the neighbour panel in `lct.show` has a fixed y-range (fallback spacing 0.05 when there are no
   neighbours), so big outliers are drawn off-panel. Use the top panel to judge outliers.

### Instructions for extending to the whole SCA02
Ask the user before launching anything large (SLURM arrays over all 720 exposures, CrowdPhot over all tiles), and
before reading files they haven't named outside this work folder and the scripts listed here.
1. **Master list (CrowdPhot on the ×4 drizzle, kept per the user)**: tile the SCA in 512² native (2048² drz) tiles with
   ~40 native px overlap; per tile run the step-3 recipe (`m13_timeseries_sca02/scripts/`, `W/step3*.py`: stamp ±40
   native px from `psf_drz_full.npy`, saturated-star handling via NEXP/local < 0.9, `near_saturated` from the model halo
   > 5 DN/s per drz px). Keep each source in the tile whose core (tile minus half the overlap) contains it. Run one outskirt
   tile and one near the core (native ~1900, 2000) first and check them by eye (circles on data + residual) before the rest.
   Also mask the guide-window strip on the drizzle (check its DQ/NEXP there). Merge to one CSV with the same columns as
   `master_box_x2300-2812_y1800-2312.csv` (x_nat, y_nat, flux_nat, saturated, near_saturated).
2. **Positions per exposure**: `aper.py` currently reads per-exposure x/y from `W/step4_all/parts/*.csv` (box only).
   Move `refine()` from `W/step4.py` (reference gwcs → sky → exposure gwcs, then an affine fitted to isolated stars with
   photutils free fits on the native PSF) into a new photometry script. Fit one affine per exposure over the whole SCA and
   check the residuals per tile; go to per-tile or second order only if they exceed ~0.05 px.
3. **Photometry**: aperture sums r 1.5 and 2.5 on `data + dumo` × area map, bad = `BAD_DQ_BITS | GW_AFFECTED_DATA` | not
   finite, `bad{r}` = flagged pixels in the aperture (exposure point dropped if > 0). Read the whole file once per exposure.
   SLURM array over exposures (template: `W/slurm_aper_dumo_gw/job.sbatch`, 24 tasks × 4 CPU); new output folder.
4. **Light curves**: `aper_lc.py` (hard-coded `MASTER`, `PSF = step4/psf_native.npy` and times from `step4_dumo/parts`:
   make these parameters; take times from the L2 `meta.exposure.start_time` instead). Fit zeropoint + sky offset per
   exposure over the whole SCA first, then check them per tile (if they differ by tile, fit per tile). Fix the guard (lesson 4).
5. **Search**: `notebooks/m13_lc_tools.py` hard-codes `MASTER` (box CSV): make it a `load()` argument. Selection as above
   (clean, < 5000 DN/s, > 80 % coverage, isolated), `lct.search(lc, stars=sel)` (~23 ms/star; parallelise over chunks of
   stars for ~10⁵ stars), `lct.candidates(cand)`, then `lct.show` on each candidate and check by eye. Measure completeness
   with `lct.inject` on the same selection.
6. **Checks to report**: rms vs flux for clean isolated stars per tile (should match the numbers above outside the core);
   dips vs brightenings above SNR 10 per magnitude; known M13 variables in the field (RR Lyrae, V1) recovered or not.

## Gotchas

- Importing `roman_phot` used to switch matplotlib to Agg (now skipped in Jupyter).
  If plots vanish, run `%matplotlib inline` after the imports.
- `jupyter nbconvert` isn't installed. To test a notebook, exec its code cells in a
  script with `plt.show` patched to save PNGs.
- MAST queries over all SCAs of 1055 take about 10 min (row-cap splitting).
  Always pin `--detector WFI02` or use the local files.
- The drizzle FITS is 4 GB per extension. Read boxes with `.section`, not
  `getdata`.
- CrowdPhot Julia compile time is ~15 s per call. Several job folders in one
  `julia run_crowdphot.jl DIR1 DIR2 ...` call share it (run_psf_job runs one at
  a time; batch for the 720).

## Status 2026-10-16 (night): whole-SCA02 pipeline (aperture only, no annulus)

Folder `S = W/sca02/` (`W` = m13_work). Scripts, in order; each SLURM sbatch is in `S/slurm/`, logs next to it.
| step | script | what | output |
|---|---|---|---|
| 1 | `tile.py` (`tiles.sbatch`, array 0-63, k = 8·row + col) | step-3 recipe on 512² native tiles of the ×4 drizzle, padded 48 native px; `psf_drz_full.npy`; saturated stars (NEXP holes) wing-fitted + subtracted; `M13_PNG=1` writes check PNGs | `S/tiles/tile_R_C.csv/.json/.png` |
| 2 | `merge.py` | sources from the tile whose core holds them, cross-tile duplicates < 0.5 px dropped, `near_saturated` (halo > 5 DN/s/drz px) on the merged list, `iso` (no neighbour > 0.3× within 2 px), `id` | `S/master_sca02.csv` |
| 3 | `phot.py` (array over exposures) | ref gwcs → sky → exposure gwcs + affine (`M13_ORDER`) from free PSF fits of ≤ 4000 isolated clean 300–5000 DN/s stars spread over the 64 tiles (per-tile residuals in the json); aperture sums r 1.5/2.5 on (data + dumo) × area, bad = BAD_DQ_BITS ∣ GW_AFFECTED_DATA | `S/phot/parts/<exp>.npz/.json` |
| 4 | `lc.py` | z_j, c_j over the SCA (40 000 clean stars), same fit per tile as a check (`tile_zp.csv`; `M13_ZP=tile` applies it); no negative-flux guard; times from L2 start_time | `S/phot/lc_r{1.5,2.5}/lightcurves.npz`, `positions.npz` |
| 5 | `search.py search` (array) / `search.py report` | `m13_lc_tools` search on clean, iso, 200–5000 DN/s, > 80 % coverage, star/aperture light > 0.3; report = candidates (depth < 1), dips vs brightenings per mag, rms per tile, injections, `figs/cand_*.png` | `lc_r2.5/search/part_*.csv`, `transit_search_clean.csv`, `candidates_clean.csv`, `summary.txt`, `rms_vs_flux.png`, `completeness.csv` |

`m13_lc_tools.load(folder, master=S/'master_sca02.csv')` now takes the master list (default still the box).

Test tiles (SLURM 14131, before the fix below): 3_3 (next to the core, 17 768 core sources, 133 s), 3_4 (16 884, 126 s),
0_7 (corner, 11 534, 53 s). 3_4 vs the old box master in the overlap: bright stars match (100–1000 DN/s 1421 of 1521,
> 1000 DN/s 542 of 561, flux ratio 0.995). Seen by eye:
- Corner tile: thousands of spurious ~0.5 DN/s detections on blank sky (drizzle noise is tiny; median flux_nat 0.47).
  Harmless for the search (selection starts at 200 DN/s) but they bloat the list. Possible later cut: flux_nat > 1–2.
- Some NEXP holes are not saturated stars (no drizzle peak there, or next to a bright unsaturated star): they were
  wing-fitted and subtracted (black/white residual pairs). **Fixed** in tile.py: a hole counts only if the smoothed drizzle
  peaks within 4 drz px of it and the wing flux > 3000 native DN/s; only accepted holes are masked. Rerun = SLURM 14155.
- Near-core tile: residual MAD 0.88, many bright stars badly fit; expected (confusion). The search selection
  (iso + star/aperture light > 0.3) should keep those out; check the rms-per-tile map.

Saturated-star check, second fix (SLURM 14158): saturated cores are NaN/depressed in the drizzle, so a peak test rejected
real ones. Now: a hole counts if the light at 6–10 drz px is > 3× that at 16–24 px, the ring centroid is within 3 drz px,
and the wing flux > 3000 native DN/s. Result: 3_3 108 accepted / 24 rejected, 3_4 125 / 19 (circles now on bright stars),
0_7 0 / 30 (its holes have no light around them at all: not stars). `M13_DEBUG=1` prints the per-hole numbers.
Leftover as in step 3: dark over-subtracted halos around fainter saturated stars (their neighbours are `near_saturated`).
phot.py tested on 2 exposures with the 3 test tiles: 7 s per exposure, shift (0.030, 0.041) / (−0.007, 0.001) px
(same as step 4), affine rms 0.050 px, per-tile residual ≤ 0.015 px; 94 % of r 2.5 apertures without a bad pixel.
**lc.py and search.py are untested** (written this session; run directly if they crash).

### Overnight chain (submitted 2026-10-16, each waits on the previous)
| job | what | dependency |
|---|---|---|
| 14161 | tiles, array 0-63 (with PNGs) | — |
| 14225 | merge → `master_sca02.csv` (exits if < 64 tiles) | afterany 14161 |
| 14226 | phot, array 0-47 (15 exposures each) | afterok 14225 |
| 14227 | lc | afterany 14226 |
| 14228 | search, array 0-31, r 2.5 | afterok 14227 |
| 14229 | report → `phot/lc_r2.5/summary.txt` | afterany 14228 |

### Next session: checks
1. `sacct -j 14161,14225,14226,14227,14228,14229 -X --format=JobID,State,Elapsed,MaxRSS`; logs in `S/slurm/`.
   If a step failed: fix it, then resubmit it and the later steps by hand. tile.py (per task), merge and lc redo
   everything; phot skips exposures that already have a json.
2. Merge output line (sources, saturated, near_saturated, clean+iso 200–5000). Look at a few `tiles/*_centre.png`
   (core row 3–4, edges) by eye.
3. phot: 720 json files; `rms_after`, `tile_resid_max` (go to `M13_ORDER=2` if > 0.05 px).
4. lc: `tile_zp.csv` (z/c per tile vs SCA; if tiles differ by more than the noise, rerun with `M13_ZP=tile`).
5. `summary.txt`: rms per tile vs the box numbers (0.57 / 0.33 / 0.24 % at 300–700 / 700–1500 / 1500–3000 DN/s),
   dips vs brightenings, completeness, candidates; look at every `figs/cand_*.png` (lessons 2–5 above).
6. Then known M13 variables in the field (V1, RR Lyrae) and r 1.5 (`M13_R=1.5` for search.py).

## Status 2026-10-16 (day): whole-SCA results checked, candidates found

All of 14161–14229 completed. Report + candidates: `S/var/REPORT.md`, `S/var/candidates_final.csv` (22 rows: 7 eclipses /
EBs, 8 new periodic, 5 known SX Phe/V*, RR Lyrae halos). Astrometry fine at first order; rms per tile matches the box.
- The dip search's 0 candidates came from the `common_mode` veto (median 0.07 over all stars on long boxes, cut 0.02).
  Fixed in `m13_lc_tools._vet` (dip must also be ≥ 30 % of the target's depth). **Rerun search (14228-style) + report.**
- Added `S/var/var.py` (between-observation spread) and `S/var/ls.py` (Lomb–Scargle, SLURM array): they find what the box
  search can't (pulsators; faint/split eclipsing stars). Dither-cadence aliases at 0.41 h and 0.75–0.95 h.
- Known RR Lyrae / W Vir are all saturated (no light curves); only their halos in neighbours' apertures vary.
Next: rerun the search with the fixed veto; periods for EBs; check the new periodic stars on the L2 difference
images; r 1.5; try `M13_ZP=tile`.

## Status 2026-10-16 (afternoon): decontaminated light curves, GIFs

- **Negative flux/median** came from lc.py giving star i every change inside its aperture: a variable neighbour's change
  (DN/s) can exceed a faint star's own light (#481244 next to eclipsing #481245, #496000 next to PK 3).
- `S/deblend.py` (every star an unknown, per-exposure sparse LSQR on the aperture couplings A_ik = PSF of k inside
  aperture i): **rejected**, rms ×3 on constant stars (1000–5000 DN/s 0.71 → 2.2 %; ~62 couplings per star near the
  core, overlapping apertures, near-duplicate master entries).
- `S/decontam.py` (SLURM 14353, minutes, no pixel reads) → `S/phot/lc_r2.5_decontam/` (+ `variables.csv`): only 86
  variables are unknowns (one per 6-px cluster of flagged stars from var_stats score > 6, ls_all periodic, candidates_final;
  the saturated known variable of a cluster if any, else the largest DN/s change), fitted per exposure on all apertures
  within 15 px (σ = E ⊕ 1 % of aperture light), their light removed from the neighbours; saturated variables get
  flux_nat + df. Constant stars unchanged. #481244, #496000, #471604, #473598 now flat; #481245, PK 3, #626779 keep
  their signal; saturated RR Lyrae NGC 6205 206 (#349666) gets a light curve from its halo (~25 % slow change).
  `S/var/decontam_examples.png`. Use this folder for the search from now on (`lct.load(S/'phot/lc_r2.5_decontam', master=...)`).
- Remaining negatives are mostly noise: 385k of the 410k stars < 0 in > 5 exposures have flux_nat < 10 DN/s (mostly
  spurious blank-sky detections, rms/own light 1.5 below 2 DN/s). Above 30 DN/s ~10k stars (1.6–5.6 %) remain: not
  investigated. A master cut at flux_nat > a few DN/s would remove most.
- **GIFs**: `S/var/gifs.py cut|render [LCDIR]` (SLURM `var/gifs.sbatch`, ~10 min) → `S/var/gifs/lc_r2.5_decontam/*.gif`,
  28 targets (candidates_final + saturated RR Lyrae/W Vir + the two faint neighbours), one frame per visit (120):
  L2 data + dumo, minus the median frame, light curve with time marker. Cutouts are resampled (bilinear) on a grid
  centred on each exposure's WCS + affine position: integer cuts jittered by ±0.5 px between dithers. Dipoles left on
  bright stars in the difference panel are undersampling (pixel phase), static per dither position.
- Next: rerun the dip search + report on `lc_r2.5_decontam` with the fixed `common_mode` veto; look at the > 30 DN/s
  stars that still go negative; EB periods; r 1.5; `M13_ZP=tile`.
- **Candidate pages on the decontaminated curves**: `S/var/cand_pages.py [LCDIR]` (SLURM `var/cand_pages.sbatch`,
  `lct.load` dither-corrected R) → `S/var/figs_decontam/page_<id>.png`: drizzle cutout with target, 3 nearest neighbours
  (> 30 DN/s, squares) and 3 constant edge stars (8–13 px, one per 120° sector, flux closest to the target's; wider/looser
  fallback in crowded spots, circles) | target light curve | the 6 others on the target's scale, offset, rms labelled.
  #88840 (corner) has 2 neighbours and no edge star. GIFs now also mark one constant edge star (cyan) and plot its light curve.

## Session record 2026-10-16 (Claude, after the overnight chain), for whoever takes over

User: Maxime. Everything below is in `S = m13_work/sca02` (= `$ROMAN_PHOT_OUTPUT_ROOT/01055/analysis/m13_work/sca02`).
Done this session, in order (details in the "(day)" and "(afternoon)" sections above):
1. Checked overnight jobs 14161–14229 (all COMPLETED); astrometry, tile zp, rms per tile → `S/var/REPORT.md`.
2. Dip search gave 0 candidates: `common_mode` veto broken (median 0.07 > cut 0.02). Fixed in `notebooks/m13_lc_tools.py` `_vet`.
3. Added variability score (`S/var/var.py`) + Lomb–Scargle (`S/var/ls.py`, SLURM 14333); SIMBAD cross-match
   (`var/known_variables_match.csv`); viewer pages (SLURM 14332, `var/figs/`); `var/candidates_final.csv` (22 rows).
4. Negative fluxes: `S/deblend.py` rejected (noise ×3, proto SLURM 14350, cancelled); `S/decontam.py` (SLURM 14353)
   → `S/phot/lc_r2.5_decontam/`.
5. GIFs `S/var/gifs.py` (SLURM 14351, 14354 resampled, 14356 + comparison star) → `var/gifs/lc_r2.5_decontam/`.
6. Candidate pages with neighbours + edge stars `S/var/cand_pages.py` (SLURM 14375) → `var/figs_decontam/`.
7. Scripts parametrised for a second pass (keeps pass-1 outputs): `search.py` `M13_LCDIR`; `var.py S [LCDIR] [OUTDIR]`;
   `ls.py S N [LCDIR] [OUTDIR]`; `decontam.py` `M13_VARDIR` (var_stats/ls_all source), `M13_OUT`.

### Pass 2 plan (rerun detection on the decontaminated light curves): status updated per step
`D = S/phot/lc_r2.5_decontam`, `V2 = S/var2`.
| step | what | how | status |
|---|---|---|---|
| P1 | dip search with fixed veto | `S/slurm/search2.sbatch` (array 0-31, `M13_LCDIR=D`) → `D/search/part_*.csv` | done (SLURM 14377) |
| P2 | report | `S/slurm/report2.sbatch` (afterany P1) → `D/summary.txt`, `candidates_clean.csv`, `completeness.csv`, `figs/` | done (14378): 0 vetted candidates, dips < brightenings in every mag bin |
| P3 | variability score | `S/var2/var.sbatch`: `var.py S D V2` → `V2/var_stats.csv` | done (SLURM 14379) |
| P4 | Lomb–Scargle | `S/var2/ls.sbatch` (array 0-15, afterok P3): `ls.py S 16 D V2` → `V2/ls_*.csv`, merged by `V2/compare.py` | done (SLURM 14411) |
| P5 | compare with pass 1 | `V2/compare.py` → `V2/candidates_pass2.csv` | done: 41 groups, 0 new; the 5 pass-1 ones not re-found are explained (REPORT.md, "Pass 2") |
| P6 | decontam pass 2 if P5 adds variables | `M13_VARDIR=V2 M13_OUT=S/phot/lc_r2.5_decontam2 decontam.py` (on the original lc_r2.5); pages + GIFs for new ones | skipped (nothing new) |
| P7 | write up | `var/REPORT.md`, this file, `var/candidates_final.csv` (v2) | done; candidates_final.csv unchanged |

Still open after pass 2: EB periods (#473599, #586541, the other eclipses); the > 30 DN/s stars that still go
negative (~10k); r 1.5 (`M13_R=1.5`); `M13_ZP=tile`; master cut flux_nat > a few DN/s.

## Difference imaging (DIA) for the crowded regions (started 2026-10-16, evening)

Why: in the core, neighbours' light dominates each aperture (star / aperture light median 0.24), the master list
is poorer (residual MAD 0.88), and the search selection (iso, own light > 0.3) leaves most core stars out.
The 72 pointings repeat to 0.002–0.08 px in all 10 observations (checked from `phot/parts`, shift nearly uniform
over the SCA: non-uniform part ≤ 0.012 px), so each exposure can be compared with the other 9 at its own pointing
on the same pixels: everything constant (neighbours, saturated halos, spikes, detector pattern, pixel phase) cancels.

Method (`S/dia.py`, one SLURM task per pointing, output `S/dia/parts/<exp>.npz/.json`):
1. Load the pointing's 10 exposures: (data + dumo) × area, err × area, bad = BAD_DQ_BITS | GW_AFFECTED_DATA | not finite.
2. Reference for exposure j = median of the other 9 (leave-one-out: no self-subtraction of the star's own
   signal or noise), variance ≈ (π/2)·mean(err²)/9.
3. Per 512-px tile: I_j = z·R + c fitted robustly on the pixels; D = I_j − z·R − c.
4. Per master star: linear PSF fit at the fixed position (phot.py's refined x, y of exposure j) on 5×5 px of D:
   ΔF = Σ w P D / Σ w P², w = 1/(err_j² + var_R), P = native PSF (`step4/psf_native.npy`) at the star's sub-pixel phase.
   Optionally (`M13_GRAD=1`) also F·∂P/∂x, F·∂P/∂y so the star's own residual shift is absorbed.
5. Light curve (`S/dia_lc.py`): F = flux_nat + ΔF − median(ΔF), plus a per-exposure scale/offset fitted on constant
   stars, in the same `lightcurves.npz` format as lc.py, so `m13_lc_tools` / search.py / var.py read it unchanged.
Caveat: a star varying in step with the 12-visit × 6-exposure pattern partly cancels in its own reference; eclipses
(one observation of 10 per pointing) and pulsators unrelated to the cadence don't.

Test plan: tiles 3_3 (core), 3_5 (intermediate) and 6_6 (outskirts); compare rms vs flux for all stars and for the clean
iso ones against `phot/lc_r2.5`; then injections; then ask before running the whole SCA.

### DIA test results (2026-10-16, night): tiles 3_3 (core), 3_5, 6_6 (outskirts), all 720 exposures
Runs: SLURM 14435/14436 (`dia_test/`, PSF only), 14507 (`dia_test_grad/`, `M13_GRAD=1`, tiles 3_3 + 6_6), 72 tasks of ~130 s
(load 15 s, the rest median + fits; cpun-2xlg, 4 CPU, 24 GB). No GPU needed. Then `dia_lc.py`, `dia_compare.py`
(→ `<dia>/compare_tiles.csv`, `compare_rms.png`). Normalised difference images: MAD 1.03–1.15 of the predicted noise.
- **Per-tile star scale is needed** (now the default in dia_lc.py, `M13_ZP=sca` for the old way): the pixel-level z of a
  sparse tile is set by sky pixels and misses a per-exposure scale of 0.85 % rms (6_6; core 0.34 %, weakly correlated).
  6_6 bright stars 0.59 → 0.29 %. No further spatial common mode inside a tile (64–256 px cells change nothing).
- Shift terms (`M13_GRAD=1`) help slightly (core 3000–5000 DN/s 0.41 → 0.32 %, dither-corrected): use them.
  The residual vs within-pointing shift is only ~2 %/px × 0.017 px rms, so shifts are not the main term.
- **Compare without dither correction for DIA.** Its reference is already per pointing; a second per-pointing division
  (and the aperture's, see below) removes noise artificially. Raw robust rms, clean unsaturated stars, M13_GRAD=1:
  | tile | DN/s | DIA rms | DIA predicted | aperture rms | aperture predicted |
  |---|---|---|---|---|---|
  | 3_3 core | 300–700 | 1.12 % | 0.83 % | 2.57 % | 1.00 % |
  | 3_3 core | 1500–5000 | 0.44 % | 0.34 % | — | 0.35 % |
  | 6_6 outskirts | 300–700 | 0.70 % | 0.63 % | 0.68 % | 0.63 % |
  | 6_6 outskirts | 1500–5000 | 0.35 % | 0.30 % | 0.38 % | 0.31 % |
  Dither-corrected aperture for comparison (biased ~8 % low): core 1.17 % / ~0.28 %, outskirts 0.53 % / ~0.22 %.
  Stars below 2 % rms in the core tile: DIA 8588 vs aperture 7981 (dither-corrected); faint core stars 30–100 DN/s 5.2 % vs 6.9 %.
- So: DIA removes the crowding systematics (core ×2.3 better than raw apertures at 300–700 DN/s) and needs no
  dither model; in the core it is still ~30 % above its own predicted noise (unexplained, independent star to star).

### The quoted precision numbers (0.54 / 0.36 / 0.25 / 0.19 %) are ~8 % optimistic
`S/var/precision_evidence.py` → `var/precision_evidence.png/.csv` (x in F146 AB, rms also in mmag). They are reproduced
exactly (median of 64 tile medians, search selection, dither-corrected), but lie below the pipeline-ERR noise
(0.62 / 0.45 / 0.34 / 0.26 %), because dividing by a per-pointing median of 10 that includes the point removes ~8 % of
its noise. Without the correction: 0.74 / 0.53 / 0.41 / 0.37 % (static per-pointing terms). AB bins: 19.90–20.82,
19.07–19.90, 18.32–19.07, 17.76–18.32 (AB = 27.01 − 2.5 log10 DN/s, from L2 PHOTMJSR 0.20976 and pixel area 2.72e-13 sr).

### Other products this session (S/var/)
- `rms_vs_mag.py` → `rms_vs_mag_lc_r2.5_decontam.png/.csv`: rms (no dither correction) vs AB for all and clean iso stars;
  > 5000 DN/s (AB < 17.76) shaded as unusable (×1.9 jumps).
- `finder_map.py` → `finder_map.png` (full SCA on the 720 stack) and `finder_map_core.png` (1200² px around the core):
  16 candidates (7 eclipse, 7 periodic, 2 unclear) + 78 SIMBAD variables (5 recovered, 15 saturated, 58 flat).
  Correction to earlier counts: 7 new periodic, not 8 ([SWL2011] 4 = #373124 is the known one).
- `showcase/known/`, `showcase/candidates/`: copies of the pages (figs_decontam) and GIFs per group.

### DIA next steps
1. Search on the DIA light curves of the test tiles (no dither correction: `lct.load(..., dither_correct=False)`),
   injections (inject into the pixels before differencing to include the reference's partial absorption), and check
   that the known SX Phe / eclipses in these tiles come back.
2. The core's 30 % excess over predicted noise: try a 7×7 box, PSF fitted on the reference (instead of master flux_nat for
   the shift terms), and reference = mean of the other 9 with outlier clipping (median noise is 1.25× the mean's).
3. Then ask before running the whole SCA: 72 tasks × ~3 min (M13_TILES=all), lightcurves ~5 GB.

### DIA search on the test tiles (2026-10-16, night; tiles 3_3 + 6_6, `dia_test_grad/lc`)
`search.py` now has `M13_DITHER=0` (no per-pointing correction: use it for DIA) and `M13_ISO=0` (no isolation cut).
Jobs (sbatch files in `S/dia/slurm/`): search 14582 (8 tasks, ~1 min each), report 14590, var 14591, LS 14592 (4 tasks);
var/LS output in `dia_test_grad/var/`.
- Selection without the isolation cut: **6938 stars** in the two tiles (the aperture search had ~5500 iso ones there).
  SNR > 10: 2 dips vs 1 brightening. Report passes 3:
  - **#355793** (x 1720, y 1927, 2580 DN/s, AB 18.5, not isolated): smooth symmetric dip ~6 %, ~3.5 h, t ≈ 5–9 h, in all 72
    pointings, common mode 0.003. New (no candidate or SIMBAD variable within 145 px). Neighbour #355794 (1.9 px, equal flux)
    shows ~1/3 of the dip: leakage between the independent fixed-position fits. Strong new eclipse candidate.
  - #367795 (750 DN/s): ~2 % slow drift over 17 h, high in the first 2 h: unclear. #351539: 0.35 % at the end, SNR 7.3 vs 5.3: marginal.
- Variability / periodicity on 17 405 stars (30–5000 DN/s): DIA and aperture find the same periodic stars (#366567 4.85 h
  power 0.87, = pass-1 candidate; #368265 ~8 h; #353002 0.95 h, at the edge of the alias window), but **DIA has no dither
  aliases** (power > 0.3 at 0.38–0.45 / 0.7–0.95 h: 0 vs 9 for apertures). No var score > 10 in either.

### Pixel injections (`dia_inject_plan.py` → `dia.py M13_INJECT` → `dia_lc.py` → `dia_inject_recover.py`, SLURM 14593 + 14669)
1200 stars (150 per depth 0.5/1/2/5 % × 30/120 min, ≥ 12 px apart, 754 in 3_3, 446 in 6_6), box dips subtracted from the L2
pixels (depth × flux_nat × PSF ±7 px) before the references are built → `dia_inj/`; compared with the same dips put into the
clean light curves (search.py report's method), same search and false-alarm threshold. `dia_inj/lc/inject_recovery.csv`.
- **The leave-one-out reference does not absorb the signal**: recovered fractions agree within the counting noise
  (e.g. 1 % × 120 min: 0.96 / 0.78 / 0.36 pixel vs 0.96 / 0.80 / 0.40 light curve at AB 17.7–19 / 19–20 / 20–21.3;
  2 % × 30 min 0.96 / 0.90 / 0.46 vs 1.00 / 0.90 / 0.48); measured depth / injected 0.98–1.05 (5 % × 120 min reads 5 % deep).
- So light-curve injections are a valid completeness measure for DIA.
- Memory: the recovery script loads two full-SCA light-curve sets: run it as a job (120 GB), not on the login node.

### Dither pattern (from a talk slide on this dataset, checked)
Slide: "12-point pattern spanning about 4 × 4 px (60 distinct positions per 72-exposure cycle, repeating every 1.8 hr);
722 F146 exposures at 82 s cadence over 17.7 h". Checked on obs 004 (`phot/parts` positions): **exposures 2 and 6 of every
visit land on the same position to < 0.1 px → 60 distinct positions per observation**; offsets span x −0.67…5.11,
y −0.65…4.54 px (12 visit centres ~4 × 4 px, ±0.7 px sub-steps within a visit). We use 720 files (obs 4–13; obs 3 has 8
more, excluded for its large dithers), 17.5 h; the slide's 722 / 17.7 h is probably a slightly different selection (not checked).
Consequence for DIA: for those 12 pairs per observation the reference could use 19 exposures instead of 9 (lower reference
noise for 1/6 of the exposures); not done yet.

### Whole-SCA02 DIA run (submitted 2026-10-16, night)
Output `S/dia/` (parts, `lc/`, `var/`); sbatch files and logs in `S/dia/slurm/`. M13_TILES=all, M13_GRAD=1.
| job | what | dependency |
|---|---|---|
| 14671 | dia.py, array 0-71 (one pointing each): done, 720/720, ~5.5 min per task, no errors | — |
| 14672 | dia_lc.py → `dia/lc/lightcurves.npz` (per-tile star scale) | afterok 14671 |
| 14673 | search.py search, array 0-31 (M13_DITHER=0, M13_ISO=0) | afterok 14672 |
| 14674 | search.py report → `dia/lc/summary.txt`, `candidates_clean.csv`, `figs/` | afterany 14673 |
| 14675 | var.py → `dia/var/var_stats.csv` | afterok 14672 |
| 14676 | ls.py, array 0-15 → `dia/var/ls_*.csv` | afterok 14675 |
Checks next session: 720 json in `dia/parts/`, no Tracebacks; summary (dips vs brightenings per mag); candidates by eye;
compare with `var/candidates_final.csv` (adapt `var2/compare.py`); rms per tile vs the aperture run (`dia_compare.py`
needs `M13_TILES`-style measured ids: works with the full run as is).

### Shareable light curves (2026-10-16): `S/share/` (`export_lc.py`, SLURM 14797, ~3 GB)
- `share/m13_sca02_f146_dia/` (DIA, 278 889 stars) and `share/m13_sca02_f146_aperture/` (aperture r 2.5 decontam,
  dither-corrected, 267 398 stars). Each: `<name>.fits` (STARS table with RA/Dec from the reference gwcs, AB mag, rms, flags,
  candidate class, SIMBAD name; EXPOSURES table with MJD start/mid; FLUX and FLUX_ERR images [star, exposure] in µJy),
  `stars/*.csv` (83 candidates / catalogued variables), `README.txt`. Kept: unsaturated, > 30 DN/s, > 80 % coverage.
- Rerun after the DIA search adds candidates (candidate_type comes from var/candidates_final.csv).
