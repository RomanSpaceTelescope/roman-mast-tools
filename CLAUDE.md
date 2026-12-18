For every request, always document your work in a dedicated markdown file as you go. Make appropriate use of flow diagrams to describe the code you write and actions you take. Explain everything at the level that a graduate student can easily follow and explain themselves. When writing notes, be explicit about what commands were sent, including any SLURM parameters. Add frequent plots including convincing "money plots". 

If it exists, load the ~/env.sh and activate the roman-mast-tools conda environment if you run the functions below.

Before any `sbatch` submission, `source ~/env.sh` in the same shell, then export the MAST token from the repo: `export MAST_API_TOKEN="$(cat mast_api_token.txt)"`. `~/env.sh` does not set the token, and SLURM jobs inherit only the submitting shell's environment. Without it, `roman-nea` and other EDB/MAST steps fail with "API token must be provided" (job 35721 did, 4919 exposures without NEA).

When you find it pertinent, augment this markdown with links to lessons learned that may be useful in the future. Keep it short: put the details in `docs/reference/module-notes.md` (per module) or a dated file in `notes/`, and add only a one-line link here.

cd to the repo root before executing code in roman-mast-tools. The MAST token is in mast_api_token.txt and the config.ini sets where to save all outputs (typically, an S3 bucket)

You are usually on the login node. Do any non-trivial processing through SLURM. 

## Where to look

- `README.md` — front page, tools table. `docs/README.md` — index of `docs/workflows/` (step-by-step on real data: 1062, 1043, 1084, 1024, ice monitor) and `docs/reference/` (every tool's options, outputs, known problems).
- `docs/reference/module-notes.md` — **the detail behind the file map below**: per module, design decisions, defaults, test results and traps. Read the section of a module before changing it.
- `docs/reference/internals.md` — how streaming works, `config.ini`, environment variables, dependencies, other scripts and notebooks, FAQ.
- `DEVELOPMENT.md` — setup, running a worktree with an existing env, iterating without re-streaming.
- `.claude/skills/roman-mast-tools.md` — orientation skill for `roman_mast`/`roman_fits`/`roman_metadata`/`roman_view_sca`/`roman_phot` (MAST filter axes, 60 s pre-signed URL expiry, AsdfFile gc-on-close, conda env + SSL hook). Load it before working on those; it does not cover telemetry.
- `notes/`, `notebooks/*.md` — dated handoffs and investigation logs.

## Common tasks

- **Real-data run**: from the repo root, `MAST_API_TOKEN=$(cat mast_api_token.txt) roman-phot ...`; outputs go under the `config.ini` root as `<root>/<program>/exposures/<exp_label>/`. Local L2 instead of MAST: `--l2-dir PATH`.
- **Many exposures / groups on SLURM**: `roman-phot-batch plan|run|report` (`slurm/README.md`), `roman-group-batch` for stacks/mosaics, `roman-l1-batch` for L1 → L2; `sbatch --array slurm/run_tool.sbatch roman-<tool> ... --slurm-array` for tools with `--count`/`--slurm-array`/`--merge`. Source `~/env.sh` and export the token first (above).
- **Find what was run and what it wrote**: `roman-cmdlog --find PATH` (every roman-* CLI logs itself; new CLIs need `@roman_cmdlog.logged('roman-x')`).
- **Add a module or console script**: `py-modules` / `[project.scripts]` in `pyproject.toml`, `pip install -e .`, a one-line entry in the file map below, a section in `docs/reference/module-notes.md`, user docs in `docs/reference/` + the README tools table.
- **Change a tool's options or outputs**: update its `docs/reference/` page (and workflow page if the example output changes) and its module-notes section.

## File map

One line per module; details in `docs/reference/module-notes.md` (same groups and order).

**Data access, images, stacks, mosaics** (`data-access.md`, `stacks-and-mosaics.md`, `roman-color.md`, `clean.md`)
- `roman_mast.py` — `roman-mast`: MAST login, search (`list_data` → `Exposure`s), visit-id parsing, streaming; `add_list_data_args` (incl. `--l2-dir` local `*_cal.asdf`, `LocalMissions`).
- `roman_fits.py` — `roman-fits`: parallel streaming, FITS/DS9, SIP WCS, same-SCA and dither stacks, L3 coadds, `--group-by`.
- `roman_metadata.py`, `roman_view_sca.py` — meta tree → CSV; one SCA in DS9/matplotlib.
- `roman_asdf.py` — `roman-asdf`: download MAST files as-is to `<root>/<program>/l1|l2|l3/` or into exposure folders.
- `roman_mast_watch.py` — `roman-mast-watch`: MAST watchdog (anonymous); weekly Markdown log of new visits grouped per program segment + field, DSS2 cutout with SCA outlines, L3 picture pasted from MAST's skycell `_thumb.png` previews (`docs/reference/mast-watch.md`).
- `roman_attitude.py` — `roman-radec-to-pitchyaw` / `roman-pitchyaw-to-radec` and every tool's pitch/roll/yaw (`roman_mast.compute_pitch_roll`); port of roman-opup-tools, which is no longer needed (`docs/reference/attitude.md`).
- `roman_gdps.py` — `roman-gdps`: grism spectral traces (x, y, λ per order) from the SSC GDPS optical model (`~/GDPS_optical_model`, `pip install -e`); pointing from an L2; overlay on the image (`docs/reference/gdps.md`).
- `roman_ssc_spec.py` — `roman-ssc-spec`: list, plot, export SSC prism `*_spec.asdf` spectra, mask-aware re-extraction + `--diversity` plot (`docs/reference/ssc-spec.md`).
- `roman_diff.py` — `roman-diff` / `roman-ratio`: A − B, A / B of two selections on the detector grid.
- `roman_stack.py`, `roman_drizzle.py`, `roman_destripe.py` — reprojected stacks, sub-pixel drizzle, row destriping.
- `roman_mosaic.py` — `roman-mosaic`: gap-filled sky mosaics per group (memmaps, sky matching, zp correction, split SLURM stages, `--from-tiles`).
- `roman_stack_depth.py` — `roman-stack-depth`: does stacking reach √N depth?
- `roman_zoom.py`, `roman_hips.py` — browser tile pyramid / MBTiles / BigTIFF; HiPS for Aladin. `roman-zoom --color-json J --usm 15 --format png,html` = Pixel Clarity colours + unsharp mask + full-res PNG (notes/color_zoom_png_usm_1089_2026-12-16.md).
- `roman_pixclarity.py` — Pixel Clarity colour-settings JSON for `roman-zoom` / `roman-hips --color-json` (any number of filters).
- `roman_color.py` — `roman-color`: RGB / grayscale of one SCA, the focal plane, stacks or mosaics.
- `roman_clean.py` — `--clean` / `roman-clean`: display-only bad-pixel masking and saturated-core fill.
- `roman_logo.py` — the Roman patch on PNGs.
- `roman_fpa_figure.py` — standard paper layout for 18-SCA images (WFI labels, RA/Dec axes, scale bar, compass); use it for every new 18-detector figure.

**roman-phot and its parts** (`roman-phot.md`, `epsf-library.md`, `crowdphot.md`, `crowded-photometry.md`)
- `roman_phot.py`, `roman_photometry.py`, `roman_pointext_demo.py`, `photometry.py` — per-exposure driver; per-SCA pipeline; point/extended classification (Fixes A–H); legacy pipeline.
- `roman_epsf.py`, `roman_epsf_lib.py`, `roman_epsf_lib_batch.py`, `roman_epsf_compare.py` — per-SCA ePSF + fit; 9-zone ePSF library (+ wings, SLURM build); compare/inspect/crds.
- `roman_zodi.py`, `roman_rbt.py` — predicted zodi (zodipy); STScI Roman Background Tool sky.
- `roman_depth.py`, `roman_dumo.py` — 5σ depth per SCA; data + dumo (uniform ramp fit) photometry.
- `roman_crowdphot.py`, `roman_crowd_epsf.py`, `roman_crowd_check.py` — CrowdPhot.jl for crowded SCAs (+ quality flags); its ePSF from its own stars; is crowded photometry right?
- `roman_zp_correct.py`, `roman_phot_rezp.py` — WFI flux-scale correction table (default in roman-phot/mosaic) and in-place fix of finished outputs; pre-2026-10-21 zeropoint fix.
- `roman_zoo_label.py`, `roman_zoo_stamps.py` — clickable zoo page, labels, class model; zoo-stamp FITS.
- `roman_zoo_trainer.py` — `roman-zoo-trainer`: one labelling app over every program's zoo pages; repo-wide labels + model in `calib/zoo/` (roman-phot's default `--class-model` once good enough).
- `roman_phot_batch.py` + `slurm/` — roman-phot as a SLURM array.

**Bright-star wings** (`psf-grating.md`, `grating-spec.md`, `halo.md`)
- `roman_psf_grating.py`, `roman_grating_spec.py` — grating streaks in saturated wings; one star's grating spectrum vs a template.
- `roman_halo.py` — remove saturated-star halos and spikes.

**Program level** (`program-tools.md`, `lflat.md`)
- `roman_catalog.py`, `roman_catalog_force.py`, `roman_catalog_plots.py` — program source catalog (`--update`, Gaia names); forced gap filling; diagnostic plots.
- `roman_l4.py` — MAST L4 catalogs as roman-phot-style folders; `roman-l4 merge` + roman-phot `--no-l4` matching (issue #205).
- `roman_lflat.py` — large-scale flat from dithered stars.
- `roman_ext_vet.py`, `roman_zoo_force.py`, `roman_zoo_align.py` — vet extended detections; forced cutouts; aligned zoo.
- `roman_sky.py`, `roman_background.py`, `roman_stars.py` — all-sky map + pitch/roll; background vs pitch/roll; tree-wide star catalog.
- `roman_group_batch.py` + `slurm/submit_groups.sh` — stacks/mosaics per group on SLURM.

**Trending and ice** (`program-tools.md`, `docs/workflows/ice.md`)
- `roman_trend.py` — `roman-trend`: repeatability and epoch-to-epoch trends (segments/stitching, colour, drops).
- `roman_cog.py`, `roman_dither.py` — aperture-ratio (PSF change) correction; across-dither repeatability and crowding.
- `roman_ice.py`, `roman_ice_prior.py`, `roman_ice_public.py`, `roman_ice_public_plots.py`, `roman_ice_phase.py`, `roman_ice_rcs.py`, `roman_seds.py` — thin-film ice fit; car-190 public model as prior / applied correction; RCS LED comparison; measured SEDs.

**Calibration and operations** (`calibration-and-ops.md`)
- `roman_l1_batch.py` + `slurm/submit_l1.sh` — romancal L1 → L2 on SLURM.
- `roman_lolo_fit.py`, `roman_flat.py` — lamp-on/lamp-off count-rate non-linearity; RCS flat/dark levels.
- `roman_cmdlog.py`, `roman_phot_digest.py` — command log; one record per roman-phot exposure.
- `roman_s3.py` — `roman-s3-check`: S3 network path and cost.

**Telemetry** (`telemetry.md`)
- `roman_telem.py`, `roman_telem_plot.py`, `roman_telem_cars.py`, `roman_telem_mast.py` — EDB queries (`MASTEngDBQuery`), plot groups (`*.yaml`, schema in telemetry.md), plots, CAR bands, program spans.
- `roman_telem_ice.py` — `--ice-monitor`: RCS photodiode trend over programs 1039 + 1063.
- `roman_nea.py` — guiding noise-equivalent angle from FAC telemetry (`roman-nea fill|map`).

## Issue routine (unattended)

`/mast-tools-issue <N>` (`.claude/skills/mast-tools-issue/SKILL.md`, which lists what it may and may not do) works one issue in `.claude/worktrees/issue-<N>` and opens a PR. `scripts/claude_issue_queue.sh` runs it over approved issues (labels and skip rules in its header; `--dry-run`); `scripts/claude_issue_schedule.sh` runs the queue at 02:00/12:00/17:00 ET (start once per container with `setsid nohup ... &`); `scripts/claude_issue_watch.sh N` follows a session. Reports: `~/.claude/issue-queue/roman-mast-tools/summary.log`. A run killed mid-issue leaves `claude-working` on the issue: remove it by hand. Optional local push guard: `.claude/settings.local.json` (not committed), passed to each session with `--settings`.

## Dev workflow

- The roman-phot watch cycles (`_runs/watch-*.out`) run the working tree: an uncommitted edit can stop all automatic reduction silently. If new data isn't reduced, look there first (notes/ice_1043_ep4_p6_p7_2026-11-06.md).
- Watchdog restricted to PID 1043 since 2026-12-09 (job 84230): notes/watch_1043_only_2026-12-09.md.
- Empty `_runs/<stamp>/` folders = cycle died in the MAST search or product-list check (empty-fallback crash; product-list POST had no timeout and hung): notes/watch_empty_query_crash_2026-11-11.md, then notes/watch_empty_query_crash_2026-11-12_followup.md (timeout was on the wrong call).
- Watch planning (2026-11-12): window searches go program-first (6 parallel); MAST's product list is off by default (1.4 s/row, drops ~7 % of rows at random): notes/watch_fast_planning_proposal_2026-11-12.md.
- The CAR-201 modulated bundle (`rges-pit/ice_model/*_modulated.npz`) holds the colleague's fitted a_j/φ_j; basis = sin² bumps between LED wavelengths; replication in notes/stellar_modfit_2026-11-10.md.
- Ice correction default (2026-11-11): v3 (car-190), scored and reported on all stars; CAR-201 recipe (notes/car201_recipe_correction_2026-11-10.md) kept for comparison only. Public scorecard: notes/v3_public_scorecard_2026-11-11.md.
- v4 ice model on 1043 (2026-12-01): ≈ v3 through EP4 P7 (F213 better, F062 trades errors); EP5 unusable: roman-phot zp/flux-scale changed between EP4 and EP5 reductions (catalog mixes conventions): notes/ice_v4_scorecard_1043_2026-12-01.md.
- SEDs behind the v3/v4 "bosz" ice corrections = `model_seds/full` (job 41396, BOSZ+MIST+Bayestar19, 19 bands, Roman mags pre-corrected with v3qe_noS0): notes/ice_sed_provenance_1043_2026-12-01.md.
- SED-blind colour term needs a free offset (stars at c=0 aren't flat in-band); median-only metrics hide cancelling errors: notes/sed_blind_colour_offset_2026-11-11.md.
- Paterson bundle has no r(λ); invert its R(d,λ) with v3's film formula to compare complex r (rms 2e-4): notes/r_complex_paterson_vs_v3_2026-11-11.md.
- CAR-201 bundle was replaced 2026-11-10 21:03 UTC (Gaussian → Amber Student-t); their recipe can't reproduce their fit (free per-star/roll terms); their plot convention+star list explain most of the tighter look: notes/paterson_code_vs_recipe_2026-11-11.md.
- Shareable SED-blind ice figures (numbered set + README, old plots in `old/`): notes/sed_blind_figures_2026-11-10.md.
- roman-mosaic applies `calib/lflat/lflat_<FILTER>.json` by default (1006 dumo "both"); `--no-flat-correction` = old behaviour: notes/lflat_default_in_mosaic_2026-11-17.md.
- roman-mosaic `--ice-correction v4 --ice-ref-time 2026-11-10T00:00:00` (car-190 P(t_ref)/P(t_exp), t_ref = 1006 epoch of calib/lflat); `~/env.sh` exports PARTITION=cpun-2xlg, overriding PARTITION= for submit_groups.sh: notes/mosaic_1043_deep_ice_2026-11-28.md.
- L-flat quality on 1008 (CAR140-style per-SCA histograms): zp table + 1006 flat leaves per-SCA medians ≤ ±8 mmag, σ 10–15 mmag; the zp table does most of it: notes/lflat1008_residual_histograms_2026-11-23.md.
- Mosaic SCA steps (1060) = additive per-SCA sky pedestals + the point-source zp k applied to the sky, not the L-flat or ice; use `--sky overlap`: notes/lflat_mosaic_artifacts_2026-11-17.md.
- L-flat 1006 one-SCA-per-task split (small nodes, merge step): notes/lflat1006_sca_split_2026-11-15.md.
- LOLO 1024 pass 34: every observation = 3 pointings × 2 exposures, so roman-lolo makes one set per pointing (`_p1/_p2/_p3`): notes/lolo_pass34_2026-11-18.md.
- LOLO pass 34 summary (CRNL in % per 4.4 dex; stacks, Abell cluster, 3-dither pedestal, catalog LOLO, L1 skip-2 rerun): one global shift per exposure, not per star; limits = lamp-off pair + pedestal map; roman-phot PSF fluxes biased at high background: notes/lolo_pass34_summary_2026-11-20.md.
- Whole-SCA CrowdPhot joint fit + `psf_refine` (no tiles; 40 exp, 3 bands): 20 min, 105 GB on mem-big-st; gwcs → polynomial `to_sky`; spikes shred into fake sources: notes/m13_sca02_v2_newpin_2026-11-13.md.
- data + dumo: dumo ≈ −1e4 DN/s on SATURATED (DQ 2) pixels, which shreds bright stars in fits that do not mask DQ 2; set dumo = 0 there (uniform_delta does not): notes/m13_sca14_ep2_v2_2026-11-21.md (2026-11-23 section).
- Aladin Lite 3.8.2 (roman-zoom panel): image layers ignore SIP and alpha; CDS outages kill SIMBAD/VizieR/Aladin at once, so roman-zoom has CfA/jsDelivr mirrors: notes/roman_zoom_gaia_ned_aladin_layer_2026-11-16.md.
- LOLO pass 27 (single pointing) with the pass 34 pedestal: lamp drifted at large scale, so use pass-34 shape × own quadratic (`scripts/lolo34/hybrid_pedestal.py`); star CRNL then matches pass 34 at r = 0.80: notes/lolo_pass27_ped34_2026-11-20.md.
- LOLO `--recenter` (ePSF shift of lamp-off onto lamp-on, opt-in): no effect on pass 27 pixel CRNL; a shift cancels in the pixel fit, the pixel−star gap is per-level and symmetric: notes/lolo_recenter_2026-11-21.md.
- LOLO pixel mode ≠ CRNL: core/wing split shows a PSF width change in peak pixels (≈2 % fake CRNL per 1e-3 width) but pixel−star is driven by faint outer-wing pixels (SCA 4/12 −15 %); size_change reads ×0.2 of true width: notes/lolo_width_corewing_2026-11-22.md.
- LOLO data vs dumo + romancal (2026-11-22): all 1024 L2 have `dumo`; dumo shifts star CRNL −0.8/−1.2; romancal 1.0.3 ≈ 1.2.0; pass 34 LED 300/600 dip = star flux changes between exposures; money plots + pass 27 L1→L2 (1.2.0) status: notes/lolo_dumo_moneyplots_2026-11-22.md.
- LOLO run-for-record v2 (notes/figures/lolo_record/lolo_crnl_record_v2.png): pass difference treated as systematic; SCA 8 +0.84 ± 0.17 is the cleanest detection, typical SCA −0.3…−0.4 %/4.4 dex at LED 1200. LOLO fields: pass 27 (RA 294.75 +39.69, 145 s) and pass 34 (RA 69.18 −61.64, 47 s) are different fields; pass 27 field has 9× more usable stars (13× at 100–1000 DN/s). LOLO run-for-record figure: notes/figures/lolo_record/lolo_crnl_record.png (scripts/lolo34/run_for_record.py). LOLO per-exposure CRNL: exposures within a visit agree at the formal error, passes 27 vs 34 differ by +3.5–3.9 %/4.4 dex at LED ≤ 600 (the real error). LOLO panel (c) (LED 300 dip / LED 600 rise): PSF-core change per visit (peak pixel ↔ 0.5–3 px, ~0.2 % of F; not wings, not pedestal, not guiding, no field pattern, opposite sign in pass 27 vs 34); flux gain and CRNL are degenerate in a stamp (r ≈ 0.95); photometry impact ≤ 0.1 % (r ≥ 3 px aperture), ≤ 0.25 % (fixed PSF), +0.2–0.3 % biased with a PSF rebuilt from lamp-on: notes/lolo_panel_c_diagnosis_2026-11-23.md.
- LOLO consecutive differences (`roman-l1-batch calibrate --save-diffs`, 1 GB/SCA; LED 1200 visit = 6.3 s diffs, others 9.5 s): star flux drifts 0.5–1.5 % within every pass 27 exposure; RCS photodiodes: lamp flat to 0.01 %; detector lamp rate vs accumulated DN = one ±1 % curve for all LED levels (linearity residual); star pixels follow it to 1.5e4 DN, then roll off −4 % at 3.7e4, −10 % at 6.5e4 DN at every lamp level = brighter-fatter (7×7 total conserved to 0.07 %, 1051 bright flats flat to 3.3e4 DN); PID 1027 RCS flats give the same curve to 0.1 % (1.5e3–1.2e4 DN) = classical NL residual: notes/lolo_consecutive_diffs_2026-11-23.md.
- Compact RCS PD trend figure (since 2026-10-01, 10-06 step = CAR-177 MCE A→B swap + sRCS-B charge-up; side-B plot starts at pass 71): notes/rcs_ice_monitor_compact_2026-11-26.md.
- 1084 F158 transient search: real difference images are full of spikes, trails, footprint-edge lines and ghost rings that fakes never show; cut by stamp shape + same-epoch crowding, and the ± sign null fails for multi-epoch events; the top 'SN-like' candidates were all warm detector pixels (same dithers repeat each plan, so they hit the same sky): trace to the L2 pixel before believing one; per-exposure veto + bright-star distance leave 4 promising of 1542; one-band SN fits cannot type them (sncosmo/eazy installed in env; SALT3 needs z ≥ 0.62 for F158): notes/sn1084_transient_search_2026-11-26.md §5, §7.6, §8, §9.
- 1084 external RT26 list (15): single-L2 F129/F158/F184 test → 11 real (3 labelled BOGUS); our veto `pk_ok` + top-pixel 50 % rules dropped the brightest real ones: notes/sn1084_transient_search_2026-11-26.md §13.
- 1084 overlap with other datasets (≥2-filter area 1.68 deg², 6.9° from NEP; PS1/Legacy/SPHEREx/TESS full, SDSS west only, no HST/JWST/Euclid DR1; Roman 1035/1036/1037/1088 overlap; big MAST CAOM box queries hang, tile them): notes/overlap_1084_datasets_2026-12-09.md.
- Other Roman programs giving extra epochs on 1084 (1035 F158 ×6 incl. 09-14/09-21, 1031, 1037, 1036 all-filter, 1088, 1028, 1033; all on the central 0.4 deg²; 16 F158 epochs 09-14→12-01): notes/roman_epochs_1084_2026-12-11.md.
- 1084 filter overlap/gaps and greedy next-pointing ranking (F106 then F087 give the biggest gain): notes/coverage_1084_next_pointings_2026-11-26.md.
- PID 1011 persistence focal-plane maps of the excess at 600 s (A·t^-B fits by tpal): notes/persistence_1011_fpa_maps_2026-11-27.md.
- CRDS classical linearity residual, all 18 SCAs to 6.5e4 DN (PID 1011 RCS flats, 30 reads): raw −14…−22 % → ≤ 0.7 % (median superpixel), a ±0.3 % ripple (period ≈ 17k DN) common to all SCAs; SCA 5 worst: notes/crds_linearity_residual_wfi_2026-11-27.md.
- roman_0093 CRDS context: new in-flight linearity files exist but CRDS never selects them for flight data (USEAFTER 2023-08-01 < ground 2026-09-01); `roman-l1-batch calibrate --override linearity=FILE` forces them; better ramps > 2e3 DN (1011/1025/1027), +1–2.5 % gain at low Q shifts LOLO CRNL by −1.8 %/4.4 dex; DARK-filter data need `--no-prefetch` under 0093: notes/crds_linearity_residual_wfi_0093_2026-11-28.md.
- Standalone linearity-residual figures (no LaTeX; one SCA, 3x6 grid, or all SCAs on one panel, `STACK=1` for full 0-6e4 DN): `scripts/lin1027/plot_resid_{example_standalone,allsca_grid,allsca_overlay}.py`; 1011 LED 1 = obs 001, LED 2 = obs 007-012: same note, 2026-12-02 sections.
- PID 1055 EP1 WFI09 filter ghosts of a G=6.3 star: 4 orders on a line, +135 px and +60 px radius per order; order 1 = 1.4-3.8e-4 of the star (Δm 8.6-9.6) in all filters (star flux from Gaia transfer, 2026-12-04: star 0.25-0.5 mag brighter than wing scaling), orders 2-4 only in F146; no model fits (STPSF lossless test fails); blobs near the core are detector features: notes/ghost_1055_ep1_wfi09_2026-11-28.md.
- Colour HiPS (GigaViewer) → roman-zoom page: resample to a mosaic grid, `scripts/hips2zoom/hips_to_zoom.py`: notes/hips_to_zoom_1060_1061_2026-12-07.md.
- PID 1020 WFI06 dragon's-breath RGB composite; user cut-out sections are numpy [rows,cols], not DS9 [x,y]: notes/dragons_breath_1020_composite_2026-11-27.md.
- L2 corner blocks: every SCA has 16x16 GW_AFFECTED_DATA boxes at det (4060,12)/(12,4060), no DO_NOT_USE, one is junk and ~4 px off the flag; roman-mosaic/--clean keep them = bright patches in mosaics: notes/gw_corner_blocks_1084_f129_2026-12-01.md.
- 1024 pass 27 L1 rows on MAST have no product_type: `roman-asdf --product-type any --kinds uncal --enumerate-products` (plain `--kinds uncal` finds 0).
- WFI zp correction is skipped per SCA for romancal ≥ 1.2.0 + CRDS ≥ roman_0102 (MAST reprocessing from 2026-11-30; also roman-zp-correct and roman-mosaic; L-flat not yet consistent): notes/zp_correction_post1128_refcheck_2026-12-01.md.
- CRDS roman_0102 (romancal 1.2.0) vs roman_0077 on 1043 (11-15 vs 11-30, same stars): stars 0.18–0.40 mag fainter raw, 0.07–0.25 after our old zp correction; PHOTMJSR explains only 0.08–0.14 (smooth), rest is per-SCA (flats); don't trend across the switch: notes/crds_conversion_change_1043_2026-12-03.md.
- romancal MosaicPipeline (drizzle 0.055″) on 1084 skycell 261p72x37y67, as-is vs our corrected L2: notes/romancal_skycell_1084_2026-12-09.md.
- 1084 full mosaics, old recipe (destripe+selfcal, sky match) without --clean, all 405 exposures (array 83992): notes/mosaic_1084_noclean_rerun_2026-12-09.md.
- 1084 integration-time (depth) maps per filter + all-filter sum from mosaic tile NEXP (F158 mixes 294/601 s): notes/exptime_map_1084_2026-12-10.md.
- 1084 mosaics clipped by the Oct-17 grid (later visits 10/13 outside); fresh grid roman-grids/p01084_20261210.json is 7.2 Gpx: notes/grid_1084_refresh_2026-12-10.md.
- 1084 deep 1 deg² mosaic handoff (cutout, `--box`, artifact diagnosis, next steps): notes/handoff_1084_deep_mosaic_2026-12-10.md.
- 1084 full-coverage satjump mosaics, all filters, 12-10 grid, no crop (array 90866): notes/mosaic_1084_full_satjump_2026-12-12.md.
- 1084 deep 1 deg² satjump mosaics QA (5/5 ok, CR streaks gone, 5σ depth vs NEXP, σ ∝ N^-0.42, F158 ≈ 28.0 AB): notes/deep1deg2_1084_qa_2026-12-11.md.
- 1084 romancal drizzle over the deep box (plans, pilot; group-batch lost per-filter selfcal patterns, fixed): notes/rc_drizzle_1084_deep1deg2_2026-12-11.md. Depth-contour .reg for Pixel Clarity (DS9 fk5 text) + paper photometry plan: notes/handoff_1084_depth_contours_2026-12-11.md.
- 1084 F158 depth contours over the full mosaic from exposure time (Pixel Clarity .reg; paper Fig. with F106/F129/F184 + prism (1084/1088/1033) and grism (1088/1033) footprints, `scripts/paper1084/fig_depth_f158_{prep,addfoot,plot}.py` (prep on SLURM once, plot in 14 s)): notes/depth_contours_1084_full_f158_2026-12-13.md.
- 1084 ePSF per epoch: core (EE50) varies up to +9 % between plans (F158 plan 2, F184 2/3/13), EE80 ≤ 1 %, not guiding (NEA r = −0.03): notes/epsf_per_epoch_1084_2026-12-14.md. Paper table tab:psfguide via scripts/paper1084/tab_psf_guiding.py.
- 1084 5-filter colour PNG at bin 1 cut to the F087 footprint (Pixel Clarity export registered on stars; argmax fails on saturated cores): notes/color_png_1084_f087_footprint_2026-12-14.md.
- 1084 colour pilot with roman-mosaic --clean + unsharp mask (clean invisible in a ≥2-exposure patch; USM σ 25 px vs 3 px): notes/clean_usm_pilot_1084_2026-12-14.md.
- 1084 deep photometry handoff (products, roman-phot --mosaic-dir, multi-band forced-phot plan, caveats): notes/handoff_1084_deep_photometry_2026-12-11.md.
- 1084 deep roman-phot on mosaic tiles, 5 filters: shallow tiles match single exposures; deep tiles (NEXP ≳ 40) have ~15 % extra light 0.4–1.1″ round stars and psf_flux_scale 1.6–2.1 (PSF mags up to 0.75 too bright); keep `--mosaic-apcorr stpsf` (default), `measured` is wrong there; aperture = `--aper`×`--fwhm` = 3.75 px; Gaia useless (saturated): notes/phot1084_deep_2026-12-11.md.
- 1043 full roman-phot rerun with no zp table / no L-flat in 01043/reproc_nozp_noflat_20261207 (job 79501): notes/reproc_1043_nozp_2026-12-07.md.
- Ice v3/v4 chain on that rerun (all roman_0104, EP3–EP6; catalog = copy of catalog_ice_ep5 + `--update` keeps source IDs/SEDs): notes/ice_reproc_1043_v3v4_2026-12-11.md.
- roman-mosaic/roman_stack skip the L-flat per SCA for romancal ≥ 1.2.0 + CRDS ≥ roman_0104 (`needs_lflat`, 2026-12-03): notes/gc_pointing_1054_2026-12-03.md.
- PID 1054 GC EP2 3-colour mosaic paper figure (Pixel Clarity JSON → matplotlib, WFI labels, N/E, scale bar): notes/gc1054_rgb_figure_2026-12-04.md.
- WFI04 noodle figure (1027 RCS flat, L1→L2 with roman_0093): notes/noodle_wfi04_1027_figure_2026-12-04.md.
- 1083 Orion vs GigaViewer composite (zip truncated: bsdtar reads it, orders 7/10 missing): log stretch + mix on bin8 → 5/255 (snapshot JSONs 16/13/9); pro contrast = unsharp mask σ 25 bin8 px, amount 1 on display luminance + fill saturated-core holes (fit spectra, not pixels); big-`hi` curves need `scripts/orion1083/rescale_fit.py`: notes/orion1083_gigaviewer_color_match_2026-12-07.md. Full-res snapshot + roman-zoom with the same fixes (colour per native px from the mosaic `tiles/`, then bin; `--interp antialiased`; custom source for `roman_zoom.export`): notes/snapshot_1083_figure_script_2026-11-25.md Updates 10-11.
- FPS temperature over a typical 70 s exposure (1007, 2026-11-14, roman-telem temp_fps): MPA ctrl 0.5 mK p2p (p95 1.3), SCEA 0 (1 step); at sensor resolution: notes/fps_temp_stability_exposure_2026-12-04.md.
- Colour HiPS vs professional GigaViewer composites (1060 NGC 1316, 1061 Abell 3128): a log stretch + mix matches to 2–6/255; most of the gap is sky gradients (and `--sky keep` F213); sky-anchor-plane F213 (1060) and F158/F213 (1061) bin1 are cut short; MAST F213 now romancal 1.2.0/roman_0104, so re-make all filters together; re-made (v120) mosaics match to 4/255 (1060) and 2/255 (1061) without a sky term, every filter keeps ±4–6 % sky domes (F062 also N–S stripes) that show as colour bands under a hard stretch; the dome is fixed to the focal plane in every filter (F213 same in 1060 and 1061, r = 0.86), so it needs a per-exposure, per-SCA sky template: notes/hips_color_match_1060_1061_2026-12-05.md §10–13.
- `sbatch --exclusive slurm/run_tool.sbatch ...` starts one srun task per 8 CPUs (4 identical roman-mosaic copies on cpun-2xlg, likely the 11-17 truncated mosaics): add `--ntasks=1 --cpus-per-task=<node CPUs>`; F062 `--sky overlap` needs 97 GB scratch > 86 GB /tmp, use mem-big-st `--scratch-dir /dev/shm`: notes/hips_color_match_1060_1061_2026-12-05.md §7.
- After adding/removing a top-level `.py` module used as a script or import target, update `py-modules` in `pyproject.toml`, then run `pip install -e .` to pick up the change (editable installs don't auto-discover new modules).

- GDPS grism optical model as the trace layer (2026-12-16): clone lives OUTSIDE the repo; on 1088 order-1 traces land on the spectra (SNR 180–950, SCAs 2/10/16) offset ~1–1.5″ per exposure because grism L2 are unguided/skip tweakreg (guide_mode NONE/WSM): measure on order 0, `roman-gdps trace --shift`; 1091 order-1 extractions via scripts/gdps/extract_order1.py: notes/gdps_optical_model_setup_2026-12-16.md. 1091 calibration (5 exp × 18 SCAs, anchored on order-1 trace + band edges): pointing ≈ 0.05″, order-1 x 0.2 px, order 0 off by (+3,+16) px in the model, dispersion scale ±0.6 % per SCA (centre long, edges short): same note, Update 6. SMC SMP 20 (PN) on all 18 SCAs of 1014, raw model: wavelength +0.9 nm / 0.4 nm rms, scale ≤ 0.05 % (the 1091 edge 'stretch' is not dispersion), products + money plots: notes/smp20_grism_products_2026-12-16.md.

## Pull request descriptions

Write PRs for a reader who knows the science but not the code: plain words, short sentences, no internal function names unless needed. Use these sections, in this order (skip one only if it truly doesn't apply):

1. **In one sentence**: the problem, and what the PR does about it. Two or three sentences at most.
2. **What's new**: one short numbered subsection per tool/feature. Say what it does and why you'd use it, not how it's coded. Use a table when listing options or labels (column: "what it means").
3. **Does it work?**: what it was tested on (program, exposures) and the key results as a few bullets with numbers. Say what was checked by eye or against real data, and what turned out differently than expected.
4. **Things to know**: limits, costs (time, memory, downloads) and caveats, one bullet each.
5. **Possible follow-ups (not in this PR)**: ideas found along the way, so they don't get lost.
6. **How to try it**: a short code block with the few commands someone would actually run, each with a comment.

End with the `🤖 Generated with [Claude Code](https://claude.com/claude-code)` line. No session links (see the workspace rules). PR #23 is the reference example.

## MAST EDB constraints

- API tokens come from `MAST_API_TOKEN` (mast) / `MAST_API_TOKEN_INT` (int) env vars, or `--api-token`.
- Mean WFI02 CrowdPhot ePSF per filter, program 1006 (cp59 dumo; header FWHM is quantised, so don't sigma-clip on it): notes/epsf1006_wfi02_mean_2026-11-26.md.
- November 2026 programs ranked by zodipy zodi (NEP/1042/1096 lowest; zp-table and --no-stpsf state per program): notes/zodi_programs_nov2026_2026-12-01.md.
- 5σ depth near zero pitch per filter (1020/1043/1087, from roman-background CSV + summary depth_ap): notes/depth_zero_pitch_2026-12-01.md.
- LOLO field search (isolated F106 stars per flux bin vs 1024 pass 27, 25 programs): 1019 plane field 3-6× (bright 8×), 1093/1052 anticentre 4× and clean; LMC/bulge too crowded: notes/lolo_field_search_2026-12-01.md.
- WFI02 (1006) PSF FWHM + ellipticity vs STPSF money plot: measured 2–5 % narrower, ellipticity 2–5 % ≈ STPSF: notes/psf_fwhm_ellip_1006_wfi02_2026-12-01.md.
- roman_epsf FWHM: header FWHM / fwhm_pix moves in steps (1–5 values per filter in the blue); use fwhm_contour_pix (FWHMC) or EE50: notes/epsf1006_wfi02_mean_2026-11-26.md.
- One-tile unsharp-mask test on the 1084 F158 mosaic (σ 200 vs 25 native px): notes/usm_tile_1084_f158_2026-12-10.md.
- PID 1085 Vega on each SCA (F062/F087/F146, 108 exp): per-exposure grating spectra; SCA-to-SCA edge shifts = local pixel scale (k×scale constant to 0.2 %, θ_A 40.8″/µm, θ_B 65.1″/µm); fit the broad glow along the arm (`tmpl` background), not the round halo; F062 A saturated; one L2 needs asdf ≥ 6: notes/vega1085_grating_spectra_2026-12-11.md.
- 1085 Vega extraction `mf_glow` (core ±5 px matched filter + per-trace glow templates, weighted median): recommended, contrast systematic ±10 %: notes/vega1085_grating_spectra_2026-12-11.md §11.
- `roman_ice.throughput(filt, sca)` silently falls back to the embedded WFI01 0.01 µm table (same for every SCA, edges 0.004–0.01 µm redder) unless `STPSF_PATH` is set (`source ~/env.sh`, also in `srun` shells): notes/vega1085_grating_spectra_2026-12-11.md §6b.
- M13 F146 light curves exported as FITS (EP1 v2-A/B, EP2 v3-B, clean set + EP1↔EP2 xmatch) in `01055/analysis/m13_work/export_lc/`; `--fmin 50` versions (`_fmin50`, below the 200 DN/s search floor) 2026-12-14: notes/m13_lightcurve_export_2026-12-11.md.
- 1043 ice chain on MAST L4 (romancal aper04 / psf) catalogs of the roman_0104 reprocessing, flats undone, v3/v4 on one flat: notes/ice_l4_1043_2026-12-11.md.
