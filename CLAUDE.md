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
- `roman_ssc_spec.py` — `roman-ssc-spec`: list, plot, export SSC prism `*_spec.asdf` spectra, mask-aware re-extraction + `--diversity` plot (`docs/reference/ssc-spec.md`).
- `roman_diff.py` — `roman-diff` / `roman-ratio`: A − B, A / B of two selections on the detector grid.
- `roman_stack.py`, `roman_drizzle.py`, `roman_destripe.py` — reprojected stacks, sub-pixel drizzle, row destriping.
- `roman_mosaic.py` — `roman-mosaic`: gap-filled sky mosaics per group (memmaps, sky matching, zp correction, split SLURM stages, `--from-tiles`).
- `roman_mosaic_l3.py` — `roman-mosaic --l3`: the same mosaics from MAST's L3 visit coadds (skycell tiles; per-tile sky offsets, one copy per visit).
- `roman_stack_depth.py` — `roman-stack-depth`: does stacking reach √N depth?
- `roman_zoom.py`, `roman_hips.py` — browser tile pyramid / MBTiles / BigTIFF; HiPS for Aladin.
- `roman_pixclarity.py` — Pixel Clarity colour-settings JSON for `roman-zoom` / `roman-hips --color-json` (any number of filters).
- `roman_color.py` — `roman-color`: RGB / grayscale of one SCA, the focal plane, stacks or mosaics.
- `roman_clean.py` — `--clean` / `roman-clean`: display-only bad-pixel masking and saturated-core fill.
- `roman_logo.py` — the Roman patch on PNGs.

**roman-phot and its parts** (`roman-phot.md`, `epsf-library.md`, `crowdphot.md`, `crowded-photometry.md`)
- `roman_phot.py`, `roman_photometry.py`, `roman_pointext_demo.py`, `photometry.py` — per-exposure driver; per-SCA pipeline; point/extended classification (Fixes A–H); legacy pipeline.
- `roman_epsf.py`, `roman_epsf_lib.py`, `roman_epsf_lib_batch.py`, `roman_epsf_compare.py` — per-SCA ePSF + fit; 9-zone ePSF library (+ wings, SLURM build); compare/inspect/crds.
- `roman_zodi.py`, `roman_rbt.py` — predicted zodi (zodipy); STScI Roman Background Tool sky.
- `roman_depth.py`, `roman_dumo.py` — 5σ depth per SCA; data + dumo (uniform ramp fit) photometry.
- `roman_crowdphot.py`, `roman_crowd_epsf.py`, `roman_crowd_check.py` — CrowdPhot.jl for crowded SCAs (+ quality flags); its ePSF from its own stars; is crowded photometry right?
- `roman_zp_correct.py`, `roman_phot_rezp.py` — WFI flux-scale correction table (default in roman-phot/mosaic) and in-place fix of finished outputs; pre-2026-10-21 zeropoint fix.
- `roman_zoo_label.py`, `roman_zoo_stamps.py` — clickable zoo page, labels, class model; zoo-stamp FITS.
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
- Empty `_runs/<stamp>/` folders = cycle died in the MAST search or product-list check (empty-fallback crash; product-list POST had no timeout and hung): notes/watch_empty_query_crash_2026-11-11.md, then notes/watch_empty_query_crash_2026-11-12_followup.md (timeout was on the wrong call).
- Watch planning (2026-11-12): window searches go program-first (6 parallel); MAST's product list is off by default (1.4 s/row, drops ~7 % of rows at random): notes/watch_fast_planning_proposal_2026-11-12.md.
- The CAR-201 modulated bundle (`rges-pit/ice_model/*_modulated.npz`) holds the colleague's fitted a_j/φ_j; basis = sin² bumps between LED wavelengths; replication in notes/stellar_modfit_2026-11-10.md.
- Ice correction default (2026-11-11): v3 (car-190), scored and reported on all stars; CAR-201 recipe (notes/car201_recipe_correction_2026-11-10.md) kept for comparison only. Public scorecard: notes/v3_public_scorecard_2026-11-11.md.
- SED-blind colour term needs a free offset (stars at c=0 aren't flat in-band); median-only metrics hide cancelling errors: notes/sed_blind_colour_offset_2026-11-11.md.
- Paterson bundle has no r(λ); invert its R(d,λ) with v3's film formula to compare complex r (rms 2e-4): notes/r_complex_paterson_vs_v3_2026-11-11.md.
- CAR-201 bundle was replaced 2026-11-10 21:03 UTC (Gaussian → Amber Student-t); their recipe can't reproduce their fit (free per-star/roll terms); their plot convention+star list explain most of the tighter look: notes/paterson_code_vs_recipe_2026-11-11.md.
- Shareable SED-blind ice figures (numbered set + README, old plots in `old/`): notes/sed_blind_figures_2026-11-10.md.
- roman-mosaic applies `calib/lflat/lflat_<FILTER>.json` by default (1006 dumo "both"); `--no-flat-correction` = old behaviour: notes/lflat_default_in_mosaic_2026-11-17.md.
- L-flat 1006 one-SCA-per-task split (small nodes, merge step): notes/lflat1006_sca_split_2026-11-15.md.
- LOLO 1024 pass 34: every observation = 3 pointings × 2 exposures, so roman-lolo makes one set per pointing (`_p1/_p2/_p3`): notes/lolo_pass34_2026-11-18.md.
- Whole-SCA CrowdPhot joint fit + `psf_refine` (no tiles; 40 exp, 3 bands): 20 min, 105 GB on mem-big-st; gwcs → polynomial `to_sky`; spikes shred into fake sources: notes/m13_sca02_v2_newpin_2026-11-13.md.
- Aladin Lite 3.8.2 (roman-zoom panel): image layers ignore SIP and alpha; CDS outages kill SIMBAD/VizieR/Aladin at once, so roman-zoom has CfA/jsDelivr mirrors: notes/roman_zoom_gaia_ned_aladin_layer_2026-11-16.md.
- MAST L3 skycell tiles are sky-matched one by one: tiles of one visit differ by a constant (up to 0.009 MJy/sr); `roman-mosaic --l3` removes it: notes/l3_mosaic_2026-11-21.md.
- After adding/removing a top-level `.py` module used as a script or import target, update `py-modules` in `pyproject.toml`, then run `pip install -e .` to pick up the change (editable installs don't auto-discover new modules).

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
