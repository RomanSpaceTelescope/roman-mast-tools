# roman-mast-tools: notes for contributors and coding agents

Modules live in `src/`, one per tool plus shared ones (`roman_mast.py`, `roman_token.py`, ...); console scripts are listed in `pyproject.toml`. Run the tests with `python -m pytest -q` (a few minutes; `--offline` skips the real-data `network` tests). Heavy processing belongs on SLURM (`slurm/README.md`), not on a login node.

## Where to look

- `README.md` — front page, tools table. `docs/README.md` — index of `docs/workflows/` (step-by-step on real data: 1062, 1043, 1084, 1024, ice monitor) and `docs/reference/` (every tool's options, outputs, known problems).
- `docs/reference/module-notes.md` — **the detail behind the file map below**: per module, design decisions, defaults, test results and traps. Read the section of a module before changing it.
- `docs/reference/internals.md` — how streaming works, `config.ini`, environment variables, dependencies, other scripts and notebooks, FAQ.
- `DEVELOPMENT.md` — setup, running a worktree with an existing env, iterating without re-streaming.
- `docs/lessons-learned.md` — what running these tools on WFI data taught us; read it before changing how data are fetched, batched or measured.
- `tests/` — unit and workflow tests on synthetic L2 (`tests/synthetic.py`, `tests/conftest.py`), plus `network`-marked tests on small real public data (`tests/test_real_mast.py`, cached in `$ROMAN_TEST_CACHE`); `tests/make_doc_figures.py` rebuilds the synthetic figures in `docs/img`.

## Common tasks

- **Real-data run**: `roman-phot ...` (no MAST token needed: Roman data and EDB telemetry are public; one saved with `roman-mast --save-token` is used when present, `roman_token.py` has the lookup order); outputs go under `$ROMAN_PHOT_OUTPUT_ROOT` (else the `config.ini` root) as `<root>/<program>/exposures/<exp_label>/`. Local L2 instead of MAST: `--l2-dir PATH`.
- **Many exposures / groups on SLURM**: `roman-phot-batch plan|run|report` (`slurm/README.md`), `roman-group-batch` for stacks/mosaics, `roman-l1-batch` for L1 → L2; `sbatch --array slurm/run_tool.sbatch roman-<tool> ... --slurm-array` for tools with `--count`/`--slurm-array`/`--merge`. Jobs source `$ROMAN_PHOT_ENV` (a copy of `slurm/env.sh.example`) and inherit only the submitting shell's environment, so the token must be readable there (`~/.mast_token` or `MAST_API_TOKEN`).
- **Find what was run and what it wrote**: `roman-cmdlog --find PATH` (every roman-* CLI logs itself; new CLIs need `@roman_cmdlog.logged('roman-x')`).
- **Add a module or console script**: put it in `src/`, add it to `py-modules` / `[project.scripts]` in `pyproject.toml`, `pip install -e .`, a `--help` check comes free from `tests/test_cli_help.py`, a one-line entry in the file map below, a section in `docs/reference/module-notes.md`, user docs in `docs/reference/` + the README tools table.
- **Change a tool's options or outputs**: update its `docs/reference/` page (and workflow page if the example output changes), its module-notes section, and its workflow test if one covers it.

## File map

One line per module; details in `docs/reference/module-notes.md` (same groups and order).

**Data access, images, stacks, mosaics** (`data-access.md`, `stacks-and-mosaics.md`, `roman-color.md`, `clean.md`)
- `roman_mast.py` — `roman-mast`: MAST login, search (`list_data` → `Exposure`s), visit-id parsing, streaming; `add_list_data_args` (incl. `--l2-dir` local `*_cal.asdf`, `LocalMissions`).
- `roman_fits.py` — `roman-fits`: parallel streaming, FITS, SIP WCS, same-SCA and dither stacks, L3 coadds, `--group-by`.
- `roman_metadata.py`, `roman_view_sca.py` — meta tree → CSV; one SCA in matplotlib.
- `roman_asdf.py` — `roman-asdf`: download MAST files as-is to `<root>/<program>/l1|l2|l3/` or into exposure folders.
- `roman_ssc_spec.py` — `roman-ssc-spec`: list, plot, export SSC prism `*_spec.asdf` spectra, mask-aware re-extraction + `--diversity` plot (`docs/reference/ssc-spec.md`).
- `roman_diff.py` — `roman-diff` / `roman-ratio`: A − B, A / B of two selections on the detector grid.
- `roman_stack.py`, `roman_drizzle.py`, `roman_destripe.py` — reprojected stacks, sub-pixel drizzle, row destriping.
- `roman_mosaic.py` — `roman-mosaic`: gap-filled sky mosaics per group (memmaps, sky matching, zp correction, split SLURM stages, `--from-tiles`).
- `roman_stack_depth.py` — `roman-stack-depth`: does stacking reach √N depth?
- `roman_zoom.py`, `roman_hips.py` — browser tile pyramid / MBTiles / BigTIFF; HiPS for Aladin.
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
- `roman_l4.py` — MAST L4 catalogs as roman-phot-style folders; `roman-l4 merge` + roman-phot `--no-l4` matching.
- `roman_l4_stats.py` — `roman-l4 stats`: MAST L4 vs roman-phot statistics per filter (completeness, offsets vs mag/colour/SCA cell, repeatability, flags, depth; issue #243).
- `roman_lflat.py` — large-scale flat from dithered stars.
- `roman_ext_vet.py`, `roman_zoo_force.py`, `roman_zoo_align.py` — vet extended detections; forced cutouts; aligned zoo.
- `roman_sky.py`, `roman_background.py`, `roman_stars.py` — all-sky map + pitch/roll; background vs pitch/roll; tree-wide star catalog.
- `roman_group_batch.py` + `slurm/submit_groups.sh` — stacks/mosaics per group on SLURM.

**Trending and ice** (`program-tools.md`, `docs/workflows/ice.md`)
- `roman_trend.py` — `roman-trend`: repeatability and epoch-to-epoch trends (segments/stitching, colour, drops).
- `roman_cog.py`, `roman_dither.py` — aperture-ratio (PSF change) correction; across-dither repeatability and crowding.
- `roman_ice.py`, `roman_ice_prior.py`, `roman_ice_public.py`, `roman_ice_public_plots.py`, `roman_ice_rcs.py`, `roman_seds.py` — thin-film ice fit; car-190 public model as prior / applied correction; RCS LED comparison; measured SEDs.

**Calibration and operations** (`calibration-and-ops.md`)
- `roman_l1_batch.py` + `slurm/submit_l1.sh` — romancal L1 → L2 on SLURM.
- `roman_lolo_fit.py`, `roman_flat.py` — lamp-on/lamp-off count-rate non-linearity; RCS flat/dark levels.
- `roman_cmdlog.py`, `roman_phot_digest.py` — command log; one record per roman-phot exposure.
- `roman_s3.py` — `roman-s3-check`: S3 network path and cost.

**Telemetry** (`telemetry.md`)
- `roman_telem.py`, `roman_telem_plot.py`, `roman_telem_cars.py`, `roman_telem_mast.py` — EDB queries (`MASTEngDBQuery`), plot groups (`*.yaml`, schema in telemetry.md), plots, CAR bands, program spans.
- `roman_telem_ice.py` — `--ice-monitor`: RCS photodiode trend over programs 1039 + 1063.
- `roman_nea.py` — guiding noise-equivalent angle from FAC telemetry (`roman-nea fill|map`).
- `roman_attitude.py` — `roman-radec-to-pitchyaw` / `roman-pitchyaw-to-radec`: Sun pitch, off-normal roll, yaw, V3PA, quaternion → RA/Dec/PA; ported from roman-opup-tools (no longer a dependency), used by `roman_mast.compute_pitch_roll` (roman-phot, roman-mast --pitch-roll, roman-sky, roman-nea, roman-color) (`attitude.md`).

## Dev workflow

- After adding/removing a module in `src/` used as a script or import target, update `py-modules` in `pyproject.toml`, then run `pip install -e .` to pick up the change (editable installs don't auto-discover new modules).
- Every `roman-*` CLI needs `@roman_cmdlog.logged('roman-x')` on its `main`, and `--help` must exit 0.
- The roman-phot watch cycles (`slurm/watch.sbatch`) run the working tree: an uncommitted edit can stop all automatic reduction silently.
- Some MAST L1 rows have no `product_type`: `roman-asdf --product-type any --kinds uncal --enumerate-products` finds them (plain `--kinds uncal` finds 0).
- Never commit a MAST token, on-orbit images, or outputs; outputs go under `$ROMAN_PHOT_OUTPUT_ROOT`, outside the repo.

## Pull request descriptions

Write PRs for a reader who knows the science but not the code: plain words, short sentences, no internal function names unless needed. Use these sections, in this order (skip one only if it truly doesn't apply):

1. **In one sentence**: the problem, and what the PR does about it. Two or three sentences at most.
2. **What's new**: one short numbered subsection per tool/feature. Say what it does and why you'd use it, not how it's coded. Use a table when listing options or labels (column: "what it means").
3. **Does it work?**: what it was tested on (program, exposures) and the key results as a few bullets with numbers. Say what was checked by eye or against real data, and what turned out differently than expected.
4. **Things to know**: limits, costs (time, memory, downloads) and caveats, one bullet each.
5. **Possible follow-ups (not in this PR)**: ideas found along the way, so they don't get lost.
6. **How to try it**: a short code block with the few commands someone would actually run, each with a comment.

## MAST and Engineering DB

- The MAST token is optional (anonymous access works for public data). When present, one token serves MAST searches and the Engineering DB, found by `roman_token.get_token()`: `--api-token`, then `MAST_API_TOKEN`, then `~/.mast_token` (or `$MAST_TOKEN_FILE`). A refused token warns and falls back to anonymous (`connect(strict=True)` for `--check-token`).
- MAST rejects more than four search filters in one query, and ignores `--visit-id` when `--detector` is given (use `--scas`).
