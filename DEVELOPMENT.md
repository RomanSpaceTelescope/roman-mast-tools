# Development notes

How to work on the code. For using the tools, see the [README](README.md)
and [docs/](docs/README.md).

## Setup

From the repository root:

```bash
pip install -e ".[dev,profile]"
```

The Python modules live in `src/`. Editable installs pick up edits at
once. After adding a module or a console script:

1. Add it to `py-modules` and/or `[project.scripts]` in `pyproject.toml`.
2. Run `pip install -e .` again.
3. Add one line to the file map in [Where things are](#where-things-are), a section with the details
   (design, defaults, test results, traps) to
   `docs/reference/module-notes.md`, and a line to the tools table in
   `README.md`; document it under `docs/reference/`.

To run a branch checked out somewhere else (e.g. a git worktree) with an
existing environment, put that checkout first on the path:

```bash
PYTHONPATH=$PWD/src python -c "import roman_phot; print(roman_phot.__file__)"   # check
PYTHONPATH=$PWD/src roman-phot ...                                              # console scripts too
```

## Where things are

One line per module (all in `src/`), grouped as in the docs. The details
behind each line (design decisions, defaults, test results, traps) are in
[docs/reference/module-notes.md](docs/reference/module-notes.md), same groups
and order; streaming, `config.ini`, environment variables, dependencies and
the other scripts are in [docs/reference/internals.md](docs/reference/internals.md).

**Data access, images, stacks, mosaics** (`data-access.md`, `stacks-and-mosaics.md`, `roman-color.md`, `clean.md`)
- `roman_mast.py` — `roman-mast`: MAST login, search (`list_data` → `Exposure`s), visit-id parsing, streaming; `add_list_data_args` (incl. `--l2-dir` local `*_cal.asdf`, `LocalMissions`).
- `roman_fits.py` — `roman-fits`: parallel streaming, FITS, SIP WCS, same-SCA and dither stacks, L3 coadds, `--group-by`.
- `roman_metadata.py`, `roman_view_sca.py` — meta tree → CSV; one SCA in matplotlib.
- `roman_asdf.py` — `roman-asdf`: download MAST files as-is to `<root>/<program>/l1|l2|l3/` or into exposure folders.
- `roman_ssc_spec.py`, `roman_ssc_spec_compare.py` — `roman-ssc-spec`: list, plot, export SSC prism `*_spec.asdf` spectra, mask-aware re-extraction + `--diversity` plot (`docs/reference/ssc-spec.md`).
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
- `roman_crowdphot.py`, `roman_crowd_epsf.py`, `roman_crowd_check.py` — CrowdPhot.jl for crowded SCAs (+ quality flags, `roman-crowdphot-install`); its ePSF from its own stars; is crowded photometry right?
- `roman_crowdphot_jl/` (package) — the Julia driver scripts (`run_crowdphot.jl`, `epsf_seed.jl`, `build_epsf.jl`) and `juliapkg.json`, the pinned optional CrowdPhot.jl dependency (`pip install ".[crowd]"` + `roman-crowdphot-install`; not vendored).
- `roman_zp_correct.py`, `roman_phot_rezp.py` — WFI flux-scale correction table (default in roman-phot/mosaic) and in-place fix of finished outputs; pre-2026-10-21 zeropoint fix.
- `roman_zoo_label.py`, `roman_zoo_stamps.py` — clickable zoo page, labels, class model; zoo-stamp FITS.
- `roman_zoo_trainer.py` — `roman-zoo-trainer`: one labelling app over every program's zoo pages; labels + model in `~/.roman-mast-tools/zoo/` (`$ROMAN_ZOO_STORE`, `--store DIR`; roman-phot's default `--class-model` once good enough).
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

**Shared**
- `roman_env.py` — safe defaults for CRDS_SERVER_URL / CRDS_PATH, applied by every CLI; no site setup script needed.
- `extract_car_info.py` — CAR spreadsheet → table (needs `openpyxl`).

## Iterating without re-streaming

Streaming one SCA takes 5–15 s. For repeated runs on the same data:

- `roman-view-sca --cache-dir ./cache ...` saves the streamed arrays
  (`.npz`) and reads them back next time.
- `roman-phot --remake-mosaics <exp_label>_mosaic_data.npz` redraws the
  background mosaics without redoing photometry.
- `roman-color ... --from-cache` reuses the aligned FITS in `--out-dir`.
- `roman-fits --to fits` once, then work from the FITS files. They hold
  data in DN/s and a SIP WCS.
- The program-level tools (`roman-catalog`, `roman-ext-vet`,
  `roman-zoo-align`) read only CSV/FITS on disk and run in seconds.
- `roman-telem --ice-monitor --ice-cache-dir DIR` caches finished passes.

A small real SCA to iterate on (public on MAST, no token; ~70 MB):

```bash
roman-view-sca --cache-dir ./cache --program 1084 --execution-plan 4 --pass 3 \
    --segment 1 --observation 8 --visit 1 --exposure 4 --sca 10 --phot   # cached in ./cache
roman-phot --visit-id 0108404003001008001 --exposures 4 --scas 10 --workers 1
```

`roman-view-sca` also takes a folder (or `s3://` prefix) and a file name
instead of the MAST options.

## Rules for contributions

- Every `roman-*` CLI needs `@roman_cmdlog.logged('roman-x')` on its `main`,
  and `--help` must exit 0 (`tests/test_cli_help.py` checks it).
- A tool must work without any site setup: no environment variable may be
  required (`roman_env.py` sets the CRDS defaults; see INSTALL.md).
- No data files in the repository that a tool reads by default: a pip
  (non-editable) install has no repository folder. Package data goes in a
  package under `src/` with `[tool.setuptools.package-data]` (like
  `src/roman_crowdphot_jl/`); user state goes under `~/.roman-mast-tools/`.
- Optional heavy dependencies (CrowdPhot.jl, gaiaxpy, tifffile) are extras
  in `pyproject.toml`; import them lazily and fail with the install command.
- Never commit a MAST token, on-orbit images, or outputs; outputs go under
  `$ROMAN_PHOT_OUTPUT_ROOT` (or `--out-dir`), outside the repository.

### MAST and the Engineering DB

- The MAST token is optional (anonymous access works for public data). When present, one token serves MAST searches and the Engineering DB, found by `roman_token.get_token()`: `--api-token`, then `MAST_API_TOKEN`, then `~/.mast_token` (or `$MAST_TOKEN_FILE`). A refused token warns and falls back to anonymous (`connect(strict=True)` for `--check-token`).
- MAST rejects more than four search filters in one query, and ignores `--visit-id` when `--detector` is given (use `--scas`).

### Pull request descriptions

Write PRs for a reader who knows the science but not the code: plain words, short sentences, no internal function names unless needed. Use these sections, in this order (skip one only if it truly doesn't apply):

1. **In one sentence**: the problem, and what the PR does about it. Two or three sentences at most.
2. **What's new**: one short numbered subsection per tool/feature. Say what it does and why you'd use it, not how it's coded. Use a table when listing options or labels (column: "what it means").
3. **Does it work?**: what it was tested on (program, exposures) and the key results as a few bullets with numbers. Say what was checked by eye or against real data, and what turned out differently than expected.
4. **Things to know**: limits, costs (time, memory, downloads) and caveats, one bullet each.
5. **Possible follow-ups (not in this PR)**: ideas found along the way, so they don't get lost.
6. **How to try it**: a short code block with the few commands someone would actually run, each with a comment.

## Testing

The tests are in `tests/` and run offline:

```bash
python -m pytest
```

`tests/test_workflow_*.py` run the 9 README workflows end to end on
synthetic L2 data made by `tests/synthetic.py`, so they need no network.
The tests marked `network` use real public data from MAST and the
Engineering DB (no token; skipped with `--offline`). Run them before every change.

Why both: synthetic data have a known answer (injected positions and
magnitudes), never change, and run anywhere in a few minutes; but their
SCAs are 512 px with a plain tangent-plane WCS, so they can't show real
distortion, crowding or what MAST's files hold. `tests/test_real_phot.py`
covers that: roman-phot on one real full-size SCA (1084 visit
0108404003001008001 exp 4, SCA 10), checked for the pixel-area map
(`pam` 0.985–1.009, along y), the CRDS zeropoint (25.28), agreement with
MAST L4 (aperture within 0.01 mag) and the guiding NEA. It downloads ~70 MB
once into `$ROMAN_TEST_CACHE`, then takes ~3 min and ~3 GB per run, and
needs the STPSF data:

```bash
python -m pytest tests/test_real_phot.py      # or -m network for every real-data test
```

Changes to measurements are also checked on real data:

- **Photometry and classification.** Compare catalogs and `summary.csv`
  against `master` on the same exposure and SCAs. The tutorial notebooks
  in `notebooks/` (`tutorial_1_pipeline_stages.ipynb`,
  `tutorial_2_morphology_classification.ipynb`) show the expected behavior.
- **Program tools.** Use an exposure set with a good WCS (e.g. 1084 EP4,
  2026-10-05, or 1062 EP1, 2026-09-29) and look at the PNGs.
- **Memory.** On machines with ≤ 8 GB use `roman-phot --workers 1–2` and few
  SCAs, and run one heavy job at a time. Render processes are the first to
  be killed (see [workflows/photometry.md](docs/workflows/photometry.md)).

## Documentation

- `README.md`: front page only: install, every workflow in short
  (commands, key result, link) and the tools table. Per-tool detail goes in
  `docs/reference/`, not here: when the README grows a tool manual again,
  merges of long-running branches interleave it.
- `docs/workflows/`: step-by-step walk-throughs on real data, with real
  output.
- `docs/reference/`: every tool's options, outputs and behaviour.
- `slurm/README.md`: batch processing.

When a tool's options or outputs change, update its page in
`docs/reference/`, and any workflow that shows its output. Keep the `--help`
epilog examples runnable against current MAST data.
