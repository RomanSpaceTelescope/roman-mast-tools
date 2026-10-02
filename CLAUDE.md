Only read files I specify, and if you feel you need to read another file ALWAYS ask first (exception: the issue routine below, which runs unattended).

## Issue routine (unattended)

- `.claude/skills/mast-tools-issue/SKILL.md` — `/mast-tools-issue <N>`: work one GitHub issue end to end in `.claude/worktrees/issue-<N>`, push branch `issue-<N>`, open a PR (questions for the issue author go in the PR). The skill states what the routine may and may not do; those rules replace "ask first" / "OK in the current session" only while it runs.
- `scripts/claude_issue_queue.sh` — the queue: open issues **assigned to the person running it**, or labeled `claude` by them (checked against the label history), oldest first, one fresh headless session each (Opus, no MCP connectors; `--dry-run`, or pass issue numbers). State lives in labels so it is visible and works across machines: `claude-working` (claimed before work starts) → `claude-done` / `claude-failed` (no automatic retry; add `claude` to retry); `claude-skip` keeps an assigned issue out of the queue. Also skips issues assigned to someone else, with an open PR mentioning them, or with `issue-<N>` already on origin. Re-reads the list after each issue, up to `MAX_ISSUES` (10) per run. If a run is killed mid-issue, remove `claude-working` by hand. Reports in `~/.claude/issue-queue/roman-mast-tools/summary.log`; `scripts/claude_issue_watch.sh N [-f]` shows what a session is doing.
- `scripts/claude_issue_schedule.sh` — runs the queue at 02:00, 12:00 and 17:00 America/New_York (`RUN_AT`, `RUN_TZ`), using the queue script from origin/master; start once per container with `setsid nohup ... &`.
- Optional local guard (not committed): a PreToolUse hook in `.claude/settings.local.json` that blocks pushes to master/main, force/delete pushes and `gh pr merge`. The queue passes that file to each session with `--settings` when it exists.

## Orientation skill and command

- `.claude/skills/roman-mast-tools.md` — detailed orientation skill covering `roman_mast.py`/`roman_fits.py`/`roman_metadata.py`/`roman_view_sca.py`/`roman_phot.py` architecture, the two MAST filter axes, streaming traps (60s pre-signed URL expiry, AsdfFile gc-on-close), conda env + SSL cert hook, and working conventions. Load it before working on anything in that module set — it does NOT currently cover `roman_telem.py`/`roman_telem_plot.py`.

## File map

- `roman_telem.py` — CLI/API for querying Roman telemetry mnemonics from the MAST Engineering DB. Contains an inlined `MASTEngDBQuery` class (query + retry + save logic) plus YAML "plot groups" handling and the `roman-telem` CLI entry point.
- `roman_telem_ice.py` — `roman-telem --ice-monitor`: RCS photodiode (PD1/PD2) trend over the ice-monitor program (APT 1039). Each pass (visit_id digits 1-10) is one epoch: a dark plus Bank-2 LED bands 1-6 (MAST `led` column; band→wavelength/filter in `RCS_LED_BANDS`, from roman_technical_information's `WFI_RCS_LEDP_centers_FWHM.ecsv`). Queries the EDB only inside each pass (optional per-pass CSV cache), reduces to in-exposure medians per LED state, % change vs. the same state in a reference pass. `KNOWN_RCS_RESETS` / `--ice-reset-after` split segments (each re-referenced); `KNOWN_WARMUP_PASSES` / `--ice-warmup-pass` are plotted hollow and never used as reference. Plot = one panel per LED state, PD1/PD2 overlaid, journal width (.pdf/.svg for vector).
- `roman_telem_plot.py` — plotting helpers (`plot_telemetry`, `plot_mnemonics`, `plot_grouped`) that consume long-format DataFrames (one row per mnemonic/time/value) with a `mnemonic` column.
- `mast_eng_db_query.py` — original standalone module `roman_telem.py` was based on; largely superseded by the inlined copy but still used elsewhere (check before assuming it's dead).
- `roman_mast.py`, `roman_fits.py`, `roman_metadata.py`, `roman_view_sca.py`, `roman_phot.py`, `photometry.py` — MAST/FITS access, metadata, SCA visualization, and photometry tools (separate CLI entry points, see `pyproject.toml`).
- `roman_zodi.py` — zodipy (DIRBE model, observer at L2) wrapper: band-averaged predicted zodiacal light in MJy/sr per WFI filter, solar-colour extrapolation below 1.25 µm; `roman-zodi` CLI. `roman_phot.predict_zodi_maps` evaluates it on the background-map superpixel grid (`zodi_mosaic.png`, `bkg_over_zodi_mosaic.png`, `zodi_*` CSV columns; `--no-zodi` skips).
- `roman_phot_batch.py` + `slurm/` — runs `roman-phot` over many exposures as a SLURM job array (`plan` → `run` → `report`, plus `warm-cache`); `slurm/README.md` covers setup, sizing and profiling. Per-exposure timing lands in `{exp_label}_timing.json`; `roman-phot --profile DIR` writes cProfile files per SCA.
- `roman_catalog.py` — `roman-catalog PROGRAM_DIR`: merges a program's per-exposure roman-phot catalogs (point, bright-star, extended; not artifacts) into one source catalog. Incremental sky cross-match (deepest exposure first, one detection per source per exposure, `--match-radius` 0.25"), IAU-style `roman_source_id`, majority-vote star/galaxy `class`, fluxes in µJy via each SCA's `zp_ab` from `{exp_label}_summary.csv`, per-filter inverse-variance means + per-exposure flux/err columns, Gaia DR3 names (cell-tiled cone queries via `roman_phot.query_gaia_region`, cached, propagated to the median epoch). Also writes a per-detection table and a per-exposure table with WCS offsets vs merged positions and vs Gaia. Only merge exposures with a good WCS.
- `roman_catalog_plots.py` — `roman-catalog-plots PROGRAM_DIR` (or a `*_catalog.csv`): diagnostic plots of a roman-catalog catalog, no MAST. Hess diagrams (adjacent filter pairs, stars/galaxies), color-color (consecutive triplets), number counts per deg² (peak bin), depth (median mag_err vs mag, SNR 5/10 crossings, extrapolated at slope 0.4 past the faintest bin), repeatability from `{prefix}_detections.csv` (detection − inverse-variance mean; pull uses σ_i² − σ_mean²; per-detection bright floor, scaled by σ_i/√(σ_i² − σ_mean²), + faint error scale), Roman − Gaia RP vs G−RP (offset at G−RP 0.8), sky density/filter coverage. Writes `{prefix}_summary.csv` + `{prefix}_repeat_exposures.csv` to `analysis/catalog_plots/`.
- `roman_ext_vet.py` — `roman-ext-vet PROGRAM_DIR`: vets every extended detection against the program's other exposures from the roman-phot CSVs alone (no streaming). Verdicts: `detector` (same SCA pixel at ≥2 sky positions), `persistence` (bright star on the pixel in an earlier exposure), `screened` (in roman-phot's artifact table within 1" in another exposure), `transient` (same-filter repeat has nothing within 1″, brighter than the per-filter 99 %-recovery magnitude), plus `blend_split` (inside a larger segment's bbox in the other exposure: deblending differs even between identical repeats), `confirmed` / `same_pixel` / `unseen_faint` / `single`. Coverage from a cubic sky→pixel fit per exposure+SCA to its point sources. Chance baselines by shifting pixels 20–80 px. Undithered repeats (same pointing, any filter) land on the same pixels, so they can't separate sky from detector. `roman_zoo_align.py` reads `analysis/ext_vet/*_ext_vet.csv` to mark tiles (D/P/S/T) and `--drop-artifacts`.
- `roman_zoo_force.py` — `roman-zoo-force PROGRAM_DIR`: second pass after roman-ext-vet. Picks targets from the vet CSV (brightest-first, non-chaining 0.5" merge; `--verdicts` selects clean or flagged), plans (exposure, SCA) files from the point-source sky→pixel maps, re-streams only those from MAST (`--workers` download threads, default 8, sharing one MAST login; each runs `roman_fits._stream_one_sca` + `roman_phot._arrays_from_dm` and holds one SCA, ~0.2 GB; per-cutout unit conversion. Network-bound: ~5 s MAST signed-URL wait + download per file, so threads beat processes), cuts stamps + forced 0.5" aperture flux + DQ fractions (JUMP_DET, PERSISTENCE, HOT, WARM). Writes zoo-stamps-layout FITS that `roman-zoo-align --forced` reads.
- `roman_stack.py` — reprojected stacks for `roman-fits --stack` (dithered groups; `--stack-reproject auto` picks it when MAST pointings differ by > 0.5 px). Output grid = the first exposure's own SCA grids (native pixels, optional `--stack-pad`), resampled with the exact gwcs (not the SIP header) + normalized bilinear interpolation, every DQ-flagged pixel dropped (quarter-weighting HOT/WARM left thousands of spikes), one scalar weight per input SCA. Registration: per (input, output SCA) pair, phase-correlation shifts in 1024-px tiles → affine fit → resample again → re-measure; pairs still > 0.5 px off are left out, slivers too small to measure borrow their exposure's correction. Writes sca_NN.fits (SCI + ERR + DQ + NEXP) + `stack_members.csv` / `stack_alignment.csv`; accumulators are memmaps in TMPDIR. `--group-by dither` (in roman_fits) = same program + filter, boresight within `--dither-radius` (600") and roll within `--dither-max-roll` (1°, meridian convergence removed) of the group's first exposure. `roman-phot --stack-dir` reads the ERR/DQ extensions.
- `roman_mosaic.py` — `roman-mosaic`: gap-filled sky mosaics straight from MAST, one per `--group-by` group (default `dither`, same fields as roman-fits). One TAN grid per group (native 0.11"/px, aligned with the first exposure's detectors unless `--north-up`; extent = first exposure's SCA footprints, opened WCS-only, shifted by each member's MAST pointing offset). Reuses `roman_stack`'s resampler/registration through a `_Window` duck-typed like `_Output`, accumulates into memmaps in TMPDIR (18 bytes/px), so peak RAM does not grow with the number of exposures. Inputs in MJy/sr (PHOTMJSR per SCA), `--sky match` subtracts each input SCA's clipped median and adds back the group median; registration is against what is already on the grid (first exposure, then registered inputs). Writes full-res tiles (SCI/ERR/NEXP), a binned FITS, a PNG with compass and an NEXP coverage PNG, plus `mosaic_members.csv` / `mosaic_inputs.csv`. `--near RA DEC --radius` crops.
- `roman_logo.py` — the Roman patch (inverted: white on the dark frames) embedded as a base64 PNG coverage mask, with `add_logo` (matplotlib) and `paste_logo` (PIL). roman-phot puts it left of the SCA-overlay title and in the empty bottom-right corner under WFI09 of its focal-plane mosaics (`_fp_logo_spot` / `_add_mosaic_logo`); roman-color puts it left of the title band (single-SCA, WCS-grid RGB) and in the bottom-left corner under WFI18 of its focal-plane PNGs (the gray colorbar holds the bottom-right).
- `*.yaml` (e.g. `tlm_groups.yaml`) — telemetry "plot groups" config files (see schema below).

## Telemetry plot-groups YAML schema

```yaml
groups:
  <group_name>:
    label: "<display label>"
    y_label: "<axis label, optional>"
    mnemonics:
      - MNEMONIC_1
      - MNEMONIC_2
```

Used by `--plot-groups`/`--select-groups` in `roman-telem` to filter and label subplots.

## Dev workflow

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

- `--server mast` (default) hits `mast.stsci.edu`; `--server int` hits `mastint.stsci.edu` (internal/test server).
- API tokens come from `MAST_API_TOKEN` (mast) / `MAST_API_TOKEN_INT` (int) env vars, or `--api-token`.