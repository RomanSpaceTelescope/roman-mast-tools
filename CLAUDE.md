Only read files I specify, and if you feel you need to read another file ALWAYS ask first

## Orientation skill and command

- `.claude/skills/roman-mast-tools.md` — detailed orientation skill covering `roman_mast.py`/`roman_fits.py`/`roman_metadata.py`/`roman_view_sca.py`/`roman_phot.py` architecture, the two MAST filter axes, streaming traps (60s pre-signed URL expiry, AsdfFile gc-on-close), conda env + SSL cert hook, and working conventions. Load it before working on anything in that module set — it does NOT currently cover `roman_telem.py`/`roman_telem_plot.py`.

## File map

- `roman_telem.py` — CLI/API for querying Roman telemetry mnemonics from the MAST Engineering DB. Contains an inlined `MASTEngDBQuery` class (query + retry + save logic) plus YAML "plot groups" handling and the `roman-telem` CLI entry point.
- `roman_telem_ice.py` — `roman-telem --ice-monitor`: RCS photodiode (PD1/PD2) trend over the ice-monitor program (APT 1039). Each pass (visit_id digits 1-10) is one epoch: a dark plus Bank-2 LED bands 1-6 (MAST `led` column; band→wavelength/filter in `RCS_LED_BANDS`, from roman_technical_information's `WFI_RCS_LEDP_centers_FWHM.ecsv`). Queries the EDB only inside each pass (optional per-pass CSV cache), reduces to in-exposure medians per LED state, % change vs. the same state in a reference pass. `KNOWN_RCS_RESETS` / `--ice-reset-after` split segments (each re-referenced); `KNOWN_WARMUP_PASSES` / `--ice-warmup-pass` are plotted hollow and never used as reference. Plot = one panel per LED state, PD1/PD2 overlaid, journal width (.pdf/.svg for vector).
- `roman_telem_plot.py` — plotting helpers (`plot_telemetry`, `plot_mnemonics`, `plot_grouped`) that consume long-format DataFrames (one row per mnemonic/time/value) with a `mnemonic` column.
- `mast_eng_db_query.py` — original standalone module `roman_telem.py` was based on; largely superseded by the inlined copy but still used elsewhere (check before assuming it's dead).
- `roman_mast.py`, `roman_fits.py`, `roman_metadata.py`, `roman_view_sca.py`, `roman_phot.py`, `photometry.py` — MAST/FITS access, metadata, SCA visualization, and photometry tools (separate CLI entry points, see `pyproject.toml`).
- `roman_phot_batch.py` + `slurm/` — runs `roman-phot` over many exposures as a SLURM job array (`plan` → `run` → `report`, plus `warm-cache`); `slurm/README.md` covers setup, sizing and profiling. Per-exposure timing lands in `{exp_label}_timing.json`; `roman-phot --profile DIR` writes cProfile files per SCA.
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