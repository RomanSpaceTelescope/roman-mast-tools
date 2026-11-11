# Issue #213: WFI zp correction in roman-phot + on existing catalogs (2026-11-04)

Implements `notes/zp_correction_roman_phot_plan_2026-11-04.md` and the issue's two extras:
apply it retroactively to existing outputs, and make it easy to redo when the table improves.

## What was built

- **roman-phot** (`_run_pointext_photometry`, zeropoint stage): `zp_ab += dmag[filter, SCA]` after the
  27.5 fallback, unless `zp_ab_fixed` (mosaic tiles) or the fallback. CrowdPhot SCAs: same dmag added to
  every `mag_*` and `meta['zp_ab']` right after `_maybe_crowdphot`. Summary columns
  `zp_correction_dmag` (0 = none) and `zp_correction_table` ('' = none) right after `zp_ab`.
  `--zp-correction ECSV` / `--no-zp-correction`; the table is read once in `phot_kwargs_from_args`
  (so roman-phot-batch tasks get it too) and passed as a `{(FILTER, sca): dmag}` dict.
- **Default table** = newest `calib/wfi_zp_correction_*.ecsv` by name (dates in the name), so dropping a
  new table into `calib/` updates roman-phot, roman-l4 and roman-zp-correct without a code change.
- **roman_zp_correct.py**: table reader (own ECSV parser, no astropy; checked equal to astropy's read on all
  144 rows), `lookup()`, CLI options, and `roman-zp-correct PATH...`:
  shift per SCA = table dmag − summary `zp_correction_dmag` (missing column = 0). Idempotent;
  corrects old outputs; moves to a newer table by the difference; `--remove`.
  The file work is `roman_phot_rezp.apply_exposure` (generalised: `record=`, `record_suffix=`,
  `summary_cols=`); history in `{exp}_zp_correction.json`.
  `--update-catalogs` rebuilds each `<prog>/catalog/**/*_catalog_state.json` catalog from its state.
- **roman-l4 convert/fetch**: zp_ab = 31.4 + dmag per SCA (the table header names MAST L4 catalogs as a use).
- **roman-phot-rezp**: solves on `zp_ab − zp_correction_dmag` and keeps the correction in `zp_new`.

## Checks (outputs in ~/claude-issue-runs/issue-213/)

1. 1009 `0100902003001015001_0001_f106`, SCA 15 (NGC2506-G31 field), roman-phot from MAST three times:
   branch default, branch `--no-zp-correction`, master (`git archive origin/master`).
   - corr − nocorr: every `mag_*` (mag_ab, mag_aper, mag_psf, *_dumo) in point/bright/extended/sources CSVs
     +0.208590000000 exactly (= dmag[F106, 15]); zp_ab, depth_ap/psf(+_pred) +0.20859;
     depth_*_sigma_ujy × k; fluxes and every other cell identical.
   - nocorr vs master: every CSV byte-identical except the summary (2 new columns: 0.0 / '') and
     `sources.csv`, whose **column order** differs: pre-existing, its columns come from a Python `set`
     (hash order changes per process). Same cells.
   - roman-zp-correct on a copy of the master output = the corrected run to ≤ 4e-15 mag.
2. 1043 EP3 P1 F062 exposures 2–4, SCA 1 (issue-212 CrowdPhot outputs, copied): roman-zp-correct
   + roman-catalog rebuild: all 10000 catalog IDs the same and in the same order, every flux × k = 0.80470
   exactly. Re-run: `current`, nothing written. A fake newer table (F062 SCA 1 +0.01): shift +0.01,
   history has 2 entries. `--remove`: back to the original, mag cells within 2e-15, other cells byte-identical.
3. roman-phot-rezp: refactor gives byte-identical files and record vs master's rezp on a fake shift;
   on corrected folders the new rezp says `ok` (master's said `unknown`: also left alone).
4. roman-l4 convert on 4 cached 1043 F062 L4 parquets: mag_ab − (no correction) = table dmag per SCA
   exactly, fluxes identical; roman-zp-correct on the uncorrected L4 folder applies the same.

## Lessons

- **roman-catalog --update keeps a µJy cap** (`peak_flux_limit` in the state). After a zeropoint change
  that lowers fluxes, an update dropped 1827 of 10000 sources (all exposures "changed", so no old source
  kept its detections and the stale cap applied to all). Hence `--update-catalogs` rebuilds by default.
- The catalog state file doesn't store `--no-gaia`: a rebuild/update queries Gaia unless told
  (`--catalog-args=--no-gaia`; argparse needs the `=` form for a value starting with `--`).
- `MOSAIC_DETECTOR` is 'WFI10': mosaic outputs can't be told by the detector column; use the
  `mosaic_phot/` parent or the `x_mosaic` catalog column.
- CrowdPhot test runs from a fresh worktree need `julia/crowdphot/Manifest.toml` (gitignored; copy from a
  worktree that instantiated it) plus the issue-212 Julia depot env.
