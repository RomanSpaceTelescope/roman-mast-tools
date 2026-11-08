# Plan: apply the WFI flux-scale correction in roman-phot by default (2026-11-04)

Status: **implemented** (issue #213, branch issue-213; see notes/zp_correction_issue213_2026-11-04.md). The fix-in-place tool for older outputs is `roman-zp-correct`.

## Why
CRDS photom and the CRDS flats disagree on who carries each SCA's response level. The flats aren't
normalised to 1 per SCA (medians 0.88–1.22), and photom already holds the per-SCA level, so L2 reads too
faint by `flat_median` on each SCA. On top of that, photom is built on the v8 effective area, which is the
end-of-life (EOL) throughput, while we're at beginning of life (BOL). Against 6 CALSPEC standards the
per-SCA rms drops from 71–85 to 22–42 mmag and the per-filter level from 1.07–1.16 to 0.95–1.08.
The evidence is in `notes/gain_from_flats_formalism_2026-11-04.md` (last sections) and
`notes/absflux_standards_plan_2026-11-03.md`.

## The correction
Table: `calib/wfi_zp_correction_2026-11-04.ecsv` (in the repo; made by `notes/work_absflux/make_zp_table.py`,
same file as `analysis/absflux/zp_correction/` on the bucket). 144 rows, one per (filter, sca).
Read it with `astropy.table.Table.read(path, format='ascii.ecsv')`. Columns used:
- `filter` (F062 … F213), `sca` (1–18)
- `dmag`: AB magnitude correction, corrected_mag = mag + dmag
- `k`: flux factor = 10^(−0.4 dmag)
- `flat_file`, `photom_file`: the CRDS refs it was derived for (recorded only, see below)

In roman-phot terms, magnitudes are `mag = −2.5 log10(flux) + zp_ab`, so the whole correction is
**`zp_ab → zp_ab + dmag[filter, sca]`**. Fluxes in the CSVs (MJy/sr × pixel sums) stay as they are.
Downstream tools that turn flux into physical units through the summary's `zp_ab` (roman-catalog µJy,
roman-catalog-force, roman-trend) then follow automatically.

## Where to hook it in `roman_phot.py`
1. **Pipeline zeropoint** (`_run_pointext_photometry`, the `with _stage(timer, 'zeropoint'):` block, ~line 542).
   After `zp_ab` is set and the 27.5 fallback is applied (~line 561), and **only** when
   `phot_kwargs.get('zp_ab_fixed') is None` (i.e. not a mosaic tile), add:
   - `dmag = zp_correction(filter_name, sca)` where sca = int(detector[3:]) (`detector` is 'WFI09');
   - skip it (dmag = 0) if `zp_ab` is the 27.5 fallback, or if the filter isn't in the table (GRISM, PRISM, DARK);
   - `zp_ab += dmag`; put `zp_correction_dmag` and `zp_correction_table` (file name) into `diag`.
   This one place covers the default MJy/sr mode (`zp_ab_mjysr`) and `--DN` (CRDS photom zp): both are built on photom.
   Everything below it (aperture mags, ePSF mags, dumo mags, `_sca_depth`, bright stars, artifacts) uses this `zp_ab`.
2. **CrowdPhot SCAs** (`roman_crowdphot.py` ~line 437–467, read back in roman_phot ~line 1174): it computes its
   own `zp` and `mag_ab`. Apply the same dmag there: either pass dmag into the reader and add it to `zp`
   before `mag` is computed, or add it to `t['mag_ab']` and `t.meta['zp_ab']` in roman_phot right after
   `_maybe_crowdphot` returns. Keep `diag['zp_ab_used']` consistent with the shifted value.
3. **Mosaic tiles** (`phot_one_mosaic_tile`, `zp_ab_fixed`): do **not** apply. A tile mixes SCAs, and the correction
   belongs in the image (×k per input SCA) before mosaicking. Leave a one-line note in `--help`.
4. **Summary** (`_summary.csv`, row dict ~line 3967): add columns `zp_correction_dmag` (per SCA; 0 when not applied)
   and keep `zp_ab` = the corrected value. Add the table name and the on/off state to the exposure's metadata/digest
   if that's simple (`roman_phot_digest` reads the summary).
5. **CLI**: correction on by default.
   - `--zp-correction PATH` (default: `calib/wfi_zp_correction_2026-11-04.ecsv`, found via
     `os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calib', ...)`);
   - `--no-zp-correction` to turn it off.
   Pass it through `phot_kwargs` (built ~line 5315). Load the table once in the main process and pass a
   plain `{(filter, sca): dmag}` dict, so spawn workers don't each read the file.
   `roman_phot_batch` (SLURM) builds roman-phot command lines: check it passes the new flags through, or that the default reaches the tasks.

## Things to get right
- **Don't double-apply.** Outputs made before this change don't have `zp_correction_dmag`. A run with the
  correction always starts from the CRDS zp, so re-running is safe. If a fix-in-place tool for older outputs is
  wanted, model it on `roman_phot_rezp.py` (shift `mag_*` cell by cell, summary zp/depth, mark
  `{exp}_zp_fix.json`): a separate task, not part of this one.
- **roman-phot-rezp (`roman_phot_rezp.py`)** recomputes zp from Ω and checks the stored `zp_ab` against
  −2.5 log10(1e6 Ω) + 8.90 (and against the old CRDS DN/s zeropoints). With the correction, stored `zp_ab` no longer matches
  the MJy/sr value. Check what it does with such rows (CLAUDE.md says unmatched zps are left alone). If it would touch them,
  make it skip rows that have `zp_correction_dmag`, so it never "fixes" corrected outputs back.
- **Depth** (`depth_*` columns) shifts by dmag too: correct, since it's in AB mag.
- **Background / sky in MJy/sr** (bkg_fit_mjysr, zodi/rbt comparisons) is *not* changed by a zp shift. The sky is
  also off by k. Leave it unchanged and say so in the docs (a follow-up could multiply those by k).
- **Reference-file pinning**: the table records `flat_file` / `photom_file`. The user decided (2026-11-04) not to match
  them against each L2's `meta.ref_file`. Don't refuse on a mismatch; at most log the L2's refs in the summary if
  cheaply available.
- **Packaging**: the repo installs with `py-modules` only (editable install). `calib/` is found via `__file__` in an
  editable install. A non-editable install would need `[tool.setuptools] data-files` or package data: say so in the docs,
  don't restructure the package.

## Tests / checks
- No test suite in the repo. Check by hand:
  1. One 1009 standard exposure (e.g. `0100902003001015001_0001_f106`, SCA 15, standard NGC2506-G31 at x = 2044, y = 2046):
     run roman-phot with and without the correction. Every `mag_*` on SCA 15 shifts by exactly `dmag[F106, 15]`
     (0.0 differences elsewhere in the row), `zp_ab` in the summary shifts by the same, fluxes unchanged.
  2. The standard's Roman/CALSPEC ratio after the correction ≈ `ratio_after` in the table for that SCA.
  3. `--no-zp-correction` output is byte-identical to the current master (except the new summary column = 0).
  4. A GRISM exposure and a mosaic run: unchanged.
  5. roman-catalog on two corrected exposures: µJy fluxes shift by k.

## Docs to update
- `docs/reference/roman-phot.md`: the zeropoint section (step 7) and the options table (`--zp-correction`,
  `--no-zp-correction`, `zp_correction_dmag` column).
- `CLAUDE.md` file map, the roman-phot entry: one sentence on the default correction and the table path.
- PR description per CLAUDE.md "Pull request descriptions" (sections in order, PR #23 style).
