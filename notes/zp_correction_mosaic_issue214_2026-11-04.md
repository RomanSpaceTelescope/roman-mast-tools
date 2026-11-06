# roman-mosaic: WFI flux-scale correction per input SCA (issue #214, 2026-11-04)

Issue #214 (mjrfringes): implement the photometric correction of
`notes/zp_correction_roman_phot_plan_2026-11-04.md` in roman-mosaic. The plan
says the correction belongs in the image, × k per input SCA, before
mosaicking (a mosaic tile mixes SCAs, so roman-phot can't apply it to
mosaic tiles through zp_ab).

## What was done
- `roman_mosaic._prepare`: MJy/sr factor = PHOTMJSR × k[filter, SCA],
  k = 10^(−0.4 dmag) (from `dmag`, so it is exactly the dmag roman-phot adds to
  zp_ab; the table's `k` column agrees to its 5 digits). Data × k, err × k,
  weight ÷ k². Sky match runs after it.
- Table: newest `calib/wfi_zp_correction_*.ecsv` by name (same rule as
  PR #216's `roman_zp_correct.default_table_path`), `--zp-correction PATH`,
  `--no-zp-correction`. Reader is a copy of #216's (plain ECSV, no astropy):
  #216 isn't merged, so roman_mosaic can't import `roman_zp_correct` yet.
- With `--flat-correction`: 'level' mode, one k per filter = geometric mean
  over the table's SCAs. Reason: the L-flat's SCA steps are the same per-SCA
  levels. 1059 F158 L4 L-flat (issue-207 run, `lflat_F158_scas.csv`
  offset_pct) vs table F158 k, both mean-removed in log: correlation 0.955,
  rms difference 2.3 % vs 7.0 % / 5.7 % spread; same CRDS flats (flat_0181 …).
  SCA 1: L-flat −12.2 %, table −8.8 %; SCA 17: +16.6 / +16.1 %.
- Not corrected: filters not in the table (GRISM/PRISM/DARK), DN/s mosaics.
- Recorded: `zp_k`, `zp_dmag` in mosaic_inputs.csv; `MOSZPCOR` (table name
  or off) and `MOSZPMOD` (sca / level / off) in every header.
- Split runs: parts store `zp_correction` in their JSON; merge refuses a
  mismatch.

## Checks (local 1084 F158 L2, `~/claude-issue-runs/issue-130/inputs_1084`,
exposures 3+4, SCAs 1+2; outputs in `~/claude-issue-runs/issue-214/`)
- `--no-zp-correction` vs master (`git archive origin/master`): tiles SCI /
  ERR / NEXP byte-identical (`--sky keep`).
- Default vs master: SCI and ERR ratio = 0.84821 on SCA 1, 0.92841 on SCA 2
  at the 0.1 and 99.9 percentiles (= table k); NEXP identical.
- `--flat-correction lflat_F158.json`: on / off ratio 0.92667 everywhere
  (= F158 geometric-mean k), `MOSZPMOD level`.
- `--sky match`: input skies SCA 1 / SCA 2 = 0.1595 / 0.1439 MJy/sr
  uncorrected (10.8 % step), 0.1353 / 0.1336 corrected (1.3 %). The PNGs
  (`--sky keep`) show SCA 1's brighter background gone.
- Split (ref, part 1, merge; chunk 1) = single job to float rounding; a merge
  with `--no-zp-correction` over corrected parts fails with a clear message.
- Wall time unchanged (0.4 min per 4-SCA run).

## Open
- Unify with `roman_zp_correct` once PR #216 is merged.
- Stars across SCAs were not compared (no SCA 1 / SCA 2 overlap in the
  2-exposure set); the sky step is the evidence.

## Update 2026-11-06: table now from the standards
`calib/wfi_zp_correction_2026-11-06.ecsv` (CALSPEC DA white dwarfs, `notes/work_absflux/make_std_zp_table.py`) is now the newest table, so
roman-mosaic uses it by default; no code change (it reads filter/sca/dmag only, loads 144 rows). The 2026-11-04 model table can still be
passed with `--zp-correction`. Numbers: `notes/absflux_standards_plan_2026-11-03.md`, last section.
