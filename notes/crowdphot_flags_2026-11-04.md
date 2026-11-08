# CrowdPhot quality flags (issue #212, 2026-11-04)

Goal: a standard set of per-detection flags in roman-phot's CrowdPhot output (`--crowdphot`), built on
the lessons in `cmd_1055_sca02_2026-11-04_quality.md`, and overlay PNGs that show only the sources
that pass them, as dots instead of circles.

## What was built
- `roman_crowdphot.quality_flags` (run per SCA in `run_sca`): `cp_chisq_rel`, `cp_bright_q`, `cp_flag`
  (first failing of no_flux / low_snr / bad_fit / near_bright / too_sharp; '' = good). Defaults in `FLAG_DEFAULTS`.
- `chisq_trend`: median log cp_chisq in equal-count magnitude bins (max(25, n/100) rows), interpolated,
  log-linear extrapolation from the outer 3 bins. First version used fixed 0.25-mag bins with a flat
  extrapolation; that did not change the result much (bright-end loss is real, see below).
- `bright_neighbour_q`: max over brighter rows of (F_b / F) · r⁻³ (r ≥ 1 px), one KD-tree ball query
  with per-row radius cbrt(F / F_min / 0.01) capped at 60 px (0.5 s on 26k rows). The first try only
  searched from the brightest 5 % (2.2 % of rows q > 1); searching from every row (9.7 %) adds close
  faint pairs, which are also bad (|Δmag| > 0.1 in 39 % of q 1–3 rows).
- roman-phot: `--crowdphot-min-snr 10 --crowdphot-max-chisq-rel 3 --crowdphot-max-bright-q 1
  --crowdphot-min-spread -0.005 --crowdphot-overlay good|all`; summary `crowdphot_n_good/no_flux/low_snr/
  bad_fit/near_bright/too_sharp`; overlay dots (`_scatter_dots`, 2.5 output px).
- `roman-crowdphot-flag PATH...` (console script, `roman_crowdphot.flag_main`): adds the three columns to
  older point_sources.csv in place; checked other cells byte-identical on the 1043 outputs.

## Test data (run dir ~/claude-issue-runs/issue-212, scripts copied to notes/work_212/)
- 1055 WFI02 F213 exp 1–8 (EP1; 1–4 and 5–8 are two pointings 3.4' apart, 4 back-to-back each).
  CrowdPhot via `run_crop.py` on a 1024 px sky box half way between the two SCA centres (~900 px from
  the M13 centre): full 4088² arrays with NaN + DO_NOT_USE outside the box (the area map and the gridded
  ePSF need detector coordinates: a real crop fails "area map (4088, 4088) vs image (1024, 1024)").
  ~26k rows per exposure, 18 s each, ~5.5 GB used on the 7.8 GB box. Matched on the sky at 0.06".
- 1043 EP3 P1 O1 F062 WFI01 exp 2–4: `roman-phot --crowdphot on --scas 1` end to end (~4 min each),
  ~21.6k CrowdPhot rows each. Back-to-back exposures move ~1 px: match on the sky, not pixels.

## Results
1055 (z = (mag − star median)/mag_err, outliers |z| > 4; 18–22 or 18–23 mag):
- cp_chisq median 880 / 396 / 173 / 79 / 29 / 15 / 9.8 / 7.3 / 3.8 at mag 14…22: fixed `cp_chisq < 5`
  keeps 0 % at 16–18 (as in the 1055 notes).
- Outliers by cp_chisq_rel: 3.7 % (< 0.5), 8–10 % (0.5–1.5), 13–18 % (1.5–3), 26 % (3–5), 39 % (5–10), 55 % (> 10).
- Bright end is bimodal: 15–18 mag, 15–40 % of detections have rel > 3, repeat 90–240 mmag vs 32–39 mmag
  for the rest.
- cp_qfit_z: monotonic (1.4 % → 58 %) but grows with flux too; qfit_rel adds nothing to chisq_rel at 3.
- cp_spread_model: stars at +0.018–0.021 in F213 (CRDS ePSF sharper than the in-flight PSF), rstd 0.008;
  fixed −0.005 removes 1–2 %, mostly faint. cp_crowding, cp_sharpness, cp_pass_number weak.
- JUMP_DET at the source pixel: 42 % outliers but on 65–70 % of 15–17 mag stars (false jumps on cores):
  not a flag.
- Flags (default): good 74 % of rows; in only one of the 4 same-pointing exposures: good 2.4 %, low_snr 37 %,
  bad_fit 14 %, near_bright 18 %, too_sharp 4 % (all rows 7.4 %). |Δmag| > 0.1: good 12 %, low_snr 51 %,
  bad_fit 28 %, near_bright 39 %, too_sharp 26 %.
- Back-to-back repeatability (exp 1–4): 40–54 mmag at 14–19 mag, quoted mag_err 1.6–8 mmag (the
  "error floor" lesson; good rows 31–47 mmag). Not changed here.

1043 (sparse, F062):
- 63 % of CrowdPhot rows have SNR < 10 (CrowdPhot's detection significance ≥ 5 is not the fit SNR);
  good 24 % (5.1k of 21.6k per exposure; roman-phot's own pipeline has ~1.7k point sources here).
- too_sharp rows: 88 % have no sky match in another exposure, 61 % sit on the same detector pixel in
  another exposure = hot/warm pixels. Confirms the fixed −0.005 (stars at +0.006–0.009 in F062).
- Good rows: in only one exposure 1–5 % at 16–22 mag, 29–47 % at 22–25 mag. Faint spurious rows left;
  among them cp_chisq_rel (< 0.26: 11 % single; 1.6–3: 66 %), cp_bright_q and cp_crowding separate best.
- Stricter preset (`--crowdphot-max-chisq-rel 1.5 --crowdphot-max-bright-q 0.1`): 1043 good rows
  15.5k → 10.0k, single 34 → 20 % (22–24 mag 39 → 24 %); 1055 kept 74 → 47 %, single 2.4 → 0.5 %,
  |Δmag| > 0.1 12 → 8 %. Not the default (cost); documented.

## Overlay
`overlay_crop.py` renders the 1055 box with the new code: dots, grey for flagged with `all`. Flagged
dots trace the spikes and halos of bright stars; good dots are the field stars. Circles for 26k
sources covered the image.

## Lessons
- A CrowdPhot "crop" can't be a smaller array: the area-map size check and the gridded ePSF need
  detector coordinates. Pass full-size arrays with NaN + DO_NOT_USE outside the box.
- Repeatability via z alone misses spurious rows (they don't repeat, so they are never scored):
  also count rows found in only one of N back-to-back exposures.
- 1043 back-to-back exposures differ by ~1 px: match on the sky.
- `roman-asdf --exposures 5-7` without `--execution-plan` also fetched 1055 EP2's exposures 5–7.
