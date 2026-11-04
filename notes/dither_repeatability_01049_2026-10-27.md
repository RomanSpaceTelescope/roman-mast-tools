# 1049 dither-to-dither photometric repeatability (2026-10-27)

Input: `$ROMAN_PHOT_OUTPUT_ROOT/01049/catalog/01049_detections.csv` (point sources, SNR > 100).
Scripts: `notes/work_1049/{rep,geo,grad,ubercal}.py`; maps `notes/work_1049/1049_f*_selfcal_map.png`.

## Layout
2 filters (F062, F158) x 2 visits x 4 exposures. The 4 exposures are a **~1900 px box dither**
(offsets ±930 px in x, ±950 px in y; same in every visit), not sub-pixel: 48 % of stars change SCA.

## Findings
- Exp 1,2 read ~+8 mmag, exp 3,4 ~−10 mmag, in every visit, filter and flux type. Exp 1,2 = +y half
  of the box, 3,4 = −y half.
- Per SCA, dm vs detector position: stars fainter at high y by +5…+30 mmag / 1000 px on 17/18 SCAs in
  both filters, plus SCA zeropoint offsets of ±10–60 mmag (SCAs 1, 8, 13, 17 worst). Residuals of
  neighbouring stars (< 300 px) correlate at 0.85 → smooth flat-field structure, not noise. No pixel-phase dependence.
- Self-cal fit m = star + exposure grey + per-SCA zp + poly(x,y), single-detection robust scatter (mmag):

| flux | F062 raw→deg 2 | F158 raw→deg 2 | expected |
|---|---|---|---|
| aper_dumo | 26 → 8.1 | 25 → 7.0 | 6.4 |
| aper | ~31 → 14.8 | ~24 → 11.2 | 6.4 |
| psf | ~35 → 22 | ~27 → 14.5 | 6.4 |

  With the flat-field term removed, aper_dumo is close to photon noise. PSF stays bad: one ePSF per
  SCA while stars move ~2000 px across it (PSF varies across the SCA); data (non-dumo) aperture is worse than data+dumo.
- Exposure grey terms are partly degenerate with a focal-plane-wide linear gradient for a box dither;
  don't read the fitted grey terms (±30 mmag in F062 visit 2) as real throughput changes.

## Why roman-trend misleads here
- Its "back-to-back repeatability" assumes the exposures in a visit are at the same pointing (1043).
  For 1049 they are the big dithers, so the 30–40 mmag "floor" is flat-field error, not repeatability.
- Its `--dither` mode treats *visits* as dithers; 1049 has 2 visits per filter, so the
  per-SCA zps are degenerate with the visit term (see dither_zp_empty_01049_2026-10-27.md).
- Follow-up: let roman_dither use exposures as dither units (when pointings within a visit differ
  by > N px) and fit per-SCA polynomials, i.e. what ubercal.py does.

## Plots (raw vs self-calibrated, colleague's layout)
`notes/work_1049/1049_{f062,f158}_dither_repeat_raw_vs_selfcal.png` (script `replot.py`).
F062 single-detection σ raw → corrected: aper 35 → 15, aper_dumo 30 → 8.3, psf 39 → 21 mmag.
