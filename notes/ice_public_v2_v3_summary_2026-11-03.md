# Ice response model v2 vs v3, tested on 1043 stellar photometry

## Summary

- **Before the decon, v2 corrects F062 better than v3**: per-SCA rms 0.48 % vs 0.90 %.
  v3 does better in F213: 0.45 % vs 0.71 %.
- **The difference is in the coating reflectance, not the ice thickness.** v2's coating with
  v3's thickness d(t) gives v2's scores in every band before the decon.
- **After the decon, only v3's thickness works.** v2 extrapolates, by design, and is off by 1–5 %.
  With v3's thickness, v2's coating is as good as v3 in F087–F158, but over-corrects F062 by
  more each pass (−0.5 → −0.8 %).

## How we test

- **Data:** 1043 ice-monitor passes EP3 P1 – EP4 P5, all 18 SCAs, 8 filters. F062 has about
  13,000 stars per epoch.
- **Correction:** each detection is divided by the model's band response at the star's
  superpixel and exposure time. The response is weighted by the star's own SED and the
  per-SCA throughput. The SED is a log-linear interpolation of the star's mean Roman
  magnitudes (83 % of stars; PS1 for the optical part of 17 %; Gaia XP / 2MASS for < 0.1 %).
  SEDs from a Pickles + extinction template fit (Roman ice-corrected means + PS1 + Gaia +
  2MASS) do not change the conclusions; see "SED check" below.
- **Score:** the star's change since EP3 P1, after correction, per filter × epoch.
  - **Field bias** = median over all stars.
  - **Per-SCA rms** = scatter of the 18 SCA medians.
  - Our targets: |field bias| < 0.2 %, per-SCA rms < 0.5 %.
- **Flight QE weighting (fixes a bug on our side):** the band weight now uses the flight QE
  per 16 px superpixel (eswitzer QE2a) relative to the SCA median, in place of the model's
  no-ice coating transmission S(0). Our earlier weighting counted the coating loss twice:
  once in S(0), and again in the throughput. Every earlier v1/v2/v3 number we may have shown
  included this error. All tables below include the fix, which improved F062/F087 in all
  releases.

## Results

Max |field bias| / median per-SCA rms, %. "v2 coating + v3 d(t)" uses v2's coating and optics
with v3's thickness, validity window and gray (both releases share the film code, optics and
256 × 256 superpixel grid).

### Before the decon (EP3 P2 → EP4 P1)

| filter | v2 | v3 | v2 coating + v3 d(t) |
|---|---|---|---|
| F062 | **0.48 / 0.48** | 0.59 / 0.90 | **0.50 / 0.47** |
| F087 | 0.24 / 0.16 | 0.32 / 0.21 | 0.21 / 0.14 |
| F106 | 0.10 / 0.09 | 0.22 / 0.13 | 0.12 / 0.09 |
| F129 | 0.05 / 0.11 | 0.06 / 0.11 | 0.06 / 0.11 |
| F146 | 0.09 / 0.10 | 0.09 / 0.11 | 0.07 / 0.10 |
| F158 | 0.29 / 0.17 | 0.13 / 0.17 | 0.21 / 0.18 |
| F184 | 0.27 / 0.24 | 0.22 / 0.20 | 0.26 / 0.24 |
| F213 | 1.59 / 0.71 | **0.92 / 0.45** | 1.51 / 0.71 |

### F062 per epoch

Field bias / per-SCA rms, %.

| epoch | v2 | v3 | v2 coating + v3 d(t) |
|---|---|---|---|
| EP3 P2 | −0.05 / 0.08 | +0.09 / 0.14 | −0.05 / 0.09 |
| EP3 P3 | −0.10 / 0.17 | +0.17 / 0.25 | −0.10 / 0.17 |
| EP3 P4 | −0.40 / 0.50 | +0.37 / 0.90 | −0.39 / 0.49 |
| EP3 P5 | −0.33 / 0.47 | +0.59 / 1.58 | −0.29 / 0.46 |
| EP3 P6 | −0.28 / 0.62 | +0.38 / 1.19 | −0.28 / 0.62 |
| EP4 P1 | −0.48 / 0.75 | −0.44 / 0.89 | −0.50 / 0.76 |
| EP4 P3 | +2.06 / 2.16 | −0.02 / 0.47 | −0.53 / 0.57 |
| EP4 P4 | +1.60 / 1.86 | +0.00 / 0.88 | −0.70 / 0.78 |
| EP4 P5 | −0.24 / 1.02 | −0.27 / 1.36 | −0.81 / 0.92 |

- **EP3 P2–P5 are fitted epochs for both releases.** v2 was fitted to RCS data up to 10-14 and
  v3 up to 10-29. Even there v2's per-SCA rms is 2–3× lower at P4/P5.
- **Sign:** v2 slightly over-corrects F062 (bias −0.3 to −0.5 %); v3 under-corrects
  (+0.4 to +0.6 %).
- **Red stars, F062, max field bias:** v2 0.84 %, v3 2.36 %.

### After the decon (EP4 P3–P5)

| filter | v2 | v3 | v2 coating + v3 d(t) |
|---|---|---|---|
| F062 | 2.06 / 1.86 | 0.27 / 0.88 | 0.81 / 0.78 |
| F087 | 3.93 / 2.58 | 0.04 / 0.15 | 0.09 / 0.15 |
| F106 | 1.07 / 1.28 | 0.33 / 0.18 | 0.23 / 0.14 |
| F129 | 2.97 / 1.85 | 0.09 / 0.17 | 0.09 / 0.17 |
| F146 | 1.54 / 1.57 | 0.17 / 0.18 | 0.14 / 0.17 |
| F158 | 4.64 / 4.44 | 0.18 / 0.22 | 0.20 / 0.21 |
| F184 | 1.38 / 1.57 | 0.10 / 0.24 | 0.16 / 0.28 |
| F213 | 5.32 / 5.00 | 0.68 / 0.66 | 1.06 / 0.82 |

v2 alone is not expected to work here: it ends before the decon.

### SED check: Pickles template SEDs instead of interpolated Roman SEDs

Same runs, flight QE weighting included; before the decon; max |field bias| / per-SCA rms, %.
Bands not listed change by ≤ 0.07 %.

| filter | v2 | v2, Pickles | v3 | v3, Pickles | v2 coat. + v3 d(t) | same, Pickles |
|---|---|---|---|---|---|---|
| F062 | 0.48 / 0.48 | 0.47 / **0.38** | 0.59 / 0.90 | 0.89 / 0.95 | 0.50 / 0.47 | 0.50 / **0.37** |
| F087 | 0.24 / 0.16 | 0.17 / 0.13 | 0.32 / 0.21 | 0.26 / 0.19 | 0.21 / 0.14 | 0.14 / 0.12 |
| F213 | 1.59 / 0.71 | 1.59 / 0.71 | 0.92 / 0.45 | 0.92 / 0.45 | 1.51 / 0.71 | 1.51 / 0.72 |

- **The Pickles SEDs widen v2's lead in F062.** Per-SCA rms drops to 0.38 % for v2 and the
  v2-coating hybrid, while v3's field bias gets worse (0.89 %).
- **F213 is unchanged in all three runs.**
- **After the decon:** the hybrid's F062 gets slightly better (0.71 / 0.64, from 0.81 / 0.78);
  the other bands are unchanged.

## Questions for the model author

1. v3 shares one coating r0 between both ice episodes. Could that constraint have pulled the
   coating in the F062 band (475–760 nm; fringe positions and the 480–520 nm rise differ from
   v2) away from what the first episode needs?
2. Would a v3 variant fitted only to pre-decon data reproduce v2's F062 score? That would
   separate "the shared coating" from "a different fit".
3. After the decon, v3's thickness with v2's coating over-corrects F062 by more each pass.
   Is v3's d(t) after the decon partly absorbing coating differences in the fit?
4. Is a coating that is v2-like in the blue and v3-like in the red physically plausible? Or
   does it point to something else, such as a wavelength-dependent gray term or the ice index?

## Caveats

- One program (1043), a single field, one pointing and roll per segment.
- The SEDs come from mean Roman magnitudes over iced epochs, so the ice slightly reddens
  them. The template fit uses ice-corrected means and gives the same conclusions (SED check
  above).
- The scores depend on our SED weighting and on using the flight QE in place of the ground
  coating term ("noS0").
- **Tables use aperture photometry without the PSF encircled-energy correction.** With it, the
  numbers change but the ordering does not. Before the decon, per-SCA rms is:
  - F062: v2 0.63, v3 0.88, v2 coating + v3 d(t) 0.62 %;
  - F213: v2 0.43, v3 0.23, v2 coating + v3 d(t) 0.44 %.
- **v2 and v3 were fitted to different stretches of RCS data**, so part of the difference may
  be the fit, not the model.

Details and history: notes/ice_public_flight_qe_2026-11-03.md, notebooks/ice_public_model_framework.md.
