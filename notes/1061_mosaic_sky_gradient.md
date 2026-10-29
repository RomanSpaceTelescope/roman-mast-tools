# 1061 mosaic: large-scale gradient in --sky overlap / overlap-gain (2026-10-28)

Outputs: s3-east2/mrizzo/scratch3/mosaics/{skymatch,overlap,overlapgain,filter_*}.
F158, 64-px binned comparison: ![](1061_mosaic_sky_f158_cmp.png)

- overlap − skymatch = smooth N–S ramp, ±0.01 MJy/sr (~5 % of the 0.18 sky), stepped by SCA.
  Too big for zodi over <1 deg -> an artefact of the offset solve.
- overlap-gain "gains" per SCA: SCA1 0.87, SCA17 1.155, SCA18 1.144 (std within an SCA ~1 %),
  and a gain plane of -0.06 per 10k px in y. Real gain errors are ~1 %: the slope fit
  (sky-dominated blocks, m 0.15-0.21) absorbs within-SCA background structure.
- Interpretation: each SCA has low-order structure inside it (L-flat / additive ramp).
  A constant-per-input offset can't model it; overlap differences at SCA edges are
  biased the same way every time and the chain of pairs integrates the bias into a
  mosaic-scale ramp. Skymatch is flat by construction but kills real extended light.

Fix options (see chat): (1) better flats / L-flat from 1059 -> removes the cause;
(2) anchor the overlap solution's lowest-order modes to per-input sky medians
(plane/quadratic over the mosaic, keeps per-SCA relative steps from overlaps);
(3) no free gains, or one gain per SCA with a prior at 1.
