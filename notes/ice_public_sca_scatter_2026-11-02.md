# Why the per-SCA scatter of the v3-corrected 1043 trend jumps after EP3 P4 (2026-11-02)

Plot: s3-nexus/01043/analysis/ice_public/money/v3_aper_dumo/money_corrected.png
Tables: trends/R0_aper_dumo_auto (raw), trends/R1_v3_aper_dumo_auto (v3 corrected), per-SCA rows (sca>0, cell_x<0).

Std over SCAs per epoch, split into a grey part (per-SCA median over 7 filters, F062 left out) and the rest:

| epoch | corr grey | corr rest | raw grey | raw rest |
|---|---|---|---|---|
| EP3 P2 | 0.02 | 0.05 | 0.03 | 0.14 |
| EP3 P3 | 0.02 | 0.06 | 0.05 | 0.25 |
| EP3 P4 | 0.03 | 0.14 | 0.12 | 0.89 |
| EP3 P5 | 0.20 | 0.31 | 0.19 | 1.75 |
| EP3 P6 | 0.15 | 0.37 | 0.29 | 2.64 |
| EP4 P1 | 0.17 | 0.38 | 0.36 | 2.86 |
| EP4 P3 (after decon, 68 nm) | 0.16 | 0.24 | 0.19 | 0.48 |
| EP4 P4 | 0.17 | 0.24 | 0.17 | 1.02 |
| EP4 P5 | 0.16 | 0.35 | 0.25 | 1.83 |

Photometric error per SCA point (pct_err): 0.02-0.06 % (F062 up to 0.18 %), flat in time.

- Not photometric noise: 0.03-0.05 % vs a 0.2-0.4 % scatter.
- Grey per-SCA offsets of ±0.3 % show up in one step between EP3 P4 (10-03) and P5 (10-08), and stay at the same size after decon 3.
  The raw data has the same grey offsets, so v3 just doesn't remove them (a grey offset per decon is the only grey term it has). They are in the measured fluxes, not added by the model.
  An ice effect would scale with thickness and drop after the decon, and these don't.
- The coloured rest grows with thickness (0.06 → 0.37) and drops after the decon (0.24): that part is the model's spectral error (mostly F213, F184).
- Same flat (ground roman_wfi_flat_0181) at P1 and EP4 P5. Not checked yet: the other reference files (gain, dark, linearity) and the CRDS context of P4 vs P5. Next step: compare meta.ref_file and the per-exposure zp/EE in the summaries (P4 vs P5).

## Follow-up (same day): cause found

1. Not zeropoints: zp_ab per SCA identical in every pass (same CRDS photom).
2. **The PSF changed at EP3 P5**, in a focal-plane pattern: EE80 P4 → P5 shrinks 1-5 % on SCAs 2,3,5,6,9,11,12,15
   (most in F062/F087, ~1 % in F184/F213), grows 1-4 % on SCAs 10,13,16 (one column), ~0 on 1,4,7,14.
   Larger in the blue = a wavefront (focus/astigmatism-like) change, not jitter: NEA ε/δ 9-13 mas in every pass.
   P1-P4 EE80 are stable to ~0.2 %. EP4 P1's pattern correlates with P5's (r 0.46).
3. A fixed 3.75-px aperture catches more light when the PSF is sharper: the per-SCA grey offset of the corrected
   trend vs ΔEE80 has r = −0.88 at EP3 P5 (SCA 6: +0.35 % / EE80 −2..−5 %; SCA 16: −0.32 % / +2 %; SCA 13, 10 likewise).
   Removing it halves the P5 grey scatter (0.20 → 0.10 %). The existing `_ee_` runs (--ee-correct) give 0.12 %.
4. **The pointing also moved at P5**: P1-P4 at the same V1 to 0.01", P5 +2.6" (~24 px), P6/EP4 P1 ~1.9" off.
   Same PA. A new acquisition = the stars land on other pixels (the L2 flat is the ground flat).
5. What's left (~0.1 % grey per SCA, even with ePSF fluxes + EE correction: psf_dumo_ee 0.04 → 0.11 % at P5) is
   not explained yet. Candidates: ground-flat error over a 24-px shift; EE correction under-correcting
   (aperture-to-ePSF EE taken from one ePSF per SCA).

## How to clean it up (answer given 2026-11-02)
- Now: `roman-trend --ee-correct` (already the `*_ee_*` runs): P5 grey 0.20 → 0.12 %. It rescales by the own-ePSF EE(3.75 px),
  but the ePSF is normalised over its own footprint, so light moved beyond it is missed (likely the ~0.1 % left).
- Proper fix: an empirical curve of growth per exposure × SCA (bright isolated stars, 3.75 px vs ~15 px aperture), relative to
  the filter/SCA median, as a drop-in replacement for the EE factor. Or rerun roman-phot with a larger `--aper`.
- Fallback: a fitted grey offset per SCA × epoch (8 filters separate it from chromatic ice), at the cost of losing any real grey ice term.

## Fix implemented: roman-cog + roman-trend --cog-correct
- roman-cog over EP3 + EP4 (array 39816, 357 exposures, all 6426 SCA files ok, median 112 stars) → s3-nexus/01043/analysis/cog/cog_ratios.csv.
- Trends: trends/R{0,1_v3}_aper_dumo_cog{7.5,10,15}_auto. Grey per-SCA scatter (v3 corrected, no F062) / median per-SCA rms:

| run | P5 | EP4 P1 | EP4 P5 | rms |
|---|---|---|---|---|
| aper_dumo | 0.20 | 0.17 | 0.16 | 0.152 |
| + ee | 0.12 | 0.14 | 0.17 | 0.142 |
| + cog 7.5 | 0.09 | 0.12 | 0.13 | 0.112 |
| + cog 10 | 0.08 | 0.11 | 0.12 | 0.111 |
| + cog 15 | 0.07 | 0.10 | 0.11 | ~0.12 (noisier per filter) |
| psf_dumo + ee | 0.11 | 0.13 | 0.13 | 0.149 |

  Per filter rms (cog10 vs plain): F087 0.12/0.14, F106 0.08/0.13, F129 0.10/0.15, F146 0.10/0.16, F158 0.10/0.21, F184 0.16/0.23, F213 0.25/0.38, F062 0.80/0.79.
- Left over: grey vs ΔEE80 still r = −0.78 at P5 (was −0.88) and −0.55 at EP4 P1: some light moves beyond 10 px, and 15 px is too noisy to use per exposure.
- Plots: money/v3_aper_dumo_cog10/.
