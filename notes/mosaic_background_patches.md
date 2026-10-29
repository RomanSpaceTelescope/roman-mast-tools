# Mosaic background patches (2026-10-28)

User: blotchy 50-200 px background in a roman-mosaic PNG (cluster field), with both
`--sky overlap-gain` and `--sky match`; not visible in single L2 SCAs.

Code read (no data run yet):
- Sky modes apply scalars per input SCA (offset, +gain) -> cannot make 100 px structure.
- No local filtering in roman_mosaic; `_stretch` (roman_mosaic.py:1357) uses one global
  sigma-clipped median/std; lo = med - 1 std, asinh.
- PNG auto-bin = ceil(max side / 8192) (`_auto_bin`, :2448), block-averaged.
- So the rms the stretch is scaled to drops by ~sqrt(NEXP) x bin vs one L2 SCA: structure at
  ~0.1 sigma of a single exposure (real ICL/halos, or low-level L2 background) becomes black/grey
  contrast. Likely the patches are in the L2 too, below that image's own noise.

Tests proposed: compare in absolute MJy/sr (--lo/--hi fixed) on L2 smoothed by the same factor;
check whether patches stay on the sky or move with the detector across exposures.

## Update: user runs --selfcal -> likely cause

`_selfcal_sca` (roman_mosaic.py:762): pattern = median over pointings of the per-pointing means on the
detector grid; sources masked only where a pointing mean exceeds the *first median* by 3 sigma
(grow 2 px). Extended light (cluster halos/ICL, ~100s px) that overlaps itself on the detector across
dithers smaller than the halo survives the first median, so it is never masked and enters the
pattern as positive blobs; subtracting the pattern on every input prints dark holes all over the
mosaic. Also min 5 pointings -> noisy median at 100 px scales. Explains: absent in L2, present with
both --sky modes.
Check: --selfcal-save DIR, look at pattern_scaNN.fits for smooth blobs at large scales.
Fix options: high-pass the pattern (subtract a ~32-64 px median-filtered copy, keep only
pixel-scale structure); mask sources per input with dilated segmentation before averaging; skip
selfcal when dither steps < extended-source size.
