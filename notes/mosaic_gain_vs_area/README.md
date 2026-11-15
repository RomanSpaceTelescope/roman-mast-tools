# 1061 overlap-gain mosaic: per-SCA gains vs pixel area (2026-10-28)

Mosaic: scratch3/mosaics/overlapgain (roman-mosaic --sky overlap-gain, 1061, by filter).
Question: is the large-scale gradient a pixel-area error?

- Fitted sky_gain per input SCA: 0.83-1.20, the per-SCA median the same in F106/F146/F158/F213
  (SCA 1 ~0.86, 17/18 ~1.15).
- CRDS area map (F158): normalised, mean = 1.000 +- 0.0004 on every SCA, so no per-SCA information.
- CRDS photom pixelareasr: 0.968-1.031 of its median (+-3 %), a 3-value pattern by SCA column.
- corr(gain, pixelareasr) = -0.50, corr(gain, 1/area) = +0.50; gain amplitude ~5x larger than the area spread.
- Conclusion: pixel area can't explain the gains (too small, pattern doesn't match). The gains are
  degenerate overlap-fit products (overlaps nearly all sky); check --sky overlap (offsets only).

Script: gain_vs_area.py ROOT -> gain_vs_area.csv
