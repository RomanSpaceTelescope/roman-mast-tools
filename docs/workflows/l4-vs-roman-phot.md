# Workflow: how MAST's own (L4) catalogs differ from roman-phot's (1043)

The Roman pipeline writes a source catalog for every L2 SCA file (L4,
romancal's source-catalog step). roman-phot measures the same L2 files
with its own detection, ePSF and apertures, and puts the L4 catalog next to
its own rows. `roman-l4 stats` turns that into statistics: what each
catalog finds that the other does not, how the star magnitudes and
positions differ and with what, how honest each catalog's errors are, and
what the flags do. Reference:
[program-tools.md](../reference/program-tools.md#stats-how-the-two-catalogs-differ-statistically).

```
roman-phot (MAST, L4 merged by default)  → exposures/<exp_label>/  (l4_* columns, {exp}_l4.csv)
roman-l4 stats                           → analysis/l4_stats/      (CSVs, report, plots)
```

## 1. Photometry

1043 EP6 pass 1 (2026-12-06, PA_V3 228.1°, CRDS `roman_0104`, romancal
1.2.0 on both sides): all eight filters, exposures 2 and 3 of each visit
(back-to-back, for the repeatability), SCAs 1, 10 and 15. 16 exposures,
48 SCA files, about 35 min on a laptop with 4 workers. With `stpsf` and its
data installed (`STPSF_PATH`), so roman-phot's aperture correction is real;
without it the correction is 1.0 and every offset below is wrong by
0.13–0.30 mag.

```bash
roman-phot --program 1043 --execution-plan 6 --pass 1 --exposures 2,3 --scas 1,10,15 --no-zoo --no-rbt --workers 4
```

## 2. The comparison

```bash
roman-l4 stats /data/phot/01043            # 4 s -> analysis/l4_stats/
```

Older roman-phot folders without the L4 columns need `roman-l4 merge
/data/phot/01043` first.

## 3. What came out (1043 EP6 P1)

Offsets are L4 − roman-phot (mag) for clean stars with roman-phot SNR > 50
(definition in the reference), median ± robust σ. roman-phot's WFI zp
correction is 0 for `roman_0104` data, so both sides use the same
calibration.

| filter | stars | L4 PSF | L4 aperture (0.4″ ÷ EE) | L4 Kron | L4 aperture, pixel area matched |
| --- | --- | --- | --- | --- | --- |
| F062 | 4999 | +0.029 ± 0.013 | −0.006 ± 0.013 | +0.110 ± 0.026 | −0.006 ± 0.007 |
| F087 | 6723 | +0.044 ± 0.014 | −0.003 ± 0.014 | +0.136 ± 0.027 | −0.003 ± 0.008 |
| F106 | 7667 | +0.061 ± 0.015 | −0.000 ± 0.013 | +0.153 ± 0.027 | −0.001 ± 0.008 |
| F129 | 8137 | +0.078 ± 0.012 | +0.000 ± 0.013 | +0.168 ± 0.029 | −0.000 ± 0.007 |
| F146 | 9504 | +0.082 ± 0.011 | +0.002 ± 0.013 | +0.169 ± 0.033 | +0.000 ± 0.008 |
| F158 | 8094 | +0.099 ± 0.012 | +0.002 ± 0.012 | +0.186 ± 0.030 | +0.002 ± 0.007 |
| F184 | 6795 | +0.121 ± 0.013 | +0.007 ± 0.012 | +0.210 ± 0.028 | +0.008 ± 0.009 |
| F213 | 5916 | +0.116 ± 0.013 | +0.008 ± 0.014 | +0.193 ± 0.027 | +0.009 ± 0.012 |

- **Aperture photometry agrees to < 1 %** in every filter (−0.6 % F062
  to +0.9 % F213), with no color term (< 0.001 mag per mag of F062 − F213)
  and no magnitude trend from 16 to 22.5 mag.
- **Pixel area.** romancal converts MJy/sr to nJy with the WCS pixel-area
  map; roman-phot uses the SCA's nominal pixel area (its `--no-pam` has no
  effect). The pixel area runs from 0.979 to 1.019 of nominal across these
  SCAs, mostly along y, so L4 − roman-phot changes by ~25 mmag from the
  bottom to the top of every SCA. Putting roman-phot on the pixel-area map
  takes the spread of the 1024-px cell offsets within an SCA from 6.5–8.8
  to 1.5–2.4 mmag (aperture) and halves the star-to-star scatter (13 → 7–8
  mmag). Which convention is right for point sources is a calibration
  question (see the PR).
- **L4 PSF fluxes are 3–12 % fainter**, growing with wavelength (F062 +0.03,
  F158 +0.10, F184/F213 +0.12 mag). L4's own aperture fluxes don't show it,
  so it is L4's PSF flux against its own aperture flux, the same on all
  three SCAs to ≤ 0.7 %.
- **Kron fluxes** of stars miss 10–21 % of the light (more in the red), and
  more for fainter stars.
- **Per SCA**, the aperture offset of SCA 15 is 0.4 % (F062) to 2 % (F213)
  below SCAs 1 and 10. The encircled-energy corrections (L4's CRDS apcorr vs
  roman-phot's STPSF) differ by ≤ 0.7 % and explain only part of it.

Detection, per SCA file, and matched fractions (SNR > 50 on the side that
has the source):

| filter | roman-phot point | roman-phot saturated | L4 point | L4 "sharp" | L4 extended | roman-phot stars in L4 | … as L4 point | L4 points in roman-phot |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| F062 | 1602 | 236 | 3326 | 861 | 2015 | 0.949 | 0.926 | 0.965 |
| F106 | 2501 | 376 | 4051 | 768 | 3406 | 0.952 | 0.907 | 0.975 |
| F158 | 2515 | 403 | 4414 | 769 | 2989 | 0.944 | 0.912 | 0.963 |
| F213 | 1935 | 271 | 3856 | 888 | 1799 | 0.953 | 0.921 | 0.974 |

- **L4 has 1.6–2× more point sources, mostly fainter**: L4 point sources
  keep going 1–1.5 mag below roman-phot's faintest point sources (F158:
  roman-phot finds 97 % of L4's point sources down to 23.0, 13 % at
  23.5–24, none fainter). L4's median SNR reaches 10 at F158 23.66
  (aperture) / 24.16 (PSF); roman-phot's point list stops near SNR 10–15.
- **L4 "sharp" point sources** (DAOFind sharpness > 1.2: 580–890 per SCA
  file) are hot pixels and cosmic rays: roman-phot has a source at 0.1–0.6 %
  of them.
- **Saturated stars.** 22 % of roman-phot's saturated stars have no L4
  source within 0.1″; the nearest L4 source is a median 0.3″ away, half
  of them L4 "extended" with SATURATED in the segment, and 6 % have nothing
  within 2″. Below 16.5 mag only 60–80 % of roman-phot stars match.
- **Class**: of the roman-phot point sources with SNR > 50 that L4 has,
  97–98 % are L4 point sources. L4 has 500–1900 extended sources per
  filter at SNR > 50 (all three SCAs, both exposures) with no roman-phot
  match within 0.3″.

Astrometry, errors, repeatability (same stars in both catalogs):

| filter | ΔRA cosδ (mas) | ΔDec (mas) | L4/roman-phot error, PSF / aperture | single-exposure floor (mmag): roman-phot / L4 PSF / L4 aperture | pull σ: roman-phot / L4 PSF / L4 aperture |
| --- | --- | --- | --- | --- | --- |
| F062 | +0.8 ± 3.0 | −0.6 ± 3.1 | 1.01 / 1.07 | 8.6 / 12.7 / 7.8 | 1.51 / 2.19 / 1.36 |
| F106 | +1.2 ± 3.2 | −1.3 ± 3.2 | 1.01 / 1.06 | 8.3 / 16.5 / 7.9 | 1.35 / 2.54 / 1.27 |
| F158 | +0.7 ± 3.5 | −1.7 ± 3.7 | 1.01 / 1.04 | 7.2 / 10.9 / 7.0 | 1.16 / 1.78 / 1.15 |
| F213 | +0.3 ± 4.2 | −1.1 ± 4.5 | 1.05 / 1.06 | 6.3 / 8.0 / 7.4 | 1.03 / 1.21 / 1.17 |

- **Positions agree to ~1 mas** in the mean (L4 0.3–1.6 mas east, 0.6–1.7
  mas south) with 3–4 mas scatter for bright stars, growing to 10–15 mas at
  the faint end. In pixels the offset is ≤ 0.016 px, so both use the same
  pixel convention.
- **Errors**: L4's quoted errors are 1–7 % larger than roman-phot's for the
  same stars. Both underestimate the real back-to-back scatter of bright
  stars; L4's PSF errors the most (pull 1.2–2.5): **the L4 PSF fluxes repeat
  worst** (8–17 mmag), L4's aperture fluxes repeat as well as roman-phot.
- **Flags**: HOT, WARM, JUMP_DET anywhere in the segment (L4
  `image_flags`) are common (8–26 % of matched stars each) and move the
  offsets by ≤ 6 mmag; `psf_flags` n_pixels_fit_partial (9 %) by ≤ 2 mmag.
  SATURATED in the segment (2–5 %) moves both PSF and aperture offsets by
  −2 % in F062–F106 and ≤ 0.7 % in the red filters.

## 4. A second epoch: 1043 EP3 P1 (2026-09-28)

The same SCAs, exposure 2 of each filter (no repeatability: one exposure
per visit), same CRDS context and romancal version:

```bash
roman-phot --program 1043 --execution-plan 3 --pass 1 --exposures 2 --scas 1,10,15 --no-zoo --no-rbt --workers 4
roman-l4 stats /data/phot/01043/exposures/0104303* --out-dir /data/phot/01043/analysis/l4_stats_ep3
```

| filter | L4 PSF, EP3 P1 | L4 PSF, EP6 P1 | L4 aperture, EP3 P1 | L4 aperture, EP6 P1 |
| --- | --- | --- | --- | --- |
| F062 | +0.064 | +0.029 | −0.006 | −0.006 |
| F087 | +0.072 | +0.044 | −0.003 | −0.003 |
| F106 | +0.092 | +0.061 | +0.001 | −0.000 |
| F129 | +0.102 | +0.078 | +0.001 | +0.000 |
| F146 | +0.107 | +0.082 | +0.002 | +0.002 |
| F158 | +0.128 | +0.099 | +0.003 | +0.002 |
| F184 | +0.136 | +0.121 | +0.008 | +0.007 |
| F213 | +0.139 | +0.116 | +0.009 | +0.008 |

- The **aperture** offsets are the same at both epochs to ≤ 1.2 mmag:
  the L4 aperture photometry tracks roman-phot over 10 weeks.
- The **L4 PSF** offset changed by 1.5–3.5 % between the two epochs
  (most in the blue), so L4's PSF fluxes are not a stable measure of a
  star's brightness from epoch to epoch (as found for EP3–EP4 in
  [program-tools.md](../reference/program-tools.md#real-example-1043-ep3--ep4-2026-10-27)).
- Pixel-area check, cell spread within an SCA (aperture): 6.0–9.4 →
  1.9–6.7 mmag (F062 keeps the most).

`l4_stats_{filter}.png` shows all of this per filter;
`l4_stats_matches.csv` has every matched star with both measurements for
other cuts.
