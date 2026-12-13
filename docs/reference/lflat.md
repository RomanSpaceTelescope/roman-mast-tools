# `roman-lflat`: large-scale flat field from dithered stars

Mosaics show steps between SCAs and smooth patterns across them. Those are
flat-field errors on scales the per-pixel flat doesn't pin down. A
dithered star field measures them directly: the same star lands on
different pixels and SCAs, and with a perfect flat every detection would
read the same magnitude. `roman-lflat` fits what changes with detector
position, then turns it into per-SCA corrections. `roman-mosaic
--flat-correction` applies them, and new per-pixel flats can be folded in.

```
roman-l4 fetch --program 1059 --observation 5 --star-flux aper04   # MAST catalogs, ~2 min
roman-lflat fit $ROOT/01059/l4 --filters F158                      # ~45 s, 1.2 GB
roman-lflat merge $ROOT/01059/l4/analysis/lflat/lflat_F158.json \
    --pflat NEW_FLATS/ --base-flat crds --out-dir flatcorr_F158    # optional: new P-flats
roman-mosaic --program 1061 --filter F158 --flat-correction flatcorr_F158
```

`roman-mosaic` applies no L-flat by default. `--flat-correction DIR` with a
folder of `lflat_<FILTER>.json` files picks each group's filter from it.
L2s from romancal 1.2.0 + CRDS roman_0104 or later are never L-flat
corrected.

## Inputs

Any roman-phot-style program folder works: roman-phot outputs, or MAST's
own catalogs written by `roman-l4 fetch` (fast: 324 SCA files of 1059 F158
in about 2 minutes, no image downloads). The `--star-flux aper04` choice is
the 0.4" aperture ÷ the file's EE fraction, and is recommended here. Its trend
matches roman-phot's (PR #204), while the L4 PSF fluxes don't. Stars used:
SNR ≥ `--snr-min` (50), more than `--edge` (30) px from the SCA edge, no
other detection brighter than 5 % of the star within `--isolation` (12) px,
not flagged (roman-phot: point class, no ext/psf flag, unsaturated core).
Detections are matched on the sky within 0.2". Stars need ≥ 3 detections,
and a random `--max-stars` (150 000) of them are fitted.

Program 1059 (CAR 169.1, 2026-10-23, Carina) has 8 filters × 3 pointings
about 0.4° apart × 6 dithers of about 100" at one roll, so stars cross both
pixels and chip gaps. 1043 (the ice monitor) repeats one pointing, so it
tells nothing about the flat except across its roll change, and the ice
changes between epochs. Use it as a check, not as an input.

## Model

Per filter, every detection:

    m - 2.5 log10 PAM(x, y) = m_star + L_sca(x, y)

* `L_sca` is a Legendre polynomial of total degree `--degree` (4: 15 terms)
  on the SCA's 4088 × 4088 pixels. Its constant term is the SCA's step
  relative to the others.
* The star magnitudes are eliminated exactly (sparse normal equations), so
  10⁵ stars cost seconds. Weights are 1/(err² + `--floor`²), 5 mmag,
  clipped at 4σ, 5 rounds. Gauge: mean L over the detections = 0.
* `PAM` = true pixel solid angle ÷ the SCA's nominal one. The L2 pipeline
  doesn't apply the AREA reference (`ref_file.area` = INCOMPLETE), and
  catalogs turn MJy/sr into flux with one pixel area per SCA. So stars read
  S/PAM, where S is the surface-brightness response that a mosaic needs to
  be flat. PAM comes from the catalogs: a cubic (x, y) → tangent-plane fit
  per exposure × SCA, Jacobian determinant. The nominal area comes from
  roman-phot's `zp_ab` or roman-l4's new `pixel_area_sr` summary column.
  On 1059 the PAM is ±1.1–2.4 % within an SCA, with mean ≈ 1 per SCA.
  `--no-pam` fits the point-source response R = S/PAM instead.
* Exposure zeropoints: none by default. With pure translations (one roll),
  a linear gradient across the focal plane changes each exposure's stars by
  one number, so free zeropoints make that tilt exactly degenerate (`--zp
  exposure` on 1059: 2 null modes; the SCA steps then move by up to ±3.5 %
  along the tilt). Without them, the per-exposure median residual is
  within ±2.2 mmag, so the space-based assumption holds.
  `--zp program` (one zeropoint per program, for several programs fitted
  together) avoids the tilt degeneracy, because the dithers within each
  program still pin it.

## Outputs (`<program>/analysis/lflat/`, or `--out-dir`)

| file | what it holds |
|---|---|
| `lflat_F.json` | Coefficients per SCA (mag) + errors, astrometric fit, PAM, fit info, statistics, split-half check, CRDS flat names |
| `lflat_F.fits` | S per SCA binned `--bin` 32 px (`SCAnn`) and PAM (`PAMnn`); divide L2 by S |
| `lflat_F_scas.csv` | Per SCA: step (%), range, within-SCA rms, model error, PAM range, star scatter before/after |
| `lflat_F_exposures.csv` | Per exposure: median residual before/after (and fitted zeropoint with `--zp`) |
| `lflat_F_cells.csv` | Per SCA × 256-px cell: binned star offsets, model, residual |
| `lflat_F_model.png` | S − 1 on the focal plane |
| `lflat_F_data.png` / `_resid.png` | Binned star offsets without the model / after it |
| `lflat_F_pam.png`, `_err.png` | PAM − 1; model 1σ error |

## `merge`: L-flat + new per-pixel flats

The L2 data were divided by the pipeline flat `base`. With a new P-flat,
the merged flat is `F = hf(pflat) × LS(base) × S`, so the correction for L2
is

    C = base / F = hf(base) / hf(pflat) / S,    hf(f) = f / LS(f)

where LS is a robust Legendre fit (same degree as the L-flat) to each flat.
The new flat brings only the scales the L-flat can't model; the large
scales and the SCA level come from the stars. Without `--pflat`,
C = 1/S. `--base-flat crds` downloads the CRDS flats that the catalogs name
(`roman_wfi_flat_0181.asdf` for 1059 F158 SCA 1: TVAC2 ground flat, about
130 MB per SCA). A folder works too. File names must contain `wfiNN` /
`scaNN` / `_NN`; FITS (first 2-D HDU, optional `DQ`) or ASDF (`roman.data`).
4096² arrays are trimmed to 4088². Output: `flatcorr_scaNN.fits` (multiply
data and err by it) + `flatcorr_summary.csv`.

Check (SCA 1, synthetic P-flat = CRDS flat × 2 % 64-px checker × 5 % tilt
× 1.3): C/(1/S/checker) median 0.9988, robust scatter 0.07 %. The tilt and
scale are dropped. P-flat = base gives C = 1/S to 6e-8.

## 1059 F158 result (L4 aper04, 18 exposures, 150 000 stars, 637 000 detections)

Star scatter (robust): 25.8 → 14.3 mmag. On held-out stars (fit on one
random half, test on the other): 28.8 → 16.0 mmag. Model noise (half
difference / 2) is 0.4–1.3 mmag rms per SCA; degree 6 gives the same
(14.2 mmag). Injection test (real positions and errors, random steps of
±8 % and shapes): recovered to 0.22 mmag rms, worst point 2 mmag.

| SCA | step (%) | within rms (%) | PAM range (%) | scatter mmag before → after |
|---|---|---|---|---|
| 1 | +12.8 | 1.7 | −1.3 / +1.1 | 34 → 13 |
| 2 | +1.8 | 0.9 | −1.6 / +1.4 | 21 → 16 |
| 3 | +7.1 | 0.6 | −1.8 / +1.7 | 24 → 13 |
| 4 | −1.4 | 1.4 | −1.6 / +1.3 | 35 → 20 |
| 5 | +1.7 | 0.7 | −1.9 / +1.6 | 21 → 16 |
| 6 | −4.0 | 1.0 | −2.1 / +1.9 | 27 → 14 |
| 7 | +6.5 | 1.0 | −1.7 / +1.5 | 24 → 13 |
| 8 | −3.5 | 1.4 | −2.1 / +1.7 | 24 → 14 |
| 9 | +0.7 | 1.5 | −2.3 / +2.1 | 22 → 12 |
| 10 | +0.3 | 1.3 | −1.3 / +1.1 | 21 → 14 |
| 11 | +3.3 | 1.5 | −1.7 / +1.4 | 23 → 15 |
| 12 | −2.9 | 0.9 | −1.9 / +1.7 | 39 → 18 |
| 13 | +2.5 | 0.7 | −1.6 / +1.3 | 23 → 12 |
| 14 | +0.1 | 1.5 | −1.9 / +1.6 | 33 → 16 |
| 15 | +9.4 | 1.2 | −2.1 / +1.9 | 36 → 14 |
| 16 | −2.2 | 1.1 | −1.8 / +1.5 | 21 → 12 |
| 17 | −15.3 | 1.5 | −2.1 / +1.7 | 34 → 15 |
| 18 | −14.0 | 0.9 | −2.4 / +2.0 | 23 → 13 |

"Step" = data reads this much high; the correction divides by it. SCA 1 vs
SCA 10 (12.5 %) agrees with roman-stars' earlier finding that SCA 10 reads
0.09–0.12 mag fainter than SCA 1 (other programs). On SCA 1, the shape
fitted from roman-phot's ePSF fluxes and from L4 aperture fluxes
correlates at 0.91 (14 and 18 mmag rms, 8 mmag rms apart): PSF changes
across the SCA enter the two photometries differently.

## Things to know

* Photometry-based: an L-flat from aperture (or PSF) fluxes includes how
  the PSF's encircled energy in that aperture changes across the SCA. That
  is right for point-source photometry, and an approximation for diffuse
  sky.
* The overall level (mean L = 0) is not fixed by this tool. Absolute
  calibration stays with photom.
* `--zp none` assumes the throughput is steady during the dither sequence
  (1059: 90 minutes).
* `roman-mosaic --selfcal` measures its pattern before the flat correction
  is applied (the pattern is additive and small).
* The L-flat corrects L2 data made with the same pipeline flats (and
  photom) as the catalogs it was fitted on; `lflat_F.json` lists them per
  SCA (`flats`). `--flat-correction` doesn't check the inputs' flat names.
* Check of `--flat-correction` (local 1084 F158 L2, 2 exposures, SCAs 1 +
  2, `--sky keep`): mosaic pixels scale by 0.86-0.90 on SCA 1 and
  0.97-0.99 on SCA 2, i.e. 1/S; header `MOSFLAT` names the file.
