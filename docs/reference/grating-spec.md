# Clean grating spectrum of one star: `roman-grating-spec`

`roman-psf-grating` finds the two grating streaks (A at 60°/240°, B at
0°/180°) around every saturated star and averages them per SCA and filter.
`roman-grating-spec` is the follow-up for one bright star: it takes a
`roman-psf-grating` output folder, re-reads that star's files, and extracts
the cleanest spectrum it can of both features, with every exposure's trace,
a robust median, and a comparison with a stellar template.

Back to the [docs index](../README.md). See also [psf-grating.md](psf-grating.md).

---

## Run it

```bash
# 1. the usual roman-psf-grating run on the star's exposures (here 1028 EP14 P17, SCA 1, F129)
roman-psf-grating --program 1028 --execution-plan 14 --pass 17 --scas 1 --r-min 200 \
    --angles 60.7,240.7,0,180 --no-fit-angles --bg-mode side --width 5 --bg-in 8 --bg-out 12 \
    --out-dir psf_grating_p17_sca01_side

# 2. the clean spectrum of the brightest star, against an IRTF K4 III spectrum
roman-grating-spec psf_grating_p17_sca01_side --irtf K4-III_HD207991 --cache /tmp/grating_cache

# Another star on the SCA, a run with several SCAs, or no template
roman-grating-spec RUN --sca 3 --star-at 2765,2841 --tag star2
```

The star's SCA files are read again (data + dq only) from MAST, or from
`--l2-dir`. `--cache DIR` keeps them as `.npy` (~130 MB per file), so a
rerun with other options takes ~20 s for 24 files.

## Why a second extraction

On 1028 EP14 P17 SCA01 F129 (11 UMi, 38 000 saturated pixels, 24
exposures) the `roman-psf-grating` profile of the brightest star had gaps,
steps and narrow notches at the same radii in every exposure:

- **Partial strips.** A third of the radii on each arm have one or more
  masked pixels in the strip, mostly hot/warm pixels (DQ bits 11/12) and
  bit 24. Bilinear sampling turns each bad pixel into a 2×2 hole. The
  strip value is the mean of the good pixels times the strip width, but the
  streak is only ~1.4 px wide (σ): a lost core pixel gives a notch, lost wing
  pixels a step, < 60 % coverage a gap. The star does not move between
  exposures, so every exposure loses the same radii.
- **Off-centre strip.** The streak sits 0.3–2.5 px off the nominal arm line
  (angle error < 0.2°; both arms of a feature shifted the same way, so
  mostly a sub-pixel centre offset).

## How it works

Per arm, over all the star's exposures:

1. **Trace.** The centroid across the strip (|d| ≤ 3 px) of the median of all
   exposures is fitted as a straight line in r over the band, iterated until
   it moves < 0.03 px; the strip is then sampled along that line.
2. **Background.** Median of the side strips (`--bg-in`…`--bg-out` px either
   side) per radius, then a running median over `--bg-smooth` radii.
   With `--bg-mode template` this pass only sets the trace and P(d); the
   background is then refitted per radius over ±25 px as a + b·d + c₁·B₁(d) +
   c₂·B₂(d), with P(d) fitted alongside (3σ clipped, on a running median
   over `--bg-smooth` radii). B₁, B₂ = the median cross-strip profile at
   λ = blue edge − 0.13…−0.02 µm and red edge + 0.03…+0.18 µm (out of band),
   each minus a line through its outer 20 %. Use it when broad light along
   the arm sits under the trace: 1028 F087 SCA 18 B has a 23 px band off to
   one side that side strips read as a 0.24 pedestal.
   `--mask-dark-rows` first masks dark row-like lines found in the median of
   the star frames (÷ a 41-px running median along y < 0.85, > 30 px long,
   grown 2 px): SCA 18 has two rows 35 % low under the star light only, not
   in sky frames, so no calibration file removes them. Count in the fit JSON
   (`n_dark_masked`).
3. **Optimal extraction.** Template P(d) = median of the in-band rows with
   every strip pixel good (normalised to sum 1). Each radius is the
   least-squares amplitude of P fitted to its good pixels only, so a missing
   pixel no longer biases the sum; NaN when the good pixels hold <
   `--min-cov` of P's weight (the core is lost).
4. **Combine.** Traces are divided by the star's halo level (from the
   `roman-psf-grating` run). Both arms of a feature are pooled (2 × n_exp
   traces): median per radius, error 1.25·MAD/√N, NaN with < `--min-traces`.

The λ axis is λ = r / k with the run's measured k for that filter
(`grating_dispersion.csv`; e.g. F129: A 374.4, B 590.4 px/µm).

**Comparison model.** Template F_λ × λ (photon counting) × λ^p_eff
(`--efficiency-power`, default −2) × the WFI system throughput of the filter
and SCA (`roman_ice.throughput`), blurred by the trace σ along r and scaled to
the data in band (least squares). λ^−2 is what a weak periodic *phase*
ripple of height h gives (diffracted fraction ∝ (2πh/λ)²); a pure amplitude
grating would give λ⁰. Ground-based templates have telluric gaps (SpeX:
NaN or noisy at 1.345–1.42 and 1.80–1.95 µm); those ranges are dropped and
interpolated over (`--telluric`). data/model is then fitted as a power law
λ^p per arm and per feature, within 0.015 µm of the band's half-max edges:
p = 0 means the assumed efficiency law plus template describe the data.

## Options

| Option | What it means |
| --- | --- |
| `RUN_DIR` | `roman-psf-grating` output folder (needs `spectra_<F>.npz`) |
| `--filters` | Filters to do (default: every `spectra_*.npz`) |
| `--sca N` | SCA, needed when the run has several |
| `--star-at X,Y`, `--star-tol` | Star nearest this pixel (within 5 px) instead of the most saturated one |
| `--l2-dir`, `--cache DIR`, `--server` | Where the files come from; `.npy` cache for reruns |
| `--width` (4), `--bg-in` (8), `--bg-out` (12), `--bg-smooth` (15) | Strip half width and side-strip background, px |
| `--bg-mode side\|template` (side) | Side-strip median, or a per-radius fit with out-of-band templates of the broad light along the arm |
| `--mask-dark-rows` | Mask dark row-like lines that appear only under the star's light |
| `--min-cov` (0.6), `--min-traces` (8) | Coverage of P's weight per radius; traces needed for the median |
| `--no-fit-trace` | Strip on the nominal arm line |
| `--r-min` (100), `--r-max` | Radius range, px (default outer = k_max × (red edge + 0.25 µm)) |
| `--irtf NAME` | IRTF spectral library file stem (e.g. `K4-III_HD207991`), downloaded to `$ROMAN_GRATING_TEMPLATES` (default `~/.cache/roman-grating-spec`) |
| `--template FILE` | Any template: columns λ (µm), F_λ |
| `--telluric` | λ ranges (µm) dropped from the template (`""` = none) |
| `--efficiency-power` (−2) | Grating efficiency ∝ λ^this |
| `--out-dir` (`RUN_DIR/spec`), `--tag` | Where outputs go; name suffix |

## Outputs

In `RUN_DIR/spec/`, named `grating_spec_<F>_scaNN[_tag]`:

| File | What it means |
| --- | --- |
| `.png` | Per feature: every trace (arm 1 blue, arm 2 orange), median ± error, scaled model; below, data/model with the power-law index per arm |
| `_spectrum.csv` | feature, r_px, lam_um, median, err, n, model, ratio |
| `_fit.json` | Exposures and star positions; per arm the trace offset/slope, template P(d) and σ, p; per feature k, model scale, p ± err, ratio rms |
| `_traces.npz` | `r`, `labels`, one (n_exp, n_r) array per arm (halo units) |

## Results: 1028 EP14 P17 SCA01 F129, 11 UMi (2026-10-22)

24 exposures, star at (2043, 2044), compared with IRTF HD 207991
(K4−III; 11 UMi = HD 136726, K4 III, is not in the IRTF library, and no
observed spectrum of it covers 1.13–1.45 µm: Gaia XP and NGSL stop at
1.05 µm, APOGEE is 1.51–1.70 µm).

- Trace offsets: A1 −0.56, A2 −2.54, B1 −0.01, B2 −0.31 px; σ 1.36–1.56 px.
- Steps, notches and most gaps are gone; the 48 traces of a feature lie on top
  of each other. B still has a few radii lost in every exposure (≈ 1.08 and
  1.345 µm) and fixed spikes (1.09, 1.25, 1.40 µm: hot pixels left unmasked,
  in most traces of one arm).
- With a flat efficiency (λ⁰), data/model ∝ λ^−2.5 (A) and λ^−3.4 to −3.7 (B).
  Other IRTF K3–K5.5 III giants differ from HD 207991 by ≤ λ^−0.5 in this band,
  so the template cannot explain that.
- With λ^−2 (default): A ∝ λ^−0.55 ± 0.05 (flat to ±5 %, a 10–15 % drop at the
  red edge, a bump at 1.24–1.26 µm); B ∝ λ^−1.45 ± 0.07, i.e. B is steeper
  than A. B1 reads ~10 % above B2 at the blue end.

## Things to know

- One star at a time, and it should sit on the same pixels in every
  exposure (or close: the trace fit is shared by all exposures).
- The halo normalisation only sets the scale, not the slope.
- The model scale is free, so only the shape is tested.
- B is ~8× fainter than A, so its background matters more; part of its extra
  slope may come from there. Checking other filters and stars of other
  colours would tell.
