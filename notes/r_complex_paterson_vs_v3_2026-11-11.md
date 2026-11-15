# Complex detector reflectance r(λ): Paterson (CAR-201) vs car-190 v3 — 2026-11-11

> **Naming.** "v3" is not a second model. There is one public ice model, the car-190 film model
> (thin-film interference, complex r per 16 px superpixel). It has been released three times on the
> mount (v1, v2, v3); v3 is the newest release, with the longest d(t) coverage (it still ends before
> EP4 P5). "v3 (car-190)" therefore means "car-190 model, release v3". Paterson/CAR-201 is the other,
> separate model (TMM + star modulation). See notes/ice_public_v2_v3_summary_2026-11-03.md.

**Axes (2026-11-11 update).** All plots now use x = 1/λ (µm⁻¹, increasing to the blue), with a
wavelength (nm) axis on top. Film fringes are periodic in 1/λ (phase 2kd ∝ n d/λ), so ripples are
evenly spaced and the blue end is not squeezed. Filter bands and LED lines are drawn in the same axis.
In 1/λ the disagreement sits at 1/λ ≈ 1.4–2.0 µm⁻¹ (500–700 nm) in |r|; the red side
(< 1.2 µm⁻¹) is nearly flat, apart from the bumps from the CAR-201 modulation.

Grey bars along the bottom of each panel are the filter bandpasses (approximate edges). Vertical dotted lines are the RCS LEDs, LED1…LED6 = 624, 853, 1039, 1270, 1481, 1670 nm (from `roman_telem_ice.RCS_LED_BANDS`; an earlier version of the plots used wrong guessed centres, fixed).

Goal: overplot the complex reflectance of the two ice models to see *where in wavelength*
they differ. Context: [car201_recipe_correction_2026-11-10.md](car201_recipe_correction_2026-11-10.md)
(the bundle is better at F062, v3 at F087–F213).

## Problem: the Paterson bundle does not store r

v3 stores r directly (`modes`, `amplitudes` per 16 px superpixel). The Paterson bundle
(`rges-pit/ice_model/wfi_all_2nm_rank16[_modulated].npz`) stores only the *result* of its
TMM: R(d, λ) = log(P_ice/P_clean) on 251 thicknesses × 1116 wavelengths, per 256 px tile.
Their fitted per-tile TMM states (`posterior_samples.npz`, `relative_response.npz`) live under
`/workspace/rcs_ice_modelling/...` and were not shipped (`reference_results/` has only the star
modulation CSVs).

## Method: invert the bundle with v3's own film formula

v3's film (`ice_response_core.film_response`):

    P(d)/P(0) = S(d)/S(0),   S(d) = (1-ρ²) / (1 + c²ρ² + 2cρ cos(φ + 2kd + ψ))
    r = ρ e^{iφ} (detector seen from the ice), b = c e^{iψ} (vacuum→ice Fresnel), k = 2π n(λ) s_Snell / λ

For every tile and wavelength, fit (ρ, φ) to the bundle's R(d, λ) (d ≤ 400 nm), using v3's
n(λ), b(λ), chromatic Snell and the tile's mean cos θ, plus **one thickness scale s per tile**
(their ice index is a constant 1.25; v3's n(λ) is 1.19–1.24). The result is the Paterson r in v3's convention, so the two
can be compared directly.

```mermaid
flowchart LR
  A[Paterson bundle npz<br/>left(d) @ right(λ)] --> B[R(d,λ) for one tile]
  V[v3 release h5<br/>n(λ), b(λ), cosθ] --> C
  B --> C[per λ: grid 35×72 in ρ,φ<br/>→ least_squares]
  C --> S[scan thickness scale s<br/>0.85–1.15 on every 25th λ]
  S --> R[r_Paterson(λ), fit rms]
  V --> M[v3 r: complex mean over<br/>256 superpixels in the tile]
  R --> P[plots: |r|, arg r, Re/Im plane,<br/>modulation check]
  M --> P
```

Both the modulated (CAR-201, default) and the unmodulated bundle are inverted. Their ratio is
compared with the bundle's stored `modulation_ratio_real/imag` as a sanity check.

## Commands

```bash
cd ~/roman-mast-tools; source ~/env.sh
sbatch slurm/r_complex_compare.sbatch     # job 44107; ~2 min
#   --partition=cpun-2xlg --cpus-per-task=1 --mem=8G --time=01:00:00
#   python notebooks/ice_public/plot_r_complex_compare.py --sca 1 7 16 --tiles 136 0 255 \
#       --out /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/ice_public/r_complex_compare
python -I notebooks/ice_public/plot_r_complex_compare_figs.py \   # now plots vs 1/lambda; PNGs copied to notes/figures/r_complex_2026-11-11/
    /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/ice_public/r_complex_compare   # login node, seconds
```

Tiles: 0 (corner), 136 (centre, their reference tile), 255 (opposite corner) on SCA 1, 7, 16.

## Results

**The inversion is exact enough.** On all 9 tiles, v3's two-beam formula reproduces their full TMM
response to 1.9–2.7 × 10⁻⁴ rms in ln P (≈0.02 %). So the whole Paterson ice response is captured
by one complex r(λ) plus a thickness scale. **s = 1.025–1.03** on every tile. That is a units
difference (1.25 / 1.22 ≈ 1.025), not physics: for the same response, v3's d is about 3 % larger
than Paterson's d.

Money plot (SCA01, tile 136):

![sca01 tile136](figures/r_complex_2026-11-11/sca01_tile136.png)

All 9 tiles (top: |r|, solid = Paterson modulated, dashed = v3; bottom: arg r_P − arg r_v3):

![all tiles](figures/r_complex_2026-11-11/all_tiles.png)

Where they differ:

| range | what differs | filters |
|---|---|---|
| 475–900 nm | v3 has deep, sharp ripples in \|r\| (down to 0.05–0.1 at 570–720 nm on SCA 7, 16) and phase swings of ±1 rad; Paterson's TMM r is smooth | F062, F087 |
| ~1000–1100 nm | both reach the AR minimum (\|r\| ≈ 0.04); they agree to ≲0.1 rad | F106 |
| 1100–1700 nm | Paterson has bumps at ~1150, 1380, 1580 nm (\|r\| +0.02–0.04, phase −0.35 rad at 1380 and 1575 nm), **the same on every SCA**. They come from the CAR-201 star modulation (sin² bumps between LEDs), not from the TMM | F129, F158 |
| > 1700 nm | phase offset −0.1 to −0.5 rad, depends on SCA; Paterson \|r\| rises past 2100 nm (modulation extrapolated outside the filter support) | F184, F213 |

Modulation check (bottom-right panel): the inverted r_mod/r_unmod has the stored ratio's bumps at
the same wavelengths, but larger amplitude, and it departs from the stored ratio above 2000 nm.
This is expected. Their multiplier acts on the *air-side* clean reflection before the ice layer
is added (admittance algebra). The inversion returns the *ice-side* effective r, and the two are
not related by the same factor. So the check is qualitative only.

## Reading

- The red-band disagreement (F129–F213), where v3 scores better, is the CAR-201 star modulation:
  coherent ≈ −0.3 rad phase dips at 1380/1575 nm and a long-wavelength phase tilt. Their TMM
  alone (pink) is closer to v3 there.
- The F062 difference, where the bundle scores better, is v3's blue ripple structure.
  Paterson's physical TMM keeps r smooth below 900 nm.
- This supports the hybrid noted in the 11-10 note: a Paterson-like r below ~900 nm and v3's r above.

## Caveats

- The bundle used here is the **current** one (Amber Student-t fit, replaced 2026-11-10 21:03 UTC), not the Gaussian bundle scored on 11-10: notes/paterson_code_vs_recipe_2026-11-11.md.

- v3 r is a complex mean over 256 superpixels. The 16–84 % band (top-left panel) shows how much
  it varies inside the tile, which is large below 700 nm.
- Normal-incidence two-beam form; their s/p pupil quadrature is absorbed into r, which is fine at
  this fit rms.
- 9 tiles only. A full 18 × 256 map would take ~4 min per SCA on one CPU.

Code: [plot_r_complex_compare.py](../notebooks/ice_public/plot_r_complex_compare.py),
[plot_r_complex_compare_figs.py](../notebooks/ice_public/plot_r_complex_compare_figs.py).
Outputs: `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/ice_public/r_complex_compare/`.
