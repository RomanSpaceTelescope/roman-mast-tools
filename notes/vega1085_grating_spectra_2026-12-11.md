# PID 1085: Vega spectra from the PSF grating streaks (2026-12-11)

**Goal.** PID 1085 puts Vega at the centre of each of the 18 SCAs in turn, in
several filters. Use the grating-streak formalism (`roman-psf-grating`,
`roman-grating-spec`) to extract Vega's spectrum systematically from every
exposure, explain why the band edges move slightly from SCA to SCA, and find
out whether a halo has to be fitted out first.

All figures were remade after the arm-angle fit (§4b), from `parts/` (job 89482); the earlier
extractions are in `parts_v1/` (no tmpl) and `parts_v2/` (nominal angles).

**Money plots:** edge λ vs SCA [figures/vega1085/money_edge_lambda_vs_sca.png](figures/vega1085/money_edge_lambda_vs_sca.png);
absolute contrast [figures/vega1085/money_grating_contrast.png](figures/vega1085/money_grating_contrast.png);
dispersion refit [figures/vega1085/dispersion_refit.png](figures/vega1085/dispersion_refit.png); spectra [figures/vega1085/money_vega_grating_tmpl.png](figures/vega1085/money_vega_grating_tmpl.png);
field distortion [figures/vega1085/money_field_distortion_tmpl.png](figures/vega1085/money_field_distortion_tmpl.png)

## Summary of findings

1. **Spectra extracted from all 108 exposures.** That's F062, F087 and F146, 2 passes × 18 SCAs each; no other filters are on MAST yet.
   72 traces per filter and feature (2 arms × 36 exposures) agree with CALSPEC Vega × λ⁻¹ × T(λ) to about ±10 % in band.
   Vega's lines show up: Hα (F062 B), P9–Pε (F087 A and B), and Pδ/Pγ/Pβ (F146 A and B). (§6)
2. **The edges move from SCA to SCA because of the field distortion.** The grating
   deflects light by a fixed sky angle: θ_A = 40.8″/µm, θ_B = 65.1″/µm. The local pixel scale at
   Vega's position changes by ±1 % (0°, B) to ±3 % (60°, A) between SCAs, and k × scale is
   constant to 0.14–0.16 % SCA to SCA (raw k: 0.65–1.8 %), after the per-exposure arm-angle fit (§4b). B moves less than A because the scale
   varies little along detector +x. Blue edges give θ 1–2 % below red edges in every filter (not understood). (§4)
3. **A halo must be fitted out, but it's the glow along the arm, not the round halo.**
   - The round halo has strong radial petals; subtracting the ring median alone is the worst option.
   - Side-strip interpolation removes the round halo and the petals, but leaves out-of-band pedestals of 0.1–0.4 (up to 1–2 in F146). These come from a broad
     ±8 px glow that runs along each arm inside r ≲ 400 px.
   - The `tmpl` background fits, per radius, the streak + two broad out-of-band profiles + a line. It brings the pedestal to ≈ 0–0.05 and changes the in-band shape by ≤ 3–5 %. **Use `tmpl`.** (§5)
4. **The grating efficiency is not λ⁻² with one index.** Leftover slope (data/model ∝ λ^p):
   - A: −0.71 (F087), −0.23 (F146)
   - B: +0.52 (F062), −0.83 (F087), −0.33 (F146)
   - In F146, both features are flat to ±3 % up to 1.4–1.7 µm, then fall 10–15 % by 1.95 µm.
   - B is steeper than A, as in 1028 F129. (§6)
5. **Limits.** F062 A saturates on Vega itself (r ≈ 190–240 px), so its blue half is lost.
   F146 B is faint: its red edge (2 µm) is found in 12 of 36 exposures. One L2 file (F087 pass 8, WFI16)
   needs asdf ≥ 6; it was read from the raw file blocks. (§1, §3, §7)
7. **Dispersion refit against CALSPEC** (§6b). λ = (r·s − ρ0)/θ, fitted to Vega (edges + lines) with the
   **per-SCA STPSF throughput**. The F087 lines then land within ≈ 0–9 Å of the model. Earlier runs used the
   embedded WFI01 0.01 µm table for every SCA (`$STPSF_PATH` not set in the `srun` shells). Its edges are
   0.004–0.01 µm redder, and that produced the line mismatch and the "0.3 % filter-edge offset" reported first, a
   mistake on our side, now corrected. θ_A = 40.69 (F087), 40.60 (F146) ″/µm; θ_B = 65.02 (F062), 65.07 (F087), 64.83 (F146) ″/µm.
8. **Absolute contrast** (§8): one arm holds C = 7.0e-6 (A) / 1.4e-6 (B) of Vega's in-band light in F087,
   1.25e-5 / 2.3e-6 in F146 and — / 3.8e-6 in F062 (A saturated). That is Δm ≈ 12.3–14.7 below the star.
   Arms of a feature agree to ≤ 10 %; the spread over exposures is ≈ 10 %. Within a filter η ∝ λ^−2.2…−2.7
   (F062 B λ^−1.4), but **η jumps between filters at the same λ** (F087 ×2–3 below F062 and F146).
   So part of the grating efficiency depends on the filter.
9. **Band-edge wavelength per SCA** (§9, [money_edge_lambda_vs_sca.png](figures/vega1085/money_edge_lambda_vs_sca.png)):
   the streaks measure each SCA's filter edges. They reproduce the STPSF per-SCA pattern (a ≈ 35–45 Å
   saw-tooth repeating over SCAs 1–9 and 10–18; 90 Å at 2 µm) to an rms of 3–7 Å (F062/F087, F146 blue).
   That is ≈ 0.05–0.1 % of λ, from single 41 s exposures of Vega. Absolute offsets from STPSF: +1…+7 Å.
10. **Cross-dispersion extraction** (§10): the streak widens toward the red more than STPSF predicts. Data FWHM
    2.1 → 2.9 px in F146 A; STPSF's profile is 10–20 % too narrow outside F087 A. The fixed-P extraction under-reads the
    F146 red end by ≈ 15–20 %. The flat ±12 px shelf is background at the blue end and real light at the red end.
    Depending on the extraction method, slopes change by up to ±0.5 in the power-law index and contrasts by ≈ ±20 %.
11. **Next steps:** a grating-efficiency curve per SCA; computing k per SCA from the WCS in `roman-psf-grating`. (§7)

## 1. The data

`roman-mast --program 1085 --show-files` (2026-12-11): 108 exposures (1944 L2 files) on MAST.

| pass | filter | exposures | Vega on |
|---|---|---|---|
| 5, 6 | F062 | 18 + 18 | WFI N in visit N |
| 7, 8 | F087 | 18 + 18 | same |
| 19, 20 | F146 | 18 + 18 | same |

No other filters are on MAST yet. Vega's saturated core holds 33–55k px
(radius 116–158 px), and it sits at detector (2043, 2043) in every exposure.
Exposure time is 41 s.

One file, `r0108503008001016001_0001_wfi16_f087_cal.asdf`, does not open with
asdf 5.4 in our env: the error is `'TaggedDict' object has no attribute 'name'`,
because it was written by asdf 6.0. I read it from the raw ASDF blocks
(`asdf.open(..., _force_raw_types=True)` + `af._blocks.blocks[source].data`,
script `_scratch/fix_one2.py`). **Lesson:** newer MAST reprocessings may need
an asdf ≥ 6 env.

## 2. The pipeline

```mermaid
flowchart TD
    A[MAST: 108 exposures] -->|fetch.py, SLURM array 12 tasks| B[cache: data+dq of Vega's SCA<br/>visit N → WFI N, check n_sat > 2000]
    B -->|extract.py, SLURM array 18 tasks| C[per exposure: centre from 12 spikes]
    C --> D[per arm A1 60°, A2 240°, B1 0°, B2 180°:<br/>polar strip ±20 px, trace line fitted]
    D --> E[background per radius, 5 models:<br/>side, lin, quad, ring, tmpl]
    E --> F[optimal extraction with this exposure's P&#40;d&#41;<br/>+ saturated-pixel fraction per radius]
    F -->|analyze.py| G[edges: erf step near k0·λ_edge ±7 %<br/>→ k_blue, k_red per exposure]
    B -->|platescale.py| H[local pixel scale at Vega<br/>from the MAST L2 catalog, along 0° and 60°]
    G --> I[k × scale vs SCA]
    H --> I
    G --> J[λ from each exposure's own two edges<br/>normalise, median of 72 traces]
    J --> K[vs CALSPEC Vega × λ⁻¹ × T_SCA&#40;λ&#41;]
```

How this differs from `roman-grating-spec`: that tool assumes one star on the
same pixels in every exposure, with one trace and one k for all. Here the star
is on a different SCA each time, so the trace, the cross-strip template P(d)
and the dispersion k are fitted **per exposure**.

### Commands (all from the repo root, after `source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"`)

```bash
# 1. cache Vega's SCA of every exposure (12-task array, mem-lg, 2 CPU, 12 GB, 3 h; job 88443, ~10 min)
sbatch scripts/vega1085/fetch.sbatch
#    -> /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01085/analysis/vega_grating/cache/  (~14 GB of .npy)
# 2. per-exposure extraction (18-task array, mem-lg, 2 CPU, 12 GB, 2 h; jobs 89235 + 89256 rerun, ~15 s per exposure)
sbatch scripts/vega1085/extract.sbatch          # -> .../vega_grating/parts/<visit>_<filt>.npz
# 3. local pixel scale (srun -p mem-lg -c 2 --mem 8G)
srun -p mem-lg -c 2 --mem 8G -t 30 python scripts/vega1085/platescale.py /mnt/.../vega_grating
# 4. edges, spectra, background comparison, per background model (srun -p mem-lg -c 4 --mem 24G)
srun -p mem-lg -c 4 --mem 24G -t 60 python scripts/vega1085/analyze.py /mnt/.../vega_grating notes/figures/vega1085 --mode tmpl
srun ... analyze.py ... --mode lin
# 5. money plot
python scripts/vega1085/money.py /mnt/.../vega_grating notes/figures/vega1085 tmpl
```

Outputs in `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01085/analysis/vega_grating/`:
`edges_<mode>.csv` (per exposure and arm: r_blue, r_red, k, S/N), `platescale.csv`,
`spectra_<F>_<feat>_<mode>.csv` (λ, median, err, n, model, ratio),
`traces_<F>_<feat>_<mode>.npz` (every trace), `summary_<mode>.json`.
`parts_v1/` is the first extraction, without `tmpl` or the saturation fraction.

## 3. What the streaks look like

[inspect_0108503005001001001_f062.png](figures/vega1085/inspect_0108503005001001001_f062.png),
[inspect_..._f146.png](figures/vega1085/inspect_0108503019001001001_f146.png): Vega, and Vega minus its
ring median. The halo is **not round**: removing the ring median leaves radial petals of ±tens of percent.

Strip views (r along the arm, d across it, side background removed):
[quicklook_f062_sca01.png](figures/vega1085/quicklook_f062_sca01.png),
[quicklook_f062_sca03.png](figures/vega1085/quicklook_f062_sca03.png),
[quicklook_f146_sca01.png](figures/vega1085/quicklook_f146_sca01.png).

- **B (0°/180°)** is a clean box, r = k·λ: F062 r ≈ 290–455 px, F146 r ≈ 555–1190 px.
- **A in F062 saturates.** Vega's A streak is saturated over r ≈ 190–240 px (the
  blue half of the band), and several sub-streaks fan out beside it. F062 A is
  unusable blueward of ≈ 0.62 µm, and probably biased by non-linearity just
  outside the saturated pixels.
- **Inside r ≲ 300–400 px, every arm carries a broad (±8 px) glow.** It is
  centred on the arm, is wider than the streak (σ ≈ 1.4 px), and reaches into
  the 8–12 px side strips. This is the "halo" that needs to be fitted out:
  not Vega's round halo, but light along the arm direction (the
  inner grating component, k ≈ 70–77, seen in 1043, extends here).

## 4. Edges and why they move from SCA to SCA

The `roman_psf_grating.edges` half-level walk fails on Vega:
- F146: Vega falls ×5 across the band, so "half the in-band median" is reached mid-band (k_A = 291 instead of 378).
- F062 B: small dips lock the walk (k = 547 instead of 599).

So `analyze.py` uses `step_edge`. For each edge it takes the steepest drop or
rise of the 5-px-smoothed profile within ±7 % of k0·λ_edge (k0 = 375 / 592),
then fits an erf step (flat outside, sloped line inside, ±30 px). An edge is kept
only if step height / residual noise ≥ 5. λ_edge are the half-max edges of the
WFI throughput: F062 0.49/0.76, F087 0.77/0.98, F146 0.93/2.00 µm.

[edges_vs_sca_tmpl.png](figures/vega1085/edges_vs_sca_tmpl.png),
[k_vs_platescale_tmpl.png](figures/vega1085/k_vs_platescale_tmpl.png):

**The edge motion is the field distortion.** A grating deflects light by a fixed
*sky* angle per µm. In pixels, k = θ / (local pixel scale). The local scale at
Vega's position (from a cubic fit of RA/Dec vs x/y in the MAST L2 catalog of that SCA)
changes from SCA to SCA by ±1.1 % along 0° (B) and ±3 % along 60° (A).

| edge | n exp | sd of k across SCAs | sd of k × scale | θ (″/µm) |
|---|---|---|---|---|
| F087 A red | 31 | 1.93 % | **0.20 %** | 40.81 |
| F087 A blue | 32 | 1.85 % | 0.18 % | 40.23 |
| F146 A red | 18 | 1.36 % | 0.26 % | 40.79 |
| F146 A blue | 30 | 1.83 % | 0.49 % | 40.55 |
| F062 B red | 32 | 0.60 % | **0.15 %** | 65.12 |
| F062 B blue | 32 | 0.95 % | 0.48 % | 64.01 |
| F087 B blue | 32 | 0.72 % | 0.19 % | 64.22 |
| F146 B blue | 18 | 0.64 % | 0.27 % | 64.81 |
| F062 A red | 22 | 2.24 % | 3.07 % | (saturated, not used) |

- The correction cuts the SCA-to-SCA scatter by ×4–10 in every well-measured edge.
- θ_A = 40.8″/µm and θ_B = 65.1″/µm (red edges). For a grating, θ = λ/period, so the
  periods are 5.06 and 3.17 mm on the sky side. This is a physical scale, not a detector one.
- Blue edges read 1–2 % lower θ than red edges, in all three filters. So either the
  edges don't pass exactly through the star (an offset r0 ≈ −5 px), or the
  throughput table's half-max edges (0.01 µm grid) are slightly off. Not resolved.
- **Money plot** ([money_field_distortion_tmpl.png](figures/vega1085/money_field_distortion_tmpl.png),
  `python scripts/vega1085/distortion_money.py OUT notes/figures/vega1085 tmpl`): focal-plane maps
  per feature showing measured k, predicted 1/scale and their ratio for each SCA. Each value is the
  median over filters, passes and edges (F062 A excluded). The right-hand panels show measured vs
  predicted for every exposure and edge. Per-SCA rms: A 1.82 % → 0.17 %, B 0.73 % → 0.20 %. Per exposure
  and edge: A 1.82 % → 0.25 % (110 edges), B 0.61 % → 0.20 % (142). The A pattern is a gradient
  across the focal plane (−2 % at SCA 7 to +4 % at SCAs 12/15/18); the B pattern is weaker and different
  (+1.4–2 % at SCAs 9 and 18). Grey = no reliable edge (A: SCAs 3, 6; B: SCA 17).
- **Update (arm-angle fit, below):** with the fitted angles all 18 SCAs have edges in both features.
  The plot was remade: A 1.79 % → 0.16 % per SCA (130 edges), B 0.65 % → 0.14 % (173 edges).
- The B arm is near detector +x (0°). There the scale changes little between SCAs,
  so B edges move less than A edges (60°), as the data show.

## 4b. Why some SCAs had no edges: the arm angle changes from SCA to SCA

The first version showed grey SCAs (A: 3, 6; B: 17). On SCA 17 the B streak runs
10–14 px off the nominal 0°/180° line at r ≈ 460–590 px. The ±4 px extraction strip missed it;
the 8–12 px side strips took it as background; and the trace fit locked onto the glow
([quicklook_f087_sca17.png](figures/vega1085/quicklook_f087_sca17.png)).

Fix (`extract.py: fit_angle`): per exposure and arm, scan φ₀ ± 3° in 0.05° steps and keep
the angle with the most in-band flux at |d| ≤ 1.5 px, minus the 3–6 px level. Only then is the
trace line fitted. Result: [quicklook_f087_sca17_fitangle.png](figures/vega1085/quicklook_f087_sca17_fitangle.png),
with the streak back on d = 0. The fitted angles are in `arm_angles.csv`.

Median fitted angles per SCA (deg; for A2 and B2, the value minus 180):

| SCA | A1 | B1 | | SCA | A1 | B1 |
|---|---|---|---|---|---|---|
| 1 | 60.57 | −0.20 | | 10 | 60.55 | +0.25 |
| 2 | 61.05 | −0.15 | | 11 | 60.82 | +0.30 |
| 3 | 61.50 | −0.25 | | 12 | 61.15 | +0.35 |
| 4 | 60.72 | −0.52 | | 13 | 60.15 | +0.45 |
| 5 | 60.92 | −0.80 | | 14 | 60.57 | +0.80 |
| 6 | 61.47 | −0.80 | | 15 | 60.77 | +0.85 |
| 7 | 60.30 | −0.83 | | 16 | 59.75 | +0.60 |
| 8 | 61.10 | −0.88 | | 17 | 60.02 | +1.05 |
| 9 | 61.52 | −1.18 | | 18 | 59.68 | +1.22 |

- The B angle runs from −1.2° (SCA 9) to +1.2° (SCA 18). It is mirror-symmetric between the left
  (1–9) and right (10–18) halves of the focal plane, and grows with distance from the centre.
- That pattern looks like the field distortion (local rotation/shear of the pixel axes), on top of
  any SCA mounting rotation. Not yet checked against the WCS Jacobian.
- An offset of 1.2° moves the streak 12 px at r = 600 px, which is more than the strip half-width. That's why the nominal angles failed.

Edge yield after the angle fit (blue / red, out of 36): F087 A 36/36, B 36/34; F062 B 36/36;
F146 A 34/27, B 34/12 (faint at 2 µm); F062 A 13/30 (saturated).

## 5. Does a halo need to be fitted out? Yes: the glow along the arm, not the round halo

Five background models, same data
([background_models.png](figures/vega1085/background_models.png)). Below are the out-of-band
levels (median of the normalised spectrum 0.03–0.10 µm outside the band; 0 = clean):

| | ring (round halo only) | side | lin | quad | **tmpl** |
|---|---|---|---|---|---|
| F062 B, blue side | 0.40 | 0.34 | 0.32 | 0.26 | **≈ 0.05** |
| F087 B, blue side | 0.11 | 0.08 | 0.09 | 0.07 | **≈ 0.01** |
| F146 A, blue side | 0.7–1 | 0.4–0.7 | 0.4–0.7 | 0.3–0.5 | **≈ 0** |
| F146 B, blue side | > 2 | 0.5–1.5 | 0.5–1.5 | 0.5–1 | **≈ 0** |

- `ring` (round halo only) is worst everywhere: the petals stay in.
- Interpolating across the arm (`side`/`lin`/`quad`) removes the round halo and
  the petals, but not the broad glow that runs along the arm.
- `tmpl` fits, per radius, P(d) for the streak, plus two broad profiles taken just
  outside the band (blue and red), plus a line. That takes the glow out.
  In band, the spectra change by ≤ 3–5 % (most at F062 B's blue end, which
  sits nearest the glow). **`tmpl` is the recommended setting.**
- Caveat: the blue template is taken from the glow itself, so a zero pedestal just
  outside the band is partly by construction. The real test is that the in-band
  shape barely changes and that the edges stay sharp, and both hold.

## 6. The spectra

[money_vega_grating_tmpl.png](figures/vega1085/money_vega_grating_tmpl.png) (and
[vega_spectra_tmpl.png](figures/vega1085/vega_spectra_tmpl.png), with the per-trace
scatter for three λ mappings in [mapping_scatter_tmpl.png](figures/vega1085/mapping_scatter_tmpl.png)).

- 72 traces per filter and feature (18 SCAs × 2 passes × 2 arms). λ comes from
  each exposure's own two edges; when only one edge is found, from that edge's k.
  Each trace is normalised to its in-band median. Radii with a saturated strip
  pixel (+3 px) are dropped.
- Model = CALSPEC `alpha_lyr_stis_012` × λ (photon counting) × λ⁻² (phase-grating
  efficiency, as in roman-grating-spec) × that SCA's throughput, blurred by 1.4 px.
- **Vega's lines are seen:** Hα (0.656 µm) in F062 B, the Paschen series P9–Pε in
  F087 (A and B), and Pδ, Pγ, Pβ in F146 A and B.
- Residual slope data/model ∝ λ^p beyond the assumed λ⁻² (`summary_tmpl.json`):

| filter | A: p | B: p |
|---|---|---|
| F062 | (+1.44 ± 0.11, saturated) | +0.52 ± 0.03 |
| F087 | −0.71 ± 0.03 | −0.83 ± 0.05 |
| F146 | −0.23 ± 0.01 | −0.33 ± 0.01 |

  (After the arm-angle fit of §4b. Before it, F146 B read −1.03 ± 0.04: on the SCAs with a
  rotated B arm the strip missed the streak, and the faint red end was the most affected.)

  So data/model stays within ±10 % in band, but p is not one number. That fits
  1028 F129 (11 UMi): A λ^−0.55, B λ^−1.45, and B is steeper than A there too. A
  single power law per feature does not describe the efficiency over
  0.5–2 µm. F146 also shows curvature: data/model rises to 1.1 at 1.2–1.5 µm,
  then falls to 0.8 at 1.9 µm. After the angle fit, F146 A is flat to ±3 % up to 1.7 µm, then falls
  by ≈ 10 % by 1.95 µm. F146 B falls ≈ 15 % from 1.4 to 1.95 µm.


## 6b. Dispersion refit against the CALSPEC lines (2026-12-11, later)

> **Correction (same day).** The tables below the line "first run" used the embedded WFI01 throughput
> table (0.01 µm grid, the same for every SCA), because `$STPSF_PATH` was not set in the `srun` shells
> (`roman_ice.throughput` falls back silently). With the per-SCA STPSF files (`source ~/env.sh`; the
> scripts now print the throughput source), the edges and lines agree, and the **'full' fit is adopted**:
>
> | case | full θ (″/µm), ρ0 | F087 line offsets, data − model measurement (Å) |
> |---|---|---|
> | F062 B | 65.02, +0.03″ | Hα −11 |
> | F087 A | 40.69, 0.00″ | P11/P10/P9/Pε −2/−6/0/+9 |
> | F087 B | 65.07, −0.07″ | +2/−1/−1/+1 |
> | F146 A | 40.60, +0.13″ | (line test unreliable: the model itself reads 15–60 Å off) |
> | F146 B | 64.83, +0.26″ | (same) |
>
> ρ0 ≤ 0.26″ (≈ 2 px) now, and B gives the same θ in F062 and F087 (65.02 vs 65.07). The lines-only fit
> (F062 B θ 63.1, ρ0 1.2″) is driven by Hα alone and is not used. After the refit, data/model ∝ λ^p:
> F087 A −0.40, F087 B −0.52, F062 B +0.80, F146 A −0.25, F146 B −0.35. The "band edges 0.3 % off"
> conclusion below is **withdrawn**: it was the coarse table. The first-run outputs are kept in `coarse_throughput_run/`.
>
> First run (embedded table):

**Why.** In the edge-based λ scale the Vega lines sat off the model (F087 P9–P11 −20…−29 Å). That
scale is pinned to the half-max edges of the WFI throughput table, which is on a 0.01 µm grid.

**How** (`scripts/vega1085/refit_dispersion.py`, `srun -p mem-lg -c 4 --mem 24G -t 60`):

```mermaid
flowchart LR
    A[each trace: tmpl flux vs r] -->|× local pixel scale s_i| B[sky radius ρ = r·s_i]
    B --> C[÷ in-band median, median of 72 traces on a ρ grid]
    C --> D{fit λ = &#40;ρ − ρ0&#41;/θ}
    D -->|full: edges + lines| E[CALSPEC × λ^&#40;1+p&#41; × T, blur σ]
    D -->|lines: both ÷ 0.04 µm running median| F[only the lines]
    D -->|full0: ρ0 = 0| E
```

Free parameters: θ, ρ0, amplitude, p, σ. Coarse grid search in θ (±3 %) and ρ0, then least squares.
Line test: the centre of each line (parabola at the minimum of the continuum-divided spectrum) minus the
CALSPEC vacuum wavelength. The same measurement on the blurred model gives the zero point ('model' row).

| case | edges θ_red | full θ, ρ0 | **lines θ, ρ0** |
|---|---|---|---|
| F062 B | 65.09 | 65.03, −0.13″ | **64.29, +0.45″** |
| F087 A | 40.81 | 40.77, −0.19″ | **40.68, 0.00″** |
| F087 B | 65.12 | 65.34, −0.48″ | **65.85, −0.75″** |
| F146 A | 40.77 | 40.62, +0.06″ | **40.75, −0.19″** |
| F146 B | 65.01 | 64.82, +0.20″ | **65.25, −0.46″** |

Line offsets (Å, observed − CALSPEC; 'model' = the same measurement on the model):

| case | under edges | under full | under lines | model |
|---|---|---|---|---|
| F062 B Hα | −11 | +14 | 0 | +1 |
| F087 A P11/P10/P9/Pε | −29/−27/−20/−18 | +25/+28/+35/+37 | 0/+3/+10/+13 | 0/+2/+5/−1 |
| F087 B P11/P10/P9/Pε | −14/−17/−17/−16 | +31/+28/+27/+27 | +3/−1/−4/−7 | +2/+1/+3/+1 |
| F146 B Pε/Pδ/Pγ/Pβ | 0/−12/−8/+1 | −3/−13/−7/+8 | +34/+20/+21/+23 | +27/+20/+12/+14 |

- (first run) The lines fit was adopted (`dispersion_refit.json`, used by `analyze.py` and `contrast.py` whenever the file exists).
  F062/F087 lines land within ≈ 0–8 Å of the model (F087 A Pε ≈ 14 Å), F146 within ≈ 10–20 Å (the lines are weak and broad there).
- When the band edges drive the fit ('full'), the F087 lines move +25…+37 Å, i.e. 0.3 %. The data's
  band edges are ≈ 0.3 % bluer than the throughput table's (seen as spikes at the edges in the money
  plot's data/model panels). **The line mismatch came from the filter-edge model, not the dispersion.** A filter-edge
  shift (angle of incidence, or the 0.01 µm grid of the table) is the likely cause; not chased further.
- The ρ0 values (≤ 0.75″ ≈ 7 px) are not a centring error (spike centres are good to 0.3 px). They absorb
  the departure from a pure r ∝ λ law, plus the residual coupling with θ. θ differs by 2 % between
  F062 B and F087 B for the same feature: λ is not exactly linear in r over 0.5–1 µm, or the
  F062 B fit is driven by Hα alone. Treat θ, ρ0 as a per-filter calibration.
- Figure: [dispersion_refit.png](figures/vega1085/dispersion_refit.png): data vs the three models, line residuals,
  and the continuum-divided spectra. The money plot [money_vega_grating_tmpl.png](figures/vega1085/money_vega_grating_tmpl.png)
  now uses this scale. After the refit, data/model ∝ λ^p: F087 A −0.49, F087 B −0.67, F062 B +0.61, F146 A −0.24, F146 B −0.35.

## 8. Absolute contrast of the features (photometry on the spectra)

**How** (`scripts/vega1085/contrast.py`, `srun -p mem-lg -c 4 --mem 16G -t 60`):

- L2 pixels are MJy/sr (romancal; `meta.photometry`: conversion_megajanskys 0.602 MJy/sr per DN/s,
  pixel_area 2.785e-13 sr = 0.01185 arcsec²; our WCS fit gives 0.0112–0.0119 arcsec² per SCA, within 5 %).
- Streak flux per µm: prof(r) [MJy/sr summed across the strip, per radial px] × dr/dλ (= θ/s px/µm) × Ω_pix × 10⁶ → Jy/µm.
- Vega in the same calibrated units: a pixel's MJy/sr value is the photon-weighted ⟨f_ν⟩ = ∫ f_ν T/λ dλ / ∫ T/λ dλ
  for any SED, so Vega's flux per µm is v(λ) = f_ν T/λ / ∫ T/λ dλ (CALSPEC, that SCA's throughput).
- η(λ) = streak / v: the fraction of Vega's light at λ that goes into one arm. The throughput cancels: the streak went through the same filter.
- C = ∫ η v dλ / ∫ v dλ over the band: one arm's share of Vega's in-band light. Missing radii (saturated, bad pixels; 4–7 % of the band) are
  filled with the median η shape of that filter and feature × this trace's scale.

```mermaid
flowchart LR
    A[prof MJy/sr per px] -->|× θ/s × Ω_pix| B[streak Jy/µm]
    C[CALSPEC f_ν] -->|× T_SCA/λ ÷ ∫T/λ| D[Vega Jy/µm]
    B --> E[η&#40;λ&#41; = B/D]
    D --> E
    E -->|weighted by D over the band| F[C per arm, Δm = −2.5 log C]
```

| filter | feature A, one arm | feature B, one arm |
|---|---|---|
| F062 | (saturated: blue half lost) | 3.8e-6 ± 0.5 (Δm 13.5) |
| F087 | 7.0e-6 ± 0.6 (Δm 12.9) | 1.4e-6 ± 0.2 (Δm 14.7) |
| F146 | 1.25e-5 ± 0.14 (Δm 12.3) | 2.3e-6 ± 0.8 (Δm 14.1) |

(median over 72 traces; ± = sd over exposures, in units of the value's exponent. A feature = 2 arms = 2 × C. Per arm,
F087: A1 6.94e-6, A2 6.98e-6, B1 1.38e-6, B2 1.33e-6.)

Per-filter power laws of η (fit in band, about the pivot): F087 A η = 6.7e-6 (λ/0.873)^−2.4, F146 A 8.7e-6 (λ/1.435)^−2.2;
F062 B 3.6e-6 (λ/0.630)^−1.4, F087 B 1.3e-6 (λ/0.873)^−2.7, F146 B 1.5e-6 (λ/1.435)^−2.3.

- **Within a filter, η ∝ λ^≈−2.3**, as expected for a weak phase grating ((2πh/λ)²). This also confirms the
  λ⁻² assumed in the spectra model.
- **Between filters, η is not continuous.** At 0.76–0.78 µm, F062 (A ≈ 1.5e-5) is ≈ 2× F087's
  9e-6. At 0.93–0.98 µm, F146 (A ≈ 2e-5) is ≈ 4× F087's 5e-6. The same holds for B. So part of the grating
  efficiency depends on the filter. Either the diffracting structure sits in or near the filter (the same
  periods, θ_A and θ_B, in every filter argue for the pupil or telescope), or the filter changes how much of the
  pupil feeds it (pupil mask, filter-dependent apodisation). This needs the other filters (F106–F213) to settle.
- **The calibration chain is good to the "decent factor" asked for:** PHOTMJSR, the pixel area and
  CALSPEC Vega are each known to ≲ 5 %, and the per-SCA flats/zp were not corrected here (the 1043 studies show ≤ 0.1–0.4 mag
  differences between CRDS contexts). So C should be good to ≈ 10–30 %, and the filter-to-filter jumps (×2–4) are well beyond that.
- **Contrast vs SCA:** smooth across the focal plane. It rises 15–40 % towards SCAs 17/18, in every filter and both features.
  F062 B shows SCA-to-SCA scatter (±15 %) and an alternating B1/B2 asymmetry. F087 A1 and A2 agree to 1–2 % on every SCA.
- Outputs: `contrast.csv` (per exposure and arm: C, Δm, Vega ⟨f_ν⟩, coverage), `contrast_summary.json`.

## 9. Band-edge wavelength as a function of SCA

**How** (`scripts/vega1085/edges_lambda_vs_sca.py`, `source ~/env.sh; srun -p mem-lg -c 2 --mem 8G -t 30 --export=ALL`):

- Data: λ_edge = (r_edge · s_i − ρ0)/θ for each exposure and feature. r_edge is the erf step fit (§4, both arms
  averaged), s_i the local pixel scale along the arm, and θ, ρ0 the 'full' refit of §6b. The dispersion
  is one number per filter and feature, so all SCA-to-SCA structure comes from the edges themselves.
- Model: the same step fit on CALSPEC × λ^(1+p) × T_SCA(λ) (per-SCA STPSF), blurred like the data and
  sampled at the same radii. Spectral slope and blur bias data and model alike. The plain half-max of each
  STPSF curve is shown too (dashed).
- Each feature is shifted by its median offset from the model (in the legend). Edges > 5 MAD (≥ 15 Å) from
  the model are rejected as failed fits (F146 red, at 2 µm, is faint).

| edge | n | offset from STPSF (Å) | rms SCA-to-SCA before → after model (Å) | STPSF peak-to-peak (Å) |
|---|---|---|---|---|
| F062 B blue / red | 36 / 36 | +6 / +7 | 9 → 12 / 12 → **3** | 41 / 35 |
| F087 A blue / red | 36 / 36 | +5 / +4 | 13 → **4** / 18 → 7 | 46 / 44 |
| F087 B blue / red | 36 / 33 | +5 / +1 | 10 → 7 / 15 → **5** | 46 / 44 |
| F146 A blue / red | 32 / 26 | −1 / +67 | 15 → 6 / 39 → 21 | 43 / 93 |
| F146 B blue / red | 29 / 11 | −7 / +43 | 13 → 6 / 37 → 40 | 43 / 93 |

("rms before" = scatter of the raw λ_edge over exposures; "after" = scatter of data − model.)

- **The measured edges follow STPSF's per-SCA filter pattern.** It's a saw-tooth that repeats over SCAs 1–9 and 10–18
  (high at 1, 10; low at 7–9, 16–18), ≈ 40 Å peak to peak at 0.5–1 µm and 90 Å at 2 µm, i.e. ≈ 0.5 % of λ in every filter.
  In other words, the edge positions scale with λ, as a filter-incidence-angle shift would.
  After the model, the rms left is 3–7 Å (0.05–0.1 %) for the well-measured edges.
- Absolute offsets from STPSF are small: +1…+7 Å at 0.48–0.98 µm, −1…−7 Å at 0.93 µm. They are partly set by θ, which was fitted
  to the same edges. So the absolute edge is only as good as the dispersion fit, but the SCA-to-SCA *change* is not.
- Exceptions: F062 blue (SCAs 6, 9, 16, 18: data 10–20 Å above the model; that edge sits on Vega's
  strong, broad Hβ line (0.486 µm), which pulls the step fit), F087 blue SCA 18 B, and F146 red (faint).
- This is a direct, independent test of the per-SCA STPSF bandpasses from 41 s exposures of Vega.

**On the focal plane** ([money_edge_lambda_fpa.png](figures/vega1085/money_edge_lambda_fpa.png),
`python scripts/vega1085/edges_lambda_fpa.py OUT notes/figures/vega1085`). There is one row per band edge, with three
maps: measured Δλ per SCA (A and B combined, each feature's offset from the model removed), STPSF, and the difference.
- The shift is **radial**: edges are reddest on the central SCAs (1, 2, 10, 11: +12…+21 Å) and bluest on the
  outer columns (7–9, 16–18: −15…−33 Å at 0.5–1 µm, −55…−89 Å at 2 µm). That is what an interference filter
  does when the chief-ray angle grows with field angle (the edge blueshifts as cos θ).
- Measured − STPSF rms (per SCA, median of up to 4 values): F062 red 2.9, F087 blue 4.8, F087 red 4.4, F146 blue 3.6 Å;
  F062 blue 12 Å (SCAs 6, 9, 16, 18 off by +11…+28 Å: Hβ at the edge) and F146 red 23 Å (faint at 2 µm, SCA 12 missing).
- No residual pattern above ≈ 5 Å in the good edges; the largest single residuals (F087 blue SCA 7 +12, F087 red SCA 14 +12 Å)
  are at the 2–3σ level of the per-SCA scatter.

## 10. Cross-dispersion extraction: does the trace width matter? (matched filters vs STPSF)

**Question.** The extraction (§2) uses one fixed cross-streak profile P(d) per exposure and arm (the in-band
median, |d| ≤ 4 px) at every wavelength. If the streak widens toward the red, a fixed P misses light there.

**Step 1: measure it** (`scripts/vega1085/trace_width.py`, [trace_width_vs_lambda.png](figures/vega1085/trace_width_vs_lambda.png)).
Compared with a ±8 px box sum, the fixed-P amplitude drifts across the band: F087 A −1 %, F087 B −4 %, F062 B −9 %,
F146 B −13 %, F146 A −25 % from the blue to the red end. Geometry on one exposure:
[extraction_geometry_0108503019001001001_f146_A1.png](figures/vega1085/extraction_geometry_0108503019001001001_f146_A1.png)
(`scripts/vega1085/geometry_plot.py OUT FIGDIR KEY ARM`). At 1.95 µm the profile keeps the same core but has wings out to
±8–10 px, which also reach the 8–12 px side bands used by the simple background.

**Step 2: compare five extractions**, all on the saved raw strips (no re-read):

| method | cross-streak shape | background |
|---|---|---|
| old | fixed in-band P, \|d\| ≤ 4 | tmpl |
| box | none: Σ \|d\| ≤ 10 (÷ data fraction within 10 of 12 px) | line through 14–20 px |
| mf_data | measured P(λ), 0.02 µm bins (F146 0.04), median of 72 traces, 3-bin running median | a + b·d fitted with a·P over ±20 px |
| mf_scale | one mid-band data P stretched ∝ λ | same |
| mf_stpsf | STPSF monochromatic PSF projected across the arm, pixel + bilinear blur, mean of WFI01/09/17 | same |

STPSF: `scripts/vega1085/stpsf_lsf.py`, `sbatch scripts/vega1085/stpsf_lsf.sbatch` (array 0–8 = F062/F087/F146 × WFI01/09/17,
mem-lg, 4 CPU, 16 GB; job 89804, a few minutes per task), stpsf 2.3.1, oversample 4, 64 px field, OVERDIST.
Comparison: `source ~/env.sh; srun -p mem-lg -c 4 --mem 32G -t 120 --export=ALL python scripts/vega1085/matched_extract.py OUT notes/figures/vega1085`
→ `OUT/matched/` (per-method traces, η, C; summary.json), figures
[matched_profiles.png](figures/vega1085/matched_profiles.png), [matched_methods.png](figures/vega1085/matched_methods.png),
[matched_spectra.png](figures/vega1085/matched_spectra.png), [money_matched_eta.png](figures/vega1085/money_matched_eta.png).

```mermaid
flowchart LR
    V[raw strips ±20 px] --> P1[data P&#40;λ&#41;: median per λ bin]
    S[STPSF mono PSFs] --> P2[projected across the arm<br/>⊛ pixel ⊛ bilinear]
    P1 --> M[a·P + b0 + b1·d per radius]
    P2 --> M
    V --> B[box ±10 px, bg 14–20]
    M --> O[flux in ±12 px ÷ STPSF frac12 → total]
    B --> O
    O --> R[spectra, η&#40;λ&#41;, contrast per method]
```

**What the profiles show** (matched_profiles.png):
- The **core** is close to STPSF in F087 A (FWHM 1.9–2.0 px vs 2.1). Elsewhere the data's core is wider than STPSF's and
  widens faster toward the red. F146 A: FWHM 2.1 → 2.9 px (data) vs 2.05 → 2.4 px (STPSF). F087 B: 2.25–2.7 vs 2.1.
- The data also have a **flat shelf** at ≈ 1 % of the peak out to ±12 px; STPSF's wings are ≈ 10× lower.
  STPSF puts 96–99 % of the light within ±12 px (frac12); that changes by ≤ 0.2 % between WFI01/09/17.
- **Shelf test** (mean light at 6–12 px, as a fraction of the in-band core; background = line through 14–20 px):
  F087 A 2.6 % just blue of the band vs 4.7 % in band and −0.7 % just red of it. F146 A 4.0 % / 4.8 % (blue end), 7 % of the
  local core at the red end vs 0.1 % beyond it. F062 B 17 % blue of the band (the glow). **So at the blue end the shelf is
  mostly background (the glow along the arm near the star). At the red end it is mostly real streak light.**

**Results** (summary.json):

| | p (data/model ∝ λ^p): old / box / mf_data / mf_scale / mf_stpsf | total contrast per arm: old / box / mf_data / mf_scale / mf_stpsf |
|---|---|---|
| F062 B | +0.80 / +0.85 / +0.79 / +1.30 / +0.80 | 3.8 / 8.5 / 4.9 / 4.7 / 3.7 e-6 |
| F087 A | −0.39 / −0.63 / −0.75 / +0.18 / −0.26 | 6.9 / 8.5 / 8.5 / 8.6 / 7.6 e-6 |
| F087 B | −0.54 / +0.34 / +0.42 / +0.05 / −0.40 | 1.33 / 1.68 / 1.65 / 1.67 / 1.31 e-6 |
| F146 A | −0.25 / +0.42 / +0.30 / +0.48 / +0.06 | 12.2 / — / 13.1 / 10.6 / 12.8 e-6 |
| F146 B | −0.35 / −0.18 / −0.03 / +0.21 / −0.11 | 2.2 / 5.3 / 2.9 / 2.7 / 2.0 e-6 |

(old = light inside its own P, no aperture correction; the others are aperture-corrected to the total with STPSF frac12.
F062 A: saturated, no contrast. Point-to-point noise of the normalised spectra: matched filters ≈ old, box 1.5–2.5× noisier.)

- **Wavelength trend** (matched_methods.png, each ÷ box): in F146 A the old fixed P and the STPSF filter fall 15–20 % below
  the box at the red end; the data-P filter follows the box to ≈ ±5 %. In F087 the methods differ by ≤ 5–10 %, mostly at the band ends.
- **The box is not a good reference** where the background is structured: F062 B and F146 B box contrasts are 2× the others
  (the line through 14–20 px misses the glow).
- **The STPSF profile is too narrow** for the data (core FWHM 10–20 % too small in B and in F146), so the STPSF matched filter
  under-reads, more toward the red. STPSF is a good *shape* proxy only for F087 A.
- **The data-P filter counts the shelf**, which is partly background at the blue end. That inflates the blue end a little and
  makes the in-band slope look shallower than it is.
- **Bottom line:** the extraction choice moves the in-band slope by up to ±0.5 in the power-law index and the contrast by
  about ±20 % (F087 A 6.9–8.6e-6, F087 B 1.3–1.7e-6, F146 A 1.06–1.31e-5, F146 B 2.0–2.9e-6 per arm). That is the
  systematic error of §6 and §8. The old fixed P under-reads the red end of F146 by ≈ 15–20 %.
- **Better estimator (not done yet):** matched filter with the data's core (|d| ≤ 5) + a background model that includes
  the glow (the tmpl out-of-band glow templates) instead of a line. The shelf would then be split into glow (removed) and
  wings (kept), with STPSF giving only the far-wing aperture correction.

## 11. The fixes from §10 and §7, rerun (2026-12-11, later)

**What was implemented** (`scripts/vega1085/matched_extract.py`, new method `mf_glow` + weighting):
1. **§10 "better estimator"**: a matched filter with the data's **core only** (P_λ for |d| ≤ 5, renormalised) and a
   background a + b·d + c1·B1(d) + c2·B2(d). B1 and B2 are **this trace's own glow templates**: the median strip at
   λ = blue edge −0.13…−0.02 µm and red edge +0.03…+0.18 µm (the same windows as `tmpl`), minus a line through |d| ≥ 16 px.
   In a second pass the glow and the line are subtracted from every strip, the profile is rebuilt from the cleaned strips
   (P_clean), and light within ±12 px = core amplitude ÷ f5(λ), where f5 = the fraction of P_clean within ±5 px.
   STPSF still gives only the far-wing correction (÷ frac12).
2. **§7 per-trace weight**: the spectra (and p) now use a weighted median over the 72 traces, with
   weight = 1/σ², σ = the point-to-point noise of each normalised trace. The plain median is kept as `p_unweighted`.

```mermaid
flowchart LR
    V[raw strip ±20 px, one trace] --> G[glow templates B1, B2<br/>out-of-band windows of the same trace]
    V --> F[per radius: a·P_core + c1·B1 + c2·B2 + b0 + b1·d]
    G --> F
    F --> C[cleaned strip = v − glow − line]
    C --> P[P_clean&#40;λ&#41;, median of 72 traces → f5&#40;λ&#41;]
    F --> A[core amplitude a]
    A --> O[a ÷ f5 = light within ±12 px ÷ STPSF frac12 = total]
    P --> O
    O --> W[weighted median over traces → spectra, p, contrast]
```

**Command** (same as §10, rerun; previous outputs kept in `OUT/matched_v1_before_glow/` and `notes/figures/vega1085/matched_v1/`):
`source ~/env.sh; srun -p mem-lg -c 4 --mem 32G -t 120 --export=ALL python scripts/vega1085/matched_extract.py /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01085/analysis/vega_grating notes/figures/vega1085`
(a few minutes). The figures [matched_methods.png](figures/vega1085/matched_methods.png),
[matched_profiles.png](figures/vega1085/matched_profiles.png) (purple = profile with the glow removed),
[matched_spectra.png](figures/vega1085/matched_spectra.png) and [money_matched_eta.png](figures/vega1085/money_matched_eta.png) now include `mf_glow`.

**Results** (summary.json; p is weighted, the unweighted p differs by ≤ 0.1 except F062 A):

| | p: old / mf_data / mf_stpsf / **mf_glow** | contrast per arm: old / mf_data / mf_stpsf / **mf_glow** | f5 range |
|---|---|---|---|
| F062 B | +0.74 / +0.78 / +0.78 / **+0.79** | 3.8 / 4.9 / 3.7 / **4.7** e-6 | 0.82–0.95 |
| F087 A | −0.38 / −0.75 / −0.25 / **−0.60** | 6.9 / 8.5 / 7.6 / **8.1** e-6 | 0.91–0.98 |
| F087 B | −0.53 / +0.41 / −0.42 / **+0.12** | 1.33 / 1.65 / 1.31 / **1.59** e-6 | 0.87–0.97 |
| F146 A | −0.24 / +0.30 / +0.05 / **+0.24** | 12.2 / 13.1 / 12.8 / **12.8** e-6 | 0.92–1.05 |
| F146 B | −0.33 / −0.03 / −0.11 / **−0.16** | 2.2 / 2.9 / 2.0 / **2.6** e-6 | 0.88–0.98 |

- **As expected, mf_glow sits between mf_data (counts the whole shelf) and mf_stpsf (too narrow).** Removing the glow takes
  3–10 % off the mf_data contrast: F087 A −5 %, F087 B −4 %, F146 A −2 %, F146 B −8 %, F062 B −4 %.
- In the methods figure the blue-end excess of mf_data (F087 A +5 % at 0.76 µm) and its red-end rise in F087 B shrink by about half
  with mf_glow. In F146 A, mf_glow follows the box/mf_data to ≈ ±5 % at the red end, so the 15–20 % red under-read of
  `old` is still fixed.
- Noise: same as the other matched filters (F087 A 0.021 per point, F146 B 0.070). The weighting barely moves p (≤ 0.1),
  so the few low-S/N traces from §7 did not bias the plain median much.
- **Caveat:** at the red end of F146 A the cleaned profile goes slightly negative at |d| ≈ 11–12 px (f5 up to 1.05). The red glow
  template there is partly real streak wing, so the glow fit over-subtracts by a few %. F146 A contrast is uncertain by about ±3 %.
- **Updated systematic error** (spread of mf_glow, mf_data and mf_stpsf; box and old dropped): contrast ±10 % (was ±20 %),
  p ±0.3–0.4 (was ±0.5). **mf_glow is the recommended estimator** for §6/§8 from now on.

### 11b. Money plots re-made with `mf_glow`

`source ~/env.sh; srun -p mem-lg -c 2 --mem 8G -t 20 --export=ALL python scripts/vega1085/money_glow.py /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01085/analysis/vega_grating notes/figures/vega1085`
(reads `OUT/matched/matched_*.npz`, takes under a minute; the old versions are kept in `figures/vega1085/matched_v1/` and `money_vega_grating_tmpl.png`).

- [money_vega_grating_mfglow.png](figures/vega1085/money_vega_grating_mfglow.png): 72 traces coloured by SCA, weighted median vs CALSPEC.
  The grey band in data/model = spread of the data-P, STPSF and mf_glow extractions. It is narrow in band (≤ 3 %) and opens only at the band ends.
  F062 A's ratio panel is empty: the streak is saturated, so its in-band normalisation is meaningless.
- [money_matched_eta.png](figures/vega1085/money_matched_eta.png): η(λ) per arm, mf_glow bold, shaded = extraction systematic,
  old fixed-P extraction dotted (it falls 15–30 % low at the red ends of F146 and of B).
- [money_grating_contrast_mfglow.png](figures/vega1085/money_grating_contrast_mfglow.png) (new): in-band contrast per SCA. Medians:
  F062 B 4.7e-6, F087 A 8.1e-6, F087 B 1.6e-6, F146 A 1.28e-5, F146 B 2.6e-6 per arm.
  **The SCA-to-SCA pattern is larger than the extraction systematic in feature A:** SCA 1 is −40 % (F087) / −45 % (F146), and SCA 17 is +50 % / +65 %.
  Both filters show the same pattern, so it is the grating efficiency changing with field position (the §7 follow-up), not noise.
  Feature B is flatter (±15 %), apart from SCAs 17/18 in F146 and F062.

### 11c. Is the efficiency ∝ λ⁻²? Power-law fit per arm

`source ~/env.sh; srun -p mem-lg -c 2 --mem 8G -t 20 --export=ALL python scripts/vega1085/eta_powerlaw.py OUT notes/figures/vega1085`
→ [money_eta_powerlaw.png](figures/vega1085/money_eta_powerlaw.png), `OUT/matched/eta_powerlaw.json`.
η = mf_glow efficiency per arm (36 traces each), in band ±0.02 µm from the edges, fit log η = q log λ + const.

| arm | q, F062 / F087 / F146 alone | one power law, all filters | **common q + one scale per filter** | scale vs F146: F062 / F087 |
|---|---|---|---|---|
| A1 | — / −2.58 / −1.80 | −0.87 (rms 0.126 dex) | **−1.81** (rms 0.042) | — / 0.35 |
| A2 | — / −2.60 / −1.70 | −0.79 (0.126) | **−1.71** (0.044) | — / 0.35 |
| B1 | −1.23 / −1.94 / −2.10 | −1.07 (0.140) | **−2.06** (0.043) | 0.41 / 0.28 |
| B2 | −1.24 / −1.93 / −2.15 | −1.08 (0.139) | **−2.09** (0.034) | 0.40 / 0.28 |

- **Yes, close to λ⁻², but only after the filters get their own scale factor.** Feature B is −2.06/−2.09. Feature A is −1.7/−1.8
  (driven by F146; F087 alone is −2.6). One power law through all filters gives a shallow q ≈ −0.8…−1.1 and 3× worse rms,
  because **F087 sits 0.28–0.35× and F062 0.40× below F146** at the same λ (visible as the steps between filters in the plot).
- So the streak efficiency is not one smooth function of λ: it changes by a factor 2.5–3.5 between filter elements.
  The grating-like structure (or its illumination) depends on the filter in the beam, and within one filter it falls ≈ λ⁻².
  An error in the η normalisation (T_SCA) could not do this: it would also bend the in-band shape.
- Also re-made: [money_grating_contrast_mfglow.png](figures/vega1085/money_grating_contrast_mfglow.png) now has the same 6-panel layout as
  `money_grating_contrast.png` (`scripts/vega1085/money_contrast_glow.py OUT FIGDIR`). `contrast.py` (tmpl) and
  `money_glow.py` now set the y-range from the data (5–95 % of the traces / the panel's own maximum), so the F146 and F062 spectra are no longer clipped.

## 7. Things to know / follow-ups

- F062 A is saturated. Getting the blue half back would need the
  ramp (L1) for the saturated pixels, or a shorter exposure.
- F146 B is faint (Vega's flux is low at 1.6–2 µm, and the efficiency falls). Single traces
  are noisy, and its red edge is found in 12/36 exposures (after the angle fit). The blue edge is enough for k.
- The trace scatter for F146 in `summary_*.json` is large because a few traces
  have tiny in-band medians. Done in §11: weighted median (1/σ²) in `matched_extract.py`; it moves p by ≤ 0.1.
- §10 core + glow-template estimator: done in §11 (`mf_glow`). Contrast systematic now ±10 %.
- A per-SCA efficiency curve, ratio(λ) per SCA from `traces_*.npz`, is the next step:
  does the grating efficiency depend on field position?
- Fold θ_A, θ_B and the per-SCA scale into `roman-psf-grating` (k per SCA from the WCS
  instead of one k per filter). That should sharpen every stacked grating profile.
- Scripts: `scripts/vega1085/{fetch,extract,platescale,analyze,money,inspect_one,quicklook}.py`.
