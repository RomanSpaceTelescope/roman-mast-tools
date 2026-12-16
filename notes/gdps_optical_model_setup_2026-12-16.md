# GDPS optical model as the grism trace layer (2026-12-16)

**What it is.** The SSC GDPS optical model gives, for a source at (RA, Dec) in an exposure pointed at WFI_CEN, where each spectral order (0, 1, 2) lands on the detector and at which wavelength. `roman-gdps` wraps it so grism traces can be the base layer for extraction.

## Flow

```mermaid
flowchart LR
  L2[L2 grism *_cal.asdf<br/>ra_v1, dec_v1, pa_v3, VA scale] --> P[wfi_cen_pointing]
  C[Gaia catalog<br/>ra, dec, G] --> F[calculate_fpa_pos<br/>sky -> focal plane]
  P --> F
  F --> M[RomanOpticalModel.get_beam_trace<br/>per order]
  M --> T[trace table<br/>id, order, sca, wavelength, x, y]
  T --> O[overlay on L2]
  T --> V[trace_xprofile.py<br/>stack data across trace]
```

## Commands

```bash
# clone OUTSIDE the repo, install editable (needs Python >= 3.12), run its own test
git clone https://github.com/RomanSpaceTelescope/GDPS_optical_model/ /home/mrizzo/GDPS_optical_model
pip install -e /home/mrizzo/GDPS_optical_model --no-deps
cd /home/mrizzo/GDPS_optical_model && PYTHONPATH=$PWD python -m pytest roman_gdps_optical_model/tests -v   # 1 passed, 10.6 s
# our wrapper (new py-module roman_gdps + console script roman-gdps), then pip install -e . in the repo
cd /home/mrizzo/roman-mast-tools && pip install -e . --no-deps && python -m pytest tests/test_roman_gdps.py   # 1 passed
# L2 of 1088 (grism exp 0108801001001011001_0001, SCA 2,5,10,16), login node, 3-5 s each
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
roman-asdf <root>/01088/exposures/0108801001001011001_0001_grism --scas 2,5,10,16
# traces + check (login node, ~15 s each; no SLURM needed at this size)
roman-gdps trace --l2 <L2> --catalog <exp>_sca02_gaia_dr3.ecsv --mag-col phot_g_mean_mag --max-mag 17 --n 150 --orders 0,1,2 --n-wl 40 --out ... --plot ...
python scripts/gdps/trace_xprofile.py <L2> <gaia.ecsv> out.png [max_mag] [order]
```

## Does it work? The check

`scripts/gdps/trace_xprofile.py` samples the L2 across each predicted order-1 trace (x offset −60…+60 px), subtracts the median, and averages over stars. If the model is right, the profile peaks at 0.

Money plot: `figures/gdps/xprofile_1088_sca02.png`.

| program / SCA | traces | peak dx | SNR |
|---|---|---|---|
| 1088 SCA 2 | 24 | **+10 px** | 562 |
| 1088 SCA 10 | 26 | +10 | 955 |
| 1088 SCA 16 | 29 | +10 | 179 |
| 1088 SCA 5 | 28 | +26 | 29 (weak) |
| 1047 SCA 2 (crowded LMC) | 861 | +46 | 8 (inconclusive) |

- The traces are real: the data is a sharp line along each prediction (FWHM ≈ 4 px), and the model orientation as returned is right (flipping x/y/both drops the SNR from 562 to ≤ 20).
- But every star on SCA 2 sits at the same +10 px in x (per-star: 9–13, independent of chip position), so it is not a roll error. Order 2 peaks at −14 px and is weak and contaminated.
- **Open:** is the constant +10 px a pointing zero point, or the model's order-1 x origin? Using the file's own `target_ra/dec/pa_aperture` instead of the V1-derived pointing gives the identical profile on 1088, so it is not that choice. Next: other exposures/dithers (same offset?), the direct-image ↔ grism reference offset, and ask the model authors (V. Mehta, G. Walth).
- Before extracting spectra, apply or understand this offset. `roman-gdps` does not hide it.

## Notes

- The in-file `pa_aperture` is not WFI_CEN's +Y_idl PA (60° apart: V3IdlYAngle = −60.14°); the `--l2` check line is informational.
- `trace_sources` flags `on_chip`; off-chip sources are kept because their traces can enter the chip. Order 2 can return NaN points.
- Only a grism config ships (`roman_wfi_grism_optmodel_20261214.yaml`); the prism config is absent and untested.

## Update: the offset is a per-exposure pointing error (Opus 5.5 agent, same day)

Scripts: `scripts/gdps/offset_2d.py` (stacks 81×81 px stamps around the predicted reference point of order 0 and order 1; ~15 s per SCA, login node), `scripts/gdps/offset_summary_plot.py` (numbers typed in by hand). Extra L2 fetched with `roman-asdf <exposure dir> --scas 2,10` for exposures 0005, 0020, 0040.

```mermaid
flowchart LR
  A[order-0 stack<br/>compact: true 2-D offset] --> C{same shift<br/>in order 1?}
  B[order-1 x-profile stack] --> C
  C -- yes --> D[source position shifted,<br/>not the order-1 origin]
  D --> E{same on other<br/>dithers?}
  E -- no, 0020 ~0 --> F[pointing error per exposure]
```

| exposure | order 0 (dx, dy) px | order 1 dx px | note |
|---|---|---|---|
| 0001 (SCA 2/10/16) | (+13,−3) (+12,−3) (+11,−1) | +10, +9, +9 | |
| 0005 | (+13,−2) (+12,−2) | +10, +9 | same V1 pointing as 0001 (1e-4 deg) |
| 0020 | (+1,+9) (+1,+10) | −1, −1 | pointing moved ~0.36 deg; x gone, ~+10 px in y |
| 0040 | (−3,−37) SCA 2 | +3, +4 | weak, unreliable |

Money plot: `figures/gdps/offset_vs_exposure_1088.png` (stamps: `offset2d_1088_sca{02,10,16}.png`).

- Order 0 and order 1 shift together, so the **source position** is off (≈ 1.1″), not the order-1 origin, dispersion or a rotation. The file's own WCS (same pointing keywords) shows the same x offset.
- It repeats for the same pointing (0001 = 0005) and changes between dithers (0020 ≈ 0), so it is not a fixed model constant. 0/1-based pixels and the 4088/4096 frame are ≤ 1-4 px and cannot change between dithers.
- Recommendation: no fixed shift in `roman-gdps`. Measure a per-exposure (dx, dy) from the order-0 or order-1 stack and apply it to all SCAs.
- Open: 4 exposures, SCAs 2/10/16 only; exposure 0040 and SCA 5 (+26) unexplained; pure shift vs small roll not separated (fit all 18 SCAs of one exposure); model authors not asked.

## Update 2: a direct image exists, and it weakens "pointing error"

1088 has F106 direct images (visits 001-010, 14:07-15:15 UT) at the same nominal pointing as the grism visit 011 (15:21 UT): V1 differs by **0.016″**, PA_V3 identical (from each exposure's `*_metadata.csv`).

```bash
python -I scripts/gdps/direct_vs_gaia.py <root>/01088/exposures/0108801001001005001_0001_f106 10 21   # login node, seconds
```

- `scripts/gdps/direct_vs_gaia.py`: roman-phot detections of the F106 exposure vs Gaia (proper motion applied), median over 18 SCAs: **dRA −0.01″, dDec 0.00″** (≈ 0.1 px, ~50 stars per SCA). So the image WCS built from these V1 keywords is right to ~0.01″.
- The grism exposure has the same V1 keywords to 0.016″, so a ~1.1″ pointing error in the grism visit is **disfavoured** (only a visit-to-visit change not visible in the keywords could still do it). The agent's "pointing error" conclusion (moderate-high) should be treated as unproven.
- Second finding, not understood: for Gaia stars on SCA 2, the model's `ref_pos_sca` (the input source position) minus the F106 measured pixel position is dx ≈ +3 px but **dy = −35 … −143 px, growing linearly with y** (SCA 10 similar). The traces still land within ~10 px of the data, so either I am misreading what `ref_pos_sca` means for a grism (the grism may shift the field in the dispersion direction), or the model's sky→SCA y mapping has a large, smooth error. The model demo notebook uses `ref_pos_sca` as the "input source position" the same way.
- Not done: direct comparison of the grism order-0 blobs to the F106 star positions (order-0 offset from the direct position per star, which does not need the model at all).

## Update 3: solved. The grism visit was not guided

```mermaid
flowchart LR
  A[F106 L2: guide_mode WIM,<br/>tweakreg shift 0.01-0.02 arcsec] --> C[keywords good when guided]
  B[grism L2 0001/0005/0020/0040:<br/>guide_mode NONE, guide star PGS0200001,<br/>tweakreg SKIPPED] --> D[keywords = unguided attitude estimate]
  D --> E[~1 arcsec error, new each dither<br/>= the +10 px]
```

- Read with `python -I /tmp/gdps_meta.py <L2>` (meta.guide_star, meta.cal_step.tweakreg, meta.wcs_fit_results). The F106 L2 (005_0001, fetched with `roman-asdf ... --scas 2`) was guided, and tweakreg moved it by only (0.010″, 0.024″). That is why Update 2 found its keywords good. Every grism L2 we checked has `guide_mode: NONE` and tweakreg SKIPPED. Nothing corrects their pointing, so an error of about 1″ that changes with each dither is expected. This matches the agent's finding (0001 = 0005, same attitude; 0020 different).
- Update 2's `ref_pos_sca` puzzle is not a model error. `convert_fpa_to_sca` uses an ideal layout (flat 0.11″/px, 100 px/mm SCA grid, no optical distortion). The real distortion is absorbed into the order maps `X_ij`/`Y_ij`. So `ref_pos_sca` is a model-internal coordinate, not the direct-image pixel, and its y difference growing linearly is the scale mismatch.
- **Fix in `roman-gdps trace`:** new `--shift DX,DY` (detector px, added to x_sca/ref_x and y_sca/ref_y). The tool now also warns when the L2 says `guide_mode NONE`. Test on 0001 SCA 2 (login node, seconds):
  `roman-gdps trace --l2 <L2> --catalog <sca02 gaia> --mag-col phot_g_mean_mag --max-mag 17 --n 150 --orders 1 --n-wl 40 --shift 12.5,-2.5`
  Order-1 cross-profile peak: dx +10 → −3 px, peak/edge 47 → 380. The leftover −3 px comes from taking the shift from the order-0 stack. For order-1 work, measure the shift on order 1 (≈ +10, −3).
- Recipe: for each unguided exposure, measure (dx, dy) with `scripts/gdps/offset_2d.py` on 1–2 bright SCAs, then pass `--shift`. The shift is the same within ±1–2 px on SCAs 2/10/16.

## Update 4: first order-1 extractions, program 1091 (HLWAS-Deep grism, COSMOS)

```mermaid
flowchart LR
  A[roman-asdf 1091 grism<br/>pass 1 exp 0001, SCAs 2/10/16] --> B[gaia_for_l2.py<br/>Gaia G&lt;19, 0.25 deg cone]
  B --> C[offset_2d.py<br/>order-0 stack: shift]
  C --> D[extract_order1.py<br/>model trace + shift, boxcar, sky side bands]
  D --> E[spec1091_sca*_hw6.png]
```

Commands (login node, each step seconds to ~1 min; small enough that SLURM isn't needed):
```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo
roman-asdf --program 1091 --visit-id 0109101001001001001 --exposures 1 --scas 2,10,16 --output-root $R   # grism, 190 s
roman-asdf --program 1091 --visit-id 0109101008001001001 --exposures 1 --scas 2,10,16 --output-root $R   # F158 (other pointing, not used yet)
python -I scripts/gdps/gaia_for_l2.py _scratch/gdps/1091 19 $R/01091/l2/*0001_wfi*_grism_cal.asdf
python -I scripts/gdps/offset_2d.py <L2> "_scratch/gdps/1091/*wfiNN*ecsv" notes/figures/gdps/offset2d_1091_scaNN.png 17.5
python -I scripts/gdps/extract_order1.py <L2> <gaia ecsv> 2,14 notes/figures/gdps/spec1091_scaNN_hw6 17 6
```

- Guiding: this grism visit is `guide_mode WSM` (1088's was NONE), tweakreg SKIPPED. The F158 visit is WIM.
- Order-0 shift (dx, dy): SCA 2 (+2,+16), SCA 10 (+2,+12), SCA 16 (+1,+14). So one shift of **(+2, +14) px ≈ 1.5″** fits the exposure. Order-1 x agrees (0 to +1). Order-1 y is undetermined because the spectrum runs along y.
- Spectra: 17 / 9 / 18 Gaia stars (G < 17) on SCAs 2/10/16, with sharp band edges at 0.98 and 1.90 µm. Money plot: `figures/gdps/spec1091_sca02_hw6.png`.
- A ±3 px box gives a sawtooth on some stars. The trace is tilted, so the integer box centre steps by one pixel, and a 1–2 px x error moves flux out of the box. ±6 px removes it (`spec1091_sca02.png` vs `_hw6.png`). A per-star x centroid or optimal extraction would let the box be narrower again.
- Units are L2 DN/s summed over the box, per detector row, with no flux calibration yet. `config/roman_wfi_grism_absflux_20261214.asdf` exists for that.
- Seen, not solved: the G = 13.0 star's red edge sits at ≈1.86 µm, the others' at 1.90. That points to a per-star y (wavelength) zero-point error of ~0.04 µm. The red/blue band edges can calibrate dy per star.

## Update 5: how good is the calibration? 1091, 5 exposures × 18 SCAs

```mermaid
flowchart LR
  A[roman-asdf 1091 grism, all 18 SCAs<br/>pass1 exp 1/12/24, pass2 exp1, pass3 exp1 = 90 L2, 19 GB] --> C
  B[gaia_for_exposure.py<br/>MAST Gaia DR3, 0.75 deg cone, G&lt;17.5] --> C
  C[calib_measure.py per L2, SLURM array 94965<br/>raw model, PM to epoch:<br/>order-0 centroid, order-1 x centroids, band edges] --> D
  D[calib_summary.py<br/>per-exposure affine on order 0,<br/>order 1 minus fit, edges with y undone] --> E[calib1091.png + CSVs]
```

Commands:
```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo
roman-asdf --program 1091 --visit-id 0109101001001001001 --exposures 1,12,24 --output-root $R --workers 8     # 81 s
roman-asdf --program 1091 --visit-id 0109101002001001001 --exposures 1 --output-root $R --workers 8           # and ...003001001001
python -I scripts/gdps/gaia_for_exposure.py $R/01091/analysis/gdps_calib/gaia/<EXP>_gaia.ecsv 17.5 0.75 <EXP wfi10 L2>   # ×5, 19 s total
sbatch --partition=cpun-2xlg scripts/gdps/calib_measure.sbatch     # job 94965: --array=0-4 (1 exposure each), 2 CPU, 16 GB, 1 h limit
python -I scripts/gdps/calib_summary.py $R/01091/analysis/gdps_calib/meas notes/figures/gdps/calib1091   # login node, seconds
```
Gaia is now queried through the MAST catalog service (`roman_phot.query_gaia_region`), one cone per exposure. The ESA Gaia archive took about a minute per SCA. Outputs: `calib1091_{stars,scas,exposures}.csv`. Money plot: `figures/gdps/calib1091.png`.

The method in one paragraph: everything is measured against the model as it stands, with no shift applied. Order 0 is a compact spot, so its offset is pointing error plus geometry error. A shift + rotation + scale (affine) fitted per exposure over all 18 SCAs takes out the pointing. What remains per SCA is model error that no pointing fix removes. Order 1 is measured only across the dispersion (x), because along y it is a long streak. Wavelength comes from where each star's spectrum reaches half its level at the blue and red ends of the band. Each edge is corrected for the exposure's fitted y offset (dispersion ≈ 1.05 nm/px).

Results (about 150 clean order-0 stars and about 1,400 order-1 traces):

| quantity | result | what it means |
|---|---|---|
| pointing (order-0 shift) | (+2.2…+2.8, +15.1…+15.9) px, the same within 0.8 px over 3 passes | 1.7″, mostly in y, stable over hours. Unguided keywords again (guide_mode WSM) |
| order-0 geometry after the affine | rms 0.22 px (x), 0.40 px (y); per-SCA medians ≤ 0.4 px | the field geometry is very good |
| order-0 x scale term | −88…−101 ppm in x per exposure | not pointing: raw order-1 x has no such gradient (−11 ppm). The model's order-0 map has a ~−70 ppm x-scale error, about ±1 px at the field edges |
| order-1 x (raw) | −0.5 ± 0.15 px on every SCA | the order-1 trace position is good to a fraction of a pixel. Panel (c)'s −2…−4 px pattern is only the order-0 scale error moved into the fit |
| order-1 trace shape | rms 0.058 px about a straight line, per star | tilt and curvature are right; a ±3 px extraction box is safe once x is fixed |
| blue edge | 983.5 nm; per-SCA medians spread 1.6 nm (SCA 7, 16: −4 nm); stars 1.9 nm | the wavelength zero point is good to about 2 px |
| red edge | 1894.9 nm; per-SCA spread 4.3 nm, range 1885.7 (SCA 16) to 1900.0 (SCA 1); stars 4.9 nm | per-SCA pattern of ~±7 px at the red end |

- The red edge is low where the blue edge is also low (SCAs 7, 8, 9, 16, 17, 18, the far left and right columns of the focal plane), and the red edge shifts about 3× as much. The ends of the trace are pulled together, so it reads as a dispersion-scale error of ~0.5–1 % on those SCAs, or as a filter edge that moves with field angle (interference coatings shift blueward off-axis). Band edges alone cannot tell these apart. Stars with spectral lines, or a source with emission lines, would settle it.
- What our numbers say about the model: geometry ✓ (≤ 0.4 px), order-1 trace shape ✓ (0.06 px), order-1 position ✓ (0.5 px). The order-0 x scale is off by ~70 ppm. The wavelength scale varies with field position by up to ~7 px at the red end. Pointing must be measured per exposure (here 1.7″, much larger than any model error).
- Caveats: the edge wavelength depends on each star's spectrum (cool stars fall off more slowly at the red end) and on the half-max definition, so these are relative numbers, not absolute λ. Order 0 is often blended with other stars' spectra (3σ clipping kept ~150 of ~250). All five exposures are in one 24 h window.

## Update 6: pointing anchored on the order-1 trace (x centroid + band edges)

The user asked for the pointing fit to be anchored on the order-1 trace, not on order 0. Script `scripts/gdps/calib_summary_o1.py` (login node, seconds), same CSVs as Update 5:
```bash
python -I scripts/gdps/calib_summary_o1.py $R/01091/analysis/gdps_calib/meas notes/figures/gdps/calib1091_o1anchor
python -I scripts/gdps/absflux_edges.py notes/figures/gdps/absflux_edges.csv   # tried as edge truth: fails, see below
```

```mermaid
flowchart LR
  S[per star] --> X["x anchor = order-1 cross-dispersion centroid"]
  S --> E["edge rows: dy_b, dy_r = (λ_edge − median λ_edge) / (dλ/drow)"]
  E --> Y["y anchor = (dy_b + dy_r)/2"]
  E --> T["stretch = dy_r − dy_b (dispersion scale)"]
  X --> F[per-exposure affine fit = pointing]
  Y --> F
  F --> R1[order-1 residuals per SCA]
  F --> R0[order 0 minus order-1 fit = model order-0 vs order-1 placement]
```

The y zero point: no file gives the true edge wavelengths. The absflux sensitivity curves stop at 1003 and 1907 nm, inside the edges, and the model YAML only has wl_min/wl_max 0.9/2.0 µm. So y is absolute only up to one constant common to all exposures, set with the median edges over all stars (999.7 and 1910.9 nm as the raw model reads them). The absflux curves still constrain that constant. At 1907 nm the sensitivity is still at 0.70 of its peak, so the true red half-max edge lies beyond 1907 nm. The order-0-anchored reading of Update 5 put it at 1895 nm, which is excluded. The raw reading of 1911 nm is consistent. **So the pointing y error is ≈ 0 within a few px, and the +15 px belongs to order 0, not the pointing.**

| quantity | result |
|---|---|
| pointing from order 1 (5 exposures) | x −0.3…−0.75 px (absolute), y −0.1…−0.9 px (up to the common constant): **≈ 0.05″**, i.e. the WSM pointing keywords are good |
| order-1 x after the fit | rms 0.19 px per star; every SCA's median within 0.3 px |
| order 0 relative to order 1 | **(+2.9, +15.7) px** on every SCA, spread across SCAs 0.6 px (x) and 1.0 px (y). The model places order 0 ~16 px from where it is relative to order 1. That is a model (order-0 map) error, so the Update 5 "1.7″ pointing" is wrong |
| order-1 y (edge midpoint) per SCA | −4.0 (SCA 9) … +3.6 px (SCA 1); star rms 3.2 px. Positive at the centre (SCAs 1, 2, 10, 11), negative on the outer columns (7–9, 16–18) |
| stretch (red − blue trace length) | −5.6 (SCA 18) … +4.1 px (SCA 1) of 866 px = **−0.64 … +0.48 %**. Longer at the centre, shorter at the edges: a radial dispersion-scale pattern the model lacks, or band edges that move with field angle |

- Update 5's "order-0 x scale −70 ppm" and its pointing numbers read the order-0 map error as pointing. Anchored on order 1, the x scale terms are only −8…−15 ppm. The y terms (dy/dY ≈ −100…−200 ppm) come from the same centre-vs-edge y/stretch pattern, which an affine fit absorbs only in part.
- What this means for extraction: with the raw model and these keywords, order 1 lands within 0.3 px across the dispersion on 1091, with no shift needed. The wavelength along the trace is good to ±4 px (±4 nm) per SCA at the edge midpoint. The scale is off by ≤ 0.65 % per SCA (±3 nm at the band ends). Order 0 must be shifted by (+3, +16) px before using it to centre or mask sources.
- 1088 (guide_mode NONE): there, order 1 was also off by +10 px in x, so it does have a real pointing error on top. Re-check 1088 with this order-1 anchor before trusting its y numbers.
- Money plot: `figures/gdps/calib1091_o1anchor.png`.

### Example traces (registration error by eye)

`python -I scripts/gdps/registration_examples.py notes/figures/gdps/calib1091_o1anchor_stars.csv $R/01091/analysis/gdps_calib/gaia $R/01091/l2 notes/figures/gdps/registration_examples_1091.png 3836078597660318720 3836070793704839552 3836000115722671872` (login node, ~30 s). Money plot: `figures/gdps/registration_examples_1091.png`. Exposure 0001 of pass 1, raw model, no shift; SCA 1 (centre, stretch +4.5 px), SCA 11 (centre, +3.9), SCA 18 (outer corner, −7.3).

- Order 1: the model line sits on the trace over its whole length, including SCA 18's tilted trace (≈ 50 px of x over 900 rows).
- Edges: on SCA 1 and 11 the blue edge is +1 to +2 px from the model row of 1000 nm and the red edge is +5.7 px from 1911 nm, so the trace is longer than the model. On SCA 18 they are −1.7 and −9.0 px, so it is shorter. The edges are sharp (10–90 % in ≈ 6 px blue, ≈ 20 px red), so shifts of a few px are clearly measurable.
- Order 0: the model point (red +) falls in an empty gap. A bright, vertically elongated spot sits ≈ 16 px above it, and a faint compact spot ≈ 16 px below. The model point is roughly midway between the two. **Open:** is the bright one order 0 and the faint one a ghost or order −1, or is the model's order-0 reference defined differently (e.g. at wl_reference 1.504 µm on a slightly dispersed order 0)? Ask the model authors before "fixing" order 0 with a shift.
