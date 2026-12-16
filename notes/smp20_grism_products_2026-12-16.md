# SMC SMP 20 grism spectra (program 1014) and what they say about the GDPS model (2026-12-16)

**Target.** SMC SMP 20, a planetary nebula in the SMC. RA 14.022449, Dec −70.323814 (NED "SMP SMC 020"); Gaia DR3 4691699098785371520, G = 15.9, 0.17″ from the NED position. Its near-IR spectrum is a continuum plus unresolved H and He I lines, which makes it a clean wavelength test.
**Data.** Program 1014 (grism) is on disk. Program 1017 (prism) has the same pointings, but the GDPS prism config is not shipped and MAST has no SSC `*_spec.asdf` through `roman-asdf`, so 1017 is **not done**. All 324 grism exposures of 1014 put the target on a chip, 18 per SCA: the program walks the PN across the focal plane on purpose. I used one exposure per SCA (the `_0001`, target nearest chip centre, whole order-1 trace on chip).

## Flow

```mermaid
flowchart LR
  M[exposure metadata CSV<br/>ra_deg, dec_deg, pa_v3 = V1] --> W[wfi_cen_pointing]
  W --> S[model: which SCA, where?<br/>18 per SCA]
  S --> D[roman-asdf: one L2 per SCA<br/>18 files, 4 GB]
  D --> R[smp20_rect.py, SLURM array 95206<br/>cut-out along the order-1 trace]
  R --> P[smp20_product.py<br/>1-D extraction, line centroids, product PNG]
  P --> A[smp20_accuracy.py<br/>model - lab wavelength, 18 SCAs]
  P --> T[smp20_stack.py<br/>median spectrum]
```

## Commands
```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo
# 1. which SCA / exposure: pointing from the metadata CSV (ra_deg, dec_deg, pa_v3 ARE ra_v1, dec_v1, pa_v3), va_scale 0.9999547
#    -> wfi_cen_pointing -> roman_gdps.trace_sources; matches the L2-derived pointing to 0.05 arcsec
# 2. one L2 per SCA (list in <root>/01014/analysis/smp20/dl_list.txt)
roman-asdf --program 1014 --visit-id 0101401001001002009 --exposures 1 --scas 1 --output-root $R     # x18, 3-5 s each
# 3. cut-outs, SLURM: partition cpun-2xlg, --array=1-18, 2 CPUs, 16 GB, 20 min (job 95206, task 18 rerun as 95258)
sbatch scripts/gdps/smp20_rect.sbatch
# 4. products, accuracy, stack (login node, seconds)
for s in $(seq -w 1 18); do python -I scripts/gdps/smp20_product.py _scratch/smp20/rect_sca$s.npz _scratch/smp20/thumb.npy _scratch/smp20/prod_sca$s; done
python -I scripts/gdps/smp20_accuracy.py _scratch/smp20 _scratch/smp20/accuracy.png
python -I scripts/gdps/smp20_stack.py _scratch/smp20 _scratch/smp20/stack
```
Outputs: `<root>/01014/analysis/smp20/` (per-SCA `prod_scaNN.png/_spec.csv/_lines.csv`, `stack.png/.csv`, `accuracy.png/.csv`). Copies of the PNGs: `notes/figures/gdps/smp20/`. The thumbnail is the F158 direct image of exposure 0101401001001001001_0001 (WFI03, found with the L2's own gwcs).

## Standard product (per SCA, and stacked)
Top left: F158 direct-image cut-out. Top: rectified 2-D spectrum (±14 px across the trace) with red ticks at the laboratory wavelengths. Bottom: 1-D order-1 spectrum (±4 px box, sky from side bands, profile-weighted so flagged pixels do not make gaps) with H/He labels. Money plots: `figures/gdps/smp20/prod_sca05.png` (cleanest), `prod_sca07.png`, `stack.png`.

## How accurate is the model? Money plot `figures/gdps/smp20/accuracy.png`
Raw model, no shift, WSM-guided exposures, 161 line centroids (9 isolated lines per SCA: Paδ, Paβ, Br10–Br15, Brε).

| quantity | result |
|---|---|
| wavelength zero point, model − laboratory | **+0.89 nm (+0.83 px)**, the same sign on all 18 SCAs (range 0.15–1.74 nm) |
| SCA-to-SCA scatter of that offset | 0.38 nm (0.36 px) |
| scatter between lines within one SCA | 0.04–0.18 nm |
| dispersion-scale error from the lines | ≤ 0.05 % on every SCA (over 1.0–1.82 µm) |
| trace position across the dispersion | −1.46 px median (0.16″), SCA-to-SCA rms 0.39 px |

- **The ±0.6 % "stretch" pattern of the 1091 band-edge calibration (Update 6) is not a dispersion error.** The lines see ≤ 0.05 %, and the per-SCA values do not correlate with the 1091 stretch (r = −0.31, panel e). The band edges themselves move with field position (interference-coating cutoffs), which was the other option left open there. Take the edges as unreliable for the wavelength scale, the lines as reliable.
- The 1091 per-SCA y offsets also do not agree with the line offsets (r = +0.03, panel f); the 1091 y values were only defined up to one common constant and rely on those edges.
- The common +0.8 px and −1.5 px are the same for all SCAs, so they are a pointing/zero-point term, not a field-dependent model error. Not separated here: pointing vs model (all 18 exposures share a similar attitude). Not separated either: one vacuum-vs-air or model-wavelength-reference convention (I assumed vacuum lab wavelengths).

## Caveats
- One exposure per SCA; the other 17 dithers per SCA (and `_0002`) are not used, so no repeatability number yet.
- SCA 2 gave a spurious +30 px peak in a first, rougher test; the product script's ±8 px centroid search avoids it, and the final dx0 is −1.8 px.
- Lines at 1.0–1.82 µm only; the Paα/HeI 1.869 blend and Paγ/HeI 1.083 are saturated by the extraction and not used.
- My first SCA choice used V1-derived metadata with an approximate rotation and picked wrong SCAs (≈ 38″ off). Do not reuse `/tmp/smp20_good.json`; use `wfi_cen_pointing` on the metadata values.
- 1017 (prism) still to do: needs a prism optical-model config or the SSC spec files.
