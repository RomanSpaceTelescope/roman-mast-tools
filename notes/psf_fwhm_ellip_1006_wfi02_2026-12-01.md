# WFI02 PSF FWHM and ellipticity vs STPSF, program 1006 (2026-12-01)

**Goal:** one summary figure of the latest PSF size and shape measurements, compared with STPSF.
It builds on notes/epsf1006_wfi02_mean_2026-11-26.md, which has the inputs, the mean ePSFs and the smooth contour FWHM.

![money](figures/psf_fwhm_ellip/wfi02_fwhm_ellip_1006.png)

## What was done
```mermaid
flowchart LR
 A[744 WFI02 CrowdPhot ePSFs, 93 per filter<br/>lflat_1006_cp59/dumo] --> B[roman_epsf.epsf_metrics:<br/>contour FWHM, moment ellipticity]
 S[STPSF WFI02 centre, det. pixels<br/>stpsf_F*_det_epix.npy] --> B
 B --> C[6-panel figure + JSON]
```
- **FWHM** = `fwhm_contour_pix`, the area inside the half-maximum contour turned into a diameter (smooth, unlike header FWHM).
- **Ellipticity** = 1 − b/a from second moments.
- **STPSF** = the same metrics on the STPSF WFI02 PSF at (2044, 2044), already made by `scripts/epsf1006/stpsf_ee50_vs_lambda.py`.
- All 744 ePSFs are used here. There is no EE50/ellipticity cut, unlike the mean-ePSF note.

## Command
```bash
source ~/env.sh
sbatch --partition=cpu-lg --cpus-per-task=2 --mem=8G --time=00:30:00 --job-name=psfsum \
  --output=slurm/_runs/sbatch/slurm-%j.out \
  --wrap "cd ~/roman-mast-tools && /home/mrizzo/.conda/envs/roman-mast-tools/bin/python scripts/epsf1006/fwhm_ellip_summary.py"
```
Job 70521. Outputs: `notes/figures/psf_fwhm_ellip/wfi02_fwhm_ellip_1006.{png,json}`.

## Results (median, 0.11″/px)
| Filter | FWHM px | STPSF px | ratio | ellip | STPSF ellip |
|---|---|---|---|---|---|
| F062 | 1.345 | 1.409 | 0.955 | 0.048 | 0.039 |
| F087 | 1.315 | 1.375 | 0.957 | 0.054 | 0.061 |
| F106 | 1.319 | 1.358 | 0.971 | 0.042 | 0.053 |
| F129 | 1.386 | 1.416 | 0.979 | 0.047 | 0.053 |
| F146 | 1.458 | 1.450 | 1.006 | 0.044 | 0.061 |
| F158 | 1.532 | 1.559 | 0.983 | 0.039 | 0.029 |
| F184 | 1.653 | 1.694 | 0.976 | 0.022 | 0.033 |
| F213 | 1.837 | 1.878 | 0.978 | 0.018 | 0.015 |

- **Measured PSFs are 2–5 % narrower than STPSF.** The gap is largest in the blue (F062/F087 −4.5 %) and is about −2 % from F129 redward. F146 is the only filter that matches.
- **FWHM is flat from F062 to F106 (≈1.32 px).** This is the undersampled regime, where the pixel response sets the core width. STPSF shows the same flattening but sits higher.
- **Ellipticity is small, 2–5 %, and falls toward the red.** It agrees with STPSF to within ±0.017 everywhere. The sign of the difference changes from filter to filter, so there is no systematic offset.
- **FWHM is stable across the 93 exposures:** scatter ≲0.5 % per filter. The one outlier is a single F158 exposure at +6 %, index 22.
- **F129 and F158 ellipticity is bimodal** (see the bottom-middle panel): one subset of exposures has ellipticity 0.015–0.03 instead of ≈0.045. This is worth tracing to roll or dither position.

## Caveats
- STPSF is one PSF at the detector centre, while each ePSF averages stars over the whole SCA. Field variation therefore enters the ratio.
- The narrow blue CrowdPhot ePSFs may partly come from how the ePSF is built (recentring and smoothing). The note from 2026-11-26 also found measured EE50 < STPSF.
