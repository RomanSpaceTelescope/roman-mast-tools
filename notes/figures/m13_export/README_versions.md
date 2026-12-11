# M13 F146 light curves (Roman PID 1055): the versions

Each file holds the F146 light curves of every "clean" star on one WFI detector over one ~17 h epoch
(720–728 exposures). Clean = not saturated or near saturation, 200–5000 DN/s, measured in > 80 % of exposures.

## The pipeline in brief

```
L2 cal files (data + dumo, DQ, pixel area)
   │
   ├─ 1. Star list: CrowdPhot PSF fit of the field → positions, fluxes, PSF model (per version, below)
   ├─ 2. Positions in every exposure: sky → pixels with the exposure WCS, + affine fix on bright isolated stars
   ├─ 3. Difference imaging, per exposure: image − reference (A or B, below); PSF-fit flux change ΔF at each star
   └─ 4. Light curve: F = reference flux + ΔF, with a per-exposure, per-512-px-tile scale/offset fitted on constant stars
         → dip/eclipse search, vetting by eye, injection tests
```

Two reference choices are used in step 3:
- **A (reference image)**: for each exposure, the median of the *other* ~9 exposures of the same group (same dither
  position in EP1; 10 consecutive exposures in EP2, which is undithered). Simple and robust, but the reference has
  its own noise and partly removes slow events (≳ 2 h).
- **B (scene model)**: the reference is a rendering of the whole star list with the PSF model. Every neighbour
  is subtracted explicitly, the reference adds no noise and slow events keep their depth, but bright stars hit a
  floor set by PSF-model errors.

All versions use the L2 `data + dumo` pixels (`dumo` repairs ramp splits from false jump detections in bright
cores). They differ in how `dumo` is treated on saturated pixels (there it is ≈ −1e4 DN/s and distorts bright stars).

| version | file | epoch, detector | star list (CrowdPhot) | DIA | stars |
|---|---|---|---|---|---|
| EP1 v1 | `../sca02/share/m13_sca02_f146_dia/m13_sca02_f146_dia.fits` (own export, µJy, own README) | EP1, WFI02 | v1: drizzle, tiles, F146 | A | 278 889 (> 30 DN/s) |
| EP1 v2-A | `m13_ep1_v2A_f146_lightcurves.fits` | EP1, WFI02 | v2: joint fit, 3 bands | A | 88 116 |
| EP1 v2-B | `m13_ep1_v2B_f146_lightcurves.fits` | EP1, WFI02 | v2: joint fit, 3 bands | B | 88 127 |
| EP2 v3-B | `m13_ep2_v3B_f146_lightcurves.fits` | EP2, WFI14 | v3: joint fit, 8 bands | B | 112 368 |

## The star list: how CrowdPhot changed between revisions

| | v1 (Oct 2026, EP1) | v2 (2026-11-13, EP1) | v3 (2026-11-23, EP2) |
|---|---|---|---|
| CrowdPhot version | repo pin of the time | `ef2bbbc` (newer) | `ef2bbbc` |
| what is fitted | catalogue of the supersampled (×4 drizzle) F146 stack of 296 exposures (the star list is this catalogue) | 40 individual L2 exposures fitted jointly (F213 ×16, F087 ×16, F146 ×8) | 96 individual L2 exposures fitted jointly (8 filters × 12) |
| how | 64 tiles of 512² native px on the drizzle; saturated stars fitted on their wings and subtracted first | one fit of the whole detector, stars detected from scratch (no seed catalogue), 10 passes | same, 10 passes |
| PSF | drizzled optical model × empirical correction, fixed | CRDS ePSF refined during the fit (per band, 3 px window, 15 % stars held out as a check) | same, 4 px window (EP2 is defocused, broader PSF) |
| `dumo` on saturated pixels | added | added | **set to 0** |
| sources | 884 606 (F146 only) | 913 956 (3-band fluxes) | 862 026 (8-band fluxes) |
| known problems | sources only in F146; no colours | diffraction spikes and saturated cores broken into chains of fake sources (flagged, `spike_flag`); not converged at 10 passes | not converged at 10 passes (cost still falling slowly) |

The refined PSF core is ~30 % lower in peak than the CRDS ePSF (light moved outward). Whether this is the
real PSF or registration smearing between exposures was not separated.

## EP1 v1: drizzle star list, reference-image DIA
The first full pass (October). Star list = CrowdPhot catalogue of the ×4 supersampled F146 drizzle (296 exposures, `stack296`), positions mapped back to native pixels; DIA = method A with the
fixed drizzle-derived PSF.
- Searched 98 571 stars, 26 vetted candidates.
- Scatter in the crowded core: 0.39 % at 3000–5000 DN/s, 1.1 % at 300–700 DN/s.
- Exported separately (October) in µJy with its own README; star ids differ from v2 (match by detector position).
- Most complete in injection tests of the three EP1 runs (2 % dips of 2 h: 0.88 vs 0.67 for v2), partly because it
  searched more faint stars.

## EP1 v2-A: new star list, reference-image DIA
Same DIA as v1, but at the v2 star-list positions with the refined PSF.
- Reproduces v1 to 1–3 % in scatter; best for bright stars (0.41 % rms at ~4400 DN/s).
- Reported errors underestimate the scatter (error / rms ≈ 0.75).

## EP1 v2-B: new star list, scene-model DIA
- 25–35 % lower scatter than A for faint stars (< 1000 DN/s) in the crowded core; errors are realistic.
- Long events keep their full depth.
- Worse than A for bright stars (≈ 0.68 % at 4400 DN/s).
- **Older run**: `dumo` added on saturated pixels, which distorts bright stars and the scene around them. Not
  rerun with the v3 fixes.

## EP2 v3-B: corrected scene-model DIA
Same method as v2-B, on the second epoch, with `dumo = 0` on saturated pixels (in the star list *and* the DIA)
and the PSF refined on this epoch's own stars.
- Lowest scatter of all versions below ~1300 DN/s (e.g. 0.58 % at 1000 DN/s).
- Bright stars (3000–5000 DN/s) still ~1.7× noisier than EP1 A. The cause is not yet known.
- Injection tests: 2 h dips ≥ 2 % deep are found 81–89 % of the time; 5 % dips 92–99 %.

## Known caveats (all versions)
- Stars near saturated variables (e.g. a patch at x ≈ 1060, y ≈ 1830 on WFI02) share a slow, RR-Lyrae-like trend:
  light from the bright star's halo, not variability of the faint stars.
- The candidate search misses some clear signals (e.g. EP2 #348655, an eclipsing binary).

## Using the files
- HDU `STARS`: one row per star (`star_id`, RA/Dec, magnitudes in all bands, `flux_median`, `rms_robust`,
  `cand_rank` > 0 = vetted candidate from the dip/eclipse search).
- HDU `TIMES`: one row per exposure (`mjd`, `t_hours`, exposure name).
- HDUs `FLUX`, `FLUX_ERR` (DN/s), `X`, `Y` (pixels): arrays of shape (star, exposure).
- Relative light curve = `FLUX[i] / STARS['flux_median'][i]`.
- EP1 A and B share `star_id`. Between EP1 and EP2 use `m13_xmatch_ep1_ep2.fits` (sky match < 0.05″).

```python
from astropy.io import fits
h = fits.open('m13_ep2_v3B_f146_lightcurves.fits', memmap=True)
s, t = h['STARS'].data, h['TIMES'].data
i = (s['star_id'] == 111665).nonzero()[0][0]           # an eclipsing binary seen in both epochs
rel = h['FLUX'].section[i, :] / s['flux_median'][i]    # plot against t['t_hours']
```
