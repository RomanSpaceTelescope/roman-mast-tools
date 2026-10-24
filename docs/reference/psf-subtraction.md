# Bright-star PSF subtraction and companion search: `roman-psfsub`

A saturated star hides everything within a few hundred pixels: its halo,
12 (often doubled) diffraction spikes and the grating streaks are many times
brighter than a faint neighbour. `roman-psfsub` removes the star with an
empirical model and searches what is left for point sources (issue #181).
No PSF model is assumed. Saturation is treated as missing data: the
saturated core and every bad pixel are left out of the target and of the
references, and the model is fitted only where both have pixels.

Back to the [docs index](../README.md). Related: the ePSF library for the
cores of unsaturated stars ([epsf-library.md](epsf-library.md)), the grating
streaks ([psf-grating.md](psf-grating.md)).

---

## The framework

Four pieces, each replaceable on its own:

| Piece | What it does | Now |
| --- | --- | --- |
| **1. Library** | Saturated-star stamps (data − sky, bad pixels NaN, 257 px) with their centres, sky positions and a local WCS, plus each SCA file's ePSF from its unsaturated stars. Grows over exposures and programs, like the ePSF library. | `roman-psfsub add` → `LIB/stamps/FILTER/scaNN/LABEL.npz` |
| **2. Star model** | Per target, three kinds of model, compared side by side: **references** (other stars, KLIP/PCA, Soummer et al. 2012), the **star's own radial-ray model** (median along each direction from the star: spikes kept, point sources rejected), and the plain **ring median** (baseline). | `roman-psfsub run` |
| **3. Detection** | Aperture sums on the residual, local background and noise along each radial ray, Student-t small-sample correction (Mawet et al. 2014), local S/N maxima → candidates with sky positions and AB magnitudes. | `psfsub_candidates.csv` |
| **4. Calibration** | Fake companions (the SCA file's ePSF) injected into the target and subtracted again with the same references: throughput per separation, 5σ limiting magnitude per method. | `psfsub_contrast.csv` |

Why references are chosen per target instead of one PSF per position: the
PSF changes over the field (spike angles differ by 0.5–3° per SCA, spikes
are doubled with an SCA-dependent separation, the halo and grating streaks
vary), and nothing models that to the accuracy needed close to a bright
core. Ranking all library stars by how well their structure matches the
target's picks the closest ones (on a two-SCA test library, 27 of the 30
references for an SCA 10 star came from SCA 10 without being told), and the
KLIP basis absorbs what is left.

Why the star's own model too: a library of one exposure rarely holds stars
as bright as the brightest target, and a fainter reference scaled up 10–60×
brings 10–60× its sky noise. The radial-ray model has no such cost. Which
model wins depends on the separation and on the library, so the S/N map
uses, per separation, the method with the deepest 5σ limit (chosen from the
noise and the fakes alone, not from the candidates).

### Stages after this one (not built yet)

1. **Flux scale of the star.** Contrasts need the saturated star's flux. The
   ePSF library (issue #60) covers unsaturated stars; chaining profiles from
   unsaturated through mildly to heavily saturated stars in the overlap of
   their wings would put every library star on one flux scale (the "ePSF for
   higher fluxes" of the issue). Until then limits are absolute AB magnitudes.
2. **Roll diversity (ADI).** The PSF is fixed to the detector and the sky
   turns with the roll, so the same star at two rolls is its own best
   reference. That works only when the star lands at nearly the same place on
   the same SCA, which needs a program designed for it. `--min-ref-sep`
   leaves the target star out today.
3. **Bigger and deeper library.** Repeats of the same field (e.g. the four
   exposures of each 1043 visit) add stars as bright as the targets and,
   with a dither, beat down detector defects. Stamps from other programs and
   epochs go in the same folder.
4. **Vetting.** Repeat detection across filters and epochs (common sky
   position), Gaia / roman-catalog cross-match, a common-proper-motion test
   between epochs.
5. **Outer spikes.** Past ~60 px the spikes of the brightest stars are only
   partly removed by fainter references; the spike model of `roman-bright-psf`
   (PR #72) or `roman-halo` (PR #173) could be added as one more basis vector.

---

## Run it

```bash
# 1. library: saturated stars of one exposure, all 18 SCAs, two filters (local L2 from roman-asdf)
roman-psfsub add lib --l2-dir /data/roman/01043/l2 --program 1043 --exposure 2 --filters F129,F158

#    or straight from MAST
roman-psfsub add lib --program 1043 --execution-plan 3 --pass 1 --exposure 2 --filters F158

roman-psfsub status lib                       # stars per filter and SCA

# 2. the 30 brightest stars of F158: subtract, S/N maps, candidates, contrast curves
roman-psfsub run lib --filter F158 --top 30 --out-dir psfsub_f158

# one star by its detector position (SCA:X,Y, 0-based px)
roman-psfsub run lib --filter F158 --target-at 10:2232,1854 --out-dir psfsub_one
```

`add` reads only data, dq and the WCS of each SCA file (about 4 s per file
from local disk). Stamps take ~0.25 MB per star (compressed npz); 40 stars
per SCA file by default (`--max-stars`).

## `add` options

| Option | What it means |
| --- | --- |
| selection flags | the usual roman-mast flags (`--program`, `--visit-id`, `--exposure`, `--l2-dir`, …) plus `--scas`, `--filters` |
| `--min-sat` | saturated pixels for a star (default 4) |
| `--max-stars` | stars saved per SCA file, largest first (default 40) |
| `--half` | stamp half size (default 128 → 257 px stamps) |
| `--spike-center-min` | stars with at least this many saturated px are centred where the spikes cross (default 200); smaller ones by point symmetry of the wings (both from `roman-psf-grating`) |
| `--overwrite` | redo files already in the library |

Saturated groups whose ring just outside the core (r_sat + 2 … + 6 px) is
below 20 sky σ are not stars and are skipped: on 1043 one SCA 8 blob of
637 saturated px has no halo and no spikes, and 22–27 small ones per filter
are the same kind.

## `run` options

| Option | What it means |
| --- | --- |
| `--filter` | filter (required) |
| `--top N` / `--label` / `--target-scas` / `--target-min-sat` / `--target-at SCA:X,Y` | which library stars are targets (default all, largest first) |
| `--n-refs` | references per target (default 30) |
| `--ref-scas all\|same` | reference pool: every SCA (default) or the target's SCA |
| `--min-ref-sep` | library stars closer than this on the sky (arcsec, default 3) are the target itself and never references; 0 allows the same star from other exposures (tests only: a real companion would subtract itself) |
| `--kl` | KLIP modes (default 5,10,20) |
| `--detect` | residual for the S/N map: `auto` (default, best 5σ limit per separation), `polar`, `median` or one K |
| `--r-in` / `--r-out` | subtracted radii (default saturated radius + 3 px … 100 px) |
| `--snr` | candidates = local S/N maxima above this (default 5) |
| `--n-inject` | fake-companion angles per separation (default 6) |
| `--self-model` | also add the star's own radial-ray model to the KLIP references (off: lower rms, but it removed 10–30 % of a companion's flux and never gave the deepest limit on 1043) |
| `--max-ref-noise` | per zone, drop references whose scaled pixel noise exceeds this × the target's (default 0 = off: a cut at 2 halved the gain on 1043) |
| `--no-pages` | skip the PNG pages |

## How a target is processed

1. **References.** Library stars of the same filter, more than
   `--min-ref-sep` from the target. Each star's *relative structure*
   (image / its own ring median − 1: spikes, streaks, halo asymmetry, but not
   brightness) is correlated with the target's over r_in … r_in + 40 px. The
   best 90 are shifted to the target's sub-pixel centre (cubic spline, NaN
   mask carried and grown by a pixel), ranked again, and the best 30 kept.
2. **Cleaning.** Each reference is scaled to the target per zone and
   compared with the median of all of them. Compact, round excesses above
   20σ (field stars in the reference) are masked; long thin ones (a spike at a
   slightly different angle on another SCA) are left alone. A 6σ cut also
   masked real PSF structure and cut the gain from 10.4× to 8.8×.
3. **Subtraction.** Annular zones from r_in to r_out, width max(6 px,
   0.2 r). Per zone: the target's good pixels; references covering at least
   90 % of them, their few missing pixels filled with the reference median
   (2 % of L2 pixels are bad, so the intersection over 30 references would
   lose half the zone); zone means removed; KLIP with K modes; plus the
   scaled median reference. Independently, the target's own models: ring
   median, and the **radial-ray model**: at each pixel, the median of the
   pixels 2–6 px inwards and outwards along the ray from the star (nearest
   pixel, no interpolation). A polar resampling did the same job but blurred
   the 2 px spikes and left bright lines along them.
4. **Detection.** Aperture sums (radius = the ePSF FWHM, clipped to
   1.5–3 px). For each pixel: value = aperture sum − the median of the
   aperture sums 3–15 px along its ray; noise = max(robust σ of the ring,
   robust σ along the ray). With the ring σ alone every spike residual was a
   line of "5σ" candidates; the ray terms take them out. The detection
   threshold at separation r is the Student-t value with the false-alarm
   probability of a Gaussian 5σ for n = 2πr / (2 r_ap) resolution elements
   (`significant` column, `fpf`).
5. **Calibration.** Fakes at separations every max(8 px, 4 r_ap), one per
   separation per pass at golden-angle steps, `--n-inject` passes, ~10σ each.
   The whole subtraction is repeated on target + fakes (the radial-ray
   model is recomputed, so its self-subtraction is measured too), and the
   throughput is (detection value with fakes − without) / injected aperture
   sum, so the noise cancels. 5σ limit = t-threshold × noise / throughput /
   encircled energy in the aperture.

Flux units: L2 data are MJy/sr, so a sum over pixels × pixel area (sr,
`meta.photometry.pixel_area`) × 10⁶ is in Jy; AB mag = −2.5 log10(Jy / 3631).

## Outputs

| File | What it holds |
| --- | --- |
| `psfsub_targets.csv` | per target: position, n_sat, references (median correlation, how many from the same SCA), aperture, candidates (all / significant / significant off-spike), methods used for detection, `gain_<method>_<r0>_<r1>` = rms of the ring-median residual / rms of that method's residual in three radial zones |
| `psfsub_refs.csv` | references per target: rank, SCA, n_sat, correlation, sky distance, pixels masked by the cleaning |
| `psfsub_contrast.csv` | per target × separation × method: robust ring σ and local noise of the aperture sums, trimmed rms, throughput, t-threshold, 5σ limiting flux and AB mag |
| `psfsub_candidates.csv` | local S/N maxima ≥ `--snr`: SCA x/y, RA/Dec (local linear WCS from the gwcs), separation (px, arcsec), angle on the detector, S/N, FPF, `significant`, method, S/N in each residual, throughput, flux, AB mag, `on_spike` (≤ 5 px from a spike direction measured on the target) |
| `targets/<tag>.fits` | target stamp, residual per method (`RES_RADIAL`, `RES_POLAR`, `RES_MEDIAN`, `RES_KL<K>`), S/N map; header: star position on the SCA and in the stamp, stamp origin, linear TAN WCS |
| `pages/<tag>.png` | data (log), own radial-ray residual, KLIP residual, S/N map with candidates, 5σ limit vs separation per method |
| `psfsub_contrast.png` | best 5σ limit vs separation for every target (and the ring-median baseline); residual rms per method / ring-median rms |

## Results on 1043 EP3 pass 1, exposure 2

Library: 1043 EP3 pass 1 exposure 2, F129 and F158, all 18 SCAs (40
saturated stars per SCA file, 720 per filter, 4 s per file, 160 MB per
filter). Targets: the 30 brightest stars of each filter (saturated radius
7–33 px), `--r-out 100`, defaults otherwise; ~5 s per target.

Median 5σ limit (AB mag) over the targets, ring median (no model) vs the
best method per separation, and which method won:

| Separation | F158 ring | F158 best | F129 ring | F129 best | Winner |
| --- | --- | --- | --- | --- | --- |
| 1–2" | 17.05 | 19.00 (+2.3) | 17.32 | 19.46 (+2.3) | KLIP (K = 20 mostly) |
| 2–3" | 18.26 | 20.08 (+1.7) | 19.41 | 20.57 (+1.3) | KLIP |
| 3–5" | 20.04 | 21.71 (+1.3) | 20.50 | 21.83 (+1.2) | KLIP / radial-ray, half each |
| 5–8" | 21.53 | 22.91 (+1.4) | 22.01 | 23.16 (+1.3) | radial-ray model |
| 8–11" | 22.61 | 23.57 (+0.7) | 22.88 | 23.54 (+0.5) | radial-ray model |

- **References chosen:** median correlation 0.69 (F158) / 0.74 (F129);
  6–7 of the 30 come from the target's own SCA (median), the rest from
  others.
- **Blind test** (80 fakes, 4 per target in the 20 brightest F158 targets,
  19.5–23.5 mag at random positions, pipeline unaware): 37 of 40 fakes
  > 0.3 mag brighter than the local 5σ limit found (S/N ≥ 5, all
  `significant`), 9 of 14 within ±0.3 mag (≈ half, as a 5σ limit should
  give), 2 of 26 fainter. Recovered − injected magnitude −0.01, robust σ 0.10.
- **Candidates:** 7–8 significant off-spike candidates per target (median).
  Of the 244 in F158, 109 are also found in F129 at the same sky position
  (≤ 0.15", S/N ≥ 4), against 4 expected by chance (candidates rotated about
  the star); 71 of the 117 with S/N > 10. Matched ones have F158 − F129 ≈
  −0.13, like stars. Both filters were taken at the same pointing, so a
  detector defect would repeat too; a dithered epoch is the real test.
- **What changed on the way:** the reference noise cut, a strict cleaning
  threshold and the self-model inside KLIP each lowered one number and hurt
  the 5σ limit; one saturated detector blob (SCA 8, 637 px, no halo) was a
  "target" until the wing check.

## Things to know

- **Same-exposure library.** One exposure gives ~40 saturated stars per
  SCA; the brightest targets have no reference as bright, so the
  radial-ray model wins beyond ~2". Add more exposures and programs.
- **Spikes past ~60 px** of the brightest stars are not fully removed; the
  ray-based noise keeps them out of the candidates, but sensitivity on the
  spikes is lower than the contrast curve (an azimuthal average) says.
- **Candidates are any point source**, not only companions: on a b ≈ 13°
  field most are background stars. Check them across filters and epochs.
- **Undersampling.** The ePSF used for the fakes and the encircled energy is
  each file's own (photutils EPSFBuilder on 80 bright unsaturated stars);
  F062/F087 are undersampled, so fake fluxes there are less exact.
- **No star flux yet**, so no contrast ratio (see the stages above).
- **Memory and time.** `run` holds the filter's stamps (~0.26 MB per star,
  720 stars ≈ 190 MB, plus a cache of the same size) and takes ~5 s per
  target with 6 injection passes; the first target of a run also fills the
  cache (~1 min for 720 stars).
