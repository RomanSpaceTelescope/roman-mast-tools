# Grating spectra in saturated-star wings: `roman-psf-grating`

Saturated WFI stars show faint radial streaks that are not part of the
expected PSF (issue #167): one at about 1 o'clock and one at about
3 o'clock, each with a mirror image on the other side of the star, half way
between two diffraction spikes. They behave like the ±1 orders of a weak
grating, e.g. a periodic ripple on a mirror: the distance from the star
grows with wavelength, r = k λ, so in each filter each streak is a small
spectrum of the star. `roman-psf-grating` finds every saturated star,
extracts these spectra star by star, averages them per SCA and filter, and
measures k.

| Arm | Angle (detector +x, counter-clockwise; y up) | Feature |
| --- | --- | --- |
| A1 | 60° ("1 o'clock") | A |
| A2 | 240° (its mirror) | A |
| B1 | 0° ("3 o'clock") | B |
| B2 | 180° (its mirror) | B |

Back to the [docs index](../README.md).

---

## Run it

```bash
# 1043 EP3 pass 1, exposure 2 of every filter (8 filters x 18 SCAs), from MAST
roman-psf-grating --program 1043 --execution-plan 3 --pass 1 --exposure 2 \
    --out-dir grating_1043

# The same from local L2 (roman-asdf downloads them; ~30 GB for this set)
roman-asdf --program 1043 --execution-plan 3 --pass 1 --exposures 2 --output-root /data/roman
roman-psf-grating --l2-dir /data/roman/01043/l2 --program 1043 --exposure 2 \
    --out-dir grating_1043

# A quick look: two filters, two SCAs
roman-psf-grating --l2-dir /data/roman/01043/l2 --program 1043 --exposure 2 \
    --filters F062,F158 --scas 1,10 --out-dir grating_test

# Combine and plot again from the saved profiles (no data read)
roman-psf-grating --replot --out-dir grating_1043
```

## How it works

1. **Stars.** Connected groups (8-neighbour) of at least `--min-sat`
   SATURATED pixels. The centre is the blob centroid refined by point
   symmetry of the unsaturated wings (log intensity, annulus just outside
   the core). Pixels with a bad DQ bit (`roman_fits.STACK_BAD_BITS` or
   SATURATED) are not used, nor are pixels within 2.5 √n_sat + 6 px of
   another saturated star.
2. **Profiles.** Along each arm, per radial pixel: the flux in a strip
   ±`--width` px across the arm, minus the median of two side strips
   `--bg-in`…`--bg-out` px on either side (removes the halo and sky). The
   radii run from 0.6 × k × the band's blue edge to 1.35 × k × its red edge
   (k = `--k`, 107 by default), within 12–420 px.
3. **Halo units.** Each profile is divided by the star's halo level: the
   median of the annulus 20–30 px per µm of the filter pivot (F062:
   12.6–18.9 px, F213: 42–64 px), sky subtracted. Stars of different
   brightness then share one scale. The scale between filters is only
   approximate, because the halo is measured at a different radius in each
   filter.
4. **SCA means.** Per SCA, arm and feature (both arms pooled):
   inverse-variance weighted mean over the stars, clipped at 4σ around the
   median (σ = the larger of the star's error and the star-to-star
   scatter). Bins far off in one star (a neighbour, a crossing spike) are
   dropped from that star first.
5. **Radius scale.** For each feature and filter, the all-SCA profile is
   smoothed (5 px) and its red edge found: the radius where it falls to
   half its in-band level. k = red edge / the band's red half-maximum
   wavelength, with a bootstrap error over stars. The weighted mean over
   filters (those with k to 5 %) sets the λ = r / k axis of the plots.
   Feature strengths are sums between the measured blue and red edges (or
   the band × k when an edge is not found).
6. **Angles.** The arm angles are fixed (`--angles` to change them). Each
   SCA's stacked image (median of its 40 brightest stars, minus a ring
   mean) is also searched ±4° around each arm, and the angle with the
   brightest arm is reported (`stack_angle_*` in the summary; not used).

## Options

| Option | Default | What it means |
| --- | --- | --- |
| `--program`, `--execution-plan`, `--pass`, `--exposure`, `--filter`, `--visit-id`, ... | | Which exposures (the usual MAST filters; at most 4 per search) |
| `--l2-dir PATH` | | Read local `*_cal.asdf` instead of MAST |
| `--scas` | all | e.g. `1,10` or `1-6` |
| `--filters` | all | Keep only these filters (client-side), e.g. `F062,F158` |
| `--out-dir` | (required) | Output folder |
| `--workers` | 2 | SCA files read and measured at once (threads, ~0.6 GB each) |
| `--min-sat` | 4 | Saturated pixels for a star |
| `--width` | 3 | Half width (px) of the strip along each arm |
| `--bg-in`, `--bg-out` | 5, 9 | Side strips for the background (px from the arm) |
| `--k` | 107 | Starting radius scale (px/µm): sets the radii extracted |
| `--angles` | 60,240,0,180 | Arm angles A1,A2,B1,B2 (deg) |
| `--star-plots` | 24 | Brightest stars per SCA file drawn in `stars/` (0 = none) |
| `--replot` | | Only combine, tabulate and plot the saved `spectra_*.npz` |

## Outputs

| File | What it holds |
| --- | --- |
| `grating_stars.csv` | One row per star: position, saturated pixels, halo, sky, flags (`center_blob`, `norm_shifted`, `no_halo`, `no_arm`), per arm coverage / used / strength / SNR, per feature strength / SNR |
| `grating_sca_summary.csv` | One row per filter × SCA: stars found, usable, detected at SNR ≥ 3 per feature, arm angles (used and measured on the stack), feature strength ± error, blue/red edges and k |
| `grating_sca_spectra.csv` | SCA means per filter, SCA (0 = all SCAs) and arm or feature: r, λ, weighted mean, error, median, number of stars |
| `grating_dispersion.csv` | Per feature and filter: band edges, feature edges (px) ± bootstrap error, k; the `all` row = weighted mean k |
| `spectra_{FILTER}.npz` | Every star's profiles and errors, the star table, the stacked images (for `--replot`) |
| `grating_mosaic_{FILTER}.png` | 18 panels in focal-plane layout: single stars (thin) and the SCA mean (thick, ±1σ) of both features vs λ |
| `sca/grating_{FILTER}_sca{NN}.png` | One SCA: stacked residual image with the arms marked, and each arm's spectra |
| `stars/grating_{FILTER}_sca{NN}_stars.png` | The brightest stars one by one: residual stamp + the four arms vs r |
| `grating_all_filters.png` | All-SCA mean per filter vs λ, and the same divided by the filter throughput |
| `grating_dispersion.png` | Feature edges (px) vs band edges (µm) with r = k λ, and the profiles with the edges marked |
| `grating_stats.png` | Filter × SCA tables: saturated, usable, feature A / B at SNR ≥ 3 |

## Results: 1043 EP3 pass 1, exposure 2 (2026-10-20)

All 8 filters, 18 SCAs (144 files): 10,288 saturated stars, 9,541 usable.
Feature A at SNR ≥ 3 in 2,859 of them, feature B in 2,119; from 768 / 463
in F062 down to 57 / 68 in F213.

- **Feature A follows r = k λ.** Its red edge sits on one line through
  the origin from F062 (80 px) to F213 (≈ 247 px): k = 104.8–107.3 px/µm
  in F062, F087, F106, F129, F158, F184, F213 (F146, the wide filter,
  101.5); weighted mean 105.9 ± 0.2 px/µm (filter-to-filter scatter 1.8).
- **A has a tail inward.** The streak starts well inside k × the band's
  blue edge (F106: from ≈ 60 px, not 100). In every filter from F087 to
  F213 the inner part fits the filter band at k ≈ 70–77 px/µm: a second,
  weaker component (0.7 × the main k), or a spread of grating periods.
- **Feature B** is weaker (about a third of A in F062), broader, and its
  red edge is noisier: k ≈ 118–125 in F062–F184, 104 in F213, 98 in F146.
  It runs along the detector rows (0°/180°); narrow peaks at fixed radii
  (≈ 135, 190, 300 px) in several filters look like something else.
- **Field dependence.** A's in-band strength in F062 is 12–14 halo units
  on most SCAs, but 5–8 on SCAs 4, 6, 12, 18 (and 9–10 on 10, 17).
- **Angles.** On the stacks: A1 60.6° ± 0.5, A2 240.7° ± 0.5 (92–93 of 144
  SCA files measured), B1 0.0° ± 0.6, B2 180.1° ± 0.6 (about 40).
- **Checked on a synthetic image** with streaks injected at k = 104 and
  120: recovered k = 104.1 and 120.3, amplitudes within 10 %.

## Things to know

- Reading is the slow part: the 144 files took 5 min from page cache and
  45 min from local disk here (2 threads); expect ~30 s per file from MAST.
  Peak memory 1.7 GB with `--workers 2`.
- Bright stars carry the signal: the SCA mean is an inverse-variance mean,
  so on SCAs where the brightest stars sit near other bright stars it can
  be noisy (F158 SCAs 1, 6, 14). Capping the weights made every SCA worse.
- Below ~45 px the side strips reach the neighbouring diffraction spikes
  (12–14° away), so the inner end of F062's profile goes negative.
- The halo-unit scale between filters is approximate (step 3).
- Repeated exposures of one pointing are measured separately; the star
  counts then count the same star more than once.
