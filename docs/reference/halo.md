# Removing saturated-star halos: `roman-halo`

A saturated WFI star throws a bright halo, diffraction spikes (often doubled)
and grating streaks hundreds of pixels across the SCA (issue #170). In
1055 SCA 9 the brightest star (F146, 6,739 saturated pixels) still lifts
the ring median by 0.5 sky σ at 600 px, and its spikes cross the whole
SCA. `roman-halo` models each saturated star's light empirically, star by
star, and subtracts it down to the local background, keeping the field
sources. The point is cosmetic (mosaics, finding charts, faint sources next
to bright stars); the per-star profiles it writes are a first look at how
far one common bright-PSF model could go.

Back to the [docs index](../README.md).

---

## Run it

```bash
# 1055 (M13 field) SCA 9, exposure 1 of observation 3 (F146), from MAST
roman-halo --program 1055 --execution-plan 1 --pass 1 --observation 3 \
    --exposure 1 --scas 9 --out-dir halo_1055

# The same from local L2 files (roman-asdf), every filter downloaded
roman-asdf --program 1055 --execution-plan 1 --pass 1 --observation 3 \
    --exposures 1 --scas 9 --output-root /data/roman
roman-halo --l2-dir /data/roman/01055/l2 --program 1055 --scas 9 --out-dir halo_1055
```

In Python, on arrays you already have:

```python
import roman_halo
res = roman_halo.remove_halos(data, dq)     # data in DN/s, dq the L2 DQ array
clean, model = res['clean'], res['model']   # res['stars']: one dict per star
```

## How it works

Per SCA: the saturated stars are the 8-connected groups of at least
`--min-sat` SATURATED pixels (as in `roman-psf-grating`). A blob within
3 r_sat of a star ten times larger is a piece of it (a saturated spike or
ring), not a star. r_sat = √(n_sat / π). Stars are modelled brightest
first. Each pass (`--iterations`, default 2) refits every star on the image
minus all the other stars' models.

Per star:

1. **Centre** from the point symmetry of the unsaturated wings.
2. **Background**: a plane fitted (clipped) to the ring r_cap … r_cap + 40
   px, where r_cap = `--extent` × r_sat (60, within 40–3000 px). A large-scale
   gradient (cluster light, sky) stays in the image.
3. **Polar image**: bilinear samples on rings 1 px apart, `--arc-px` (0.5)
   px apart along each ring. Bad DQ pixels and other stars' saturated
   cores are left out.
4. **Model** = ring profile + angular term.
   - Ring profile: the clipped median of each ring.
   - Angular term: the polar image minus the ring profile, median-filtered
     **along r only** (`--smooth-r` 21 px; `--smooth-frac` 0.1 × r near the
     core, where spikes ripple along r). Spikes and grating streaks are
     radial, so they stay sharp; compact sources do not get in. Smoothing
     across angles too blurred the spikes and left ±residuals along them.
   - Field sources are masked and the model refitted, twice. A source is a
     sample `--src-sigma` (3) above a full-length radial median, alone or
     in a ~3 × 4 px box (faint galaxies), and also above the model's own
     level there. That last condition keeps spike ripples and halo lobes,
     which are smaller than the spike or halo itself, from being taken for
     sources. The mask is grown by `--src-grow` (3) px.
   - The angular term is shrunk by A² / (A² + s²). Here s is its noise,
     estimated from differences between neighbouring rings, so where there
     is no structure the model adds no noise. The ring's own scatter is
     dominated by real structure near the core and over-subtracted the
     halo by ~0.5 % at 2–6 r_sat.
5. The model is tapered to zero over the last 20 % of r_cap, mapped back to
   the pixels from the inner radius (the first ring with half its samples
   good) to r_cap, and subtracted. Pixels inside the inner radius are NaN in
   CLEAN (`--core-fill sky|keep` to change).

## Options

| Option | Default | What it means |
| --- | --- | --- |
| `--program`, `--observation`, `--exposure`, `--visit-id`, `--l2-dir`, ... | | Which files (the usual selection; MAST or local L2) |
| `--scas`, `--filters` | all | e.g. `--scas 9`, `--filters F146,F213` |
| `--out-dir` | (required) | Output folder |
| `--workers` | 1 | SCA files at once (threads) |
| `--min-sat` | 4 | Saturated pixels for a star |
| `--extent`, `--r-min`, `--r-max` | 60, 40, 3000 | Model out to r_cap = extent × r_sat, within these px |
| `--arc-px` | 0.5 | Sample spacing along a ring (px) |
| `--smooth-r`, `--smooth-frac` | 21, 0.1 | Radial median window: px, and at most this × r |
| `--smooth-theta` | 1 | Angular median window (samples; > 1 blurs spikes) |
| `--src-sigma`, `--src-grow` | 3, 3 | Field-source masking: threshold, and px grown around |
| `--iterations` | 2 | Passes over the stars |
| `--floor` | 0.05 | r_halo = where the ring median falls below this × sky σ (reported only) |
| `--core-fill` | nan | Pixels inside the inner radius in CLEAN: `nan`, `sky`, `keep` |
| `--star-plots` | 6 | Brightest stars per SCA drawn in `{tag}_stars.png` |
| `--no-fits` | | Skip the FITS files (plots and tables only) |

## Outputs

tag = `{visit_id}_{exposure}_{filter}_sca{NN}`

| File | What it holds |
| --- | --- |
| `{tag}_halo.fits` | CLEAN (data − model), MODEL (DN/s), MASK (1 modelled, 2 core), each with the SCA's SIP WCS |
| `{tag}_halo.png` | Whole SCA before / model / after (same stretch), r_halo circles |
| `{tag}_stars.png` | The brightest stars: before and after stamps, ring median before and after vs radius (sky σ) |
| `halo_stars.csv` | One row per star: centre, n_sat, r_sat, r_in, r_halo, r_cap, background plane, sky σ, level at 10 r_sat, and per zone (inner 1–3, mid 3–10, outer 10–30 r_sat) the rms of the 1-px ring medians and the fraction of pixels above 3σ, before and after |
| `halo_profiles.csv` | Ring medians (DN/s above the plane) before and after, in log-spaced bins per star |
| `halo_profiles.png` | Every star's profile divided by its value at 10 r_sat vs r / r_sat, per filter |

## Results: 1055 SCA 9, exposure 1 of observations 1, 2, 3, 14 (2026-10-21)

One file each in F213, F087, F146 and F158: 46 saturated stars, all
modelled, 4 min for the four files (local L2, `.venv-scratch`).

The brightest star (one star, n_sat 1,465–6,739, r_sat 22–46 px, r_cap
1,300–2,800 px), ring-median rms in sky σ and pixels above 3σ:

| Filter | 1–3 r_sat | 3–10 r_sat | 10–30 r_sat | > 3σ at 10–30 r_sat |
| --- | --- | --- | --- | --- |
| F087 | 2701 → 36 | 91 → 0.57 | 2.77 → 0.067 | 20 % → 1.4 % |
| F146 | 1523 → 5.6 | 49 → 0.29 | 1.84 → 0.073 | 13 % → 1.2 % |
| F158 | 2402 → 69 | 84 → 0.49 | 2.58 → 0.071 | 19 % → 1.2 % |
| F213 | 1642 → 23 | 61 → 0.32 | 1.68 → 0.044 | 12 % → 0.5 % |

The > 3σ fraction after includes the field sources, which are kept.
Over all 46 stars (median): 695 → 86, 91 → 7.0 and 3.3 → 0.13 sky σ.

- **Down to the background beyond ~3 r_sat.** Beyond ~100 px from the
  brightest star the clean image is flat to < 0.1 sky σ per ring, and the
  spikes are gone out to r_cap.
- **Inside 3 r_sat** 0.4–3 % of the halo is left, as spike edges and
  ring-like ripples (the PSF changes faster with r there than a radial
  median follows). This is where a real bright-PSF model is needed.
- **One profile shape.** Divided by its value at 10 r_sat, every star's
  ring profile follows ≈ r⁻³ from 2 to 60 r_sat, in every filter, to
  ~±30 % (`halo_profiles.png`). F146 has a flatter tail beyond 20 r_sat in
  some stars (neighbouring halos, cluster light).
- **Synthetic check** (r⁻³ halo with lobes + 8 spikes + 400 point sources
  and small galaxies, 2048²): clean − truth median within ±0.01 DN/s and
  rms equal to the noise (0.140) from 60 px out. Injected sources keep
  0.96 (60–200 px from the star) and 1.00 (200–900 px) of their flux;
  galaxies with σ = 4 px keep 0.94.

## Things to know

- **Spikes beyond r_cap stay.** The brightest stars' spikes run past r_cap
  (60 r_sat) to the SCA edge; raise `--extent` (or `--r-max`) to take them
  too. Halos of stars just off the SCA are not modelled (no saturated
  core on the SCA).
- **Very narrow spikes** (F146, 1–2 px) leave a faint ± line along their
  centre: resampling into polar coordinates and back blurs them by ~1 px.
- **Large bright galaxies** inside the halo can still leave a faint,
  radially smeared imprint in the model (a few % of their flux); the
  synthetic σ = 4 px galaxies lose ~6 %.
- **Inside the inner radius** (the saturated core) nothing is modelled:
  NaN in CLEAN by default.
- **Cost:** 40–100 s per SCA file with one star of r_sat 30–46 px
  (r_cap 1,800–2,800 px; most of it is that star); small stars take
  seconds. Memory was not measured; it grows with the brightest star's
  r_cap (arrays of the (2 r_cap)² box).

## Next steps toward a bright-PSF model

The per-star models already contain everything a library would need: the
profiles collapse onto one shape, and the angular term is mostly the
spikes and streaks. A stacked polar template per filter and SCA region
(scaled per star by its level at 10 r_sat, the measured `roman-bright-psf`
spike geometry from PR #72) would let the model reach inside 3 r_sat with
less noise, and would fit stars whose halo is mostly off the SCA.
