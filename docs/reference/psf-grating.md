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

Back to the [docs index](../README.md). For one bright star, the clean
spectrum and the template comparison: [grating-spec.md](grating-spec.md).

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

### On SLURM: one array task per SCA file

Use the same selection arguments in every step. `--count` lists the files
once and saves them to `OUT/files.json`; the array tasks read that list
instead of searching MAST (hundreds of tasks searching at once got HTTP
429s). Each task writes `OUT/parts/part_NNNNN.npz` and skips a part that
already exists.

```bash
ARGS="--program 1043 --execution-plan 3 --pass 1 --exposure 2 --out-dir grating_1043"
N=$(roman-psf-grating $ARGS --count | tail -1)            # 144 here
J=$(sbatch --parsable --array=0-$((N-1))%40 --cpus-per-task=2 --mem=8G \
      slurm/run_tool.sbatch roman-psf-grating $ARGS --slurm-array)
sbatch --dependency=afterany:$J slurm/run_tool.sbatch roman-psf-grating $ARGS --merge

# Optional second pass: one angle per SCA from all filters (step 6 below)
roman-psf-grating $ARGS --fit-sca-angles                 # -> grating_1043/angles.json
A="$ARGS --angles-file grating_1043/angles.json"          # parts go to parts_sca_angles/
J=$(sbatch --parsable --array=0-$((N-1))%40 --cpus-per-task=2 --mem=8G \
      slurm/run_tool.sbatch roman-psf-grating $A --slurm-array)
sbatch --dependency=afterany:$J slurm/run_tool.sbatch roman-psf-grating $A --merge
```

To write the results straight to a Mountpoint-S3 folder (it can't rename
files), add `--work-dir LOCAL_DIR` to every step: `files.json`, `parts/`
and `angles.json` go there (`angles.json` is also copied to `--out-dir`),
and the merged spectra, tables and plots go to `--out-dir`. Use the same
`--work-dir` in all steps.

Both merges write the same output names in `--out-dir`: copy the first
result aside before the second merge if you want to compare. Run one pass
per output folder (stars are averaged over everything in the folder).

## How it works

1. **Stars.** Connected groups (8-neighbour) of at least `--min-sat`
   SATURATED pixels. The centre is the blob centroid refined by point
   symmetry of the unsaturated wings (log intensity, annulus just outside
   the core). Pixels with a bad DQ bit (`roman_fits.STACK_BAD_BITS` or
   SATURATED) are not used, nor are pixels within 2.5 √n_sat + 6 px of
   another saturated star.
2. **Profiles.** Along each arm, per radial pixel: the flux in a strip
   ±`--width` px (4) across the arm, minus a background. Default
   (`--bg-mode ring`): at each radius, the median of the whole circle
   around the star (removes halo + sky; spikes and streaks are a small
   part of the circle). `--bg-mode box`: one level per arm, the mean of the strip itself over
   the last `--bg-box` (20) radii of the profile, beyond the feature; noise
   from the pixel scatter in that box; the arm is dropped when < 60 % of
   the box is usable. `--bg-mode side` = the earlier per-radius median of
   side strips `--bg-in`…`--bg-out` px from the arm. The
   radii run from 0.4 × k_A × the band's blue edge (`--r-min-frac` changes
   the 0.4, `--r-min` sets a radius in px) to 1.35 × k_B × its red edge
   (k_A = `--k`, 375 by default; k_B = `--k-b`, 592; both from the 1028 F129
   calibration below), within 12–1500 px (`--r-max` goes further).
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
6. **Angles.** Each SCA file's stacked image (median of its 40 brightest
   stars, minus a ring mean) is averaged with its 180° rotation (an arm
   and its mirror are one line) and searched ±4° around A1 and B1
   (nominal or `--angles`); the brightest angle at ≥ 5σ is used for that
   file, with A2 = A1 + 180°, B2 = B1 + 180° (`--no-fit-angles`: nominal).
   The angle is a detector property, so `--fit-sca-angles` instead adds up
   the angle profiles of every file of an SCA (all filters, each over its
   own band radii) and writes one A and one B angle per SCA to
   `angles.json` (A kept at ≥ 5σ, B at ≥ 8σ, else nominal);
   `--angles-file` then extracts every file of that SCA with them.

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
| `--width` | 4 | Half width (px) of the strip along each arm |
| `--bg-mode` | ring | `ring` = full-circle median per radius; `box` = strip mean over the last `--bg-box` radii; `side` = side strips per radius |
| `--spike-center-min` | 200 | Stars with at least this many saturated px get their centre from where their 12 diffraction spikes cross (each spike fitted as a line, least squares; kept if the lines scatter ≤ 1.5 px and the shift ≤ 10 px; flags `spike_center` / `spike_center_failed`, columns `spike_rms`, `spike_lines`); 0 = off |
| `--halo-term` | none | Also subtract α × the star's halo profile (ring median − sky), α fitted per arm beyond 1.1 × k × the red edge (`red`) or also inside 0.9 × k × the blue edge (`outside`); `halo_alpha_*` in grating_stars.csv. Tested on one bright star (1054 F106): over-subtracts strongly inside r ≈ 60 px, so the light outside the band does not follow the halo shape |
| `--bg-box` | 20 | Length (px) of the end-of-profile background box |
| `--bg-in`, `--bg-out` | 5, 9 | Side strips for `--bg-mode side` (px from the arm) |
| `--k`, `--k-b` | 375, 592 | Starting radius scale of features A and B (px/µm): set the radii extracted and the in-band windows. The 1043 runs before 2026-10-22 used 107 (the inner streaks) |
| `--r-min-frac F` | 0.4 | Inner end of each filter's profiles = F × k_A × the filter's blue edge, so it scales with the filter. 0.47 = the `--r-min 200` used on 1028 F129, carried to the other filters |
| `--r-min`, `--r-max` | | Inner / outer end in px, the same for every filter (`--r-min` wins over `--r-min-frac`) |
| `--traces [MIN_SNR]` | off | Also write the per-star traces (see Outputs), for stars whose feature SNR ≥ MIN_SNR (default: every used arm). Works with `--replot` |
| `--angles` | 60,240,0,180 | Arm angles A1,A2,B1,B2 (deg) |
| `--check-plots` | 2 | Strip-check pages per SCA file in `check/` (stars spread over the brightest quarter; 0 = none) |
| `--check-at X,Y` | | Also a check page for the saturated star nearest this detector position (repeatable) |
| `--star-plots` | 24 | Brightest stars per SCA file drawn in `stars/` (0 = none) |
| `--no-fit-angles` | | Use the nominal / `--angles` values, no per-file angle fit |
| `--count` | | List the files, save `files.json`, print N (array size 0..N−1) |
| `--work-dir DIR` | | Folder for `files.json`, `parts/`, `angles.json` (written by rename); default `--out-dir` |
| `--slurm-array`, `--task N` | | Measure file `$SLURM_ARRAY_TASK_ID` (or N) only, into `parts/` |
| `--merge` | | Join the parts into `spectra_*.npz`, then combine and plot |
| `--fit-sca-angles` | | Per-SCA all-filter angles from `parts/` → `angles.json` |
| `--angles-file JSON` | | Use those per-SCA angles; parts go to `parts_sca_angles/` |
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
| `check/check_{FILTER}_sca{NN}_star{N}.png` | One star: residual image with each arm's strip outlined, each arm's strip straightened (r along, d across, strip edges in orange) and its extracted profile. With several exposures per filter the name holds the exposure label instead of the filter |
| `stars/grating_{FILTER}_sca{NN}_stars.png` | The brightest stars one by one: residual stamp + the four arms vs r |
| `grating_all_filters.png` | All-SCA mean per filter vs λ; divided by the filter throughput with a power law A λ^-p fitted over all filters; the ratio to that power law |
| `grating_powerlaw.csv` | Per feature: A at 1 µm, p ± error, points used (from the throughput-divided curves, clipped) |
| `traces/grating_traces_{FILTER}.csv.gz` | With `--traces`: one row per star × arm × radius, over each feature's edges ± 25 % of its width. Star: `label`, `sca`, `star`, `x_star`, `y_star` (0-based SCA pixels, x = column), `n_sat`, `halo` (DN/s), `sky`. Trace point: `arm`, `feature`, `angle_deg`, `r_px`, `lam_um` (= r / k of the run), `in_band`, `x_sca`, `y_sca`. Signal: `flux`, `err` (DN/s summed across the strip, background subtracted, per radial px), `flux_halo`, `err_halo` (÷ halo), `clipped` (1 = dropped from the SCA mean as an outlier) |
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

### Rerun with box background, width 4, fitted angles (2026-10-21)

Same 144 files, as a SLURM array (40 at a time, no MAST errors).

- **k is unchanged.** Per-file angles: A 105.3 ± 0.2 px/µm, B 112.2 ± 0.4.
  Per-SCA angles: A 105.7 ± 0.2, B 112.8 ± 0.3. Stars with A / B at
  SNR ≥ 3: 4,584 / 3,651 vs 4,564 / 3,647; median SCA strength A 11.2 vs
  11.6, B 4.0 in both.
- **Per-SCA angles (all filters).** A1 59.7–61.7° (S/N 10–66); the offset
  from 60° changes across the focal plane (≈ +1.1–1.7° on SCAs 2, 3, 6,
  9, 12; ≈ 0° on 16–18). B1 −1.0…+1.2° at 8–19σ on 16 SCAs (one file
  alone gives ~5σ); SCAs 6 and 14 stay at 0° (5σ).

### Width 1, ring background, per-SCA angles (2026-10-21)

The `box` background left the halo in the profiles (one constant per arm
can't follow it), which hid the filter bands; `ring` brings them back.
A: k = 105.5 ± 0.2 px/µm, F062–F213 within 105 ± 1.5 (F146 99.8).
B: k = 126.0 ± 0.4 (F062–F184 123–133; F213 no edge). B in the red
filters goes negative at its inner end (B sits in a part of the PSF
below the ring median there).

### Spike centring on bright stars (2026-10-21)

The centre from the saturated core is off by up to several px on bright
stars (the core is lopsided), and a strip ±1–2 px wide then misses the
streak. Measured where the 12 spikes cross: 1055 F087 (1,450 saturated
px) 0.87 px (by hand 0.85 ± 0.15; the grating arms cross 1.03 px off, so
the streaks start at the PSF center); 8 brightest Gaia stars in the output tree
(G 2.7–5.0): shifts 0.1–6.5 px, line scatter 0.12–1.3 px; 1083 F213
(G 4.7): A arms from ±5 px off the strip to centred.

### The outer streaks: 1028 calibration and 1043 rerun (issue #175, 2026-10-22)

The streaks studied above (k ≈ 105) are an inner feature. The ones that
are clean spectra on a bright star sit about 3.5× further out (Maxime
Rizzo, 1028 F129). Steps:

```bash
# 1. calibrate on 1028 EP14 P17 SCA 1 (11 UMi, F129, 24 exposures)
roman-asdf --program 1028 --execution-plan 14 --pass 17 --scas 1 --output-root L2ROOT
roman-psf-grating --l2-dir L2ROOT/01028/l2 --program 1028 --scas 1 --r-min 200 \
    --angles 60.7,240.7,0,180 --no-fit-angles --bg-mode side --width 5 --bg-in 8 --bg-out 12 \
    --traces --out-dir g1028_p17_sca01
# 2. 1043 EP3 pass 1 exposure 2, all filters, same strip; r-min scaled per filter
roman-psf-grating --l2-dir L2ROOT/01043/l2 --program 1043 --exposure 2 --r-min-frac 0.47 \
    --angles 60.7,240.7,0,180 --no-fit-angles --bg-mode side --width 5 --bg-in 8 --bg-out 12 \
    --traces 3 --workers 1 --out-dir g1043_ep3p1e2
```

- **1028 F129:** A between r = 421.7 and 542.9 px, B between 664.4 and
  856.1 px (half-level edges, ±0.02–0.06 px over the 996 star × exposure
  rows). Both edges give the same k: A 373.2 (blue) / 374.4 (red) px/µm,
  B 588.0 / 590.4. So r = k λ through the origin, and in every filter A
  lies at 374 × the band and B at 590 × the band: F062 A 184–285 px,
  B 290–450; F213 A 739–866, B 1166–1368. `--r-min 200` on F129 is
  0.47 × k_A × its blue edge, hence `--r-min-frac 0.47` for all filters
  (F062 from 86 px, F213 from 346 px).
- **1043 A, one exposure per filter** (144 files, 10,153 saturated
  stars): found where 1028 puts it in F062, F087, F106 and F129. Both
  edges are at k = 372–389 px/µm. In-band level over the off-band level
  is 14–27σ (robust). F146 to F213 show nothing (≤ 1.5σ).
- **1043 B:** not detected in any filter. Its all-SCA mean is dominated
  by narrow peaks at the same radius in several filters (r ≈ 690 px on
  the B arms in F087, F106, F129 and F146), so they are not grating light.
- **Red filters: the angle is not the whole story.** On the brightest star
  (SCA 17, 2,060 saturated px in F087) the A streak sits 3 px off the
  60.7° line at r ≈ 330 px (F087) and about 5 px off at r ≈ 600 px
  (F158), on both arms, about −0.5°. A ±5 px strip then starts to lose
  it beyond r ≈ 600 px. But F158 rerun with a ±9 px strip (side
  background 12–16 px) still shows nothing (−1.0σ against −1.1σ). So per
  exposure the red filters are mostly short of signal: fewer saturated
  stars (F184 778, F213 638 vs ~1,250), larger radii where each star's
  light is spread thinner, and an efficiency that falls roughly as λ^−2.
  Per-SCA angles at these radii are still worth fitting: a fit with 8
  stars per SCA on F087 alone was not significant (1–3σ), and the
  stacked images are too small (±300 px) to reach the outer radii.
- **Projecting out other filters (1-D prototype, not in the tool).** Per
  star and arm, the target filter's profile minus a least-squares
  combination of the same star's profiles in filters with no A or B
  light at those radii, fitted off band. On 1043 this did not lower the
  per-star in-band scatter (F087 A 2.67 → 2.61 halo units, F129 A
  3.26 → 3.37). It also took 10–65 % of the in-band level with it. Each
  filter's r grid starts at its own inner radius, so most targets have
  no clean reference covering their window. A 2-D version on the images
  is the better test (see the PR).

## Things to know

- Reading is the slow part: the 144 files took 5 min from page cache and
  45 min from local disk here (2 threads); expect ~30 s per file from MAST.
  Peak memory 1.7 GB with `--workers 2`.
- Bright stars carry the signal: the SCA mean is an inverse-variance mean,
  so on SCAs where the brightest stars sit near other bright stars it can
  be noisy (F158 SCAs 1, 6, 14). Capping the weights made every SCA worse.
- With `--bg-mode side`, below ~45 px the side strips reach the
  neighbouring diffraction spikes (12–14° away), so the inner end of
  F062's profile goes negative.
- In `box` mode a star whose arm leaves the detector before the last 20 px
  loses that arm. Neighbouring objects on a strip are not masked within a
  star; only the clip across stars removes them.
- The `--angles-file` pass reads every file again (~as long as the first).
- The halo-unit scale between filters is approximate (step 3).
- Repeated exposures of one pointing are measured separately; the star
  counts then count the same star more than once.
