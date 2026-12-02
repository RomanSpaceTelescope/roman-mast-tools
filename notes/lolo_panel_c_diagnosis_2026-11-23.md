# What is panel (c) of the pass 27 star money plot telling us? (2026-11-23)

Figure in question: [money_star_pass27_dumo.png](figures/lolo27_ped34/money_star_pass27_dumo.png), panel (c):
median aperture residual Δ/ΣP of all kept stars (18 SCAs, pass 27, F106, dumo) against lamp-off star flux F,
each (SCA, level) set to 0 on its faintest third. LED 300 dips to −0.07 % at F ≈ 100 DN/s and then rises.
LED 600 rises at the bright end. Neither the single-α nor the per-level-α power law follows the dip.

Question: is this a pedestal problem, a population of bad stars, or does another model explain it?

## Short answer

| hypothesis | test | result |
|---|---|---|
| Pedestal-shape error | split the stars by pedestal level (ΣP tercile) and by radius on the SCA (T2) | **No.** Same curve in every tercile and every radius bin; only offsets of ≤ 0.02 % |
| A subset of SCAs / stars | one curve per SCA (T1) | **No.** LED 300 residual is negative at 40–400 DN/s on **18/18** SCAs, with the same shape |
| Measured star flux (point-source response) changes between exposures | on2 − on1 within each level (T3b, T5) | Bright stars are stable to ≈ 0.05 % of F inside a level, so the star does not drift *within* the level |
| Persistence from the previous (brighter) lamp exposure | LED 300 is the only level taken right after a brighter one (LED 600). Fading persistence would make its two exposures differ (T5) | **Disfavoured.** on2 − on1 at LED 300 is flat (≤ 0.01 % ΣP) over the whole dip; the dip is identical in both exposures |
| Power law is the wrong shape, or the LED 300 fit is pulled | extra terms on top of the fitted model (T4) | `ε·F + γ·F·lnF` (a flux change plus a correction to α) removes most of the dip: Δχ² = 1745 at LED 300, 127 at 600, −32 at 1200 |

**So panel (c) shows a property of the LED 300 visit (015), not of the detector's CRNL and not of the
pedestal.** It is the same on every SCA and in both exposures of the visit, and LED 600/1200 don't have it
(their residual is ≤ 0.01 % ΣP everywhere). A true detector CRNL depends on the total rate, so it would
appear at every lamp level. This does not.

The best description so far: in the LED 300 visit, stars of 30–300 DN/s have ≈ **0.4 % less flux** in the
3 px aperture than in lamp-off (T3a), and the bright stars don't. The per-level power law then picks an α
that splits the difference. That gives the "dip, then rise" in Δ/ΣP. Panel (b)/(a) inherit it through the
joint fit, so the LED 300 level should come out of the headline CRNL (the 2026-11-22 note says the same).

## Flow of the tests

```mermaid
flowchart TD
  A[stars.csv per SCA, dumo, kept_joint] --> B[res = Δ − model_sum, /ΣP, faint third = 0]
  B --> T1[T1: one curve per SCA]
  B --> T2[T2: split by ΣP tercile and SCA radius]
  B --> T3[T3: res and on2−on1 in % of star flux]
  B --> T4[T4: fit extra terms ε·F, γ·F·lnF, δ·F·ln²F]
  A --> T5[T5: res vs on2−on1 per level, with exposure order]
  T1 -->|18/18 SCAs same| X[not a population]
  T2 -->|curves overlap| Y[not the pedestal]
  T5 -->|on2−on1 flat| Z[not fading persistence]
  T4 -->|ε + Δα captures dip| W[LED 300 visit-specific flux change]
```

## Things that came up

- **Exposure order** (pass 27, from `lolo_files.csv`): off (08:27, 08:30), LED 60, LED 600 (08:39, 08:42),
  **LED 300 (08:46, 08:48)**, LED 1200 (08:52, 08:54). LED 300 is the only level that follows a brighter one.
  Persistence is the obvious suspect, but T5 argues against it. A persistence with a time constant much longer
  than 3 min would still be possible, because it would hardly change between the two exposures.
- **PSF width per level** (fit.json `width_change`, measured against lamp-off; per the 2026-11-22 note it reads
  about ×0.2 of the true change): LED 600 +0.0045 (> 0 on 18/18 SCAs), LED 1200 +0.0034 (17/18), **LED 300 −0.0004
  (10/18 negative)**. LED 300 is the odd one out here as well, but a width change scales with F and does not
  by itself make the bright end come back.
- The faint end of T3 (% of F) blows up as ΣP/F: that is the faint-third re-centring and lamp drift, not stars.

## Suggested changes to the money plot

1. Panel (c): plot the residual **after the fit** (data − model), not data with model lines on top. Show
   LED 600/1200 as the "CRNL works" levels and LED 300 in grey with the label "visit 015, follows LED 600:
   visit-specific, see note". The T1 figure (18 thin lines + the median) is a good model for it.
2. Headline α from LED ≥ 600 only (already listed as a next step).
3. Same T1/T5 for pass 34 (its LED 300 dip is 3× deeper). If the order is different there and the dip still
   shows, that also rules out "follows a brighter exposure".

## Commands

```bash
cd ~/roman-mast-tools; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
# T1–T4 (mem-med, 2 CPU, 24 GB, 1 h): job 59069 (plots OK, JSON crash), rerun 59070
sbatch scripts/lolo34/panel_c_diagnose.sbatch s3-nexus/01024/lolo27_hybrid_dumo notes/figures/lolo27_ped34/panelc dumo
# T5 persistence test, same resources: job 59071
sbatch scripts/lolo34/panel_c_persistence.sbatch s3-nexus/01024/lolo27_hybrid_dumo notes/figures/lolo27_ped34/panelc/T5_persistence.png dumo
```

## Figures

| file | what it shows |
|---|---|
| [T1_per_sca.png](figures/lolo27_ped34/panelc/T1_per_sca.png) | **money plot**: residual after the per-level fit, one line per SCA; LED 300 dip on all 18 |
| [T2_pedestal_radius.png](figures/lolo27_ped34/panelc/T2_pedestal_radius.png) | split by ΣP tercile and SCA radius: curves overlap, so not the pedestal |
| [T3_flux_units.png](figures/lolo27_ped34/panelc/T3_flux_units.png) | residual and on2 − on1 in % of the star's flux |
| [T4_models.png](figures/lolo27_ped34/panelc/T4_models.png) | extra terms on top of the power law; ε·F + γ·F·lnF captures most of the dip |
| [T5_persistence.png](figures/lolo27_ped34/panelc/T5_persistence.png) | residual vs on2 − on1 per level, labelled by the level taken before it |

Numbers: `figures/lolo27_ped34/panelc/summary.json`.

## Follow-up: why do the LED 600 (orange) points rise at the bright end?

The per-level α fits the rise (T1: LED 600 residual after its own fit ≤ 0.01 % ΣP), so the question is what
that α is made of. Three facts say it is not detector CRNL:

1. **The sign changes between lamp levels.** Per-level star CRNL (median over 18 SCAs, % per 4.4 dex):
   LED 600 **+0.47** (> 0 on 18/18 SCAs), LED 1200 −0.31 (> 0 on 5/18), LED 300 −0.91 (4/18). A power-law
   detector CRNL is a single number for the whole detector. It cannot be positive at 600 and negative at
   1200 on the same SCAs.
2. **The bright stars *measure* brighter and wider in the LED 600 images.** The stamp decomposition in fit.json
   (`star_residuals`: flux change, size change and α − 1 fitted together per flux bin), median over SCAs:

   | level | F ≈ 330 DN/s: flux change | F ≈ 870 DN/s: flux change | size change (bright bins) |
   |---|---|---|---|
   | 300 | −0.11 % (> 0 on 4/18) | +0.11 % (17/18) | −0.001 … +0.001 |
   | **600** | **+0.21 % (18/18)** | **+0.26 % (18/18)** | **+0.003** |
   | 1200 | +0.07 % (12/18) | +0.01 % (10/18) | +0.002 |

   A flux gain ε·F adds ε·F/ΣP to Δ/ΣP. That grows linearly with F, which is the orange rise. The
   per-level fit then reads it as positive CRNL.
3. **The two LED 600 exposures disagree by the same amount.** In T5, on2 − on1 for LED 600 reaches
   +0.044 % ΣP in the brightest bin, about the size of the orange rise there (+0.06 %). The measured bright-star
   aperture flux (not the star) is not stable from one exposure to the next at this level.

So the orange rise is the same kind of thing as the LED 300 dip. The stars are constant; the **telescope +
detector response to a point source** changes by a few tenths of a percent between visits (PSF width / focus,
guiding jitter, pointing, or a detector response change), with a measurable PSF size change, and differently
per visit (LED 300: 30–300 DN/s stars lose aperture flux; LED 600: bright stars gain it). A single power law absorbs it as a
spurious α. The 2026-11-22 difference-PSF result (bright stars +ε·F/P, centre pixel dips) says the same.
Caveat: the per-bin decomposition is degenerate between flux change, α and offset, so treat the faint-bin
values (F < 50) as unreliable. The bright-bin signs are consistent on 18/18 SCAs.

**For the money plot:** label the panel "point-source response changes between visits; this is not CRNL". Use the stamp
fit's flux change / size change per level as an extra panel or inset. A CRNL headline should come from a
fit that has a per-visit flux-change and width term (the `--recenter` machinery already fits shift; it
would need width + flux).

**Wording (2026-11-23):** "flux change" in fit.json and in this note means the *measured* aperture flux of a
constant star, i.e. a change in the point-source response (optics, guiding, detector), never the star itself.
How to tell the causes apart:
- guiding: per-visit noise-equivalent angle (NEA) from FAC telemetry (`roman-nea`) for visits 012–016;
- optics / focus: does the size change follow position on the focal plane (a pattern across SCAs) or is it
  the same everywhere (jitter)?
- detector: a response change driven by the lamp charge should grow steadily with lamp level; LED 300 / 600 /
  1200 don't (−, +, ≈0).

## What changes the point-source response? Guiding and focal-plane checks (2026-11-23)

Script `scripts/lolo34/response_cause.py` (one EDB query of `WFIF_FAC_EPSILON/DELTA/ZETA` over 08:25–09:00
via `roman_nea.query_fac`, then per-exposure std = NEA and mean; plus per-SCA `width_change`, bright-star flux
change (inverse-variance mean of the `star_residuals` bins with F ≥ 300 DN/s) and shift from fit.json).

```bash
cd ~/roman-mast-tools; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
# mem-med, 2 CPU, 24 GB, 1 h; job 59111 (~1 min)
sbatch scripts/lolo34/response_cause.sbatch s3-nexus/01024/lolo27_hybrid_dumo notes/figures/lolo27_ped34/response dumo
```

```mermaid
flowchart LR
  A[lolo_files.csv: start + exptime] --> B[EDB FAC 5 Hz, 9055 samples] --> C[NEA + mean per exposure]
  D[fit.json x 18 SCAs] --> E[width, bright flux, shift per SCA x level] --> F[focal-plane maps]
  E --> G[fit width = c0 + tilt + radial]
  E --> H[same SCAs at every level?]
```

### Guiding: not the cause

| exposures | NEA ε (mas) | NEA δ (mas) | NEA ζ, roll (mas) |
|---|---|---|---|
| off ×2 (reference) | 10.4, 8.4 | 11.8, 9.9 | 87, 88 |
| LED 60 ×2 | 8.2, 8.2 | 9.2, 7.8 | 87, 88 |
| LED 600 ×2 | 8.0, 7.7 | 8.4, 7.2 | 94, 100 |
| LED 300 ×2 | 8.5, 8.0 | 7.0, 7.9 | 86, 91 |
| LED 1200 ×2 | 7.6, 8.2 | 7.3, 7.7 | 85, 93 |

- All lamp-on visits have the **same** jitter (7–9 mas, well under 0.1 px = 11 mas). LED 600 is not worse
  than LED 300 or 1200, so jitter can't make LED 600 the wide one. Mean attitude offsets are ≈ 1 mas.
- The lamp-off reference has slightly *more* jitter (≈ 10 mas). For an F106 PSF with σ ≈ 45 mas that makes
  every lamp-on image ≈ 1 % *narrower* than off (true width; ≈ −0.002 in the fit's ×0.2 units). That's a
  small common offset of the wrong sign for 600/1200.
- Roll (ζ ≈ 90 mas rms) moves stars at the field edge by < 1 mas: negligible.
- Plot: [fac_timeline.png](figures/lolo27_ped34/response/fac_timeline.png) (the spikes are slews/settling between exposures, outside the exposure windows).

### Focal plane: a common offset per visit plus a fixed per-SCA pattern, no focus-like shape

[response_focal_plane.png](figures/lolo27_ped34/response/response_focal_plane.png) (money plot: rows = width, bright flux, shift x; columns = level):

- **Width:** at LED 600 / 1200 it is mostly one offset over the whole field (+0.0050 / +0.0032). A tilt plus a
  radial term across the focal plane reduces the SCA-to-SCA rms only from 0.0021 to 0.0019 (600), 0.0019 to
  0.0015 (300) and 0.0015 to 0.0014 (1200). There is no smooth field pattern, so it doesn't look like a
  focus change. The SCA-to-SCA scatter is still well above the errors (χ² 160–430 for 14 dof).
- **The per-SCA pattern repeats at every level.** SCA-by-SCA correlation of width between levels: 300–600
  r = 0.89, 300–1200 0.57, 600–1200 0.54. For bright-star flux: 0.74, 0.73, 0.81. Bright flux is highest
  on **SCAs 17, 18, 8** at every level. Those are the three SCAs with the clean positive CRNL in the
  2026-11-22 note, so that part of the pattern is plausibly real detector CRNL.
- **Shift:** the same on all SCAs (scatter ≤ 0.0006 px), +0.002 px (600), −0.006 px (1200). That is a tiny
  whole-field pointing offset, irrelevant for a 3 px aperture.
- **Wider goes with brighter.** Across SCAs within each level, width change and bright-star flux change
  correlate positively (r = +0.71 / +0.49 / +0.57 at 300 / 600 / 1200;
  [width_vs_flux.png](figures/lolo27_ped34/response/width_vs_flux.png)). Optical blur or jitter does the
  opposite: wider means *less* light in the aperture.

### What this means

The response change splits into two parts:

1. **Per visit, common to all SCAs:** width +0.005 at LED 600, +0.003 at 1200, ≈ 0 at 300; bright flux
   +0.25 % at 600, ≈ 0 elsewhere. Guiding doesn't explain it: same jitter in every lamp-on visit, and the
   wrong sign compared with lamp-off. A focus change is unlikely: no field pattern. It is also not
   monotonic in lamp level.
2. **Per SCA, fixed:** the same SCAs are wide or bright at every level. This looks like a property of the
   detector (17, 18, 8 = the positive-CRNL SCAs).

Because "wider" comes with "more aperture flux", the measured "width" is probably not a blur. It looks
more like extra signal around the star, for example a background- or charge-dependent change in how charge
is shared between pixels (IPC / brighter-fatter-like), or a local pedestal mismatch near stars. That would
be a detector effect after all, but not a power-law CRNL. Untested.

### Next checks

- Core vs wing split per level (`scripts/lolo34/core_wing_split.py`): is the LED 600 gain in the wings (an
  extra halo) or in the core?
- Look at the `local_offset` in the `star_residuals` bins per level: a local pedestal mismatch at the star
  would show there.
- Pass 34 (3 pointings, different order): repeat `response_cause.py`; if its per-visit offsets follow the
  lamp level rather than the visit, it's detector; if they follow the visit, something else changes.

## Three follow-up checks (2026-11-23, later)

```bash
cd ~/roman-mast-tools; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; R=s3-nexus/01024
# checks 1+2: stacked star stamps of pass 27 dumo (mem-med, 2 CPU, 24 GB); jobs 59130, then 59135 (model-free rings)
sbatch scripts/lolo34/stamp_profiles.sbatch $R/lolo27_hybrid_dumo/stamps notes/figures/lolo27_ped34/stamps_profile
# check 3: guiding + focal plane on pass 34 (3 pointings averaged per SCA); job 59131
sbatch scripts/lolo34/response_cause.sbatch $R/lolo34_pedref_no60_dumo notes/figures/lolo34_summary/response dumo '*6034*f106_p*'
# pass 27 rerun with the edited script (identical numbers): job 59132
```

```mermaid
flowchart LR
  S[stamps: R = on − off − P, T = off − sky, 15×15 px] --> K[stack R/F per level and flux bin]
  K --> C1[check 1: sums in rings r<0.5, 0.5–1.5, 1.5–3, 3–5, 5–7]
  K --> C2[check 2: level at r = 5–7 px = local pedestal offset]
  K --> X[shape fit a·T + w·W + c + e·B: T and B degenerate]
  P34[pass 34: order off,60,300,600,1200,3000] --> C3[check 3: NEA + per-SCA width/flux per level]
```

### A trap first: flux gain and CRNL look the same in a stamp

Inside r ≤ 5 px, the lamp-off star image T and the CRNL shape B (∂model/∂α) correlate at **r = 0.90–0.99**
(`corr_T_B` in `stamp_decomposition.csv`). A fit with both terms trades them against each other (LED 600 bright:
"flux −1.2 %, CRNL +1.5 %"). The shape alone cannot tell a flux-scale change of the star from CRNL. This also
applies to the per-star `flux_change` in fit.json, which is fitted without B and so contains whatever CRNL there
is. The fitted-shape panels ([radial_profiles.png](figures/lolo27_ped34/stamps_profile/radial_profiles.png),
[aperture_budget.png](figures/lolo27_ped34/stamps_profile/aperture_budget.png)) are kept only to show this.
The results below are model-free.

### Check 1: where in the star is the change? In the core and the first ring, not the wings

[core_vs_ring_and_offset.png](figures/lolo27_ped34/stamps_profile/core_vs_ring_and_offset.png) (left; money plot).
Residual R = on − off − P summed per ring, % of star flux, all 18 SCAs stacked (raw R: no CRNL model, no
faint-third re-centring):

| level, F (DN/s) | centre pixel | 0.5–3 px | 3–5 px | 5–7 px |
|---|---|---|---|---|
| LED 300, 30–100 | −0.11 | **−0.89** | −0.15 | −0.12 |
| LED 300, 1000–4000 | −0.07 | +0.07 | −0.08 | −0.05 |
| LED 600, 300–1000 | **−0.15** | **+0.24** | −0.03 | −0.00 |
| LED 600, 1000–4000 | **−0.21** | **+0.30** | −0.02 | −0.03 |
| LED 1200, 300–1000 | −0.12 | +0.10 | +0.01 | +0.04 |

- **LED 600 bright stars (the orange rise):** the centre pixel loses 0.15–0.21 % of the star's flux, and the
  pixels at 0.5–3 px gain 0.24–0.30 %. Net in the 3 px aperture: +0.08–0.09 % of F, the size of the orange
  rise. Beyond 3 px nothing changes. So light moves from the peak pixel into the first two rings, and the
  rings gain a bit more than the peak loses. It's a change in the PSF core, not a halo.
- **LED 300 faint and mid stars (the dip):** the deficit is in the first rings (0.5–3 px, −0.9 % of F at
  30–100 DN/s, −0.4 % at 100–300). The centre pixel hardly changes. For the bright stars at LED 300 nothing
  happens.
- LED 1200 has the same core-to-ring move as 600, at half the size, and it nets to about 0 in the aperture.

### Check 2: local pedestal offset at stars: too small to matter

Right panel of the same figure. The residual at r = 5–7 px is ≤ 0.005 % of the pedestal per pixel for
F < 300 DN/s. It goes to −0.035 % (LED 300) and −0.012 % (LED 600) for the brightest stars. Spread over the
28 px aperture, that is ≤ 0.03 % of F, 3–30× smaller than the ring changes above. Its sign is also negative
where the orange rise is positive. **A pedestal mismatch at the stars is not the cause.**

### Check 3: pass 34, where the levels come in increasing order

Pass 34 runs off, 60, 300, 600, 1200, 3000 (one visit per level, each with 3 pointings × 2 exposures), so
there is no "after a brighter exposure" step. Median over 18 SCAs, against pass 34's own lamp-off:

| level | width change (p1 / p2 / p3) | bright-star flux change (p1 / p2 / p3) | NEA ε / δ (mas, range) |
|---|---|---|---|
| off | – | – | 4.1–9.9 / 6.5–14.5 |
| 300 | −0.0043 / −0.0043 / −0.0021 | −0.20 / −0.15 / −0.25 % | 4.4–7.7 / 6.5–11.5 |
| 600 | −0.0096 / −0.0067 / −0.0054 | −0.21 / −0.08 / −0.29 % | 5.1–7.1 / 4.6–11.8 |
| 1200 | −0.0084 / −0.0064 / −0.0076 | +0.19 / +0.29 / +0.13 % | 4.5–7.8 / 5.5–15.0 |
| 3000 | −0.0215 / −0.0204 / −0.0216 | +0.18 / +0.22 / +0.02 % | 3.6–5.9 / 4.8–12.0 |

- **Guiding:** again the same in every lamp-on visit, and lamp-off is no better. It is not the cause in pass 34
  either.
- **Focal plane:** per-SCA errors are larger in pass 34 (shorter exposures); χ² of a constant ≈ dof (8.6–13
  for 14). No field pattern or per-SCA pattern can be seen above the noise, so it is one change over the
  whole field.
- **The three pointings agree.** The change is stable within a visit (≈ 6 min), as in pass 27.
- **Pass 34 PSFs get *narrower*** with lamp level (−0.003 → −0.021, steady with level, and so also with time).
  In pass 27 they got *wider* at 600 / 1200 (+0.005 / +0.003). Bright-star flux changes sign between 600 and
  1200 in pass 34, and between 300 and 600 in pass 27.

### What we know now

1. The point-source response change between visits is a **change in the PSF core**: peak pixel ↔ first
   rings (r ≲ 3 px), of order 0.1–0.3 % of the star's flux. Wings beyond 3 px and the local pedestal don't
   change. The 3 px aperture cuts through the region where light moves, so the aperture flux changes by a
   few × 0.01–0.1 % of F.
2. It is **the same over the whole field** (no focus-like tilt or radial pattern; pass 27 has a weaker fixed
   per-SCA part), **stable within a visit**, and **not guiding** (NEA the same in every visit, both passes).
3. **It is not a fixed function of the lamp level.** Pass 27 and pass 34 disagree in sign at the same level
   (600: pass 27 wider, pass 34 narrower). So a detector effect set only by the lamp level (count-rate-dependent
   IPC / charge sharing) cannot be the whole story. Something about the visit sets it. In pass 34 it grows
   steadily with time as well as level, so a slow drift (thermal or focus over ~50 min) fits there. Pass 27
   (non-monotonic order, 25 min) doesn't follow time order.
4. Because flux-scale and CRNL shapes are degenerate in a stamp, **star-mode CRNL from one lamp-on visit can't
   be separated from this core change.** Any CRNL measured on stars at the 0.1 % level per visit inherits it.
   The robust detections are the ones that repeat in every visit and pass: SCAs 17, 18, 8.

### Next ideas (not run)

- Make the comparison within one visit: lamp-on and lamp-off exposures taken back to back (pass 34's
  LED 15000 visit is followed by a lamp-off, visit 009). The change between consecutive exposures with the
  lamp switched would isolate the lamp's own effect from the drift.
- Measure the same core/ring change on two lamp-off exposures far apart in time (start vs end of pass 34)
  to see whether the drift exists without any lamp.
- Pixel-mode CRNL (no stars) is not affected by PSF changes. Use it as the headline, with stars as a check
  only on the SCAs where it repeats.

## Sanity check: local-annulus background (2026-11-23)

Question: the star flux F and Δ use one global sky per SCA (F = Σ_ap off − N·sky_off; Δ = Σ_ap (on − off),
compared with k·ΣP), not a local annulus. Could a local background explain the LED 300 dip?
`scripts/lolo34/panel_c_annulus.py` rebuilds the panel (c) quantity from the pass 27 dumo stamps, as now and
with the 5–7 px median subtracted from both the lamp-off stamp (for F) and the residual (for Δ). ΣP ≈ P_med·28 px
(the pedestal stamp is not stored). Faint third = 0 per (SCA, level), as in panel (c).

```bash
sbatch scripts/lolo34/panel_c_annulus.sbatch s3-nexus/01024/lolo27_hybrid_dumo/stamps \
  notes/figures/lolo27_ped34/panelc/T6_annulus.png          # mem-med, 2 CPU, 24 GB; job 59163, ~2 min
```

![annulus check](figures/lolo27_ped34/panelc/T6_annulus.png)

- **The stamps reproduce panel (c):** the LED 300 dip reaches −0.063 % at 100–300 DN/s (−0.07 in panel c).
- **With the annulus the dip is unchanged:** −0.062 % at its deepest. The local annulus changes the curve by
  ≤ 0.005 % below 200 DN/s, and by +0.01 … +0.03 % only for the brightest bins (the recovery starts a little
  earlier). LED 600 and 1200 move by about the same amounts.
- The lamp-off annulus is +0.05 % of F per pixel for every star from 30 DN/s up. That is the star's own PSF
  wing at 5–7 px, not background. Subtracting it lowers F by ≈ 1.4 % for every star, so the x-axis shifts
  slightly and the shape doesn't change.
- **Conclusion: local background is not the cause of the dip.**

## Catalog LOLO for pass 27 (roman-phot aperture fluxes) (2026-11-23)

`scripts/lolo34/catalog_lolo_p27.py`: stars with SNR > 20 and no flags, matched (< 1 px) between both lamp-off
exposures and each lamp-on exposure. Ratio r = F_on / mean(F_off) of roman-phot `flux_aper`, set to 0 on the
faint third per SCA and exposure, binned by flux. 18 SCAs, 28k–91k stars per exposure.

```bash
sbatch scripts/lolo34/catalog_lolo_p27.sbatch s3-nexus/01024/exposures s3-nexus/01024/lolo27_hybrid_dumo \
  notes/figures/lolo27_ped34/panelc/T7_catalog_lolo      # mem-med, 2 CPU, 24 GB; job 59170, ~3 min
```

![catalog lolo pass 27](figures/lolo27_ped34/panelc/T7_catalog_lolo.png)

- **Catalog ratios rise steadily with flux in every exposure**, by +1 … +2 % of F from 40 to 800 DN/s:
  LED 300 +2.0 %, **LED 60 +2.1 %** (pedestal only ≈ 6 DN/s), LED 600 +1.2 %, LED 1200 +0.9 %. Even the
  lamp-off pair off2/off1 rises by +0.6 %.
- This is 10–30× the panel (c) signal (in panel (c) units it reaches +1.7 % of ΣP at LED 300, where roman-lolo
  shows −0.06 … +0.05 %). It is as large at LED 60 as at LED 300, so it isn't the lamp. **It comes from the
  catalog photometry, not the detector.** Likely causes (not tested): roman-phot's local background annulus
  picking up star wings, or aperture centroids that scatter more for faint stars in the noisier lamp-on images.
- The sharp rise at the faintest bins is the SNR > 20 cut: the cut sits at a different flux in each exposure
  (lamp noise), so stars just above it are biased high in one exposure only.
- Within-level nulls (exp 2 vs exp 1 of the same level) are flat to ≈ 0.1 %, apart from LED 300's brightest
  bin (−0.5 %).
- **Conclusion:** at their current precision, roman-phot catalogs can't test the panel (c) features (0.05 %
  of ΣP ≈ 0.1–0.5 % of F). The catalog floor (≈ 0.6 % across 2 dex even for off/off) is bigger than the
  effect. This matches the pass 34 catalog result (floor ±2 % per 4.4 dex).

## What "faint third = 0" means in panel (c)

For every star, y = Δ / ΣP: the lamp-on minus lamp-off flux in the 3 px aperture, divided by the pedestal
(lamp) flux the model predicts in the same aperture. With no CRNL and a perfect pedestal map, y = k for every
star, the same constant. k is close to 1 but is not known to 0.1 %: the lamp scale and pedestal normalisation
differ per SCA and per level. To put 18 SCAs on one plot, each (SCA, level) is divided by the median y of its
**faintest third of stars** (lamp-off aperture flux below its 33rd percentile, F ≲ 10 DN/s here; range
6.6–11.3), and 1 is subtracted. By construction the faint stars sit at 0, and the curve shows how brighter
stars differ from faint stars **on the same SCA and level**.

Why faint stars: for F ≪ ΣP (pedestal ≈ 850–3400 DN/s in the aperture) the star hardly changes the pixel rates,
so a count-rate effect acts on them almost like on empty sky. They are the closest thing to a "no CRNL"
reference.

What it implies:
- Any change that is the same for all stars (lamp scale, pedestal offset) is removed. Only flux *trends* are
  left.
- The zero point is only as good as the faint stars. If faint stars are affected themselves, the whole curve
  shifts.
- The LED 300 "dip" means: stars of 30–300 DN/s get 0.06 % of ΣP less Δ than stars of ≲ 10 DN/s on the same SCA.
- The model lines are normalised the same way, so data and model are compared on equal terms.

## Does the PSF-core change affect photometry? (2026-11-23)

`scripts/lolo34/phot_sensitivity.py` on the pass 27 dumo stamps. Lamp-on star = T + R − c (c = median of R at
6–7 px), lamp-off star = T. (1) aperture ratios at r = 1, 2, 3, 5 px. (2) PSF fits (amplitude + constant,
r ≤ 4 px, 1/σ² weights) with a **fixed** lamp-off PSF (per SCA, stack of bright stars) and with a PSF **rebuilt**
from the same stars' lamp-on stamps (same normalisation, only the shape differs). Raw ratios: no faint-third
normalisation, so the true CRNL and any lamp scale are in them.

```bash
sbatch scripts/lolo34/phot_sensitivity.sbatch s3-nexus/01024/lolo27_hybrid_dumo/stamps \
  notes/figures/lolo27_ped34/phot_sensitivity          # mem-med, 2 CPU, 24 GB; job 59210, ~3 min
```

```mermaid
flowchart LR
  S[stamps T, R per star] --> A[aperture sums r = 1,2,3,5]
  S --> B[PSF_off = stack T/F, bright stars, per SCA]
  S --> C[PSF_on = stack of T+R, same stars]
  B --> F1[fixed: PSF_off on off and on]
  B --> F2[rebuilt: PSF_off on off, PSF_on on on]
  C --> F2
  A & F1 & F2 --> O[lamp-on / lamp-off − 1 vs F, per level]
```

![photometry sensitivity](figures/lolo27_ped34/phot_sensitivity/phot_sensitivity.png)

Bright stars (F = 300–4000 DN/s, the clean regime), % of star flux, median over 18 SCAs:

| method | LED 300 | LED 600 | LED 1200 | SCA-to-SCA rms |
|---|---|---|---|---|
| aperture r = 1 px | −0.01 / −0.08 | **−0.19 / −0.35** | −0.29 / −0.21 | – |
| aperture r = 2 px | −0.02 / +0.02 | +0.03 / −0.05 | −0.11 / −0.13 | – |
| aperture r = 3 px | −0.07 / +0.02 | +0.09 / +0.08 | −0.03 / −0.03 | 0.04–0.13 |
| aperture r = 5 px | −0.09 / −0.04 | +0.08 / +0.09 | −0.02 / +0.04 | – |
| PSF fit, fixed lamp-off PSF | +0.06 / +0.17 | +0.01 / +0.11 | −0.24 / −0.10 | 0.05–0.13 |
| PSF fit, PSF rebuilt from lamp-on | +0.04 / +0.19 | **+0.23 / +0.29** | **+0.18 / +0.27** | **0.16–0.64** |

(two numbers = F 300–1000 / 1000–4000 DN/s)

- **Aperture photometry:** the smaller the aperture, the more it sees the core change. r = 1 px loses up to
  0.35 %. r ≥ 3 px stays within ±0.1 % for bright stars at every level.
- **PSF fit with a fixed PSF:** within ±0.25 %. The width mismatch costs much less than my earlier Gaussian
  estimate of "≈ 1 % per 1 % width". The measured core change is a redistribution between the peak and the
  first ring, not a uniform broadening, and the fit's flux is set mostly by the core plus ring together.
- **PSF fit with a PSF rebuilt from the lamp-on image is the worst:** biased high by +0.2 … +0.3 % at
  600/1200, with 2–5× more SCA-to-SCA scatter (up to 0.64 %). The lamp-on stack is noisier (pedestal noise in
  the wings), and that noise goes into the model. This is in the same direction as the pass 34 finding that
  roman-phot PSF fluxes (per-exposure ePSF) are biased high at high lamp background (2–4 % at 1200–3000).
  It supports, but doesn't prove, that the per-exposure ePSF is the cause there.
- **Faint stars (10–100 DN/s) lose 0.3–1.3 % with every method.** Do not read this as the core change. The
  stars are selected on the lamp-off image, so the faint ones are biased high there (Eddington-like), which
  biases the ratio low. The remaining part is the panel (c) dip / true CRNL. This test can't separate the
  two; the bright end is the clean result.

**For photometry users:** for bright, isolated stars, an r ≥ 3 px aperture or a PSF fit with a stable
(library or lamp-off) PSF is stable to ≈ 0.1–0.25 % across these visits. A PSF rebuilt from a high-background
image adds +0.2–0.3 % bias and more scatter. Very small apertures (r ≈ 1 px) see the core change directly
(up to 0.35 %).

### Why the rebuilt PSF was not the most consistent (follow-up, job 59223)

A PSF rebuilt from the lamp-on image follows the shape change, but its **flux scale is whatever its
normalisation says**. The first run normalised it so its sum within r ≤ 7 px matched the lamp-off PSF. At 4–7 px
the lamp-on stack is dominated by lamp noise, so the scale of the whole PSF of an SCA, and with it every star's
flux on that SCA, came out with a common random error. Rerun with the normalisation radius varied
(same radius for the lamp-off and lamp-on PSF):

| bright stars (F 300–1000 / 1000–4000) | LED 600 bias | LED 600 SCA rms | LED 1200 bias | LED 1200 SCA rms |
|---|---|---|---|---|
| aperture r = 3 px | +0.09 / +0.08 | 0.08 / 0.09 | −0.03 / −0.03 | 0.13 / 0.12 |
| fixed lamp-off PSF | +0.01 / +0.11 | 0.10 / 0.10 | −0.24 / −0.10 | 0.13 / 0.11 |
| rebuilt, normalised r ≤ 2 px | +0.06 / +0.13 | 0.10 / 0.11 | −0.17 / −0.08 | 0.29 / 0.18 |
| rebuilt, normalised r ≤ 3 px | +0.17 / +0.23 | 0.21 / 0.17 | +0.01 / +0.13 | 0.37 / 0.25 |
| rebuilt, normalised r ≤ 7 px (first run) | +0.23 / +0.29 | 0.30 / 0.27 | +0.18 / +0.27 | 0.64 / 0.56 |

- **The normalisation radius explains most of it.** Bias and scatter fall steadily as the radius shrinks
  (LED 1200 scatter 0.56 → 0.18 %). The noisy outer pixels were setting the flux scale.
- **Even at small radii the rebuilt PSF is no better than the fixed one.** The lamp-on stack is built from ≈ 1700
  bright stars per SCA sitting on a 30–120 DN/s pedestal, so it carries the lamp's pixel noise, and that noise
  goes into every star's fit. The scatter grows with lamp level (300 < 600 < 1200), as that predicts.
- **There's also a choice with no right answer.** When light moves between the peak and the first ring, "the
  flux" depends on which radius you call the reference. A rebuilt PSF only moves the question into its
  normalisation radius: small radius = sees the core change, large radius = noisy.
- In ordinary sky images (background ≈ 0.3–1 DN/s instead of 30–120) the rebuilt PSF would not have this noise
  problem, and should be the better option there. This test is specific to lamp-level backgrounds.

## Proposal: observing sequence robust to visit-to-visit response changes (2026-11-23)

What the data say (pass 27 + 34): the point-source response (PSF core plus a net flux change of 0.1–0.4 % of F)
changes **between visits**, is stable **within** a visit (≈ 6 min), is the same over the field, isn't
guiding, and has a different sign in the two passes. At one lamp level, a flux-scale change and CRNL look the
same in a stamp (r ≈ 0.95). Each lamp level is currently its own visit, so "level" and "visit" can't be
separated. In pass 34, "level" and "time" can't be separated either (monotonic order).

Design rules:
1. **Several lamp levels inside one response state.** CRNL predicts a specific dependence on pedestal at fixed
   star flux; a visit nuisance (flux scale, width) is the same for every level in that visit. With ≥ 3 levels
   in one visit the two separate. One level per visit can never separate them.
2. **Bracket with lamp-off:** off – on – off – on – off within the visit, so every lamp-on exposure has a
   lamp-off reference a few minutes away, and linear drifts cancel.
3. **Non-monotonic, repeated orders:** e.g. visit A 300 → 3000 → 600 → 1200, visit B the reverse. That breaks
   level ↔ time and tests persistence (bright → dim vs dim → bright) on purpose.
4. **Repeat visits, not just exposures:** each level in ≥ 2 visits, to measure the visit-to-visit floor
   directly (it is the real error bar).
5. **Vary exposure time at fixed lamp level** (e.g. ×1 and ×2–3): count-rate non-linearity depends on rate,
   brighter-fatter / charge-sharing changes depend on accumulated charge. That separates them, and the PSF-core
   change may be the second kind.
6. **Same readout (MA table) and exposure time for lamp-off and lamp-on** (pass 27: 145 s, pass 34: ~60 s), the
   same pointing for all star comparisons, and the pedestal-shape (dithered) sequence kept separate.
7. **Field:** many unsaturated stars over 2–4 dex, including stars with S ≈ P at the lamp levels used (that's
   where CRNL shows), the same field in every pass.

Analysis to go with it: star mode, aperture ≥ 3 px (5 px check), one flux-scale and width nuisance per visit
fitted jointly with one CRNL over all levels of that visit, errors from repeat visits.

Feasibility questions for operations (not known here): can the RCS lamp level change within one visit (in
1024 each level is a separate visit), what is the lamp settling time, and can lamp-off exposures be put
between lamp-on ones without a new visit.

Can be checked with existing data first: pass 34's LED 15000 exposure is followed straight away by lamp-off
visit 009. And the per-exposure fits (jobs 59245/59263/59264/59265) give the current exposure / pointing /
pass scatter budget.

## Per-exposure CRNL and the scatter budget (2026-11-23)

Star-mode CRNL (dumo, 3 px, per-level fit) with **one lamp-on exposure per level**, against both lamp-off
exposures. No code change: the inventories keep only lamp-on exposure 1 (or 2) of each pointing.

```bash
cd ~/roman-mast-tools; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; R=s3-nexus/01024
# inventories R/lolo{27,34}_perexp_e{1,2}/lolo_files.csv: lamp-off rows all kept, lamp-on rows with exposure % 2 == e % 2
for e in 1 2; do   # slurm/run_tool.sbatch: cpu-lg, 8 CPU, 28 GB, 4 h; jobs 59245 + 59264 (pass 27), 59263 + 59265 (pass 34)
sbatch --array=0-17 slurm/run_tool.sbatch roman-lolo run --inventory $R/lolo27_perexp_e$e/lolo_files.csv \
  --out-dir $R/lolo27_perexp_e$e --sets 0102405027001012001_f106 --counts 300,600,1200 --image dumo \
  --pedestal-shape-file "$R/lolo27_hybrid/pedestal_ref/lamp_shape_F106_LED3_sca{sca}.fits" --no-plots --slurm-array
sbatch --array=0-53 slurm/run_tool.sbatch roman-lolo run --inventory $R/lolo34_perexp_e$e/lolo_files.csv \
  --out-dir $R/lolo34_perexp_e$e --sets 0102406034001002001_f106_p1,0102406034001002001_f106_p2,0102406034001002001_f106_p3 \
  --counts 300,600,1200,3000 --image dumo \
  --pedestal-shape-file "$R/lolo34/pedestal_ref/lamp_shape_F106_LED3_sca{sca}.fits" --no-plots --slurm-array
done
sbatch scripts/lolo34/perexp_compare.sbatch $R notes/figures/lolo34_summary/perexp    # mem-med; job 59419
```

```mermaid
flowchart LR
  I[lolo_files.csv] -->|keep lamp-on exp 1| E1[roman-lolo run e1]
  I -->|keep lamp-on exp 2| E2[roman-lolo run e2]
  E1 & E2 --> C[perexp_compare.py: CRNL per SCA x level x pointing x exposure]
  C --> B[budget: exposure / pointing / pass vs formal]
```

![per exposure](figures/lolo34_summary/perexp/perexp_crnl.png)
![budget](figures/lolo34_summary/perexp/scatter_budget.png)

Median over 18 SCAs, % per 4.4 dex:

| | LED 300 | LED 600 | LED 1200 | LED 3000 |
|---|---|---|---|---|
| pass 27 exp 1 / exp 2 | −1.08 / −0.80 | +0.46 / +0.43 | −0.37 / −0.35 | – |
| pass 34, 6 exposures (range) | −5.4 … −4.0 | −3.1 … −2.1 | −0.4 … +0.0 | −1.1 … −0.3 |

Scatter budget (per SCA, % per 4.4 dex):

| | LED 300 | LED 600 | LED 1200 | LED 3000 |
|---|---|---|---|---|
| formal error, one exposure: pass 27 / pass 34 | 0.14 / 0.79 | 0.13 / 0.68 | 0.15 / 0.64 | – / 0.61 |
| exposure-to-exposure rms, same visit: pass 27 / pass 34 | 0.20 / 0.90 | 0.17 / 0.86 | 0.23 / 0.64 | – / 0.68 |
| pointing-to-pointing (pass 34, beyond exposure noise) | 0.19 | 0.39 | 0.43 | 0.18 |
| **pass 27 − pass 34, median offset** | **+3.90** | **+3.47** | −0.17 | – |
| pass 27 − pass 34, per-SCA rms around it | 0.63 | 0.90 | 0.99 | – |
| per-SCA correlation pass 27 vs 34 | 0.75 | 0.61 | 0.20 | – |

- **Within a visit, exposures agree at about the formal error** (pass 27: 1.2–1.5× formal; pass 34: 1.0–1.1×).
  Pointings within pass 34 add only 0.2–0.4.
- **Between passes, LED 300 and 600 are offset by +3.5 to +3.9 % per 4.4 dex**, 20× the pass 27 exposure
  scatter and 5× the pass 34 one. That offset is the dominant error, and it is invisible inside a pass. At
  LED 1200 the passes agree in the median (−0.17).
- The **per-SCA pattern repeats** between passes (r = 0.75 / 0.61 at 300 / 600) on top of the offset. SCA 17
  is the most positive SCA in every exposure of both passes (up to +7 at LED 3000 in pass 34). SCA 18 is
  positive in pass 34 at 1200 / 3000.
- **For the run-for-record:** quote the per-exposure scatter as the statistical error, and the pass-to-pass
  offset per level (≈ 3.5–4 at LED ≤ 600, ≈ 0.2 at 1200) as the systematic error. The formal errors
  (0.13–0.15 in pass 27) understate the real uncertainty at low lamp levels by ≈ 25×.

## Run-for-record figure (2026-11-23)

![run for record](figures/lolo_record/lolo_crnl_record.png)

`scripts/lolo34/run_for_record.py` (via `run_for_record.sbatch`, mem-med, 2 CPU, 24 GB; final job 59437). Inputs are
the per-exposure table, the scatter budget, `phot_sensitivity.csv` and the pass 27 dumo run. Per-SCA table:
`figures/lolo_record/lolo_crnl_record_per_sca.csv` (mean, std, n per SCA × level × pass).

```bash
sbatch scripts/lolo34/run_for_record.sbatch notes/figures/lolo34_summary/perexp \
  notes/figures/lolo27_ped34/phot_sensitivity/phot_sensitivity.csv s3-nexus/01024/lolo27_hybrid_dumo \
  notes/figures/lolo_record/lolo_crnl_record.png
```

Panels: (a) CRNL per SCA at LED 1200 (passes agree), mean of 8 exposures; (b) median CRNL per level, one point
per exposure; (c) pass 27 residual after the per-level fit, one line per SCA; (d) aperture 1/3/5 px against
flux; (e) scatter budget; (f) take-aways. Correction made while checking the text against the numbers:
"SCAs 17, 18, 8 positive in every visit" is wrong. In pass 34 at LED ≤ 600 all SCAs are negative (pass
offset). The true statement is relative: median rank among the 18 SCAs over all exposures and levels =
2 (SCA 17), 2 (SCA 18), 4 (SCA 8).

Update (job 59458): the take-away panel was removed. Panel (f) is now the median lamp-on − lamp-off
difference of bright stars (F 300–4000 DN/s, n = 13174, pass 27 stamps, local 6–7 px offset removed), LED 1200:
- **Raw: a dipole of ±0.10 % of F per pixel along x.** That is the −0.006 px lamp-on/off shift of this visit. It
  cancels in aperture sums (so it doesn't affect CRNL in star mode), but it dominates the picture.
- **Point-symmetric part** ((img + img rotated 180°)/2, shift removed): centre −0.08 %, 0.5–3 px +0.07 %,
  > 3 px +0.06 % of F. The deficit is elongated along y (centre pixel and its ±y neighbours), so the core
  change is not round. The ring-mean subplot compares LED 300 / 600 / 1200: LED 600 has the largest centre loss
  (−0.16 % per px).
- Lesson: when looking at difference PSFs, always split off the antisymmetric (shift) part first; the
  2026-11-22 difference-PSF plot did this by symmetrising.

## The two LOLO fields: star histograms (2026-11-23)

**Correction:** passes 27 and 34 are **different fields**. Pass 27: RA 294.75, Dec +39.69 (l = 73°, b = +9°),
145 s exposures. Pass 34: RA 69.18, Dec −61.64 (l = 272°, b = −39°), 47 s, 3 pointings. Earlier in this note
"keep the field for continuity with both passes" was wrong. The pass 27 − 34 offset therefore compares
different stars and exposure times as well as different visits.

`scripts/lolo34/field_star_hist.py` (mem-med, 2 CPU, 24 GB; job 59468, title fix 59470): stars roman-lolo star
mode keeps (lamp-off aperture flux, DN/s, r = 3 px), per SCA, plus roman-phot bright/saturated flags. Markers:
the star flux F (total in the 3 px aperture) whose **peak pixel** equals the lamp pedestal **per pixel**: F = P / 0.256
(the peak pixel holds 25.6 % of the 3 px flux, from the stamps). Pass 27 pedestals: 30 / 59 / 118 DN/s per pixel at
LED 300 / 600 / 1200 → F ≈ 116 / 230 / 461 DN/s (LED 3000 from pass 34: 301 → 1176). The top axis of the figure is the
peak-pixel rate, so it can be read directly against the pedestal. Rerun: job 59483.

```bash
sbatch scripts/lolo34/field_star_hist.sbatch s3-nexus/01024 notes/figures/lolo_record/field_star_hist.png
```

![fields](figures/lolo_record/field_star_hist.png)

| per SCA (median of 18) | pass 27 field | pass 34 field | ratio |
|---|---|---|---|
| usable stars, all fluxes | 17 032 | 1 854 | 9.2 |
| 10–100 DN/s | 7 856 | 1 378 | 5.7 |
| 100–1000 DN/s (peak ≈ pedestal at LED 300–1200) | 3 096 | 238 | 13 |
| 1000–10⁴ DN/s | 282 | 55 | 5.1 |
| bright / saturated (roman-phot `bs_flag`) | 476 | 1 | – |
| catalog detections (roman-phot) | 6 348 | 356 | 18 |

- The pass 27 field has **9× more usable stars**, and **13× more in the decade that matters most**
  (100–1000 DN/s, where a star's peak pixel matches the lamp at LED 300–1200; markers at 116, 230, 461 and
  1176 DN/s star flux for LED 300, 600, 1200 and 3000).
- Its limit is saturation, not stars: 476 stars per SCA are flagged bright or saturated at 145 s, and the
  usable counts drop sharply above ≈ 1500 DN/s. Shorter exposures (pass 34 used 47 s) move the limit up to
  ≈ 4000 DN/s and would recover many of those 476.
- **Recommendation: use the pass 27 field with two exposure times** (≈ 145 s and ≈ 50 s). That gives the
  pass 27 star numbers and the pass 34 dynamic range, and the rate vs accumulated-charge test.
- Seen in passing: the pass 27 LED 300 dip (30–300 DN/s) sits around the flux where the peak pixel equals the
  LED 300 pedestal (star flux ≈ 116 DN/s, i.e. peak pixel ≈ 30 DN/s). That may be a hint about its origin. Not tested.

## Run-for-record v2: error bars that include the pass difference (2026-11-23)

`notes/figures/lolo_record/lolo_crnl_record_v2.png` (v1 kept as `lolo_crnl_record.png`); same script, output name
`..._v2.png`; final job 59498. Per-SCA LED 1200 table: `lolo_crnl_record_v2_led1200_per_sca.csv`.

Why: passes 27 and 34 are different fields with different exposure times (145 s vs 47 s), so their difference is a
systematic, not noise that averages down with more exposures. v1 averaged all 8 exposures equally (6 of them
pass 34) with error = scatter/√8.

Changes:
- (a) per SCA at LED 1200: mean = (pass 27 + pass 34)/2; error = ½√(σ27² + σ34²) ⊕ ½|pass 27 − pass 34|, where σ is
  each pass's exposure scatter/√n. Median statistical 0.17, median systematic 0.34. SCA median −0.34.
  (Remade 2026-11-23, job 60088: all SCA boxes now have the same thin outline; the thick ≥ 3σ / dashed 2–3σ
  outlines are gone. Significance is still printed in each box.)
- (b) legend names the field, exposure time and number of exposures of each pass.
- (e) the pass bar is labelled "field + exposure time + visit".

What changes in the conclusions:
- **SCA 8: +0.84 ± 0.17 (4.9σ), the cleanest detection**: the two passes agree to 0.02.
- SCA 17: +1.16 ± 0.58 (2.0σ). SCA 18: +0.70 ± 0.68 (1.0σ, not significant).
- SCA 7: −1.11 ± 1.19 (v1 showed −1.70 ± 0.45): not significant; the passes disagree by 2.4.
- SCAs 14 (−0.44 ± 0.11, 3.9σ), 1, 11, 5, 15, 13 (−0.3 … −0.7, 2–3σ): a small, consistent negative CRNL.
  "CRNL ≈ 0 on most SCAs" is too strong. The typical SCA is about −0.3 to −0.4 % per 4.4 dex at LED 1200.

## Pass 27, all 7 filters: the LED 300 dip is not a visit effect (2026-11-23)

Pass 27 has one lamp-off + one lamp-on pair in 6 more filters besides F106, each with its own LED
(F062 LED 1, F087 LED 2, F146 LED 3, F129 LED 4, F158 LED 5, F184 LED 6), all at pedestal P ≈ 30 DN/s
(level 300; F184 is labelled 700 but its P is also 31 DN/s). Same field, same 145 s, 7 different visits.

```bash
cd ~/roman-mast-tools; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; R=s3-nexus/01024
sbatch slurm/run_tool.sbatch roman-lolo list $(ls -d $R/l2/0102405027001{002..011}001_000?_* $R/l2/0102405027001{017,018}001_000?_*) \
  --out-dir $R/lolo27_allfilt                                                                     # job 60089
sbatch --array=0-107 slurm/run_tool.sbatch roman-lolo run --inventory $R/lolo27_allfilt/lolo_files.csv \
  --out-dir $R/lolo27_allfilt --image both --slurm-array      # job 60090; 6 sets x 18 SCAs; own poly pedestal (no pass 34 shape for these LEDs)
sbatch --dependency=afterok:60090 slurm/run_tool.sbatch roman-lolo report $R/lolo27_allfilt       # job 60091
sbatch scripts/lolo34/allfilt_p27.sbatch $R/lolo27_allfilt $R/lolo27_hybrid_dumo notes/figures/lolo_record/p27_allfilt.png  # mem-med, 2 CPU, 24 GB; job 60201
```
(`slurm/run_tool.sbatch` defaults: cpu-lg, 8 CPU, 28 GB, 4 h.)

```mermaid
flowchart LR
  L[L2, 6 filters x off/on] --> I[roman-lolo list: 6 sets] --> F[roman-lolo run, data + dumo, poly pedestal] --> S[lolo_summary.csv + stars.csv]
  H[F106 hybrid dumo run] --> P
  S --> P[allfilt_p27.py: CRNL per filter + residual vs F]
```

![all filters](figures/lolo_record/p27_allfilt.png)

- **Left:** star CRNL (dumo, 3 px) is negative in every filter at P ≈ 30: −0.7 (F087) to −2.0 (F184) % per 4.4 dex,
  per-SCA scatter ≈ 0.7. F106 at LED 300 (−0.9) is in the middle. Only F106 has other levels (600: +0.47, 1200: −0.31).
  Data vs dumo can differ a lot (F146: −3.7 data, −1.8 dumo).
- **Right (money plot):** the residual after the power-law fit has **the same dip, −0.04 to −0.06 % of ΣP at F ≈ 100 DN/s,
  and the same bright-end rise, in all 7 filters**: 7 visits, 6 LEDs, the same pedestal level.
  Numbers: `p27_allfilt_resid.csv`; per SCA: `p27_allfilt_per_sca.csv`.
- **So the panel (c) title "a visit effect, not noise" is wrong.** The dip follows the pedestal level (P ≈ 30 DN/s, where
  a F ≈ 100 DN/s star's peak pixel ≈ P), not the visit and not the wavelength. It is either the response of the detector
  not being a power law at these rates, or something in how the model evaluates it (next section).

## Test 3: inject a pure power law into the real stamps (2026-11-23)

Question: can the star-mode model itself (per-pixel power law, then sum over the r = 3 px aperture) make the dip when the
pedestal (≈ 30 DN/s) is about the size of the peak pixel? The model is exact for a true power law at any φ/s, but noise in
the lamp-off pixels fed into a non-linear model (sky 0.27 DN/s vs 0.30 DN/s per-pixel noise) or the fit (clipping,
normalisation) could still bias it.

`scripts/lolo34/inject_powerlaw.py` on the pass 27 F106 LED 300 dumo stamps (18 SCAs, 5 000–9 000 stars each), fitted
with `roman_lolo_fit.fit_lolo` exactly as star mode does:

| case | D (observed Δ, aperture sum) | model input |
|---|---|---|
| real | on − off, from the stamps | lamp-off S |
| inj_clean | power law of S at α_in + noise | S (no added noise) |
| inj_noisy | same | S + lamp-off noise (σ/√2 per pixel) |

```bash
sbatch scripts/lolo34/inject_powerlaw.sbatch s3-nexus/01024/lolo27_hybrid_dumo/stamps \
  notes/figures/lolo27_ped34/panelc/T8_inject.png 0.999 0.99      # mem-med, 2 CPU, 24 GB; job 60203, ~3 min
```

![injection](figures/lolo27_ped34/panelc/T8_inject.png)

- **Injected residuals are flat to ±0.005 % of ΣP** (α_in = 0.999 and 0.99, clean or noisy input). The real data rebuilt
  through the same code give the dip, −0.04 % at F ≈ 50–130 DN/s. The dip is 8× larger than anything the fit makes.
- CRNL comes back correctly: injected −1.01 → −1.03 (clean) / −0.94 (noisy); injected −9.6 → −9.67 / −9.54
  (SCA scatter 0.11). Lamp-off noise in the model input biases CRNL by ≈ +0.1, and does not make a dip.
- **So the dip is in the data, not made by the model or the fit.** The detector's response at P ≈ 30 DN/s is not
  what one power law of the per-pixel rate predicts (or the rate zero is off; test 2). Numbers: `T8_inject_fits.csv`, `T8_inject_curves.csv`.

## Run-for-record v3: panel (f) = pass 27 all filters (2026-11-23)

`notes/figures/lolo_record/lolo_crnl_record_v3.png` (v2 kept). Panel (f), the bright-star PSF difference, is replaced by the
pass 27 7-filter residual (`p27_allfilt_resid.csv`) with the test 3 injected power law as a grey band (±0.005 %).
Panel (c) title: "a visit effect, not noise" → "the same on all 18 SCAs and in all 7 filters (panel f)".
The PSF-difference plot is still in the earlier sections of this note.

```bash
sbatch scripts/lolo34/run_for_record.sbatch notes/figures/lolo34_summary/perexp \
  notes/figures/lolo27_ped34/phot_sensitivity/phot_sensitivity.csv s3-nexus/01024/lolo27_hybrid_dumo \
  notes/figures/lolo_record/lolo_crnl_record_v3.png \
  notes/figures/lolo_record/p27_allfilt_resid.csv notes/figures/lolo27_ped34/panelc/T8_inject_curves.csv   # job 60204
```

## Does pass 34 show the dip? (2026-11-23)

`scripts/lolo34/resid_p34.py`: the panel (c) residual (per-level fit, faint third = 0, median over SCAs; pass 34 = 18 SCAs ×
3 pointings) for pass 34 (`lolo34_pedref_no60_dumo`) next to pass 27 (`lolo27_hybrid_dumo`).

```bash
sbatch scripts/lolo34/resid_p34.sbatch s3-nexus/01024/lolo34_pedref_no60_dumo s3-nexus/01024/lolo27_hybrid_dumo \
  notes/figures/lolo27_ped34/panelc/T9_resid_p34.png      # mem-med, 2 CPU, 24 GB; job 60208
```

![pass 34 vs 27](figures/lolo27_ped34/panelc/T9_resid_p34.png)

- **Yes, pass 34 has a dip of the same depth (−0.04 to −0.06 % of ΣP), but at F ≈ 130–500 DN/s, not ≈ 100,** and at
  **LED 300, 600 and 1200 alike** (LED 3000: −0.015). In pass 27 only LED 300 has it (600: −0.011, 1200: flat).
- So in pass 34 the dip does **not** follow the pedestal: P differs 4× between LED 300 and 1200, the dip doesn't move.
  "Dip where peak pixel ≈ P" (dotted lines) holds for pass 27 LED 300 only.
- Exposure time: pass 34 is 47 s, pass 27 145 s (×3.1). Dip centre × exposure time: pass 27 ≈ 100 × 145 ≈ 15 000 DN,
  pass 34 ≈ 250 × 47 ≈ 12 000 DN; the bright-end rise starts at ≈ 400 DN/s (58 000 DN) vs ≈ 1 000 DN/s (47 000 DN).
  Both features sit at about the same **accumulated charge in the aperture**, not the same rate: a hint of a
  charge-dependent effect (brighter-fatter, or the ramp fit/linearity), not count-rate. It does not explain why pass 27
  LED 600/1200 are flat. Not tested yet; the pass 27 first-8-resultants run (≈ 70 s) is the direct test: if it is
  charge, the pass 27 features should move to ≈ 2× higher F.
- Numbers: `T9_resid_p34.csv`.

## Pass 27 F106 with only the first 8 of 16 resultants (2026-11-23)

Why: (1) brighter stars in the pass 27 (Kepler) field stay unsaturated over a ≈ 70 s ramp instead of 145 s (DROP_2_OF_3: one read per resultant, 9.5 s apart; resultant 7 at 69.6 s, baseline 3.2–69.6 s);
(2) the direct test of "the dip follows accumulated charge" (previous section): the features should move to ≈ 2× higher F.

### New option: `roman-l1-batch calibrate --keep-resultants K`

`roman_l1_batch.py` (uncommitted). Fit only resultants 0..K−1 of the ramp:

```mermaid
flowchart TD
  U[uncal ramp, 16 resultants] --> DQ[DQInitStep by hand]
  DQ --> SAT[SaturationStep by hand]
  SAT --> CL["groupdq[K:]: clear SATURATED, set DO_NOT_USE;<br/>pixeldq SATURATED = any SATURATED in resultants 0..K-1"]
  CL --> PIPE["ExposurePipeline with dq_init + saturation skipped<br/>(ramp fit ignores DO_NOT_USE)"]
  PIPE --> DU["dumo: uniform-weight slope over resultants 0..K-1 only<br/>(_drop_resultants_from_dumo)"]
  DU --> L2[_cal.asdf]
```

Two traps found on the one-SCA test (`r0102405027001012001_0001_wfi01`, job 60206 → 60211 → 60215, 6.5 min, 5.2 GB):
- Flagging DO_NOT_USE alone is not enough: the saturation step flags saturation reached **after** resultant K−1 and it
  ends up as SATURATED in the L2 dq (28 554 px in both full and keep-8), so roman-lolo would still reject the
  bright stars. Fixed by running the saturation step by hand and keeping its flags only on resultants < K.
- Overwriting the dropped end with resultant K−1 (first attempt) makes the jump detection flag 6 478 extra star pixels
  (JUMP_DET; `--dumo-jumps clip` then changes dumo there). The data are now left untouched.

Final test vs the full-ramp romancal 1.2.0 L2 (`l2_p27_rc120`, same CRDS `roman_0078.pmap`):

| pixels (DN/s), clean in both | n | keep-8 / full slope | err ratio |
|---|---|---|---|
| 0.5–2 | 656 232 | 0.9970 | 2.02 |
| 2–20 | 179 701 | 1.0006 | 1.64 |
| 20–200 | 13 392 | **0.9931** | 1.49 |
| 200–2000 | 62 | 0.9996 | 1.47 |

SATURATED pixels 28 554 → 23 182 (−19 %; the rest saturate before 69.6 s). JUMP_DET 107 363 → 51 169.
The −0.7 % at 20–200 DN/s (bright star pixels) between a 70 s and a 145 s ramp of the **same** exposure is itself a
non-linearity in accumulated charge (or a linearity-correction error), worth following up.

### Runs

```bash
cd ~/roman-mast-tools; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; R=s3-nexus/01024
PED="$R/lolo27_hybrid/pedestal_ref/lamp_shape_F106_LED3_sca{sca}.fits"
ls $PWD/$R/l1/r01024050270010{12..16}001_000?_wfi??_f106_uncal.asdf > _runs/l1_p27_keep8/files.txt   # 180 ramps
# _runs/l1_p27_keep8/l1_keep8.sbatch = _runs/l1_p27/l1_p27.sbatch + --keep-resultants 8 -> $R/l2_p27_keep8/
#   (mem-med, 2 CPU, 30 GB, 2 h, --requeue)
sbatch --array=0 _runs/l1_p27_keep8/l1_keep8.sbatch            # test, job 60215
sbatch --array=1-179%60 _runs/l1_p27_keep8/l1_keep8.sbatch     # job 60217
sbatch --dependency=afterok:60217 slurm/run_tool.sbatch roman-lolo list $R/l2_p27_keep8 --out-dir $R/lolo27_keep8   # 60218
# like-for-like control: the full-ramp romancal 1.2.0 L2 through the same roman-lolo (the earlier pass 27 runs used the archive L2, romancal 1.0.3)
sbatch slurm/run_tool.sbatch roman-lolo list $R/l2_p27_rc120/01024050270010{12..16}001_000?_f106 --out-dir $R/lolo27_full120   # 60265
# both: dumo, star stamps, hybrid pedestal, as lolo27_hybrid_dumo (cpun-2xlg, 8 CPU, 28 GB, 4 h)
sbatch --dependency=afterok:60265 --array=0-17 scripts/lolo34/dump_star_stamps.sbatch --inventory $R/lolo27_full120/lolo_files.csv \
  --out-dir $R/lolo27_full120 --sets 0102405027001012001_f106 --counts 300,600,1200 --image dumo --pedestal-shape-file "$PED" --slurm-array  # 60266
sbatch --dependency=afterok:60218 --array=0-17 scripts/lolo34/dump_star_stamps.sbatch --inventory $R/lolo27_keep8/lolo_files.csv \
  --out-dir $R/lolo27_keep8 --sets 0102405027001012001_f106 --counts 300,600,1200 --image dumo --pedestal-shape-file "$PED" --slurm-array    # 60267
# reports 60268 (full120), 60269 (keep8)
```

## Annulus-only pedestal vs the global pedestal map: refitted CRNL (2026-11-23)

T6 only subtracted an annulus on top of the global fit and kept α. Here α (+ k) is **refitted** per SCA and level
(`fit_lolo`, 3 px aperture sums, pass 27 F106 dumo stamps) two ways:
- **global:** pedestal = the SCA's P (P_med: the stamp pedestal is not stored, so this is a flat-P version of roman-lolo's fit);
- **annulus:** no pedestal map; pedestal per star = median of (on − off) at 5–7 px around that star.

```bash
sbatch scripts/lolo34/annulus_vs_global.sbatch s3-nexus/01024/lolo27_hybrid_dumo/stamps \
  notes/figures/lolo27_ped34/panelc/T10_annulus_vs_global.png     # mem-med, 2 CPU, 24 GB; job 60354, ~4 min
```

![annulus vs global](figures/lolo27_ped34/panelc/T10_annulus_vs_global.png)

| LED | CRNL global (median, SCA rms) | CRNL annulus | annulus − global (median, rms) | formal err global / annulus |
|---|---|---|---|---|
| 300 | −1.19 (0.70) | −0.88 (0.63) | **+0.27** (0.18) | 0.165 / 0.168 |
| 600 | +0.33 (0.37) | +0.44 (0.40) | **+0.16** (0.14) | 0.169 / 0.162 |
| 1200 | −0.28 (0.57) | −0.08 (0.56) | **+0.20** (0.27) | 0.193 / 0.183 |

- **Residual shape: the same** (panel c of the figure): the LED 300 dip and the bright-end rise are unchanged.
- **Precision: the same** (formal errors within 5 %); the SCA-to-SCA pattern is kept (points along the 1:1 line).
- **But the annulus shifts CRNL by +0.16 … +0.27 % per 4.4 dex on every SCA and level**, about 1σ of one SCA's
  formal error and about the size of the SCA-median signal at LED 1200 (−0.28 → −0.08). Most likely the star's
  own PSF wing at 5–7 px: its Δ carries part of the star's non-linear response, and the annulus removes it
  as "pedestal".
- **Answer: as good for the shape and the noise, not for the absolute CRNL.** Keep the global pedestal map for the
  numbers; an annulus is fine for relative checks. A larger annulus (≥ 10 px, out of the wing) would need
  bigger stamps. Numbers: `T10_annulus_vs_global_fits.csv`.

### Result: keep 8 vs full ramp (same exposures, romancal 1.2.0)

```bash
sbatch scripts/lolo34/keep8_compare.sbatch s3-nexus/01024/lolo27_full120 s3-nexus/01024/lolo27_keep8 \
  notes/figures/lolo27_ped34/keep8/keep8_vs_full.png      # mem-med, 2 CPU, 24 GB; job 60440
```

![keep 8 vs full](figures/lolo27_ped34/keep8/keep8_vs_full.png)

| LED | CRNL full 145 s (archive 1.0.3 run) | CRNL keep 8, 70 s | pass 34, 47 s (panel b) |
|---|---|---|---|
| 300 | −0.92 (−0.91) | **−4.03** | ≈ −5 |
| 600 | +0.47 (+0.47) | **−1.36** | ≈ −3 |
| 1200 | −0.31 (−0.31) | −0.49 | ≈ −0.2 |

(% per 4.4 dex, star mode, dumo, median of 18 SCAs; SCA rms 0.6–0.9.)

- **romancal 1.2.0 vs 1.0.3 changes nothing** (full120 = the archive-L2 run to 0.01).
- **Cutting the ramp of the same exposures from 145 s to 70 s moves LED 300 by −3.1 and LED 600 by −1.8, towards
  pass 34 (47 s).** Same field, same visits, same stars: only the ramp length changed. **Most of the pass 27 − pass 34
  difference at LED ≤ 600 (+3.9 / +3.5, panel e) is probably the ramp length / exposure time, not the field or the visit.**
- So this "CRNL" is not a pure count-rate effect: a rate non-linearity would not depend on how long the ramp is.
  The result depends on the ramp length, i.e. on accumulated charge (or on the first resultants, which weigh more in a
  short ramp; the pass 34 skip-2 test is the check for that).
- **The dip:** with keep 8 it moves to higher F (bottom ≈ 200–300 DN/s instead of ≈ 100) and shows up at LED 600 and
  1200 too, like pass 34. Against accumulated charge (panel c) the LED 300 dips of both runs line up (bottom at
  ≈ 1–3 × 10⁴ DN in the aperture). **The dip follows charge, not rate.** The bright-end rise lines up in neither axis.
- **Bright stars:** stars above 1000 DN/s double (6 100 → 12 000 per level); the brightest used go from ≈ 2 000 to
  ≈ 4 000 DN/s. Faint stars (F < 5 DN/s) drop out (noise ×1.5–2). Numbers: `keep8_vs_full.csv`, `_resid.csv`.
