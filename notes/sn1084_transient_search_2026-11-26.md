# PID 1084 F158: searching for supernovae and other transients by difference imaging (2026-11-26)

**Question.** 1084 observed the same field (RA 17h36m, Dec +73°, near the north ecliptic pole) many times.
How do we find things that changed between visits — supernovae, flaring AGN, variable stars?

**Answer (pipeline).** Build one F158 mosaic per visit (epoch) on the same pixel grid, subtract a
reference made from all *other* epochs, look for PSF-shaped peaks in the noise-normalised difference,
throw out known artefact shapes, group detections on the sky, and measure a light curve at each one.
Code: `scripts/sn1084/` (stages A–D). Outputs: `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/transients/`.

## 1. The data: 8 F158 epochs over 37 days

Each 1084 execution plan is one visit to the field. F158 has the most epochs (185 exposures in total):

| plan | date (UTC) | F158 exposures | pointings | roll (dPA) |
|---|---|---|---|---|
| 02 | 2026-10-01 | 36 | 4 | 0° |
| 04 | 2026-10-05 | 23 | 5 | 0° |
| 05 | 2026-10-07 | 12 | 4 | 0° |
| 06 | 2026-10-10 | 20 | 4 | −28.2° |
| 08 | 2026-10-14 | 28 | 4 | −28.2° |
| 09 | 2026-10-29 | 24 | 4 | −28.2° |
| 10 | 2026-11-06 | 30 | 25 | −28.2° |
| 12 | 2026-11-07 | 12 | 1 | −53.5° |

(From `roman-mosaic --program 1084 --execution-plan N --optical-element F158 --group-by filter --list`,
and `mosaic_members.csv` of the deep `filter_F158_n185` mosaic.) A type Ia supernova at z ≈ 0.5 rises and
fades over ~ 2–6 weeks in the observer frame, so this cadence (2–15 day gaps) samples it well.
Note: the visit-ID digits are `01084 | PP plan | PPP pass | ...`; the *plan* (not the pass) is the epoch.

## 2. The method in pictures

```mermaid
flowchart TD
    A["MAST L2 *_cal.asdf<br/>185 F158 exposures"] --> B["Stage A: roman-mosaic per execution plan<br/>(8 SLURM tasks) on the shared grid p01084.json<br/>same destripe + saved self-cal pattern + L-flat + zp table"]
    B --> C["8 epoch mosaics, 4096² tiles: SCI, ERR, NEXP<br/>pixel (x,y) = same sky in every epoch"]
    C --> D["Stage B: diff.py, one SLURM task per tile (112)"]
    D --> D1["reference R_e = inverse-variance mean<br/>of the OTHER 7 epochs (leave-one-out)"]
    D1 --> D2["D_e = S_e − R_e − local sky (128-px median grid)"]
    D2 --> D3["matched filter with the empirical PSF<br/>SNR = Σ(D w P) / √Σ(w P²), rescaled to unit MAD"]
    D3 --> D4["local extrema |SNR| ≥ 4.5, both signs<br/>+ shape numbers + 21×21 stamps"]
    D --> I["same with 300 fake stars per epoch per tile<br/>(--inject 300): completeness"]
    D4 --> E["Stage C: events.py"]
    I --> E
    E --> E1["artefact cuts: nexp ≥ 2, not masked,<br/>no +/− dipole, PSF-sized, not a bright-star residual"]
    E1 --> E2["cluster on the sky (2.5 px = 0.27″) across epochs<br/>candidate = peak SNR ≥ 6"]
    E2 --> E3["forced PSF photometry in all 8 epochs<br/>ΔF = F − baseline(quiet epochs, iterative)"]
    E3 --> E4["class: transient / variable_point / single_epoch"]
    E4 --> F["Stage D: plots.py: SNR tails, completeness,<br/>depth per epoch, sky map, stamp + light-curve gallery"]
```

### Why these choices (for a reader new to difference imaging)

- **Same pixel grid for all epochs.** `--grid-from roman-grids/p01084.json` is the grid of the deep
  mosaic, so subtracting two epochs is a pixel-by-pixel operation. No re-alignment step is needed.
- **Leave-one-out reference.** The reference for epoch *e* is the noise-weighted mean of the other 7
  epochs. It is deep (≈ 150 exposures against ≈ 25), so the difference noise is dominated by epoch *e*.
  A transient that lasts several epochs is partly in the reference too; that only lowers its difference
  signal (and makes it negative in its "off" epochs — useful, because it confirms the event).
- **Noise model.** σ² = ERR_e² + ERR_R² + (0.03 × reference source flux)². The last term says "near a
  bright source, expect ~3 % residuals" — the PSF differs between rolls (0°, −28°, −53°) and the
  detector is undersampled, so stars never subtract perfectly. Then the SNR map is divided by its own
  robust width (1.4826 × MAD) to absorb correlated noise from resampling.
- **Matched filter.** Convolving with the PSF is the optimal detector for a point source in white noise.
  The PSF is a median stack of ~200 isolated stars of the same tile in the all-epoch image, so it
  includes the mosaic resampling blur.
- **Both signs.** Pure noise is symmetric, so the *negative* detections tell us how many false positives
  to expect among the positive ones. This is the key false-alarm test (money plot 1).
- **Artefact cuts** (per detection, `events.py:clean_mask`):

  | cut | rejects | why |
  |---|---|---|
  | `nexp ≥ 2` | areas seen by one exposure in that epoch | a lone cosmic ray / hot pixel cannot be rejected there |
  | `mask_frac ≤ 0.05` | peaks touching masked pixels or chip gaps | edge effects |
  | `dipole ≤ 0.4` | +/− pairs (negative / positive flux within 3 px) | mis-registration, PSF change between rolls |
  | `0.6 ≤ size/size_psf ≤ 1.6` | sharper or broader than the PSF | cosmic rays, unflagged pixels; sky/galaxy-scale residuals |
  | `ref_over_diff ≤ 5` | change < 20 % of a bright reference source | brighter-fatter / PSF residuals on bright stars |
- **Classification.** `transient` = nothing compact under it when it is off (typical supernova: on or
  next to a galaxy, or hostless); `variable_point` = sits on a compact source seen in the quiet epochs
  (variable star, AGN nucleus); `single_epoch` = seen in one epoch only (asteroid, unrejected artefact,
  or a fast transient) — lowest confidence. Asteroids are rare here (ecliptic latitude ≈ +90°).

## 3. Commands (exactly as submitted)

```bash
cd /home/mrizzo/roman-mast-tools
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"

# Stage A: 8 epoch mosaics.  cpun-2xlg, 18 CPU, 64G, 14 h, --array=0-7 (plan = 2 4 5 6 8 9 10 12)
sbatch scripts/sn1084/epoch_mosaics.sbatch                                   # job 61897
#   each task runs:
#   roman-mosaic --program 1084 --execution-plan $P --optical-element F158 --group-by filter --destripe \
#     --selfcal-from <root>/01084/mosaics_selfcal/patterns_20261108 --grid-from roman-grids/p01084.json \
#     --tiles full --bin 8 --no-png --no-hips --max-mpix 2000 --out-dir <root>/01084/transients/epochs/planNN

# Stage B: detection and injection, one task per tile (112).  mem-med, 4 CPU, 48G, 3 h, %40 at once
sbatch --dependency=afterok:61897 --array=0-111%40 scripts/sn1084/diff.sbatch              # job 61916
sbatch --dependency=afterok:61897 --array=0-111%40 scripts/sn1084/diff.sbatch --inject 300 # job 61917

# Stage C + D: candidates, light curves, figures.  mem-med, 4 CPU, 48G
sbatch --dependency=afterok:61916:61917 scripts/sn1084/events.sbatch          # job 61918
```

The self-cal pattern is *reused* from the deep run (`--selfcal-from`) rather than re-measured per epoch:
re-measuring from 12–36 exposures would be noisy and would differ between epochs, which would show up as
fake changes in the difference.

## 4. Validation on fake data (before touching the real epochs)

Test (`scripts/sn1084/test.sbatch`, `make_fake_epochs.py`; jobs 61906, 61908, 61909, 61911; mem-med 4 CPU 60G):
take one deep-mosaic tile (x05y04), make 4 fake "epochs" = tile + independent Gaussian noise of 4 × ERR,
and add 4 fake supernovae (AB 24.0, 25.5, 26.5, 27.0 at peak in plan 04, 0.7 mag fainter in plan 05,
absent in 02 and 06).

| check | result |
|---|---|
| SNR map width on pure noise | 1.00 (all 4 epochs) — the noise model is right |
| candidates from the pure-noise run | **0** |
| fake supernovae recovered | **4 / 4**, all `transient` |
| recovered peak mag (true) | 23.97 (24.0), 25.46 (25.5), 26.43 (26.5), 27.08 (27.0) |
| plan 05 / plan 04 flux ratio (true 0.525) | 0.53 |
| off-epoch light-curve points | 0 ± 1.1 σ |
| 50 % completeness (4 × ERR fakes) | ≈ 27.6 AB after cuts, ≈ 27.8 before |
| cost | 147 s per tile per run (4 epochs) |

![fake SN gallery](figures/sn1084/test/fake_sn_gallery.png)

*Each row: the epoch image at peak, the leave-one-out reference, the difference (red = brighter), and
the forced light curve normalised to its peak. Rows 3–4 sit next to a galaxy-like source, as a real SN would.*

![completeness on fakes](figures/sn1084/test/completeness_fake.png)

*Recovery of 400 injected point sources per epoch. The artefact cuts (solid) cost ~15 % only in the last
half-magnitude above the limit (the dipole cut: noise near threshold scatters negative pixels next to the peak).*

Two bugs found and fixed by the test:
1. The brightest fake was first called `variable_point`: the "is there a compact source under it?" test
   used the leave-one-out reference, which contains the SN itself (from the other bright epoch). Now it uses
   the forced cutouts of the **quiet** epochs only.
2. The light-curve baseline included plan 05 (SN still on but not flagged as detected), pulling the off
   epochs to −0.2 of peak. Now the baseline is iterative: epochs > 3σ above it are dropped and it is recomputed.

## 5. Results on the real 1084 epochs

### 5.1 What ran (2026-11-27 check)

| job | stage | result |
|---|---|---|
| 61897 (8 tasks) | A: epoch mosaics | all COMPLETED, 0.8–2.4 h each |
| 61916, 61917 (112 tasks each) | B: detect / inject | all COMPLETED |
| 61918 | C: events.py | **OUT_OF_MEMORY** at 48 GB after 21 min, after writing `detections_clean.csv` |

### 5.2 First problem: 2.45 million "detections", not tens

`detections_clean.csv` held 2,452,469 peaks with |SNR| ≥ 5 — about 2,700 per tile per epoch.
Gaussian noise would give ≈ 1. On fake data (§4) the same code gave zero false candidates,
because pure Gaussian noise has none of the structures real images have. 1.70 M of them passed
all the §2 artefact cuts. That (and keeping every 21×21×3 stamp in memory) killed job 61918.

Where they sit (clean detections, counted by sign and by the per-pixel reference SNR under them):

| reference under it | SNR 5–6 (−/+) | SNR 6–8 | SNR 8–12 | SNR > 12 |
|---|---|---|---|---|
| blank (ref_snr < 3) | 38.7k / 134k | 26.1k / 144k | 15.5k / 123k | 11.2k / **128k** |
| faint source (3–10) | 102k / 35k | 111k / 48k | 69k / 53k | 17k / 76k |
| source (10–30) | 26k / 14k | 47k / 22k | 76k / 32k | 116k / 94k |

Noise is symmetric, so the 3–11× **positive excess on blank sky** is a real-image structure that
appears in one epoch only. Near sources, the excess is negative-heavy (PSF residuals around
stars). A stamp gallery of random blank-sky positives (`scripts/sn1084/inspect_blank_pos.py x03y04`):

![blank-sky positives](figures/sn1084/real/blank_pos_x03y04.png)

*Columns: epoch, reference, difference, row (black) and column (red) cut through the centre.
Six of eight are **straight streaks**: diffraction spikes of bright stars and satellite/stray-light
trails. The spikes turn with the roll (0°, −28°, −53°), so an epoch's spikes are not in the
mixed-roll reference at the same place. Plan 12 (the only −53.5° visit) has the most.
Row 3 is a single-pixel hit.*

Across a streak the profile is PSF-wide, so the radial `size` cut cannot see it. The fix is a
**shape** test on the difference stamp (`scripts/sn1084/shape.py`):

- `elong` = √(λ_max/λ_min) of the flux-weighted second moments of the positive pixels within
  5 px. A round PSF gives ≈ 1; a line gives ≫ 1.
- `sharp` = peak pixel / sum of the 3×3 core. The PSF gives a narrow band near 0.24; a
  pixel hit gives > 0.5, a broad smooth streak gives < 0.18.

Calibration (`srun -p mem-med -c 2 --mem 16G -t 30 python scripts/sn1084/calib_shape.py`,
5 tiles, |SNR| > 6, nexp ≥ 2, dipole ≤ 0.4):

| sample | N | elong median / 90 % / 99 % | sharp median / 99 % |
|---|---|---|---|
| injected fakes (recovered) | 8114 | 1.08 / 1.27 / 1.67 | 0.24 / 0.29 |
| real blank-sky positives | 15000 | 1.45 / 2.04 / 2.52 | 0.15 / 0.67 |
| real blank-sky negatives | 11166 | 1.17 / 1.51 / 2.25 | 0.16 / 0.68 |

| cut | fakes kept | blank positives kept | blank negatives kept |
|---|---|---|---|
| elong ≤ 1.6, sharp ≤ 0.4 | 98.7 % | 47.6 % | 72.5 % |
| elong ≤ 1.6, 0.18 ≤ sharp ≤ 0.4 | 96.8 % | 13.7 % | 20.7 % |
| **elong ≤ 1.5, 0.18 ≤ sharp ≤ 0.38 (adopted)** | **96.1 %** | **11.3 %** | **17.8 %** |
| elong ≤ 1.45, 0.20 ≤ sharp ≤ 0.36 | 91.8 % | 7.3 % | 10.8 % |

```mermaid
flowchart LR
    A["clean detections<br/>(§2 cuts)"] --> B{"elong ≤ 1.5?"}
    B -- no --> X1["spike / trail"]
    B -- yes --> C{"0.18 ≤ sharp ≤ 0.38?"}
    C -- "> 0.38" --> X2["pixel hit"]
    C -- "< 0.18" --> X3["broad streak / sky"]
    C -- yes --> D["to clustering"]
```

Code changes: `events.py` computes `elong`, `sharp` per tile while loading (and keeps stamps only
for SNR ≥ `--snr-cand` seeds: the OOM fix; also `NpzFile` is now read once per tile — reading
`z['stamps']` inside a loop decompresses the whole array every time, which made the first calibration
run take > 20 min); `clean_mask` adds the two cuts; `plots.py` applies them to the injections too, so
the completeness curve includes their cost. `events.sbatch` memory 48G → 60G (mem-med maximum).

Rerun of stages C + D: `sbatch scripts/sn1084/events.sbatch` → **job 63327** (mem-med, 4 CPU, 60G, 3 h).

### 5.3 After the shape cuts (job 63327, 19.6 min): clustered artefacts remain

Clean detections at |SNR| ≥ 5 dropped from 958k / 745k (+/−) to **111k / 89k**. The shape cuts removed
1.68 M peaks for elongation (the counts in `summary.json` overlap: one peak can fail several cuts).
But 69,672 candidates (49k `single_epoch`) are still far too many. Count by threshold (clean, + / −):

| SNR ≥ | 6 | 8 | 10 | 15 | 20 | 30 | 50 |
|---|---|---|---|---|---|---|---|
| positive | 71226 | 40158 | 27076 | 12381 | 6210 | 2109 | 445 |
| negative | 47666 | 19010 | 9469 | 2362 | 747 | 137 | 26 |

At |SNR| ≥ 10, blank-sky positives still beat negatives 22.7k to 2.4k, and **plan 09 has 11.3k positives
against 600 negatives**, mostly in tiles x04y05 (1913) and x04y06 (1546).
(`srun -p mem-med -c 2 --mem 16G -t 20 python scripts/sn1084/inspect_hotspot.py 09 x04y05`):

![plan 09 hotspot](figures/sn1084/real/hotspot_plan09_x04y05.png)

*Left: plan 09 epoch image; right: its exposure count. Red = clean |SNR| ≥ 10 blank-sky positives of plan 09,
cyan = positives of the other plans, orange = negatives. Plan 09's form **lines along footprint
edges** (where NEXP steps) and **~100 px rings** (optical ghosts of bright stars or persistence). Each
looks PSF-like by itself, so every per-peak cut passes it. The cyan and orange points are spread
evenly, as real events and noise should be.*

The fix is a **same-epoch crowding cut**: reject a peak if ≥ 3 other clean |SNR| ≥ 5 peaks of the *same
epoch* lie within 64 px. The random density of clean peaks is ≈ 1.4 × 10⁻⁵ px⁻² per epoch, which gives
0.18 expected neighbours in 64 px. So the cut costs ~1 % of isolated real events. A supernova is only
"crowded" if it is in the middle of an artefact structure. `events.py --crowd-r 64 --crowd-max 3`
(defaults). `summary.json` now also gives `pos_neg_by_snr`, so the false-alarm rate (= the negatives) can
be read for any threshold.

Rerun: `sbatch scripts/sn1084/events.sbatch` → **job 63366** (mem-med, 4 CPU, 60G).

### 5.4 After the crowding cut (job 63366, 12.8 min)

`summary.json`: clean |SNR| ≥ 5 = **63,272 + / 56,578 −**; the crowding cut removed 80,359 peaks.
**35,858 candidates** (23,981 `single_epoch`, 11,840 `transient`, 37 `variable_point`).

| SNR ≥ | 6 | 8 | 10 | 15 | 20 | 30 | 50 |
|---|---|---|---|---|---|---|---|
| clean positive | 36694 | 18161 | 11146 | 4622 | 2408 | 897 | 147 |
| clean negative | 29702 | 12110 | 6213 | 1615 | 534 | 109 | 22 |
| excess (+ − −) | 6992 | 6051 | 4933 | 3007 | 1874 | 788 | 125 |

![SNR tails](figures/sn1084/snr_hist.png)

*Left: all local extrema; right: after every cut. Below SNR ≈ 8 the two tails agree: it is noise (non-Gaussian:
~10⁴ peaks at 5σ, where Gaussian noise gives ~10², hence the high thresholds). Above it the red excess grows with SNR.*

![top candidates](figures/sn1084/gallery_00.png)

*The six highest-SNR `transient` candidates. #3168 is still a streak: its seed peak passed the shape cut, and
it needs a cluster-level shape test. The other five are compact brightenings at 24–25 AB with smooth multi-epoch
light curves: #18841 rises over ~15 days and is gone 8 days later; #18695 peaks at day 13 and fades; #20083 is a
~2-day flare on a faint compact source; #12949 rises over 3 weeks, then drops by 97 % in the 1.4 days from plan 10
to plan 12. That is too fast for a supernova, and plan 12 is the odd-roll visit: check it before believing it.*

**Multi-epoch false alarms cannot be read from the negatives**
(`srun -p mem-med -c 2 --mem 16G -t 20 python scripts/sn1084/multi_epoch_far.py`; clusters of each sign separately):

| SNR ≥, epochs ≥ | 6, 2 | 8, 2 | 10, 2 | 15, 2 | 20, 2 | 10, 3 | 20, 3 |
|---|---|---|---|---|---|---|---|
| positive clusters | 1061 | 632 | 414 | 162 | 85 | 72 | 15 |
| negative clusters | 3839 | 2359 | 1404 | 395 | 101 | 792 | 57 |

Negatives win, and that is expected: with a leave-one-out reference an event that is bright in epoch *e* is
in the reference of every other epoch at 1/7 of its level, so it shows up *negative* there. The same holds
for any variable star. The sign test is only a clean null for single-epoch peaks.

### 5.5 Status and next steps (2026-11-27)

Done: stages A–D run end-to-end on real data. Three classes of real-image artefact were found and cut
(spikes/trails/pixel hits by shape; footprint-edge and ghost-ring structures by same-epoch crowding).
The OOM is fixed.
Not yet a clean candidate list: ~1,900 excess single peaks at SNR ≥ 20, and the 2-epoch list (85 at SNR ≥ 20)
needs vetting. Planned next:
1. **Cluster-level shape**: elongation of the summed difference stamp of all the cluster's epochs, which removes
   #3168-like streaks whose single seed peak looked round.
2. **Null for multi-epoch events**: run Stage B with a *time-scrambled* or *sign-flipped* epoch set, or use
   the injection run's non-injected peaks, instead of the negatives.
3. **F184 confirmation**: a real SN must appear in F184 in the same plans (84 exposures): run Stage A–B for F184
   and require a ≥ 3σ F184 counterpart.
4. Check plan 12 (only −53.5° visit) separately: a large share of `single_epoch` peaks at SNR ≥ 20 (284).
5. `plots.py` completeness does not yet include the crowding cut (expected cost ~1 %).

## 6. Known limits

- Events lasting most of the 37 days get into every reference and are partly subtracted; slow risers
  (e.g. superluminous SNe) need a reference from the first or last epochs only (`events.py` baseline is
  already quiet-epoch based, but detection uses leave-one-out).
- Only F158. F184 has 84 exposures over the same plans; a second filter would give colours (and is a
  strong check: a real SN appears in both).
- Plan 12 is one pointing at a third roll (−53.5°): small area, the largest PSF change, expect more dipoles.
- Magnitudes are PSF-stamp fluxes (21 × 21 px); light outside the stamp (~few %) is not corrected.

## 7. Best candidates and F184 confirmation (2026-11-28)

### 7.1 A "gold" list (`scripts/sn1084/best.py`)

`srun -p mem-med -c 2 --mem 16G -t 20 python scripts/sn1084/best.py` → `<root>/events/gold.csv`, figures
`notes/figures/sn1084/real/gold_0{0,1,2}.png`.

| cut | why |
|---|---|
| class `transient` or `variable_point` | not seen in one epoch only |
| peak SNR ≥ 10 | above the noise tail (§5.4) |
| ≥ 2 forced light-curve epochs at ≥ 3σ | the brightening is measured twice, independently |
| quiet epochs χ²/dof < 3 | flat when "off" (no residual junk around it) |
| seed elongation ≤ 1.3 | round |

Result: 35,858 → **1,542 gold** (by peak plan: 02 100, 04 303, 05 213, 06 106, 08 272, 09 331, 10 185, 12 32).
That is still far more than the tens of supernovae expected in ~0.3 deg² over 37 days.

![gold 7-12](figures/sn1084/real/gold_01.png)
![gold 13-18](figures/sn1084/real/gold_02.png)

*Ranks 7–18 (ranks 1–6 = §5.4 gallery). Light curves are ΔF in units of 10⁻³ MJy/sr · px.*

What the eye says about the top 18:
- **Fast plan-04 "flashes"** (#20083, #25876, #18004, #5820, #27606, #11838): peak in plan 04, already down
  to ~5–12 % in plan 05, 1.5 days later; flat everywhere else. A supernova lasts weeks, so these are not SNe.
  The 04 → 05 ratio is similar (≈ 0.1) for most of them, which points to something instrumental; flare stars
  are the astrophysical alternative. Next test: is the flux in **every exposure** of plan 04 (sky) or in
  only one or two (cosmic-ray shower / persistence that the mosaic outlier rejection kept)?
- **Streak**: #3168 and #3172 sit on the same bright streak (plan 10). A cluster-level shape test (§5.5 item 1)
  is still needed.
- **SN-like** (weeks-long rise/fall, compact, faint or no host): #18695 (peak day 13, faded by day 28),
  #9524 (day 6 → 13 rise, gone by day 36), #2272 and #18934 (rising day 13 → 36), #12514 (two peaks, needs a look),
  #18841 (rises over ~15 days and is gone 8 days later; §5.4).

### 7.2 F184 confirmation: jobs submitted

A real astrophysical change must also appear in F184 in the same plan. F184 has 12 exposures in each of
plans **02, 03, 05, 06, 08, 09, 10** (no 04, no 12: the plan-04 flashes can only be bracketed by 03 and 05).

The self-cal pattern of the deep F184 run (2026-11-08) was saved to `patterns_20261108`, and the F158 run of the same
command then overwrote it (pattern headers say NFILES = 185 = F158). So the F184 pattern is rebuilt first:

```mermaid
flowchart LR
    A["job 63702: roman-mosaic F184, all 84 exp<br/>--selfcal --selfcal-save patterns_F184"] -->|afterok| B["job 63703 (array 0-6): F184 epoch mosaics<br/>plans 2 3 5 6 8 9 10, --selfcal-from patterns_F184"]
    B --> C["next: forced F184 photometry at every<br/>F158 gold position, all 7 epochs"]
    C --> D["confirmed = ≥ 3σ F184 ΔF in an epoch<br/>where F158 is ≥ 3σ, same sign"]
```

```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
# cpun-2xlg, 18 CPU, 64G, 14 h
sbatch scripts/sn1084/selfcal_f184.sbatch                                         # job 63702
#   roman-mosaic --program 1084 --optical-element F184 --group-by filter --destripe --selfcal \
#     --selfcal-save <root>/01084/mosaics_selfcal/patterns_F184 --grid-from roman-grids/p01084.json \
#     --bin 8 --no-png --no-hips --max-mpix 2000 --out-dir <root>/01084/transients_F184/deep
# same resources, 7 tasks, after 63702 succeeds
FILT=F184 PLANS_STR="2 3 5 6 8 9 10" SELFCAL=patterns_F184 TROOT=transients_F184 \
  sbatch --export=ALL --array=0-6 --dependency=afterok:63702 scripts/sn1084/epoch_mosaics.sbatch   # job 63703
```

`epoch_mosaics.sbatch` now takes `FILT`, `PLANS_STR`, `SELFCAL`, `TROOT` (defaults = the F158 run), and
`diff.py`/`events.py` find `filter_*_n*` epochs, so `--root .../transients_F184` runs Stages B–C on F184 unchanged.

The confirmation step is written and queued behind the epoch mosaics:
`sbatch --dependency=afterok:63703 scripts/sn1084/confirm_f184.sbatch` → **job 63705** (mem-med, 4 CPU, 48G, 4 h).
`confirm_f184.py` does forced PSF photometry (same method as `events.py`) at every gold position in each F184 epoch.
The baseline comes from the plans that are quiet in F158; plan 03 has no F158, so it is measured but left out of the baseline.
Outputs: `<root>/01084/transients_F184/events/confirm_f184.csv`, `lc_f184.csv`; money plot
`notes/figures/sn1084/real/f184_confirm.png` (F184 vs F158 ΔF, and the distribution of F184 significance).

### 7.3 Still to do
- Read the F184 result (jobs 63702 → 63703 → 63705, about 10–12 h in total).
- Per-exposure test of the plan-04 flashes: does the flux appear in every L2 exposure of that plan, or only in a few?
- Cluster-level shape cut for streaks (#3168, #3172).

### 7.4 The six SN-like candidates

`srun -p mem-med -c 2 --mem 16G -t 20 python scripts/sn1084/best.py --cids 18695,9524,18841,2272,18934,12514 --name sn_like`

![SN-like candidates](figures/sn1084/real/sn_like_00.png)

*Each row: the epoch at peak, the leave-one-out reference, the difference, and the forced F158 light curve.
#18934 and #12514 fall to zero between plan 10 and plan 12 (1.4 days). Plan 12 is the single −53.5° pointing,
so check that drop before trusting it.*

### 7.5 GIFs through the epochs, and what they show

`srun -p mem-med -c 2 --mem 16G -t 20 python scripts/sn1084/gif.py --cids 18695,9524,18841,2272,18934,12514 --out $PWD/notes/figures/sn1084/real/gif`
(61 × 61 px = 6.6″ cut-outs of each F158 epoch mosaic, in time order, the same stretch in every frame, red circle = candidate.
Give `--out` as an absolute path: the first run with a relative path, under srun, wrote nothing that could be found.)

![grid](figures/sn1084/real/gif/sn_like_grid.gif)

Per candidate, with the light curve and the current epoch marked: `figures/sn1084/real/gif/cand_<cid>.gif`.

**Finding: most of these "SN-like" events are sharper than the PSF.** At peak, #18695, #12514 (plan 08), #18841 and
#18934 (plan 09) are 1–2 px squares. The stars in the same cut-outs are ~4–5 px wide (size_psf = 1.68 px rms).
Light from the sky cannot be sharper than the PSF, so these are almost certainly **detector-pixel artefacts**, not supernovae.
Only #2272 looks PSF-shaped; #9524 is faint and unclear.

Why they look like slow transients: all of them peak in plans 08–10, which share the −28.2° roll and repeat the same pointings.
A warm or hot pixel that turns on after about day 10 and is not in the DQ mask lands on the same sky pixel in every exposure
at that roll. It is then absent at roll 0° (plans 02–05) and lands somewhere else at −53.5° (plan 12): exactly the "drop to
zero in 1.4 days" seen in #18934 and #12514. Why the cuts missed it: a 2×2 square has sharpness ≈ 0.25, inside the 0.18–0.38
window that the cut keeps.

Next tests:
1. For each candidate and exposure, map the sky position back to (SCA, detector x, y). One detector pixel in every exposure
   = artefact.
2. Add a "narrower than the PSF" cut, e.g. the flux in the central 2×2 px over the flux within r ≤ 4 px, calibrated on the injections.
3. F184 (job 63705) is an independent check: a hot pixel in an F158 exposure does not appear in F184 at the same sky position.

### 7.6 Tracing the six candidates back to detector pixels: all six are warm pixels

```mermaid
flowchart LR
    A["candidate RA, Dec"] --> B["trace_pixels.py: per exposure + SCA, affine fit<br/>to roman-phot stars within 90″ → detector x, y<br/>(799 exposure-SCA pairs, no download)"]
    B --> C["stamp_l2.py (SLURM array 0-7): stream those 646 L2 SCAs,<br/>exact gwcs inverse, 15×15 stamp, r = 2 px aperture flux"]
    C --> D{"flux in every exposure<br/>of an 'on' epoch?"}
    D -- "only in exposures on one detector pixel" --> E["detector artefact"]
    D -- "in all, whatever the pixel" --> F["sky source"]
```

Commands:
```bash
srun -p mem-med -c 2 --mem 16G -t 30 python scripts/sn1084/trace_pixels.py \
     --cids 18695,9524,18841,2272,18934,12514 --fig $PWD/notes/figures/sn1084/real
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
sbatch --array=0-7 scripts/sn1084/stamp_l2.sbatch       # job 63710, mem-med 4 CPU 32G; 3.6-4.1 min per task
srun -p mem-med -c 2 --mem 16G -t 20 python scripts/sn1084/stamp_l2.py --merge
```
Outputs: `<root>/events/trace_pixels.csv`, `l2stamps.csv`, `l2stamps_summary.csv`; figures `trace_<cid>.png`, `l2_<cid>.png`.
The affine positions agree with the gwcs inverse to 0.47 px (median).

**Result.** For every candidate, *all* the bright single exposures land on **one detector pixel** (±1 px of rounding),
and the other exposures of the same epochs, which see the same sky through other pixels, show nothing:

| cand | detector pixel (SCA: x, y) | bright exposures on that pixel, median S/N per plan | other exposures, same epochs |
|---|---|---|---|
| #18695 | SCA 1: 2849, 1933 | plan 08: 7 at 118σ; 09: 6 at 56σ | ≈ 0σ |
| #18841 | SCA 2: 1956, 2107 | 08: 7 at 51σ; 09: 6 at 116σ | ≈ 0σ |
| #9524 | SCA 12: 2902, 240 | 08: 7 at 85σ; 09: 6 at 28σ | ≈ 0σ |
| #12514 | SCA 13: 3406, 178 | 08: 7 at 52σ; 09: 6 at 29σ; 10: 6 at 27σ (DQ bit 2²⁴ set in most) | ≈ 0σ |
| #18934 | SCA 1: 1830, 614 | 08: 7 at 1σ (off); 09: 6 at 52σ; 10: 6 at 53σ | ≈ 0σ |
| #2272 | SCA 18: 1193, 2388 | 08: 7 at 12σ; 09: 6 at 64σ; 10: 6 at 61σ | ≈ 0σ |

![L2 per exposure, #18695](figures/sn1084/real/l2_18695.png)

*Top: r = 2 px flux in every single L2 exposure at #18695's sky position. Red = plans 08/09, where the mosaic says "on".
Within each "on" plan the points split into two groups: ~7 exposures at 25–30 (08) or ~8 (09), and the rest at 0.
Bottom: the L2 stamps. The bright ones are a compact **plus-shaped** spot: one hot pixel plus interpixel-capacitance
coupling into its 4 neighbours, not a PSF.*

**Why it fooled the pipeline.**
- 1084 repeats the same pointings and dithers, and plans 06–10 share the −28.2° roll.
  So one detector pixel looks at the same sky spot in ~7 exposures of each plan.
- The mosaic's outlier rejection compares the exposures that cover a sky pixel. 7 of ~25 is too many to be called an outlier.
- The pixel's level changes from plan to plan (it turns on after day 13 for #18934, and fades 08 → 09 for #18695 and #9524).
  So the leave-one-out difference sees a "light curve". In the rolls where this detector pixel does not land there (0°, −53.5°),
  the event "disappears": that is the sudden drop into plan 12.
- After resampling, the IPC cross is a 2×2 square, which passes the sharpness window (§7.5).

**Conclusion:** none of the six SN-like candidates is real. The plan-04 "flashes" (§7.1) are probably the same thing
(warm pixels at roll 0°, plans 02–05). The next pipeline change must be a **per-exposure consistency veto**:
for a candidate, measure every L2 exposure that covers it and require the epoch's excess to be present across
*different* detector pixels (for example ≥ 3σ in ≥ 60 % of the covering exposures, and no single detector pixel holding most of the signal).
Cheaper first step: build a "warm pixel per epoch" mask from pixels that are high in all exposures of an epoch
relative to the other epochs at the same detector position, and apply it in Stage A.

## 8. Per-exposure veto on all 1,542 gold candidates (2026-11-28)

```mermaid
flowchart TD
    A["1542 gold (§7.1)"] --> B["vet_l2.py: stream all 186 F158 exposures × used SCAs (SLURM 16 tasks),<br/>gwcs-invert every gold position, r = 2 px flux in every L2 exposure"]
    B --> C["change = flux − median of the quiet-plan exposures (+3 % of it in the error)"]
    C --> D{"PEAK plan: ≥ 60 % of covering exposures ≥ 3σ<br/>and ≤ 50 % of the flux on one detector pixel?"}
    D -- "no: 1496" --> X1["warm pixel / single-exposure artefact"]
    D -- "yes: 33" --> E{"brightest source within 15 px<br/>> 20× the candidate's change?"}
    E -- "yes: 20" --> X2["bright-star PSF-wing feature"]
    E -- "no: 13" --> F["by eye (montage)"]
    F --> G["4 promising, 5 artefacts, 4 unclear"]
```

Commands:
```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
sbatch --array=0-15 scripts/sn1084/vet_l2.sbatch     # job 63721: mem-med, 4 CPU, 32G; all 16 COMPLETED, ~12 exposures/task
srun -p mem-med -c 4 --mem 48G -t 60 python scripts/sn1084/vet_l2.py --merge
#   (merge is baseline-subtracted; peak-plan selection then done inline -> events/vet_l2_peak.csv)
srun -p mem-med -c 2 --mem 16G -t 20 python scripts/sn1084/near_star.py                  # -> events/vet_final.csv
srun -p mem-med -c 2 --mem 16G -t 20 python scripts/sn1084/montage.py --cids <13 ids> --name final13
srun -p mem-med -c 2 --mem 16G -t 20 python scripts/sn1084/gif.py --cids <13 ids> --name final13 --out $PWD/notes/figures/sn1084/real/gif
```

### 8.1 Two traps found on the way
1. **Total light vs change.** The first merge required ≥ 3σ *aperture flux* per exposure, and 58 passed. Any candidate on a
   static galaxy or star passes that trivially. The flux must be measured relative to the same position in the quiet plans,
   which leaves 72 passing in some "on" plan.
2. **Pass in the peak plan.** Many of the 72 passed only in a plan that was not their peak (e.g. #21443: peak in 09, pass in 02).
   That is roll-dependent aperture flux on a host or neighbour. Requiring the veto to pass in the candidate's own peak plan
   leaves **33**.

### 8.2 Bright-star PSF features
20 of the 33 lie 13–15 px (≈ 1.5″) from a star 200–4,000× brighter than the candidate's change (`near_star.py`, on a 61 × 61
cut-out of the median epoch image). Real transients have no reason to prefer that distance from bright stars, so these are a
roll-dependent PSF-wing feature. A first check with the 21 × 21 stamps missed most of them: the star sat just outside r = 10 px.

### 8.3 The 13 survivors by eye

![final 13](figures/sn1084/real/final13_montage.png)

*One row per candidate, one column per epoch (blank = not covered). The stretch is set by the candidate's own peak.
Each title is the forced light-curve S/N in that epoch (red ≥ 3σ). Animated version: `figures/sn1084/real/gif/final13.gif`.*

| class | candidates | why |
|---|---|---|
| **promising** | **#25190, #3131, #31660, #31594** | faint and off on days 0–9; compact brightening from day 13 or 28; on or next to a galaxy. Not roll-locked: plan 06 (same −28° roll as 08–10) is off, and #25190 and #3131 stay on in plan 12 (−53.5°) |
| artefact | #31335 | a stray-light / satellite streak crosses it in plans 06–10 |
| artefact | #1246, #32710, #7575 | inside bright-star halos, spikes or stray-light fans |
| artefact | #3728 | "off" only in plan 02, constant everywhere else: a plan-02 baseline problem |
| unclear | #33627, #22695, #32977, #23752 | noisy fields, partial coverage |

| cand | RA, Dec | peak plan, mag | per-exposure veto (peak plan) |
|---|---|---|---|
| #25190 | 264.91801, +73.21130 | 09, 26.9 AB | 92 % of 24 exposures ≥ 3σ, over 4 detector pixels |
| #3131 | 262.89946, +73.07003 | 09, 27.0 AB | 92 % of 24, 4 pixels |
| #31660 | 265.18971, +73.01162 | 09, 26.5 AB | 83 % of 18, 3 pixels |
| #31594 | 265.09638, +73.05016 | 09, 26.7 AB | 88 % of 24, 4 pixels |

### 8.4 Next
- F184 at these four positions (job chain 63702 → 63703 → 63705, `confirm_f184.csv`). F184 has plans 08, 09 and 10, so all four are testable.
- Light-curve fit: a type Ia template at a free redshift and peak date vs a slow-rise alternative. Host photometric redshift from the deep mosaics.
- Fold the per-exposure and near-star vetoes into `events.py`. Build a warm-pixel mask for Stage A.

## 9. Light curves, SN-template fits and host photo-z for the 4 promising candidates (2026-11-28)

![4 candidates](figures/sn1084/real/promising4_montage.png)

`srun -p mem-med -c 2 --mem 16G -t 20 python scripts/sn1084/montage.py --cids 25190,3131,31660,31594 --name promising4 --half 25`

```mermaid
flowchart LR
    A["deep F087/F106/F129/F158/F184 mosaics<br/>(same p01084 grid)"] --> B["host = smoothed F158 peak within 1.6″<br/>minimising distance/√peak; r = 0.54″ aperture"]
    B --> C["photo-z: 12 eazy fsps_QSF_12_v3 templates,<br/>non-negative sum, z = 0.05–4, WFI bandpasses"]
    D["F158 forced light curve (8 epochs)"] --> E["sncosmo: SALT3 Ia (c = 0), Nugent IIP / IIL / Ibc<br/>on z = 0.1–2.5, multi-start t0"]
    C -->|"p(z) weight"| E
    E --> F["best fit per class + implied peak M vs class range"]
```

Command (after `pip install sncosmo iminuit eazy` into the roman-mast-tools env; templates via `eazy.fetch_eazy_photoz()`):
`srun -p mem-med -c 4 --mem 32G -t 90 python scripts/sn1084/sn_fit.py --cids 25190,3131,31660,31594`
→ `notes/figures/sn1084/real/sn_fits.png`, `<root>/01084/transients/events/sn_fit_summary.csv`, `sn_fit.pkl`.

![SN fits](figures/sn1084/real/sn_fits.png)

*Columns: deep F158 cut-out (+ = SN, ○ = host aperture); host SED with the best template (the spikes are template emission lines);
host p(z) (grey = 16–84 %); F158 light curve with the best fit of each class (z chosen by χ² − 2 ln p(z)); and the peak absolute
magnitude each class would need at each z (shaded bands = typical ranges: Ia −19.3 ± 0.3; IIP −16.8 ± 1.0; IIL −17.8 ± 0.9; Ibc −17.6 ± 0.9).*

| cand | host offset | host photo-z (16–84 %) | light curve | Ia (SALT3) | CC (Nugent) best |
|---|---|---|---|---|---|
| #25190 | 0.32″ (on the elongated galaxy) | 1.37 (0.37–2.14) | rise from day 9, plateau / peak ~ day 30–37; 7 epochs | χ² 9.7/5, M = −18.1, 4σ too faint | IIP χ² 8.0/6 at z 1.5, M = −17.9; Ibc 8.7/6 |
| #3131 | 0.69″ | 1.73 (1.02–1.75) | same shape as #25190; 7 epochs | χ² 12.0/4, M = −18.2, 3.6σ faint | Ibc χ² 9.3/5, M = −18.3; IIP 11.7/5 |
| #31660 | 1.55″ (bright galaxy) | 1.21 (0.33–1.57) | off to day 13, rising at days 28 and 36; no plan 12 | χ² 2.6/4, M = −18.6 | all CC χ² ≈ 2.4–2.8 |
| #31594 | 0.76″ | 1.03 (0.35–1.60) | as #31660 | χ² 3.9/4, M = −18.0 | IIP/IIL χ² 2.0/5 |

**What this does and does not say**
- All four look like real, slowly rising transients: weeks-long rises that are smooth across 2–4 epochs. That fits SNe at z ≈ 1–2,
  where time dilation stretches a ~15-day rest-frame rise to 30–45 observed days.
- **The class is not constrained.** With one band and ≤ 7 epochs, every template fits about equally well (Δχ² ≤ 4). SALT3 needs z ≥ 0.62
  to reach F158 in the rest frame (it ends at 1.1 μm), and colour is fixed at c = 0, so "Ia too faint by 3.6–4σ" may just mean
  extinction or a wrong z. It is not a rejection.
- **The host photo-z is broad** (5 bands, 0.87–1.84 μm, no optical; spiky p(z) driven by template emission lines). Only #3131 has a
  fairly sharp peak (z ≈ 1.75, with a secondary peak at 1.0).
- Host matching: #25190 first took a compact neighbour 1.3″ away (brightest peak). Choosing by distance/√peak puts it on the galaxy it
  sits on (0.32″), and its z changed from 0.60 to 1.37. For #31594 the chosen host is the compact source 0.76″ away; check by eye.

**What would decide it:** F184 at the same epochs (jobs 63702 → 63703 → 63705, in progress) gives a colour at each epoch and pins c and
z. Then F129/F106 follow-up epochs would help, and so would a spectroscopic redshift of the hosts. #25190 and #3131 are the best placed:
they have plan-12 coverage, and the plateau shows that the peak is being reached.

## 10. F184 confirmation from single L2 exposures (2026-11-28)

No F184 mosaics needed: stream all 84 F184 L2 exposures (all SCAs), invert each SCA's gwcs at the four positions,
measure an r = 2 px aperture flux, subtract the median of the early plans (02–06), and average per plan.
The per-plan error is the larger of the formal error and the exposure-to-exposure scatter / √n.

```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
sbatch --array=0-7 scripts/sn1084/l2_points.sbatch --filter F184 --cids 25190,3131,31660,31594   # job 64699, mem-med 4 CPU 32G, 4.2-4.7 min/task
srun -p mem-med -c 2 --mem 16G -t 20 python scripts/sn1084/l2_points.py --filter F184 --cids 25190,3131,31660,31594 --merge
```
Outputs: `<root>/01084/transients/events/l2_points_F184/{exposures,summary}.csv`, figure `notes/figures/sn1084/real/l2_f184_confirm.png`.

![F184 confirmation](figures/sn1084/real/l2_f184_confirm.png)

*Left: change in a 2 px aperture in every single L2 exposure (small dots) and per-plan means (big points), F158 in blue and F184 in red,
measured the same way. Right: the mean F184 L2 stamp of the early plans, of plans 09+10, and their difference (15 × 15 detector px):
a new compact source at the centre.*

| cand | F184 plan 08 | F184 plan 09 | F184 plan 10 | F184/F158 (r = 2 px, plans 09–10) |
|---|---|---|---|---|
| #25190 | −0.0σ | **10.0σ** | **12.2σ** | 0.55–0.67 |
| #3131 | 4.1σ | **9.6σ** | **8.5σ** | 0.52–0.53 |
| #31660 | 0.8σ | 3.0σ | **9.7σ** | 0.42–0.48 |
| #31594 | 0.0σ | **9.2σ** | **10.9σ** | 0.51–0.66 |

**All four are confirmed in F184.** The brightening appears in a second filter at the same epochs. The light-curve shape follows F158
(#3131 already shows at 4σ in plan 08, where F158 is at 12σ; #31660 rises latest, as in F158). ~~The F184 exposures put these positions
on different detector pixels from F158~~ (wrong: F184 reuses the same dither pixels as F158; see §12). The 12 single exposures per plan scatter
around the plan mean as expected.

The colour is a rough guide only. ΔF(F184)/ΔF(F158) ≈ 0.4–0.7 in a fixed 2 px aperture, and the wider F184 PSF puts less light in that
aperture, so the true f_ν ratio is somewhat higher. Put through the SN templates with an encircled-energy correction, it would constrain the type and z (§9).

## 11. Money plot: F158 + F184 for the 4 promising candidates (2026-11-28)

```mermaid
flowchart LR
    A["F158 epoch mosaics (§3, plans 02–12)"] --> C["4.4″ cut-out at the candidate, same pixel<br/>on the shared p01084 grid in both filters"]
    B["F184 epoch mosaics (jobs 63702→63703, plans 02–10)"] --> C
    D["single-L2 r = 2 px fluxes<br/>F158: vet_l2_exposures.csv (§8), F184: l2_points_F184 (§10)"] --> E["per-plan ΔF vs plans 02–06,<br/>S/N in each stamp, μJy light curve"]
    C --> F["money_f158_f184.png"]
    E --> F
```

Command (reads existing mosaics and photometry only):
`srun -p mem-med -c 2 --mem 16G -t 20 python scripts/sn1084/montage_f158_f184.py --cids 25190,3131,31660,31594`

![money plot](figures/sn1084/real/money_f158_f184.png)

*Two rows per candidate (blue frame = F158, red = F184), one column per plan, in time order. Each cut-out comes from that plan's
epoch mosaic, so all stamps are on the same sky grid. The stretch is set per candidate and band (−2σ to the peak). Each box shows the S/N of that plan's
change in single L2 exposures (coloured if ≥ 3σ). Grey = that filter was not observed in that plan (F158: plan 03; F184: plans 04, 12)
or the tile is not covered (#3131 plan 06 F158, #31660 plan 12). Right: μJy in a 2 px aperture, not aperture-corrected (×0.284 from MJy/sr·px at 0.11″).*

**First attempt dropped:** averaging single-L2 stamps (scripts/sn1084/money_f158_f184.py) mixes detector orientations, because the
plans have different rolls. The early and late stamps did not line up. Use mosaic cut-outs on a common grid for stamps.

What it shows: in both bands a compact source appears at the same sky position, on or next to a galaxy that stays fixed in every epoch.
It is absent on days 0–9 and shows from day 13 (#3131, #25190 F158) or day 28 (all four). The two filters rise together. F184 is ≈ 0.5–0.65 × F158 in the fixed aperture.

## 12. Are the candidates at the same detector pixels? (2026-11-28)

Check (login node, reads only `vet_l2_exposures.csv` and `l2_points_F184/exposures.csv`): for every exposure, the (SCA, x, y)
of each candidate; then the late-plan signal per 3×3-px pixel group.

| cand | late exposures (plans 08–12) | distinct pixel groups | SCAs | early exposures on a late pixel |
|---|---|---|---|---|
| #25190 | 108 | 10 | 4, 5, 14 | 0 |
| #3131 | 107 | 12 | 1, 17, 18 | 0 |
| #31660 | 69 | 9 | 4, 7, 10, 12 | 0 |
| #31594 | 99 | 15 | 4, 5, 7, 8, 10, 13 | 0 |

- **Not one pixel.** In each plan the source lands on 4–6 dither positions, 1000s of px apart, and often on different SCAs.
  Every group shows the brightening (median per-exposure S/N 3–7 in F158, 2–6 in F184). The only exception is one #31594 exposure on SCA 5 (−0.1σ).
  A warm pixel would show at one position only.
- **Plans 10/12 add new pixels.** Plan 12 F158 (−53.5° roll: #25190 on SCA 4, #3131 on SCA 18) and #31660 plan 10 (SCAs 10 and 12) put the source on
  pixels never used before, and it is still there.
- **F158 and F184 share pixels.** Within a plan, F184 lands on the same pixels as F158 (closest ≤ 0.1 px), so the second filter
  is *not* an independent-pixel test. The §10 statement is corrected.
- **Caveat.** The late dither pattern never repeats an early one (0 early exposures on a late pixel), so the same pixel can't be compared early vs late.
  The evidence is the same signal at many unrelated pixels.

## 13. Vetting an external candidate list (15 RT26* objects, 2026-11-29)

We were given a list of 15 candidates (`RT26*`) from an independent pipeline: filters, first/last detection, its real/bogus
label, CNN score, photometric class and host z. Stored as `<root>/01084/transients/events/rt26_list.tsv`.
The aim was to run the same single-L2 test (§10, §12) on all 15 in F129, F158 and F184.

```mermaid
flowchart LR
    A["rt26_list.tsv (15 RA/Dec)"] --> X["cross-match to our candidates.csv / gold / vet tables"]
    A --> B["l2_points.py --pos-csv (new option): every L2 exposure in F129 / F158 / F184,<br/>gwcs-invert, r = 2 px aperture, 15×15 stamp"]
    B --> C["rt26_vet.py: ΔF vs baseline plans 02–08 (02–03 for RT26kxl),<br/>per plan: S/N, frac ≥ 3σ, # detector pixel groups ≥ 3σ, top-pixel share"]
    C --> D{"'on' plan: S/N ≥ 5, ≥ 50 % of exposures ≥ 3σ,<br/>≥ 2 pixel groups, ≤ 60 % of flux on one"}
    D --> E["verdict: on in ≥ 2 filters = real"]
```

Commands:
```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
P=<root>/01084/transients/events/rt26_list.tsv
for F in F129 F158 F184; do sbatch --array=0-7 --job-name=rt26-$F scripts/sn1084/l2_points.sbatch --filter $F --pos-csv $P --tag rt26; done
#   jobs 67304 (F129), 67305 (F158), 67306 (F184): mem-med, 4 CPU, 32G; all 24 tasks COMPLETED
srun -p mem-med -c 2 --mem 16G -t 20 python -W ignore scripts/sn1084/rt26_vet.py
```
Outputs: `events/l2_points_{F129,F158,F184}_rt26/exposures.csv`, `events/rt26_perplan.csv`, `events/rt26_verdict.csv`,
figure `notes/figures/sn1084/real/rt26_vet.png`.

**Coverage.** F129 has only 3 epochs: plans 03 and 05 (days 2–6) and plan 10 (day 36). So every F129 "first seen 2026-11-06"
in the list is plan 10 against days 2–6. F184 has plans 02–10, without 04 or 12. Plan 12 is a single F158 pointing, so there it can
only ever be "one pixel group". That is structural, not a warm-pixel sign, and plan 12 is ignored in the verdict.

![RT26 vet](figures/sn1084/real/rt26_vet.png)

*One row per object: ΔF in a 2 px aperture in every single L2 exposure (dots) and the per-plan means (F129 green, F158 blue, F184 red).
Right: mean L2 stamp before day 14 | after day 20 | difference. These mix rolls, so a static neighbour can leave a dipole.*

| name | list label | our pipeline (F158) | single-L2 result | our verdict |
|---|---|---|---|---|
| RT26hmb | REAL | #21688, candidate, not gold | off to day 28; on day 36 in F129 17σ, F184 9σ, F158 14–30σ; sits on a bright-star wing (stamp) | **real, new at day 36** (check the star wing) |
| RT26izw | REAL | none (4.8″) | off to day 28; F129 18σ, F184 9σ at day 36, F158 46σ in plan 12 | **real, new at day 36**, on a galaxy |
| RT26hox | REAL | #894: failed the veto (2 pixels, 52 % on one) | F158 28σ day 28, three filters | **real**; our veto was too strict |
| RT26ipf | REAL | #2568: passed the veto, dropped by `pk_ok` | peak day 28 (F158 33σ), three filters, 6 pixel groups | **real**: best by S/N; `pk_ok` lost it |
| RT26lzv | REAL | #8100 (plan-12 peak, 1 pixel) | F129 18σ, F158 9σ at day 36; F184 only 2.5σ | **likely real**; faint or late in F184 |
| RT26kxa | REAL | none (6.6″) | F158 7–13σ but only ≤ 40 % of exposures ≥ 3σ; 10σ already at day 0 | **doubtful**: noisy baseline, no 2nd filter |
| RT26acfg | REAL | **#31594** (our promising 4) | three filters | **real** (agrees, §8–11) |
| RT26oyu | REAL | #1357: failed the veto (56 % on one pixel) | on from day 6–13, flat to day 36, 2 filters | **real but slow / long-lived**: variable or AGN rather than SN? |
| RT26phl | REAL | **#3131** (promising 4) | three filters | **real** (agrees) |
| RT26wqw | REAL | none (4.2″) | F129 7σ only; F158/F184 < 4σ; stamp = dipole on a bright neighbour | **doubtful**: probably subtraction residual |
| RT26uue | REAL | **#25190** (promising 4) | three filters | **real** (agrees) |
| RT26mvv | BOGUS | #32630: passed the veto, dropped by `pk_ok` | F129 49σ, F158 35σ, F184 14σ; clean point source | **real**: brightest of all; the list's BOGUS is wrong |
| RT26kxl | BOGUS | none (10″) | already on at day 4, plateau days 13–36 in all three filters | **real variable source** (not a new SN) |
| RT26vbl | BOGUS | **#31660** (promising 4) | three filters | **real**: the list's BOGUS is wrong |
| RT26adhk | BOGUS | none (9″) | < 2σ in every plan and filter | **not detected**: agree BOGUS |

**Summary.**
- **11 of 15 are real changes seen in ≥ 2 filters, on ≥ 2 detector pixel groups.** RT26kxl and probably RT26oyu are long-lived variables,
  not young SNe. RT26lzv is likely real (F129 + F158). RT26kxa and RT26wqw are doubtful. RT26adhk is not there.
- **3 of the list's 4 BOGUS are real** (mvv, vbl, kxl). Its `lc_real_bogus` seems to penalise single-filter, single-epoch
  detections. RT26mvv is the brightest change of all 15 (F129 2.2 MJy/sr·px).
- **What this tells us about our pipeline.** It found 10 of the 15 (≤ 0.11″). The 5 missed are mostly ones first seen in F129/F184
  (we searched F158 only) or slow (kxl was already on in our reference epochs). But the gold/veto steps lost good ones:
  - `pk_ok` (veto must pass in the peak plan) dropped **#2568 (ipf)** and **#32630 (mvv)**, the two highest-S/N real events. Fix: accept a pass in any plan within ±1 of the peak.
  - The top-pixel ≤ 50 % rule dropped **#894 (hox)** at 52 % and **#1357 (oyu)**: with 2–3 dithers per plan a real source
    naturally puts ~50 % on one group. Fix: require ≥ 2 groups each ≥ 3σ instead of a flux share. (This test came from the warm pixels of §7.6, which sat at ~100 %.)
  - Our 4 "promising" ones (§8) were not the best: by L2 S/N, ipf, mvv, hox, kxl and hmb are all brighter.
- Our list adds that RT26hmb and izw are **new at day 36**. Their peak and type are still open.

**Next:** relax the two veto rules and re-run `vet_l2.py --merge` on all gold candidates; run a deep F129 search on plan 10
(the list's F129-only finds); run `sn_fit.py` with three-filter photometry on the 11 real ones; check RT26hmb against the neighbouring star wing.
