# M13 (program 1055) F146: transient / variability search by detection in difference images — plan

Replaces steps 2 and 4–6 of `m13_allsca_plan.md` (master list → per-star light curves → search). Same data:
720 exposures per SCA (observations 4–13, 72 pointings × 10 observations, 66 s each, ~17.5 h), all 18 SCAs.

## Why change

The old pipeline measures every master-list star in every exposure, then searches the light curves. Any error in
the master list or the PSF becomes a fake event:
- 85–97 % of the "isolated" search stars have a master source within 3 px (SCA03: median 1.6 px, ~15 % of the
  flux, at preferred angles) = PSF-mismatch residuals fitted as sources; ~10 % of positions stuck on a whole pixel.
- Undersampled PSF + 4 × 4 px dither: a slightly wrong position gives a light curve that follows the dither
  position. The step-5 candidates were almost all of this kind, or one bad exposure set, or regional systematics.

The new pipeline looks for **changes in the difference images** first and measures only what changed. A wrong PSF
or catalogue cannot make a source vary there: a static star subtracts to noise wherever the master list put it.

## What is kept

- Streaming, bad mask (`BAD_DQ_BITS | GW_AFFECTED_DATA | not finite`), `data + dumo`, > 5000 DN/s unusable,
  REF gwcs per SCA, native stacks (step 1) — all from `allsca/common.py` / `pointing.py`.
- The DIA reference: per pointing, leave-one-out median of the other 9 exposures, z/c per 512-px tile, shift
  terms (`M13_GRAD=1`). Step 3 showed it works on every SCA (normalised difference MAD 1.00–1.02).

Dropped: `master.py` as the photometry list, `lc.py`, the dither correction, `iso`, `decontam.py`.

## Time sampling (what "persistent" means here)

The 10 exposures of one pointing come from the 10 observations, i.e. are spread over the whole 17.5 h. Exposures
consecutive in time are at **different pointings** (different pixels, ~1.5 min apart). So:
- a real event lasting ≥ ~5 min shows in several time-consecutive exposures, **at the same sky position but on
  different detector pixels**;
- a detector artefact (hot/unflagged pixel, persistence, jump) stays on the same pixel and jumps around on the sky.
This is the main artefact test, and it needs no model.

Limit: an event covering ≥ ~5 of the 10 observations (≳ 8 h) gets into the median reference and is partly
subtracted. Long-period variables need a different reference (step 6).

## Steps

### 1. Difference-image pass (`diff.py`, SLURM: one task per SCA × pointing, 17 × 72 = 1224 tasks)
Same streaming and reference as `pointing.py`. Per exposure:
- noise-normalised difference S = (D − z·R − c) / √(E² + z²·var_R), bad pixels and saturated cores (stack NEXP
  holes, > 5000 DN/s in R) masked;
- detection map = S convolved with the native PSF (used only as a matched filter, so errors in it cost a little
  sensitivity, not false events), normalised to unit noise from its own clipped MAD;
- keep peaks with |significance| ≥ 4 (both signs: dips and brightenings);
- per detection save: x, y (exposure pixels), RA/Dec (exposure gwcs), significance, forced ΔF (PSF-weighted sum
  at the peak, fixed position), reference flux there, DQ bits within 2 px, pixel phase, and a 21 × 21 px stamp
  of D, R and S (float16);
- per exposure save: noise MAD, z/c per tile, number of peaks (a jump in this flags a bad exposure).
Output: `scaNN/diff/parts/<exp>.npz/.json`. Expected size: a few MB per exposure (4σ peaks of pure noise are
~10³–10⁴ per 16 Mpx image; stamps dominate), so ~10–50 GB in total. Measure on the test.
Cost: about step 3's DIA half again plus streaming, ~4–5 min per task, ~100 task-hours, ~2.6 TB streamed.

### 2. Sky clustering (`events.py`, per SCA, minutes)
- Put every detection on the REF frame (RA/Dec), sort by time.
- Cluster within 1.5 px (0.16") on the sky. A **candidate** = ≥ 3 detections of the same sign in exposures
  within a sliding window (e.g. 2 h), from ≥ 2 different pointings.
- Artefact vetoes (all from the detection table, no images):
  - pixel-fixed: the same exposure pixel gives detections at ≥ 2 sky positions → bad pixel, veto that pixel;
  - single observation: all detections from one observation (one pointing set) → reject;
  - bad exposure: exposures with an outlier peak count are left out;
  - first visit / known streak and halo zones (SCA09 streak, SCA11 patch, saturated-star spikes from the stack)
    → flagged, not dropped, so they can be counted.

### 3. Forced light curves at candidates
Candidates should number hundreds per SCA, not 10⁵ stars. Two options (to choose after the step-1 test):
- (a) **one more streaming pass**, only for the SCAs and pointings with candidates: forced ΔF at fixed sky
  positions in all 720 differences (PSF-weighted sum, no fit). Same cost as step 1 at worst.
- (b) **keep S on scratch** during step 1 (float16, ~33 MB per exposure, ~400 GB for 12 240), read stamps from
  it, delete afterwards. No second pass; needs the disk space.
Light curve = ΔF(t) at the candidate position + the reference flux of the star there (from R, not the master).

### 4. Attribution
Which star varies: the centroid of the summed difference stamps over the event (not the master position).
Matched to the nearest source in the stack (roman-phot-style detection is fine here: only used for the name and
the baseline flux) and to Gaia DR3 when bright. Offset > 0.5 px from every stack source → noted (blend or
faint variable). This replaces decontamination: the neighbour is identified by where the change is.

### 5. Classification and report
Per candidate: dip / brightening / periodic (Lomb–Scargle and BLS on the candidate light curves only, with
`m13_lc_tools`), duration, depth, number of pointings involved, vetoes passed. Plots: S stamps in time order
next to the light curve, with the dither position marked (artefacts are obvious there). One table for all SCAs
with RA/Dec, SIMBAD match.

### 6. Validation (before trusting any candidate)
- **Injections**: add PSF-shaped dips and flares (depths 0.5–5 %, durations 15 min–4 h) to real stars in the
  raw exposures inside `diff.py` (flag `M13_INJECT`, a seeded list per SCA), run steps 1–3, measure the recovered
  fraction vs depth/duration/flux and the false-alarm rate. One SCA, sparse (SCA01) and dense (SCA03), ~1 h each.
- **SCA02**: run the new pipeline on SCA02 (local files, `M13_L2DIR`) and compare with the old SCA02 results
  (`var/candidates_final.csv`, 26 DIA candidates, known EBs / SX Phe / RR Lyrae): what is found, missed and why.
- Long-period variables (longer than ~8 h): reference = native stack instead of the leave-one-out median, as a
  second, separate search (not in the first version).

## Order and costs

| step | test first | full | compute |
|---|---|---|---|
| 1 diff.py | SCA01 + SCA03, 1 pointing each: time, size, peaks per exposure | 1224 tasks | ~100 task-h, 2.6 TB streamed |
| 2 events.py | same SCAs | per SCA | minutes |
| 3 forced LCs | — | (a) or (b) | (a) ≤ 100 task-h / (b) 400 GB scratch |
| 4–5 | — | per SCA | minutes–1 h |
| 6 injections + SCA02 | SCA01, SCA03 | SCA02 | ~3 × step 1 on 1 SCA |

Do step 6's injections on the two test SCAs **before** the full step 1, so the thresholds (4σ, ≥ 3 detections,
2 h window) are set from the measured false-alarm rate, not guessed.

## Decisions for the user

1. Step 3 option (a) second pass or (b) scratch space (~400 GB)?
2. Which events matter most (transit-like dips of what depth/duration, flares, variables)? This sets the
   detection threshold and the window.
3. Include SCA02 in the full run, or only as the validation set?
4. Is ~100 task-hours of streaming acceptable again, or test on a subset of SCAs first?
