# Correcting 1043 photometry with the public ice model: framework and work plan

Started 2026-11-02. Handoff for the next instance: `notebooks/ice_public_handoff.md`. Status: **executing**; see "Findings so far" and the log at the bottom.
Earlier work: `notebooks/ice_model_handoff.md`, `s3-nexus/01043/analysis/clean/README.md`,
`s3-nexus/01043/analysis/ice_fits/`.

## Findings so far (2026-11-02)

Zero-parameter v3, per detection (max |field bias| / median per-SCA rms, %):

| | F062 | F087 | F106 | F129 | F146 | F158 | F184 | F213 |
|---|---|---|---|---|---|---|---|---|
| raw | 2.5 / 0.9 | 4.8 / 1.4 | 1.0 / 0.5 | 4.1 / 1.7 | 1.0 / 0.2 | 2.1 / 0.4 | 2.1 / 1.3 | 2.7 / 0.8 |
| v3, aper_dumo | 2.5 / 1.6 | 0.48 / 0.25 | 0.31 / 0.16 | 0.08 / 0.14 | 0.14 / 0.16 | 0.17 / 0.21 | 0.23 / 0.24 | 0.92 / 0.66 |
| v3, aper_dumo + EE | 2.2 / 1.6 | 0.32 / 0.33 | 0.35 / 0.18 | 0.15 / 0.15 | 0.19 / 0.17 | 0.29 / 0.25 | 0.14 / 0.22 | 0.44 / 0.35 |

- Per-SCA target met in every band but F062 (F213 with EE); field target met or marginal
  in F106-F184, F087 0.3-0.5 %. Holds across decon 3 and the PA change; EP4 P5 = forecast.
- Per star (F129): corrected widths 0.42-0.61 % vs 0.40 % noise; F087-F184 1.0-1.5x noise.
- Model: response is vs no ice; ground L2 flat -> factor = P(t). Own physics matters
  (normal incidence wrong by up to 2.5-4 % in F062). v3 beats v1/v2 in F184/F213 and after
  decon 3, loses in F062 on segment 1.
- F062: band = small leftover of 5-18 % swings; v3's error is at 640-770 nm (RCS gap
  645-794 nm), fringes 10-20 nm bluer than v1's, stars side with v1; star scatter > 3x noise.
- CAR-94: independent check of v3's SCA-to-SCA level to 0.03-0.12 %; flats normalised per
  pass. CAR-94 alone fails; + v3 bridge mixed. Pickles SEDs: <= 0.1 %. EE helps F213.
- 2026-11-03: S(0) was double-counted in the band weight (stpsf T already has QE + coating).
  With the flight QE in its place (`factors --qe H5 --qe-mode noS0`), F062 2.5 / 1.6 ->
  0.6 / 0.9, F087 0.48 / 0.25 -> 0.32 / 0.17; the within-SCA QE shape does nothing.
  `notes/ice_public_flight_qe_2026-11-03.md`. The double count was in our
  `_factors_at`, not the releases (their `band_response` says: full throughput incl. QE,
  no S(0)); every earlier v1/v2/v3 number has it. Fixed, segment 1: v2 still beats v3 in
  F062 (per-SCA 0.48 vs 0.90 %, red stars 0.84 vs 2.36 %): v3's F062 reflectance.
- Open: LOO fits for k / LED1-LED2 phase (phase coefficients hit the +-1.5 rad bounds in
  early fits); nulls, error budget, car94_flat_transfer closure, test C on overlap stars,
  F062 vs colour.

## Logic diagram

![logic diagram](ice_public/ice_public_flow.png)

Source: `ice_public/ice_public_flow.dot` (Graphviz). Redraw with
`~/.conda/envs/diagrams/bin/dot -Tpng -Gdpi=150 ice_public_flow.dot -o ice_public_flow.png`
(and `-Tsvg`); `dot` lives in the `diagrams` conda env, not roman-mast-tools. An earlier diagram (`ice_correction_flow.png`, from another
session) was only in `/tmp/flow/` on another node and is lost; this one lives in
the repo.

### Where the code is for each box (2026-11-02)

Paths relative to the repo; outputs under `s3-nexus/01043/analysis/ice_public/` (= `$R`).

| box | code | output |
|---|---|---|
| 1043 roman-phot (fixed zp) | `roman_phot.py` (+ `roman_phot_rezp.py` for the zp fix, `roman_dumo.py` for `*_dumo`, `roman_epsf.py` for the EE) | `s3-nexus/01043/exposures/<label>/` |
| roman-catalog --update, clean stars, SEDs | `roman_catalog.py`; `notebooks/ice_public/make_star_list.py`; `roman_seds.py` (+ `notebooks/ice_public/fit_seds.py` for Pickles) | `s3-nexus/01043/catalog_ice/`, `$R/snapshot/{stars.csv,seds/}`, `$R/seds_pickles/` |
| frozen snapshot | the three above, chained by `notebooks/ice_public/submit_pipeline.sh` step 1 | `$R/snapshot/` |
| roman-cog aperture ratio (COG) | `roman_cog.py` (`roman-cog`: per exposure x SCA, median F(3.75 px)/F(r) of its own isolated stars, r = 7.5/10/15 px); used by `roman_trend.cog_corrections` (`--cog-correct [CSV] --cog-radius 10`), relative to the filter/SCA median; why: `notes/ice_public_sca_scatter_2026-11-02.md` | `s3-nexus/01043/analysis/cog/cog_ratios.csv`; trends `$R/trends/R{0,1_v3}_aper_dumo_cog{7.5,10,15}_auto`, money `$R/money/v3_aper_dumo_cog10/` |
| stpsf throughput per SCA | `roman_ice.throughput` (`$STPSF_PATH`), used in `roman_ice_public.band_grid` | |
| CAR-94 flats + CRDS flat 0181 | `roman_ice_public._car94`, `_crds_flat`, `run_flatstats` | `$R/car94/flatstats/` |
| car-190 release vN | `roman_ice_public.load_release` (the release's own `ice_response_model.py` / `ice_response_core.py`), `releases`, `check` | release folders on the rrn-ops mount |
| band_response per (superpixel, t) | `roman_ice_public._factors_at` (model's `response`, `reflectance`, `optics_at`, `gray`; SED x throughput x S(0) weights), `detection_factors`, `SEDs`, `exposure_times` | |
| flags | `detection_factors` (`reportable`, `ref_imputed`), `run_factors` (`extrapolated`) | columns in `factors.parquet` |
| R1 factor | `roman_ice_public.run_factors` / `merge_factors` (`roman-ice-public factors`, one SLURM task per SCA) | `$R/vN/factors/factors.parquet` (not `corr_vN.parquet` as drawn) |
| R2 re-flat | `roman_ice_public.run_reflat` (`roman-ice-public reflat`); `notebooks/ice_public/submit_r2.sh` | `$R/v3/reflat/` |
| corrected flux per route | `roman_ice_public.run_apply` (`roman-ice-public apply`) | `s3-nexus/01043/icecorr_<vN>_<column>/` |
| optional star-calibrated term (dashed) | `roman_ice_phase.py` (k / phase / mode variants, LOO: `Problem`, `folds`, `run_fit`); `notebooks/ice_public/make_derived_release.py` + `submit_derived.sh` turn a fit into a release | `$R/phase_led12/`, `$R/releases/v3m10/` |
| roman-trend on corrected flux | `roman_trend.py` (`main`; `trend`, `find_segments` + `stitch_trend` for segments, `repeatability`, `ee_corrections`, `cog_corrections`; `roman_cog.py` makes the COG ratios) | `$R/trends/<run>/` |
| reference lines | raw = R0 trends; noise floor = roman-trend's repeatability tables; previous version = the v1/v2 runs | `$R/trends/R0_*`, `R1_v1_*`, `R1_v2_*` |
| scorecard | `roman_ice_public.scorecard`, `run_score`, `test_label` (`roman-ice-public score`) | `$R/score/scorecard{,_summary}.csv` |
| tests A / B / C | `test_label` puts each row in A, B, C, C+B; test C on overlap stars: `notebooks/ice_public/segment_overlap.py` + roman-trend `--segments none --sources` | `$R/nulls/score_testC/` |
| nulls | `roman_ice_public.null_positions`, `reverse_times` (`factors --null`); `notebooks/ice_public/submit_nulls.sh`, `null_check.py` | `$R/nulls/{score,trends}/` |
| hold-outs | forecast flag in `scorecard` (`--model-last-utc`); the LOO folds in `roman_ice_phase.py` | |
| CAR-94 flat transfer | the release's own `car94_flat_transfer.py` (v3 folder); summary `notebooks/ice_public/car94_closure.py` | `$R/car94/closure/` |
| error budget | `notebooks/ice_public/error_budget.py` | `$R/nulls/budget/error_budget.csv` |
| money plots (not drawn) | `roman_ice_public_plots.py` (`money_trend`, `money_corrected`, `money_tests`, `money_versions`, `money_focalplane`, `money_spectrum`, `star_changes`) | `$R/money/`, `$R/v3/money/` |
| answer per band | written by hand: "Findings so far" above, `notes/ice_public_trust_checks_2026-11-02.md` | |

## The question

Given the public car-190 ice response model, how well can we correct the
photometry so that it matches what 1043 sees? Target: residuals below 1 %, with
a justification that holds up.

"Correct" means: divide each detection's flux by the model's predicted
response for that star, at its pixel and its exposure time. If the model is
right, the corrected flux of every star stays flat over time.

## What we already know (v1, 64x64, EP3 P1 → EP4 P1)

- Public v1 as is, with star SEDs, zero parameters fitted to 1043: rms
  residual 0.12-0.15 % in F106/F129/F158 and 0.23-0.29 % in F087/F146. F062
  0.64 %, F184 0.34 %, F213 1.03 %.
- Fitting a growth scale k gives k = 0.98 ± 0.02 (cells 0.91-1.05). It adds
  nothing in prediction inside the LED range (0.6-1.7 µm).
- Outside the LEDs the model is off: F184 × 0.84-0.90, F213 × 0.60-0.74
  (band scales). F062 is not a scale. Its colour term is twice the model's, so
  it is probably not all ice.
- Non-ice effects at the 0.3-0.5 % level: the PSF (focus) step between P4 and
  P5. A fixed aperture correction turns it into a per-SCA gray step.
  `--ee-correct` removes most of it.
- Fidelity gaps in our own code (`roman_ice_prior.py`): normal incidence
  (cos θ = 1, no chromatic Snell), and no per-decon gray. Each region was
  averaged over a 16x16 sample of superpixels, not each star's own one. The
  model's `band_response` has all three.

## What is new in v3

| | v1 | v3 |
|---|---|---|
| grid | 64x64 superpixels per SCA (64 px) | 256x256 (16 px), 1.18 M superpixels, 490 MB |
| r0 modes | 6 | 10 (fitted on 64x64, projected to 256x256) |
| RCS epochs | 205, to 2026-10-14 | 236, 2026-09-12 → 10-29 (up to the AOM temperature bump; CAR-216 cool-down left out) |
| decon cycles | 2 | 3 (episode 2 starts 2026-10-20 20:37) |
| guide window at t = 0 | gap | imputed (`ref_imputed`, 27,504 superpixels) |
| extras | | `rate_param_cov` (12x12, shared rate blocks), `quality_mask` bits, `led_bands`, a code snapshot in the release folder |

How the 1043 passes fall (v3 thickness, SCAs 1/6/10 centre):

| pass | UTC | PA_V3 | v3 episode | d (nm) | covered by |
|---|---|---|---|---|---|
| EP3 P1 … P6 | 09-28 → 10-14 | 276.65 | 1 | 28 → 212 | v1-v3 (P6 18 h past v1's end) |
| EP4 P1 | 10-18 08:35 | 276.65 | 1 | 244 | v2, v3 (v1 extrapolated) |
| EP4 P2 | 10-18 09:34 | **250.88** | 1 | 244 | v2, v3 |
| decon 3 | 10-19 → 10-20 | | | | |
| EP4 P3 | 10-23 22:28 | 250.88 | 2 | 68 | v3 only |
| EP4 P4 | 10-27 05:32 | 250.88 | 2 | 101 | v3 only |
| EP4 P5 | 10-31 20:42 | 250.88 | 2 | 142 | **extrapolated** (2 days past v3) |

This gives tests we did not have before:
- **Across a decon at a fixed pointing**: EP4 P2 → P3/P4/P5 (same PA). It
  checks the model's thickness reset, the new episode's offset and the
  episode-2 gray.
- EP1 is not used (user, 2026-11-02).
- **A true forecast**: EP4 P3-P5 for v1/v2 (all after their data), and P5 for
  v3.

The catalog we used (`catalog_ep3_ep4`, built 10-20) stops at EP4 P2, so it
must be updated.

## The framework: how to handle new model releases

Rule: **the 1043 data are frozen. Only the model changes from one run to the
next.** Then any change in the score comes from the model.

### 1. Data snapshot (once, and again only when 1043 gets new passes)

- `roman-catalog --update` on `catalog_ep3_ep4` with EP3 + EP4 P1-P5
  (or a new `catalog_ice/` folder). Use the zeropoint-fixed photometry.
- One star list: the clean `cell7_ee`-style stars (≥ 7 bands, class star),
  plus measured SEDs (`roman-seds`).
- Per-detection inputs in one table: `roman_source_id`, exposure, SCA, x, y,
  exposure mid-time (UTC), filter, flux (`aper_dumo`) and error, EE correction
  factor, SED id.
- Saved as `analysis/ice_public/snapshot_<date>/` with a fingerprint
  (hash of the detections table + the trend options), written into every
  result.

### 2. Model adapter (new module `roman_ice_public.py`)

- Load a release by version (`v1`, `v2`, `v3`, …) from the mount. Import
  **that release's own code snapshot** (`<release>/ice_response_model.py` and
  `ice_response_core.py`), not `~/RST_commissioning`: the reader and the h5
  must match. Record version, sha256 and `release_utc`.
- Evaluate with the model's own `band_response` (cos θ, chromatic Snell,
  gray), so we test the public model exactly as published.
- Per detection: superpixel from (SCA, x, y). Convert science pixel to
  detector pixel with +4, as in car94_flat_transfer. Weight = star SED ×
  the per-SCA stpsf throughput.
  Cost: compute P(λ) once per (superpixel, exposure) on a 5 nm grid, then one
  dot product per star. The work splits per SCA: a SLURM array, 18 tasks.
- Flags per detection: `reportable`, `ref_imputed`, `extrapolated` (time past
  the last epoch), `in_decon` (model NaN).
- Output: `corr_<version>.parquet`, the factor per detection
  (`P(t) / P(t_ref)`), plus a gray-only and an ice-only factor.

### 3. Scorecard (the same for every version)

Run roman-trend on the corrected fluxes (`flux / factor`), with segments,
stitching, `--cell`, colour groups and `--ee-correct` as before. A perfect
model gives a flat trend. Metrics per filter × epoch:

| metric | what it means |
|---|---|
| field bias | median residual change over all stars (is the overall level right?) |
| SCA rms / cell rms | scatter of the per-SCA / per-cell residual (is the spatial pattern right?) |
| star-level excess | scatter of single-star changes minus the scatter expected from errors and from back-to-back repeatability (is there anything left on small scales?) |
| colour term | residual slope against star colour (is the SED handling right?) |
| decon jump | residual step across decon 3 (EP4 P2 → P3) |
| forecast | the same metrics on epochs after the model's last RCS epoch |

Each metric gets an error (bootstrap over stars). The scorecard also shows
three reference lines:
- **raw**: no correction (how big the ice effect is);
- **noise floor**: the repeatability between back-to-back exposures within a
  visit (the best any correction can do);
- **previous version**: same table for v1/v2.

Written to `analysis/ice_public/<version>/scorecard.{csv,json,png}`. One row
per version goes into `analysis/ice_public/versions.csv`.
`compare <old> <new>` makes a side-by-side table and a figure.

### 4. When a new release appears

`roman-ice-public check` lists `ice_response_model/` on the mount and reports
any version that has no scorecard. Running steps 2-3 for it is one sbatch
chain, about an hour. Whether this runs on a schedule or by hand is your call.
Nothing needs re-fitting. The snapshot is rebuilt only when 1043 has new
passes; then every version is re-scored on the new snapshot, so the
versions stay comparable.

## Why the result can be trusted

The headline number is the **zero-parameter prediction**. Nothing is fitted
to 1043: the public model is applied as published. Fits (k, band scales, δr0)
are diagnostics only. If one goes into a recommended correction, it must
pass the hold-out tests below and its error is quoted separately.

Checks that the corrected flatness comes from the model being right, and not
from chance or from averaging:

1. **Spatial null.** Apply the model at the wrong position (another SCA, or
   shifted by N superpixels; a mirrored SCA). The real position must win, by
   a margin we can state. The test asks: does the 16-px structure carry
   information the stars can see? Compare v3 at 16 px with v3 averaged to 64 px
   and to the whole SCA. That tells how much the finer grid buys.
2. **Time null.** Swap the epochs or use the wrong episode's thickness. This
   checks that the per-epoch agreement is not just "everything changes a bit".
3. **Hold-out by time.** Forecast epochs (after the model's data) are scored
   apart from the epochs inside the fit window. v1/v2 on EP4 P3-P5 show how
   the forecast quality falls with distance from the release.
4. **Physics vs systematics.** Check the residuals against the PSF change
   (EE80, FWHM per SCA × epoch), background, star colour, magnitude and
   crowding. A residual that tracks EE is not ice, and the scorecard reports
   it with and without `--ee-correct`.
5. **Independent closure from the RCS side.** Run `car94_flat_transfer.py`
   for a few SCAs (passes 12 → 16, 16 → 17). The model's closure on LED flats
   gives the floor it reaches on its own fitting data. Stars should not do
   better than that, and if they do much worse in the LED bands, that points
   at our side.
6. **Error budget.** Each part is measured on its own, then compared with the
   observed residual:
   - stars (bootstrap);
   - SED choice (pivot vs measured vs flat);
   - throughput (per-SCA vs WFI01);
   - model: v2 → v3 differences, and the `rate_param_cov` propagated to the
     band response;
   - PSF/aperture (with/without EE correction).
   The claim is only "sub-percent" where the budget adds up.
7. **Reproducibility.** Every number in the write-up comes from a scorecard
   file. That file names the model version + sha256, the snapshot
   fingerprint and the code commit (roman-cmdlog already logs the last).

Expected outcome (to be confirmed, not assumed): sub-percent (likely
0.1-0.3 %) in F087-F158 inside the LED range. F184 should be marginal and
F213 out of reach without a red-band term. F062 is open, because of the
colour term.

## Work plan

| step | what | output | rough cost |
|---|---|---|---|
| 0 | Check the v3 reader: `band_response` vs our normal-incidence code on v1 (quantify the cos θ/Snell/gray difference); v3 load memory | note in this file | 30 min |
| 1 | Data snapshot: catalog update to EP4 P5, star list, SEDs, per-detection table | `snapshot_<date>/` | catalog ~1 h, seds 15 min (SLURM) |
| 2 | `roman_ice_public.py` (adapter + `correct` + `check`), tests on a 2-SCA subset | module + pyproject entry | 1 day |
| 3 | Factors for v1, v2, v3 on the snapshot (18-task array per version) | `corr_<v>.parquet` | ~20 min per version |
| 4 | Corrected trends + scorecard + versions table + compare | `scorecard.*`, `versions.csv` | ~1 h per version |
| 5 | Null tests (spatial, temporal, grid resolution) on v3 | `v3/nulls/` | ~2 h |
| 6 | Systematics + error budget + car94 closure on 2-3 SCAs | `v3/budget/`, `car94/` | half a day |
| 7 | Diagnostic fits on v3 (k, red band scales, F062) with hold-outs, using the existing `roman-ice --ice-prior`. Update it for the model's own band integral first | `v3/diag/` | a few hours on SLURM |
| 8 | Write-up: the answer per filter, with the budget; docs/workflows/ice.md §5 update | doc | |

Steps 1 and 2 can run in parallel. Each later step needs the one before.
All compute goes through sbatch, with `source ~/env.sh` and
`MAST_API_TOKEN` exported (catalog update / roman-phot only).

## Questions for you before I start

1. **What "sub-percent" means.** It could be the field median per
   filter × epoch, the per-SCA rms, the per-cell rms, or single stars. My
   proposal: per-SCA rms < 0.5 % and |field bias| < 0.2 %, checked on 1043
   with errors. Do you have a requirement number?
2. **Bands.** Is the answer for F087-F158 (inside the LEDs) enough, with
   F062/F184/F213 reported as limits? Or should we also deliver a red-band
   correction (band scales) as a "public + star-calibrated" option?
3. **Photometry.** `aper_dumo` + `--ee-correct` as before, or also the ePSF
   flux (which follows the PSF)?
4. **Updates.** Should the new-release check run by hand, or on a schedule
   (the issue-queue style scheduler)?
5. **Outward-facing.** Should the results (e.g. the red-band constraint) go
   back to the car-190 authors? I won't contact anyone without your go-ahead.

## Decisions (2026-11-02, user)

1. Target: per-SCA rms < 0.5 % and |field bias| < 0.2 % per filter x epoch.
2. All 8 bands are scored. A star-calibrated correction for the bands without
   an LED (F062 blue part, F184, F213) is a goal (step 7b).
3. Both `aper_dumo` (+/- `--ee-correct`) and the ePSF flux (`psf_dumo`): the
   scorecard is run for every flux type.
4. New releases are checked by hand (`roman-ice-public check`).
5. No contact with car-190 authors from me; the user handles communication.

## The PA change (EP4 P1 -> P2) and the decon (EP4 P2 -> P3)

Three kinds of comparison, scored separately:

| test | epochs | what changes | what it tests |
|---|---|---|---|
| A. time, same pixels | seg 1: EP3 P1 ... EP4 P1; seg 2: EP4 P3 -> P5 | ice thickness only | the growth d(t) and r0 |
| B. across a decon, same pixels | EP4 P2 -> P3/P4/P5 | 244 -> 68 nm reset + gray step | the episode offset, the per-decon gray |
| C. across the PA change, same time | EP4 P1 -> P2 (1 h apart, ~0.4 nm of growth) | the pixels each star lands on | the model's spatial pattern (16 px grid) |

- Correcting each detection at its own pixel and time removes the need to
  stitch: if the model is right, a star's corrected flux is the same at both
  pointings. A residual left at the P1 -> P2 link is either a model error in
  the spatial pattern or a flat-field error. The ice is ~240 nm there, so the
  predicted pixel-to-pixel ice differences are several %. That makes this a
  strong test.
- The flat-field part: the L2 flat is relative to the epoch the CRDS flat
  represents (t_flat). Correction = P(x, y, t) / P(x, y, t_flat). To do: find
  the CRDS flat's date. If it is before the ice (before 2026-09-12), the link
  test has no free parameter. If not, the link residual is compared with the
  model's prediction of the flat's own ice pattern (P(t_flat)).
- Segment 2 is referenced to EP4 P2 (its first epoch). The roman-trend trend
  keeps its segments for the raw table; the corrected table is also run as
  one segment (no stitch), which is test C.
- Model epochs: P2 is in episode 1, P3-P5 in episode 2 (decon warm-up
  10-19 15:25 -> 10-20 20:37). Nothing is evaluated inside the warm-up.

## Red bands: star-calibrated term (step 7b)

- Candidates, simplest first: (a) per-band scale on the public change
  (F184 0.84-0.90, F213 0.60-0.74 on v1); (b) one delta-r0 outside the LED
  range shared by the whole focal plane; (c) per SCA.
- Proof that it is robust: fit on segment 1 (episode 1, PA 276.65), predict
  segment 2 across the decon and the PA change (episode 2, another thickness,
  other pixels), plus test C. A term that only absorbs noise or PSF changes
  will fail there. Then fit on segment 2 and predict segment 1 (both ways).
- Also check it against the PSF step (EE correction on/off, ePSF flux) so it
  does not take in an aperture effect.

## CAR-94 flats: a second correction route (user, 2026-11-02)

CAR-94 and CAR-190 share no exposures, so the CAR-94 interim flats are
independent of the model fit, and their SNR is higher than CAR-190's.

Facts checked 2026-11-02:
- 1043 L2 (EP3 P1 and EP4 P5, SCA 1, F158; contexts roman_0072 / 0077) both
  list `roman_wfi_flat_0181.asdf`: pedigree **ground** (TVAC2 science monitor
  + CfA, LED band 5 through DARK, used as F158), useafter 2026-09-01,
  active from 2026-09-24. So the L2 flat has **no ice in it** (t_flat = no ice).
  User: all L2 exposures are currently calibrated with the same ground-test
  flat set (one file per SCA x filter: 144 delivered = 18 x 8). The code
  still checks `meta.ref_file.flat` per file (L2 header only) and stops if a
  non-ground flat shows up (a future CRDS delivery would change t_flat).
- `interim_refflats/roman_flat_wfiNN_{F062,F087,F106,F129,F158,F184}[_passP].asdf`
  = LED1-6, passes 11 (no suffix), 12, 13, 14, 16, 17; also
  `F087_pass14_gwtest{,2}` (what are they?). No F146, no F213.
- Pass mid-times (SCA 1, LED 3; `car94_flat_transfer.pass_times`): 11 09-15
  19:29, 12 09-28 03:26, 13 10-04 06:56, 14 10-11 05:03, 16 10-18 11:41, 17
  10-26 01:54.

| 1043 pass | UTC | nearest CAR-94 pass | gap |
|---|---|---|---|
| EP3 P1 | 09-28 05:56 | 12 | +2.5 h |
| EP3 P4 / P5 | 10-02 / 10-07 | 13 | -2 / +3 d |
| EP3 P6 | 10-14 21:12 | 14 | +3.7 d |
| EP4 P1 / P2 | 10-18 08:35 / 09:34 | 16 | -2 to -3 h |
| EP4 P3 | 10-23 22:28 | 16 (before decon 3) or 17 | 17: -2.1 d |
| EP4 P4 | 10-27 05:32 | 17 | +1.1 d |
| EP4 P5 | 10-31 20:42 | 17 | +5.8 d |

The algebra (per pixel, filter f, LED j for f, pass p at t_p):
signal = F x Q_f x P_f(t); L2 = signal / CRDS_f; CAR-94 flat C_j,p = Q_j x P_j(t_p).
Re-flat: L2 x CRDS_f / C_j,p = F x (Q_f / Q_j) x P_f(t) / P_j(t_p).

Routes, each scored with the same scorecard:

| route | correction | uses the model? |
|---|---|---|
| R0 raw | L2 as delivered (ground flat) | no |
| R1 model | L2 / [P_f(t) / P_f(t_ref)] | yes, whole time span |
| R2a CAR-94 only | L2 x CRDS_f / C_j,p (nearest pass) | no: assumes P_f(t) = P_j(t_p) |
| R2b hybrid | R2a x P_j(t_p) / P_f(t) | only for the gap t - t_p and the LED -> filter band conversion |

- R2b is the strongest candidate: the flat measures the actual ice pattern at
  t_p at full resolution, the model only bridges hours to a few days and
  converts the narrow LED band to the filter band (inside its own fitted
  range for F087-F158).
- R2a vs R2b separates "the flat is right" from "the model's bridge is right".
  R1 vs R2b on the same stars is the cleanest test of the model's
  spatial pattern, with independent data.
- Q_f / Q_j: the no-ice pixel response in the filter vs the LED. Assumed
  1 (the ground flat itself is LED5 used for F158); its error is a
  time-constant per-pixel term, so it cancels in ratios between epochs but not
  in test C (PA link). To quantify: compare R2a's corrected flat at the
  reference epoch with the stars.

Implementation (cheap first):
1. Catalog level: per detection, the mean of CRDS_f / C_j,p over the star's
   aperture (flats are smooth over 3.75 px), applied to the catalog flux.
   No re-streaming; reads 18 CRDS flats per filter (~130 MB each, fetched once
   via JSON-RPC, as roman_crowdphot does) and the 6 x 6 x 18 CAR-94 flats.
2. Check on 2-3 exposures with a full re-flat (`roman-phot --reflat CAR94_DIR`,
   new option: data and err x CRDS / C after streaming, then the normal
   pipeline): catalog-level vs full re-flat should agree to << 0.1 %. If
   background subtraction makes them differ, switch to the full route.
3. CAR-94 closure as before (`car94_flat_transfer.py` 12 -> 16, 16 -> 17, all
   18 SCAs): the model's own transfer on independent LED data (now a real
   validation, not a consistency check).

Decisions (user, 2026-11-02):
- F146: mean of LED4, LED5, LED6 flats (F129, F158, F184).
- F213: both ways: (a) LED6 (F184) flat + model band conversion (R2b), (b) R1
  only; scored side by side.
- Normalisation: the interim flats should already share one scale across
  SCAs; double-check (below).
- `gwtest` flats: ignore.
- EP4 P3: pass 17 only (pass 16 is before decon 3, never used across it).

Earlier open questions (answered above):
- F146 and F213 have no LED flat. F146: LED5 (F158) or the mean of LED4/5;
  F213: LED6 (F184) + the model band conversion (outside the LEDs: the red-end
  error goes straight in). Or leave both on R1 only?
- Normalisation: the interim flats are "not normalized to one". Divide each
  by its SCA median (then the SCA-to-SCA level of the ice comes from the
  model: x median P_j(t_p) over the SCA), or are they on a common scale
  across SCAs ("normalized to the dark element")?
- `gwtest` flats (pass 14, F087): guide-window tests? Use or ignore?
- EP4 P3 (2 d after decon 3): pass 17 (after it, same episode) is the only
  choice; pass 16 is before the decon and must not be used across it.

## Money plots

Templates: `s3-nexus/01043/analysis/clean/ice_prior/sca_konly/01043_aper_dumo_iceprior_{fit,spectrum,spectrum_resid}.png`
(and `ice_fits/plot_public_model.py`'s `public_money*.png`). Same layout and
style, so the old and new figures can be put side by side. One set per model
version x flux type (`aper_dumo`, `aper_dumo` + EE, `psf_dumo`), in
`analysis/ice_public/<version>/<flux>/money/`. Every figure's title names the
version, flux type and snapshot fingerprint.

Changes from the old figures (they assumed one segment, EP3 P1 -> EP4 P1):
- x axis = days since EP3 P1 over the whole span (EP3 P1 at 0 ... EP4 P5 at
  +33 d), with vertical markers for decon 3 (between EP4 P2 and P3)
  and the PA change (EP4 P1 -> P2). The time after the model's last RCS epoch
  is shaded ("forecast").
- Points coloured by test: A (same pixels), B (after a decon), C (the PA link).
  Segment 2 starts at EP4 P2, so the B points are the change since P2.
- The "public model as is" line is now the zero-parameter correction. A refit
  line appears only in the step-7 diagnostic version.

| # | figure | rows / panels | what it answers |
|---|---|---|---|
| M1 | `money_trend.png` (= old `_fit.png`) | 8 filters across. Row 1: field median change, data (dots) vs public vN (line), raw axis. Row 2: field data − model, with the noise floor band (back-to-back repeatability) and the ±0.2 % target. Row 3: data − model per SCA (thin lines), rms in the title | does the model follow the ice, filter by filter, inside and outside the RCS data? |
| M2 | `money_corrected.png` | 8 filters across. The corrected flux (flux / factor) per SCA vs time, next to the raw change on the same axis; ±0.5 % band | the headline figure: how flat is the photometry after the correction? |
| M3 | `money_spectrum_<epoch>.png` (= old `_spectrum.png`) | field panel + 18 SCA panels: model change vs wavelength (monochromatic line), band model (rings), data (squares). One per key epoch: EP4 P1 (end of seg 1), EP4 P3 (just after decon 3), EP4 P5 (forecast). LED wavelengths marked | is the shape vs wavelength right, especially outside the LEDs (blue F062, F184, F213)? |
| M4 | `money_spectrum_resid_<epoch>.png` (= old `_spectrum_resid.png`) | data − band model vs wavelength, field + 18 SCAs, with errors and rms; LED range shaded | where in wavelength the model fails |
| M5 | `money_tests.png` | 3 columns, one per test (A time / B decon / C PA link), 8 filters as rows or symbols: field bias and per-SCA rms with errors; target lines | the three kinds of comparison on one page |
| M6 | `money_versions.png` | per filter: per-SCA rms and field bias vs model version (v1, v2, v3, ...), raw and noise floor as references; filled = inside each version's data, hollow = forecast | did the new release help? (the figure for periodic updates) |
| M7 | `money_fluxtypes.png` | as M1 row 2, the three flux types overlaid | how much of the residual is PSF/aperture, not ice |
| M8 | `money_focalplane_<filter>.png` | focal-plane maps (roman-phot mosaic layout, RdBu_r, one scale per filter) of data − model per 1024-px cell, one panel per epoch | is the residual spatial (per SCA or within an SCA)? also shows the PA-link residual |
| M9 | `money_car94.png` | per LED band: CAR-94 flat-transfer residual rms per SCA (model's own closure) next to the stars' per-SCA rms in the nearest filter, for the same pass pairs | can the stars expect better than the model does on its own LED flats? |
| M11 | `money_routes.png` | per filter: per-SCA rms and field bias vs epoch for R0, R1, R2a, R2b on one panel; CAR-94 pass times marked | does the CAR-94 re-flat beat the model alone, and is the model's bridge right? |
| M10 | `money_redterm.png` (step 7) | F062/F184/F213: public as is vs + star-calibrated term, fitted on seg 1, predicted on seg 2 (and the other way); rms in the title | is the red-band term robust? |

Code: one module `roman_ice_public_plots.py` (or functions in
`roman_ice_public.py`) reading only the scorecard/trend CSVs, so every figure
can be redrawn without recomputing (`roman-ice-public plots RUN_DIR`).
Reuse `roman_ice_prior.plot_spectrum`'s drawing for M3/M4,
`roman_phot.make_bkg_mosaic_png(cmap=, vlim=)` for M8, and the light theme
(`roman_catalog_plots.themed('light')`). Check M1-M4 by eye against the old
`clean/ice_prior/sca_konly` figures for v1 on the old span: they must match.

## Plots along the way (per step; every folder gets them)

| step | plots |
|---|---|
| 0 | v3 vs our normal-incidence code: band response vs time per filter (3 SCAs), difference map per filter; v1 vs v3 thickness maps at each 1043 pass |
| 1 | pass timeline vs model epochs/decons/rate blocks; star counts per filter x epoch x SCA; SED coverage |
| 3 | focal-plane maps of the correction factor per filter x epoch (16-px resolution); factor vs time per SCA; ice-only vs gray-only part |
| 4 | per filter: raw vs corrected field trend with the noise floor; per-SCA residual lines; residual focal-plane maps per epoch; star-level residual histograms; colour-term plots; one scorecard summary figure per version; version-to-version comparison |
| 5 | null tests: metric for true vs shifted / mirrored / time-swapped models; 16 vs 64 px vs whole-SCA scores |
| 6 | residual vs dEE80 / dFWHM per SCA x epoch; error-budget bar chart per filter; CAR-94 transfer maps (the tool's own) and LED-flat closure vs star closure per band |
| 7 | red-band term: fit-on-seg-1 / predict-seg-2 residuals, and the other way; tests A/B/C before and after the term |

## Log

- 2026-11-02: logic diagram `ice_public/ice_public_flow.dot` (Graphviz, top to bottom).
- 2026-11-02: reviewed the handoff, `analysis/clean`, `analysis/ice_fits`, the v3
  release (MANIFEST, README, h5 layout) and car94_flat_transfer.py. Found 1043
  EP4 P2-P5 (10-18 → 10-31, PA 250.88) not yet in any catalog/trend; EP4
  P2 → P3 crosses decon 3; P5 is 2 days past v3's last epoch.
- 2026-11-02: execution started. Jobs: 38881 CAR-94 flat scale check
  (`analysis/ice_public/checks/flat_scale/`), 38882 roman-catalog EP3 + EP4 P1-P5
  -> `s3-nexus/01043/catalog_ice/` (same options as catalog_ep3_ep4; all 5 EP4
  passes processed, 33 exposures each), 38883 step 0 (`checks/step0/`).
- Model semantics (ice_response_core.film_response): response = S(d)/S(0), i.e.
  relative to NO ice, with the absolute thickness (episode offset included).
  With the ground (no-ice) L2 flat, the R1 correction is P(x, y, t) itself; no
  reference-epoch term, and test C needs no extra assumption.
- 2026-11-02 flat scale (job 38881, `checks/flat_scale/flat_scale.{csv,png}`, LED3/5,
  passes 11/12/16/17): the CAR-94 interim flats ARE on one scale across SCAs
  (SCA-to-SCA change of the medians vs v3's LED band response: r 0.97-1.00,
  slope ~1, residual rms 0.03-0.12 %, max 0.36 %), BUT each pass is
  normalised over the focal plane (median ~1.01 at every pass; e.g. LED5
  12 -> 16: flats +0.06 %, model +4.46 %). So R2 takes the focal-plane level
  from the model: C_true = C x <P_j(t_p)>_FP / <C>_FP (one number per LED and
  pass); everything spatial (within and between SCAs) from the flat.
  First independent check of v3 (CAR-94 is not in its fit): SCA-to-SCA level
  right to ~0.1 %.
- `roman_ice_public.py` (check / factors / apply) written; `roman-ice-public
  check` lists v1 (64 px, data to 10-14), v2 (256 px, 6 modes, data to 10-14),
  v3 (256 px, 10 modes, data to 10-29).
- 2026-11-02 step 0 (job 38885, `checks/step0/`): the model's own band response
  (cos theta, chromatic Snell, S(0) weight) vs roman_ice_prior's normal-incidence
  version: median |diff| F062 0.63 % (up to -2.5 / -4 % late), F087 0.14 % (up
  to ~0.35 %), others <= 0.1 %; SCAs 17, 18 carry a constant +1.0 / +1.1 % gray
  (episode 1 vs 0; 6, 12: +0.2-0.3 %) that roman_ice_prior left out (cancels
  within an episode, not across a decon). Part of the earlier F062 misfit may
  be the normal-incidence approximation. v3 - v1: up to 1-2 % in F062/F213 by
  EP4 P1; after decon 3 v1/v2 know nothing of it (several %): score v1/v2 only
  up to EP4 P2. v1's reader has no no_ice_weight / no_ice_transmission:
  roman_ice_public carries the formula.
- Star list: rule = class star + aper_dumo in >= 7 bands, Gaia or not
  (`ice_public/make_star_list.py`); the old 45,033 list came from the pre-10-20
  catalog build (old catalog now: 48,266, all old ones in it).
- 2026-11-02 pipeline: `ice_public/submit_pipeline.sh 38882` (star list 38887 -> seds 38888 ->
  factors v1/v2/v3 arrays -> merge -> apply (factor, factor_flat_sed) -> roman-trend
  R0 / R1 x {aper_dumo_ee, aper_dumo, psf_dumo_ee} x segments {auto, none};
  outputs `analysis/ice_public/{snapshot,vN/factors,trends/<run>}`, corrected tables
  `s3-nexus/01043/icecorr_<vN>_<column>/`).
- roman_ice_public: `flatstats` (array 38980 -> `analysis/ice_public/car94/flatstats/`),
  `reflat` (R2a/R2b; test 38981 on SCA 3, old catalog), `score` (scorecard.csv +
  scorecard_summary.csv). Old raw trend (clean/trend) as baseline: field bias up to
  4.8 % (F087), SCA rms up to 5 %.
- 2026-11-02 segment overlap (old catalog, 45,033 stars, `checks/segment_overlap_old/`,
  `ice_public/segment_overlap.py`): one catalog for both PAs (sky cross-match); 48-51 %
  of star x filter pairs seen in both segments; 21,106 stars with >= 7 bands in both,
  15,259 with 8. Segment-1 stars also in segment 2 per SCA (F158): SCA 7 0 %, 4 21 %,
  18 29 %, 9/15 ~60 %, the rest 72-85 %. So: tests A/B use every star (each segment
  on its own first epoch); test C (segments none) only the overlap stars: none on
  SCA 7, weak on 4/18; add a ">= 7 bands in both segments" list to the snapshot and
  report test-C star counts per SCA. The auto stitch links SCA by SCA at EP4 P1 -> P2
  with different stars on each side (same ice an hour apart).
- Partitions: star list, factor arrays, merges and apply on cpu-lg (16 CPU, 62 GB;
  apply 50G); roman-seds and roman-trend (100G) stay on mem-lg. sacct is down
  (accounting DB timeout), so no measured peak RSS yet.
- 2026-11-02 first scorecard (`analysis/ice_public/score/scorecard{,_summary}.csv`; catalog_ice
  383,015 sources / 20.5 M detections / 352 exposures; 49,480 stars; all 27 trends done).
  Max |field bias| / median per-SCA rms (%), aper_dumo + EE, segments auto:
  raw R0: F062 2.51/0.88, F087 4.77/1.36, F106 1.02/0.50, F129 4.11/1.71, F146 0.92/0.22,
  F158 2.01/0.42, F184 2.25/1.37, F213 3.17/0.98.
  R1 v3 (zero parameters): F062 2.21/1.56, F087 0.32/0.33, F106 0.35/0.18, F129 0.15/0.15,
  F146 0.19/0.17, F158 0.29/0.25, F184 0.14/0.22, F213 0.44/0.35.
  F062 is worse than raw in per-SCA rms; flat-SED weighting does better there (1.41/1.25).
  v1/v2 numbers include post-decon epochs (they don't model decon 3): compare segment 1 only.
- 2026-11-02 money plots (`roman_ice_public_plots.py`, `roman-ice-public plots`): M1, M2, M5,
  M6, M8 in `analysis/ice_public/v3/money/aper_dumo_ee/`. Readings (v3, aper_dumo + EE):
  F062 residual is coherent over SCAs (+2 to +4.5 % at day 10: v3's F062 dip comes early
  or too deep everywhere, not spatial); F087 one SCA jumps ~+1 % at the PA change and
  stays (stitch); F158 one SCA drifts to -0.8 %; F213 several SCAs +1 % by EP4 P1 (model
  F213 drop too steep there); F106-F184 otherwise within +-0.5 % per SCA, also after
  decon 3. Without --ee-correct v3 does better in most bands on segment 1 (per-SCA
  F129 0.10 vs 0.15 %, F158 0.15 vs 0.24 %): the EE correction may be adding noise.
- Bug fixed: roman-trend looks for {prefix}_exposures with the detections table's
  extension; apply copied only the CSV, so corrected trends had no MJD (plots only;
  segmentation worked). apply now also writes the parquet; plots take MJDs from the raw run.
- Checked: F062 exposure 1 of every EP3 pass dropped in every trend (6 exposures); EP4
  O1 (the single F062 settling exposure per pass) not in catalog_ice at all.
- Real SEDs (user): `ice_public/fit_seds.py`, Pickles (131 empirical spectra, cached in
  ~/.cache/roman_sed_lib) x CCM89 A_V 0-2, Roman (ice-corrected means) + PS1 + Gaia +
  2MASS (SVO passbands), band zeropoints self-calibrated on PS1 r/i; job 39111 ->
  `analysis/ice_public/seds_pickles/`. roman-seds' SEDs: 41,008 of 49,480 stars have an
  optical piece built from Roman mags only (log-linear between pivots), 8,445 PS1, 22 XP.
  Cross-check source: /mnt/roman-science/touchstone_fields_catalog_specs/
  NGC6811_CAR201_30arcmin_full_cat_specs (tpal: 8,692 Gaia stars, BOSZ for 2,270).
- R2 (CAR-94) full run: `ice_public/submit_r2.sh v3` (reflat array 39112, merge 39113,
  apply r2a/r2b, trends aper_dumo +- EE, auto/none).
- 2026-11-02 M3/M4 spectrum money plots (`roman-ice-public spectrum`, layout of
  clean/ice_prior/sca_scale/..._spectrum.png): `v3/money/aper_dumo_ee/money_spectrum{,_resid}_EP4_P{1,3,5}.png`,
  v3 line, v1 dashed. IMPORTANT: with --segments auto roman-trend stitches segment 2 onto
  segment 1, so every pct (raw and corrected) is the change since EP3 P1 (ref_epoch),
  not since EP4 P2; test "B" is therefore the stitched change EP3 P1 -> EP4 P3..P5
  (link at EP4 P1 -> P2). First version of the plot used EP4 P2 as reference (wrong).
  Check: SCA 5 F129 band factor 1.0474 (EP4 P2) -> 1.0163 (P3), monochromatic 1.29 um
  -3.9 %: line and factors agree.
  EP4 P1 residuals: F087-F158 field within +-0.3 %, SCAs mostly +-0.5 %; F213 +0.45 %
  field, up to +1.1 % per SCA (v3 red change slightly too strong); F184 +0.15 %; F062
  +-1-2 % per SCA, SCA 16 worst (+2.3 %).
- 2026-11-02 F062 diagnosis (`ice_public/f062_diag.py`, `checks/f062/f062_pieces.{png,csv}`;
  flat F_nu, SCA medians of an 8x8 superpixel sample): the F062 band change is a small
  leftover of a large cancellation (480-560 nm +10-18 %, 560-640 nm -7..-9 %, 640-770 nm
  +-5 % at P4/P5; weights 17-19 / ~30 / ~52 %). Segment 1, stars vs v1 vs v3 (%): P4 +0.89 /
  +0.95 / -0.06, P5 +0.56 / +0.26 / -0.79, P6 -1.54 / -1.57 / -2.39, EP4 P1 -2.51 / -1.80 /
  -2.09: v1 follows the stars, v3 does not. Most of v1 -> v3 is in 640-770 nm (P4 +2.6 ->
  -1.3 %), between LED1 (622) and LED2 (845): v3's fringes there sit ~10-20 nm bluer at
  P4-P5; both agree at LED1. So v3's F062 misfit is the reflectance phase interpolated
  between LED1 and LED2 (10-mode refit), not the unconstrained blue end. The pivot SEDs
  make it worse (+1.35 % flat -> +2.2 % in the trends): the red stars weight the red half
  of F062. Candidate star-calibrated term: a phase correction between LED1 and LED2.
- 2026-11-02 plan for a star-calibrated phase correction in the RCS gap 645-794 nm (LED1
  599-645, LED2 794-871 nm in v3's quadrature): `notebooks/ice_public_phase_led12_plan.md`
  (separate module, outputs in `analysis/ice_public/phase_led12/`, not run yet).
- 2026-11-02 scorecard after all jobs (`score/scorecard_summary.csv`), aper_dumo no EE, auto,
  max |bias| / median SCA rms (%): Pickles SEDs vs pivot: <= 0.1 % change in every band
  (F062 2.57/1.61 vs 2.46/1.57) -> SEDs are not the F062 problem. R2a (CAR-94 only): fails
  (F062 14.2/8.1). R2b (CAR-94 + model bridge): F062 1.59/1.00 and F213 better, F087 2.25/0.56
  and F158 0.74/0.35 worse: mixed. EE correction helps F213 (0.44/0.35 vs 0.92/0.66), slightly
  hurts F087-F158.
- Phase plan extended into a general "improve the model with the stars, judged by
  leave-one-out CV" approach (`ice_public_phase_led12_plan.md`).
- 2026-11-02 money plots for the new runs: `analysis/ice_public/money/{v3_aper_dumo,v3pickles_aper_dumo,r2b_aper_dumo}/`.
  v3 aper_dumo (no EE): F106-F158 field <= 0.3 % at every epoch incl. after decon 3, SCA rms
  0.14-0.21 %; F087 hump +0.48 % at day 10 (timing -> growth scale k?); F184 <= +0.23 %;
  F213 +0.9 % by day 20 (EE: 0.44 %); F062 +2.4 % at day 10. R2b: F062 better (0.77 %), F087
  +2.2 %, F158 -0.7 %, coherent over SCAs (LED -> filter band bridge, not the flats' spatial
  pattern). v1/v2 better in F062 on segment 1 (0.4-0.5 vs 1.3 %), v3 better in F184/F213.
- `roman_ice_phase.py` (phase / k corrections, leave-one-out; plan in ice_public_phase_led12_plan.md):
  check passed (zero test 4e-16, LED1/LED2 unchanged by a 0.3 rad bump: 0.0 %). Fit job 39196
  (11 variants x segment / epoch / SCA / filter folds) -> `analysis/ice_public/phase_led12/aper_dumo/`.
- 2026-11-02 per-star histograms (`roman-ice-public stars`, focal-plane mosaic via
  `roman_ice_public_plots.fp_axes`; spectra figures now in the same layout):
  `money/v3_aper_dumo/stars/` (2.45 M star changes since each segment's first epoch, same SCA).
  F129 EP4 P1, stars err < 0.5 %: raw +2.4..+5.3 % per SCA, corrected medians within +-0.3 %,
  robust width 0.42-0.61 % vs expected 0.38-0.43 %. Scatter / expected: F087-F158 1.0-1.5
  (higher at EP3 P5-EP4 P1: PSF step); F184 similar; F213 1.5-2 (SCA 13 > 3); F062 > 3 on most
  SCAs from EP3 P5 on: the F062 residual differs star to star (SED inside F062, or 16-px
  structure), not only a common shift.
- 2026-11-02 partial LOO results (job 39196, 7 of 11 variants; `phase_led12/aper_dumo/fits/`).
  Leave-one-segment-out CV rms per SCA x epoch (%), F062/F087/F106/F129/F146/F158/F184/F213:
  base 1.55/0.27/0.18/0.14/0.14/0.19/0.25/0.66; k1 (0.954, stable 0.950-0.954 over folds)
  1.48/0.43/0.22/0.15/0.14/0.18/0.25/0.60 -> rejected (F087-F129 worse: bands disagree on k =
  spectral, not a rate error); kep unstable (1.10 vs 0.95); ksca 0.85-1.04, doesn't transfer;
  phase p2/p3/p4: F062 1.23/1.15/1.06, F087 0.27/0.31/0.28, others unchanged by construction,
  same in epoch / SCA folds. BUT phase coefficients at the +-1.5 rad bounds (guard rail
  |dphi| < 0.5 rad violated): refit with wider bounds; check F062 residual vs star colour.
- 2026-11-02 handoff for another instance: `notebooks/ice_public_handoff.md` (state, files,
  commands, next steps, gotchas). CLAUDE.md file map gained a roman_ice_public entry.
- 2026-11-03 LOO job 39196 complete (370 fits; `phase_led12/aper_dumo/{cv_summary,fit_scores}.csv`).
  Leave-one-segment-out CV rms (%) F062 / F087 (F106-F213 unchanged by phase-only variants):
  base 1.55/0.27; p3 1.15/0.31; p4 1.06/0.28; **p3amp 0.94/0.22** (also best in epoch / SCA
  folds: 0.97/0.22, 0.97/0.21); k1p3 1.14/0.35 (k 0.978); kepp3 1.27/0.32 (F129/F158/F213
  worse); null_blue_p3 (500-560 nm) 1.55/0.27 = no gain (null passes). Keep rule: p3amp
  passes on CV (both target bands better, others unchanged), k rejected. BUT p3amp 'all'
  params phase [-1.5, -0.13, 0.98], ln|r| [-1.5, 0.28, 1.16]: at the bounds (|r| x ~0.2
  locally) -> fails the physics guard rail. Conclusion so far: the 645-794 nm gap needs a
  correction (CV-proven, null passes) but not necessarily this one; F062 still 0.94 % (> 0.5 %).
- 2026-11-02 (new instance, from the handoff) step 2, phase bounds: new variants in
  `roman_ice_phase.py` (existing ones unchanged; per-variant `bound` / `amp_bound`):
  p2w/p3w/p4w (|a| <= pi, extra starts at +-1 and a -1.5..1.5 ramp), p3ampw (pi / ln|r| 3),
  and inside the guard rail p3g (0.5 rad), p3ampg (0.5 rad, ln|r| 0.3). Job 39702 ->
  `phase_led12/aper_dumo_bounds/`.
- 2026-11-02 step 3, F062 vs colour (R*_aper_dumo_groups color_slope.csv, field, %/mag of
  F062 - F213, stars span -0.1..2.1 mag): raw +0.4 (EP3 P4) / -0.48 (EP4 P1); v3 pivot
  +0.33 (EP3 P4-P5), -0.23 (EP4 P1), +0.3 (EP4 P4-P5); v3 Pickles +0.20/+0.08, -0.30/-0.35
  (EP3 P6/EP4 P1), +0.03..0.12 (EP4). F087: raw -0.4 -> v3 -0.13 %/mag. F213 0. So v3
  leaves a +-0.7 % colour spread in F062 whose sign follows the fringe phase over time:
  consistent with a misplaced 645-794 nm phase (moves red vs blue stars differently), not
  only an SED error. Per-star vs Pickles Teff/A_V: `notebooks/ice_public/f062_colour.py`,
  job 39704 -> `checks/f062_colour/`.
- 2026-11-02 per-star F062 vs Pickles Teff / A_V (`checks/f062_colour/colour_bins.{csv,png}`,
  stars err < 0.5 %, SED chi2r < 20; change since each segment's first epoch, v3 aper_dumo):
  the median F062 residual is mostly common to every Teff bin (EP3 P4 +1.3..1.6 %, P5
  +1.9..2.7 %, EP4 P5 +0.8..1.5 %). Teff dependence is secondary: EP3 P5 rises +0.8 % from
  4000 to 6200 K, EP3 P6 +0.8 % to 7000 K, EP4 P3-P5 goes the other way (-0.5 %). A_V bins
  differ by <= 0.6 %. F087: flat in Teff to <= 0.15 %. So the F062 misfit is mainly a
  common (band-shape / phase) term, with a smaller SED-dependent part whose sign changes
  between epochs, as expected if the 645-794 nm phase is misplaced. SED handling alone
  can't fix F062.
  Gotcha: `sbatch --wrap` runs under sh, so `source ~/env.sh` fails ("source: not
  found"); the job runs with the submitting shell's environment. Use `bash -lc '...'`.
- 2026-11-02 bounds study done (job 39702, `phase_led12/aper_dumo_bounds/`). CV rms (%) F062 / F087,
  leave-one-segment-out (epoch / SCA folds agree to 0.03); F106-F213 unchanged:
  base 1.55/0.27; p3 (+-1.5) 1.15/0.31; p3amp 0.94/0.22;
  wide (+-pi): p2w 1.08/0.31, p3w 0.98/0.28, p4w 0.92/0.28, p3ampw 0.88/0.21;
  guard rail: p3g (0.5 rad) 1.31/0.27, p3ampg (0.5 rad, |r| x/1.35) 1.23/0.24.
  Every variant sits on its bounds: the first spline (blue end of the gap, ~650-700 nm) goes
  to -pi in every wide fit, in every fold (exp(-i pi) = sign flip of r there); the guard-rail
  fits have all coefficients at +-0.5 / +-0.3. The gain grows steadily with the freedom given and
  never gets to the 0.5 % target. Reading: the stars want a large change of r(λ) at 650-700 nm,
  not a small phase shift. Either v3's gap interpolation is badly wrong there (then v1 - v3 in the
  gap should be large too: test T4, next), or the phase is standing in for another F062
  term. The guard-rail variant (p3ampg) is the only one that passes the physics rule: it takes
  F062 from 1.55 to 1.23 % and F087 from 0.27 to 0.24 % in every fold type. Not yet adopted.
- 2026-11-02 v3 author's suggestion (via the user): test whether the release's own 10 complex
  reflectance modes suffice, with a joint fit. `roman_ice_phase.py` variants m10 / m5 (shared
  shift da of the first 10 / 5 mode amplitudes, 20 / 10 real numbers in units of each mode's
  rms amplitude 4.84 ... 0.042) fitted to stars + RCS jointly, m10stars = stars only. RCS term
  = change of each SCA's median LED band response (release led_bands quadrature, 8x8 sample,
  30 epochs spread over the release's 236, ratio to the first) over `--rcs-sig-pct`. Checks
  (`phase_led12/modes_test/`): da = 0 reproduces m.led_band_response(gray=False) exactly and the
  residuals to 2e-14; 0.1 x rms on mode 1 moves LED1 0.23 %, F062 0.08 %.
  RCS data: `rcs_trend_v4/digests/digests_v4_11_01_26/time_series_SCA*.ecsv` (242 epochs).
  v3 vs digests (`notebooks/ice_public/rcs_vs_v3.py`, `phase_led12/rcs_check/`), _tgcorr form,
  SCA medians: LED2-6 rms 0.11-0.19 %, epoch-to-epoch noise 0.006-0.012 %; LED1 1.0 % = a
  constant +0.6 % (digest above model) from day 2 in every cycle + decon-3 warm-up epochs
  (Oct 20-22, +3..5 %): RCS calibration steps the release doesn't apply (`not_applied`), not a
  model miss. So the RCS term constrains the change from v3 (v3 = the RCS fit), not the digests.
  Jobs 39764 (sigma 0.05 %) / 39765 (0.15 %) -> `phase_led12/aper_dumo_modes_rcs{0.05,0.15}/`.
- 2026-11-02 modes joint fit done (jobs 39764/39765). Leave-one-segment-out CV rms (%),
  F062/F087/F106/F129/F146/F158/F184/F213:
  base     1.55/0.27/0.18/0.135/0.144/0.19/0.25/0.66
  m10 (RCS 0.05 %) 0.91/0.25/0.16/0.139/0.148/0.19/0.22/0.39; LED change rms 0.006-0.022 %, max 0.09 %
  m5  (RCS 0.05 %) 0.91/0.28/0.21/0.14/0.15/0.18/0.27/0.53
  m10stars (no RCS) 0.83/0.21/0.18/0.19/0.19/0.20/0.28/0.39, but LED1 moves 1.9 % rms (max 4.4 %):
  ruled out by the RCS. RCS sigma 0.15 %: m10 about the same (0.89 F062).
  Epoch and SCA folds agree to within 0.04. m10 = the best physically allowed correction so far: F062 as
  good as the unbounded phase, F213 0.66 -> 0.39, F184 0.25 -> 0.22, F106 0.18 -> 0.16, while the
  LED bands stay within 0.02 % of v3. F129/F146 +0.004 (within noise; check against the bootstrap
  error for the keep rule). Answer to the author's question: the existing 10 modes have room the RCS
  doesn't pin: the stars use it without changing the LEDs. 5 modes aren't enough (F213, F087,
  F106 worse). Some high-order mode coefficients sit on the +-3 rms bounds (modes 6, 8, 9, 10:
  small rms amplitudes), so check the fitted r(λ) for physical sense. F062 still 0.9 % > 0.5 %.
- 2026-11-02 derived release v3m10 (v3 + m10 'all' shift; `ice_public/releases/v3m10/`, factors,
  corrected table `icecorr_v3m10_factor`, trends `trends/R1_v3m10_*`, `v3m10/`, money + stars in
  `money/v3m10_aper_dumo/`). Scorecard, aper_dumo no EE, auto: F062 field bias 0.32 %, SCA rms
  median 0.84 % (v3: 1.57 %); F087 0.16/0.18; F106 0.12/0.15 (pass); F213 and others in the
  scorecard_summary. Keep rule (bootstrap over SCAs, leave-one-segment-out): better F062 (-0.68 +-0.16),
  F087, F106, F158, F213 (-0.26 +-0.05); F129 and F146 WORSE by +0.004/+0.005 (p 0.93-0.96, tiny but
  not noise-free); F184 same.
  CONCERN (checks/v3m10_checks/checks.json): the m10 shift is not local. R = |r|^2 changes by up to
  0.72 at 480-600 nm and the phase by up to pi there (sign flip), 0.13 in 645-794, 0.018 at
  1745-2340; the derived R reaches 1.33 (> 1) and 0.0004 (v3 range 5e-6 to 0.67): unphysical
  values, and the LED bands are only protected at the LED band edges. 480-600 nm is outside
  every RCS band the fit sees (LED1 starts at 599), so the stars' F062 gain comes at least partly
  from a blue-end reshaping the RCS cannot check. Do not adopt until the shift is kept physical
  (bounded amplitude / phase change, or a penalty on R and phase outside the LED bands).

## Review and proposed next work (2026-11-02, after the v3m10 concern)

State: zero-parameter v3 meets the per-SCA 0.5 % target in F087-F213 (F213 with EE);
F062 is the only failing band (CV 1.55 %). Every star-fitted correction that helps F062
(wide phase, p3amp, m10) does it by reshaping r(λ) where nothing checks it (phase at
±pi, R > 1 at 480-600 nm). The only physically allowed gain so far is p3ampg (1.23 %).
Separately, ~0.1-0.2 % grey per-SCA offsets from EP3 P5 on are PSF/pointing, not ice
(notes/ice_public_sca_scatter_2026-11-02.md), and inflate every band's SCA rms.

Proposed, in order:
1. **Physical m10 (m10p):** same joint fit with a penalty on R ∉ [0, v3 max] and on
   |δφ|, |δ ln r| outside the LED bands (or bound the fit to 480-600 nm with the LED1
   blue wing). Keep rule + bootstrap as for m10. If F062 CV drops back to ~1.2 %, the
   m10 gain was the unphysical blue reshaping.
2. **Test T4:** v1 − v3 in 645-794 nm and 480-600 nm (stars sided with v1 in F062). If
   the release-to-release difference is as large as what the stars ask for, the gap is
   genuinely unconstrained and a bounded spline there (p3ampg-like) is justified; report
   it as the stars' constraint for the RCS model.
3. **Remove the non-ice grey first:** empirical curve of growth per exposure × SCA
   (3.75 vs ~15 px, bright isolated stars) replacing `--ee-correct`; rerun scorecard and
   the LOO with it. Expected to shrink the P5-onward SCA rms in every band and to stop the
   ice terms absorbing PSF steps (fall back: grey per SCA × epoch nuisance).
4. **F062 star-to-star scatter (>3x noise):** split per SCA into common vs per-star
   (16-px superpixel structure: correlate residual with the v3 superpixel r0 gradient;
   SED: Teff part is ≤ 0.8 %). Decides whether F062 is reachable at 0.5 % at all.
5. **Remaining trust items:** nulls (wrong pixel/time, 16/64 px/whole SCA grids), error
   budget, car94_flat_transfer closure, test C on overlap stars. Needed before any
   number is quoted.
6. EP4 P5 is 2 days past v3: re-score as a forecast once v4 (or a v3 extension) lands;
   the framework already makes that a single rerun.
- 2026-11-02 item 5 (nulls, error budget, CAR-94 closure, test C), with roman-cog folded in:
  `notes/ice_public_trust_checks_2026-11-02.md`. New `roman-ice-public factors --null
  sca+K|rot180|shift:N|bin:N|time:reverse` and `--throughput-sca`; `submit_nulls.sh`,
  `error_budget.py`, `car94_closure.py`; outputs `nulls/`, `car94/closure/`.
  Reversed time and the wrong SCA fail badly; rot180 / 1024-px shifts double the cell scatter in
  F087/F106; <= 256 px shifts and 64/256-px averaging can't be told apart from v3. F062: a
  shifted v3 scores as well (no information). CAR-94 closure: 0.02-0.05 % within SCAs for every
  LED and pass pair, across decon 3 too. Budget with COG closes the per-SCA excess in F087-F184
  to 0.03-0.05 %; at field level COG makes F106-F158 0.05-0.09 % worse (open). Test C (22,523
  overlap stars): v3 field bias 0.1-0.35 % in F087-F184, F213 0.46-0.87, F062 1.9.
