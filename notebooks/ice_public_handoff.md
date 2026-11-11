# Handoff: public ice model vs 1043 (written 2026-11-02, for the next AI instance)

Read in this order:
1. This file: state, files, how to continue.
2. `notebooks/ice_public_model_framework.md`: the plan, the user's decisions, the
   findings summary (top), and a dated log of everything run (bottom).
3. `notebooks/ice_public_phase_led12_plan.md`: the plan for improving the model with the
   stars, judged by leave-one-out (LOO). Work in progress.
4. Background: `notebooks/ice_model_handoff.md` (October work with release v1).

The question (user): given the public car-190 ice model, how well can we correct 1043
photometry so it matches the stars? Target: sub-percent, with a rock-solid justification.
The user's targets: per-SCA rms < 0.5 % and |field bias| < 0.2 % per filter x epoch.
All 8 bands, all flux types. New releases are checked by hand. **Never contact the car-190
authors; the user handles communication.**

## Where things stand

Done (results in the framework doc's "Findings so far"):
- **Snapshot:** `s3-nexus/01043/catalog_ice/` (EP3 + EP4 P1-P5, `--exclude 'EP4 O1'`),
  `analysis/ice_public/snapshot/stars.csv` (49,480 stars), and pivot SEDs in
  `snapshot/seds/`.
- **Per-detection factors** for v1/v2/v3 (`analysis/ice_public/vN/factors/`) and the
  corrected tables `s3-nexus/01043/icecorr_<vN>_<column>/`.
- **Trends** for raw (R0), model-only (R1: v1/v2/v3, with pivot / flat / Pickles SEDs),
  CAR-94 re-flat (R2a, R2b). Each with aper_dumo ± EE and psf_dumo + EE, segments
  auto / none; colour-group trends. All in `analysis/ice_public/trends/`.
- **Scorecard:** `analysis/ice_public/score/scorecard{,_summary}.csv`.
- **Money plots:**
  - `analysis/ice_public/v3/money/aper_dumo_ee/`;
  - `analysis/ice_public/money/{v3_aper_dumo,v3pickles_aper_dumo,r2b_aper_dumo}/`
    (trend, corrected, tests, versions, focal-plane maps, spectra in the focal-plane
    layout);
  - `money/v3_aper_dumo/stars/` (per-star histograms per SCA).
- **Checks:** `analysis/ice_public/checks/{step0,flat_scale,segment_overlap_old,f062}/`.
- **SED fit:** `analysis/ice_public/seds_pickles/` (Pickles x CCM89, Roman + PS1 + Gaia +
  2MASS).

**Update 2026-11-03: job 39196 finished** (all 370 fits). Final CV numbers are in the last
log entry of the framework doc. Best: p3amp (phase + amplitude, 3 splines) F062 1.55 ->
0.94 %, F087 0.27 -> 0.22 % in every fold type; null window gains nothing; k rejected.
Its parameters are at the bounds (guard rail fails), so step 2 below is the priority.

Was running when written: **job 39196** (`ice-phase-fit`, cpun-2xlg, 30 workers, 8 h limit),
the LOO fits of `roman_ice_phase.py`. Log: `analysis/ice_public/phase_led12/fit.log`,
output `analysis/ice_public/phase_led12/aper_dumo/` (`fits/*.json` per variant x fold;
at the end `fit_scores.csv`, `cv_summary.csv`, `phase.json`). 7 of 11 variants were done
(base, k1, kep, ksca, p2, p3, p4); still running: p3amp, k1p3, kepp3, null_blue_p3.
Expected to finish ~15-30 min after 2026-11-02 ~23:50 job time. If it died, rerun with
`--variants p3amp k1p3 kepp3 null_blue_p3` (same command, see below), then rebuild the
summary from all `fits/*.json` (the inline script in the framework log shows how; or
call `roman_ice_phase.summarize` on the concatenated `scores`).

Partial LOO result (framework log, last entries):
- **k (growth scale) rejected:** global k = 0.954, stable over folds, but it makes
  F087-F129 worse.
- **The LED1-LED2 phase** improves F062's CV rms from 1.55 to 1.06 % (4 splines) in
  every fold type, F087 about unchanged.
- **But the phase coefficients hit the ±1.5 rad bounds**, breaking the plan's guard
  rail (|δφ| < 0.5 rad). Treat as unproven.

## Next steps (in order)

1. **(Done 2026-11-03, see the log.) Finish the LOO analysis:** read `cv_summary.csv` for all 11 variants. Apply the
   keep rule (lower outer CV residual by more than its bootstrap error in the target
   bands, no band worse). The null (`null_blue_p3`, a window at 500-560 nm) must not
   beat the real window.
2. **Phase at the bounds:** refit p2-p4 with wider bounds (edit `Problem.fit`
   lo/hi; add a variant rather than changing the existing ones). Plot δφ(λ) per fold
   (`phase_dphi.png` in the phase plan) and compare with v1 − v3 phase in 645-794 nm
   (test T4). Decide whether a large phase is physical or the phase is absorbing the
   star-to-star F062 scatter.
3. **F062 vs star colour:** trends `trends/{R0,R1_v3,R1_v3pickles}_aper_dumo_groups/`
   (3 colour groups) exist but have not been looked at. Also use
   `money/v3_aper_dumo/stars/star_changes.parquet` joined with
   `seds_pickles/sed_fit.csv` (teff, A_V) to see if the per-star F062 residual tracks
   colour / Teff.
4. **The plan's remaining items** (framework doc, "Why the result can be trusted" and the
   work plan):
   - null tests: wrong pixel / wrong time / 16 vs 64 px vs whole-SCA grid;
   - error budget;
   - `car94_flat_transfer.py` closure runs (18 SCAs, passes 12 -> 16 and 16 -> 17;
     the script is in the v3 release folder);
   - test C restricted to stars seen in both segments (`ice_public/segment_overlap.py`
     on catalog_ice).
5. **Step P4 of the phase plan** (full per-detection pipeline with the chosen correction)
   only if a variant passes.
6. **Write-up:** update `docs/workflows/ice.md` §5 and add a reference page for
   `roman-ice-public`. Per CLAUDE.md, update docs when tools change. Ask the user before
   opening a PR. Nothing is committed: all of this is uncommitted work on master.

## Code (all uncommitted)

| file | what |
|---|---|
| `roman_ice_public.py` | `roman-ice-public` CLI: `check`, `factors`, `flatstats`, `reflat`, `apply`, `score`, `plots`, `spectrum`, `stars`. In pyproject (entry point + py-modules) |
| `roman_ice_public_plots.py` | money plots (M1, M2, M5, M6, M8, spectra M3/M4, per-star histograms); `fp_axes` = panels in the focal-plane layout. In pyproject py-modules |
| `roman_ice_phase.py` | star-calibrated k / phase corrections + LOO. NOT in pyproject: run as `python -I roman_ice_phase.py ...` (kept separate so queued jobs importing roman_ice_public were never affected) |
| `notebooks/ice_public/submit_pipeline.sh` | snapshot -> factors (v1 v2 v3) -> apply -> trends (R0, R1) |
| `notebooks/ice_public/submit_r2.sh` | CAR-94 route for one release |
| `notebooks/ice_public/{step0_reader_check,check_flat_scale,make_star_list,segment_overlap,fit_seds,f062_diag}.py` | one-off checks, each documented in its docstring |
| `notebooks/ice_public/ice_public_flow.dot` (+ .png/.svg) | logic diagram. Render with `~/.conda/envs/diagrams/bin/dot` (graphviz is only in the `diagrams` env) |

Other edits: `pyproject.toml` (two modules + `roman-ice-public` entry point).

## Commands

Everything runs through sbatch (the login node has 1 CPU). `source ~/env.sh`. Use
`export STPSF_PATH=/home/mrizzo/stpsf-data` for per-SCA throughputs, and export
`MAST_API_TOKEN` only for MAST steps. Partitions: cpu-lg (16 CPU, 62 GB) for factors /
apply / plots; mem-lg (100G) for roman-trend and roman-seds; cpun-2xlg for wide pools.

```bash
R=s3-nexus/01043/analysis/ice_public; T=$R/trends
# releases on the mount and which have factors
roman-ice-public check
# the LOO fits (job 39196's command)
python -I roman_ice_phase.py fit --raw $T/R0_aper_dumo_auto --corr $T/R1_v3_aper_dumo_auto \
  --seds $R/snapshot/seds/01043_seds.npz --factors $R/v3/factors --workers 30 \
  --out-dir $R/phase_led12/aper_dumo [--variants ...] [--folds all seg ep sca filt]
# rescore all trends
roman-ice-public score $(for d in $T/*; do echo "$(basename $d)=$d"; done) --out-dir $R/score
# money plots for a raw/corrected pair (+ spectra, + per-star histograms)
roman-ice-public plots --raw $T/R0_aper_dumo_auto --corr $T/R1_v3_aper_dumo_auto \
  --scorecard $R/score/scorecard.csv --model-last-utc 2026-10-29T15:03 --label '...' --out-dir DIR
roman-ice-public spectrum --raw ... --corr ... --version v3 --compare v1 --out-dir DIR
roman-ice-public stars --corr-table s3-nexus/01043/icecorr_v3_factor --factors $R/v3/factors --out-dir DIR
# a new release vN: factors + trends for it only, then rescore
bash notebooks/ice_public/submit_pipeline.sh "" vN
```

## Gotchas found (don't rediscover them)

- **Stitched references.** With `--segments auto`, roman-trend stitches segment 2 onto
  segment 1: every `pct` (raw and corrected) is the change since EP3 P1 (`ref_epoch`),
  not since EP4 P2. Test "B" = EP3 P1 -> EP4 P3..P5 through the EP4 P1 -> P2 link.
  Segment-reference epochs (EP4 P2) have no row in the trend table; take their MJD from
  `*_segments.csv` (`roman_ice_public_plots.epoch_mjd`).
- **No MJD on SCA / cell rows.** Trend rows for SCAs and cells have no MJD; map it from
  the field rows (`_trend`).
- **Exposures table extension.** roman-trend looks for `{prefix}_exposures` with the
  detections table's extension. `apply` writes both .csv and .parquet (older
  `icecorr_*` folders were patched by hand).
- **v1's reader** has no `no_ice_transmission` / `no_ice_weight`. `roman_ice_public`
  carries the formula (`no_ice_transmission`). Each release is loaded with its own code
  snapshot (`load_release`).
- **The model is relative to no ice.** The response is S(d)/S(0) with the absolute
  thickness. The L2 flat is the ground flat `roman_wfi_flat_0181` (pedigree ground,
  TVAC2), so factor = P(x, y, t). `reflat` stops if a non-ground flat appears.
- **CAR-94 interim flats** (`/mnt/roman-s3-romcom/activities/CAR-94-Science-Monitor/interim_refflats`)
  share one scale across SCAs, but each pass is normalised over the focal plane: R2 takes
  the focal-plane level from the model (`flatstats`). F146 uses the mean of LED4-6; F213
  uses LED6 (and R1, side by side); `gwtest` flats are ignored. Pass 16 is never used
  across decon 3.
- **Star list.** class star + aper_dumo in ≥ 7 bands, Gaia stars included. The old
  45,033 list came from an older catalog build.
- **Roman source ids** are IAU names from mean positions; they change between catalog
  builds. Rebuild star lists / SEDs per catalog.
- **sacct is down** (accounting DB timeout): no measured peak RSS. Memory requests are
  guesses that worked: factors 30G, apply 50G, trend 100G.
- **Exposure exclusions:** F062 exposure 1 of every EP3 pass is dropped in the trends
  (`--drop-exposures F062:1:EP3`); EP4 O1 is excluded in the catalog. Both checked.
- **Tests C and the PA link:** only ~half the stars are seen at both PAs (none on SCA 7;
  21 % on SCA 4, 29 % on SCA 18).
