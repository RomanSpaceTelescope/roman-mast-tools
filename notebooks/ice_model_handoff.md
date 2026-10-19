# Ice model (roman_ice.py) — working notes / handoff

Started 2026-10-19. Goal: a fit to 1043 EP3 whose ice starts near 0 nm and
grows at a realistic rate (user expects ~10 nm/day); the old default gave
466 nm at the start, 3.5 nm/day, chi2r 506.

Input everywhere:
`s3-nexus/01043/analysis/trend/01043_aper_dumo_trend.csv` (from
`roman-trend .../01043_detections.csv --flux aper_dumo --ice --cell 1024 --drop-exposures F062:1`).
Per-SCA throughputs: `export STPSF_PATH=/home/mrizzo/stpsf-data` (not set in
the shell by default; without it every SCA uses WFI01's curve).
Each run takes ~6 min (stage 2 per-cell fits dominate); runs go to `/tmp/ice_*`.

## Findings so far

| run | chi2r | field rate nm/d | notes |
|---|---|---|---|
| default (1-layer coating, d0 fit-region) | 506 | 3.5 | d0 466 nm; SCA 6, 15 alias to 768 nm, negative rates; coating at the R0 cap |
| coating, `--ice-d0 0` | 1136 | -1.6 | thin ice on a 1-layer AR can't make the alternating band pattern |
| coating, `--ice-d0 0 --ice-grey` | 1110 | -2.3 | |
| `--ice-substrate free` | 104 | 6.36 ± 0.06 | SCAs 4.9-9.6; F062 rise-and-fall = quarter wave reproduced |
| free + `--ice-grey` | 100 | 6.18 | grey drifts +0.02 → +0.77 % over P2-P6 |
| free + `--ice-growth sqrt` | 104 | 6.36 | tau → upper bound (1e5 d): no slow-down |
| free, without F146 | 112 | — | F146 fits well (chi2r 44): keep it |

Free fit chi2r per filter: F062 42, F087 135, F106 208, F129 166, F146 44,
F158 40, F184 80, F213 75. Per epoch: P2 7, P3 17, P4 99, P5 171, P6 201.
Much of the residual is SCA-to-SCA scatter at one epoch (±1 % in F087/F106 at
day 10) that a per-SCA rate can't produce.

Per-cell rate map of the old default
(`s3-nexus/01043/analysis/trend/01043_aper_dumo_ice_rate_cells.png`): a smooth
focal-plane gradient, top row (WFI01/10/18/07) ~4.5-5, bottom row
(WFI03/06/15/12) ~2-2.5 nm/day, up to ~1.5 nm/day within one SCA.

## Why "free" / "spline" fix d0 = 0

Ice d0 already on the coating is, at each wavelength, just another stack
with its own r0; growing d0 → d0 + Δd is exactly Δd on that stack
(`free_reflection` converts r0 from vacuum to inside-ice, exact). So with a
free substrate d0 is not identifiable — the fit measures ice grown since the
reference epoch. Absolute d0 would need the A/R prescription (not available).
The sign of the rate is also degenerate (rate, phase → -rate, -phase); the fit
reports growth by convention.

## Code changes (uncommitted, roman_ice.py)

- `--ice-substrate coating|free|spline`
  - free: |r0| and phase per filter, shared by SCAs (`FreeSubstrate`, `_free_start` grid).
  - spline: complex r0(λ), Re/Im at `--ice-knots` (default 8) knots evenly in
    1/λ over 0.45-2.4 µm, natural cubic (`SplineSubstrate`), band-averaged;
    |r0| ≤ 0.7 penalty, optional `--ice-smooth` second-difference penalty.
    Start = the free fit mapped onto the knots (`_spline_start`).
    Check: 8 knots follow a 1-layer coating's band change to 0.07 % at 100 nm
    of ice (6 knots: 0.27 %, 4: 1.8 %).
- `--ice-growth linear|sqrt` (rate × sqrt(tau/(tau+t)), one tau).
- Per-SCA stpsf throughput in `IceModel(scas=...)`, used automatically when
  `$STPSF_PATH` has the files (log line "own stpsf curve for N of 18").
  F106 at 100 nm: SCA 5 −2.44 % vs WFI01 −2.35 %.
- `--ice-sys-pct auto`: error floor s with Σ r²/(σ²+s²) = dof, refit (≤ 4 iterations), `sys_floor`.
- Outputs: `ice_fit.json` has `substrate`, `n_knots`, `growth`, `tau_days`,
  `sys_pct_auto`; free mode writes `ice_coating.csv` per filter.
- `.claude/settings.local.json`: allow rules for roman-ice, python -c, etc.

## Plan / status

1. [x] free substrate, sqrt growth (above).
2. [~] Runs. This login machine has ONE CPU: run fits with sbatch, outputs
   in `s3-nexus/01043/analysis/ice_fits/` (compute-node /tmp is node-local). Submitted
   2026-10-19 as jobs 16828-16831 (`squeue -u mrizzo`; logs `s3-nexus/01043/analysis/ice_fits/<name>.log`):
   spline, spline_sys, spline_smooth (`--ice-smooth 5`), spline_smooth_sys.
   ```bash
   RI=/home/mrizzo/.conda/envs/roman-mast-tools/bin/roman-ice
   sbatch -J ice_spline -c 1 --mem=2G -t 04:00:00 -o s3-nexus/01043/analysis/ice_fits/spline.log \
     --export=ALL,STPSF_PATH=/home/mrizzo/stpsf-data \
     --wrap "cd /home/mrizzo/roman-mast-tools && $RI $T --cell 1024 --ice-substrate spline --out-dir s3-nexus/01043/analysis/ice_fits/spline"
   ```
   - free + per-SCA throughputs (`/tmp/ice_free_sca`, crashed in the summary
     after writing rates; bug fixed): chi2 71217 vs 71166, field 6.34 nm/d —
     per-SCA throughputs change nothing.
   - 2-SCA spline test (`--scas 1,2 --ice-sys-pct auto`, /tmp/ice_test): runs
     end to end; floor converges to 0.60 %; field 7.3 ± 0.3 nm/d. PROBLEM:
     knots evenly in 1/λ put 4 of 8 at ≤ 0.69 µm where only F062 constrains
     them → R0 38-49 % there (unphysical). Fix to consider: knots spaced over
     the band pivots / fewer in the blue, or a per-λ R0 cap (~15 %), or smooth.
   Results of 16828-16831 (knots evenly in 1/λ, no per-λ cap):

   | run | chi2r | field nm/d | F062 band R0 |
   |---|---|---|---|
   | free (reference) | 104 | 6.4 | 1.3 % |
   | spline | 184 | 9.3 ± 0.3 | 38 % |
   | spline_sys (floor 0.50 %) | 1.00 | 9.0 ± 0.4 | 24 % |
   | spline_smooth (5) | 188 | 8.4 ± 0.3 | 36 % |
   | spline_smooth_sys (floor 0.52 %) | 1.00 | 9.1 ± 0.4 | 23 % |

   Spline is worse than free (184 vs 104) and its ~9 nm/d leans on an
   unphysical blue end (R0 30-80 % at the 0.59/0.69 µm knots). Above 0.8 µm
   all runs agree (R0 1-11 %). Smooth penalty 5 does nothing useful.
   Fix (code changed): knots evenly in log λ; `--ice-max-r0-lambda` (default
   15 %) caps R0 at every wavelength (penalty, R0_SOFT scale).
   Submitted 16832 logk_cap15, 16833 logk_cap15_sys, 16834 logk_cap10_sys.

   Results of 16832-16834 (EP3, log-λ knots, per-λ cap):

   | run | chi2r (no floor) | floor | field nm/d | F062 band R0 |
   |---|---|---|---|---|
   | logk_cap15 | 118 | — | 7.35 ± 0.11 | 6.6 % |
   | logk_cap15_sys | 118 | 0.38 % | 7.13 ± 0.24 | 6.1 % |
   | logk_cap10_sys | 128 | 0.40 % | 7.26 ± 0.26 | 4.1 % |

   Blue end now physical; the uncapped ~9 nm/d was an artefact of it.

   Results of 16836-16839 (EP3 + EP4 P1, 20.1 d, no cells, user's trend):

   | run | chi2r (no floor) | floor | field nm/d | notes |
   |---|---|---|---|---|
   | default (= --ice) | 674 | — | 3.44 | d0 472 nm, coating at the R0 cap |
   | free | 136 | — | 6.03 ± 0.06 | |
   | free_sys | 136 | 0.41 % | 5.80 ± 0.17 | |
   | spline_cap15_sys | 157 | 0.45 % | 6.92 ± 0.23 | 139 nm at EP4 P1; SCAs 5.1 (6) - 10.1 (1) |

   Spline R0 touches the 15 % cap at ~0.45 and ~0.72 µm (cap binding there).
   Field points fit well in every band; residual = SCA-to-SCA scatter (~0.4-0.45 %).
   Conclusion so far: 6-7.3 nm/d, model-dependent by ~1 nm/d (free vs smooth
   r0), not 10. Cell runs 16840-16844 were still queued (cluster busy with s5-* arrays).

   QE prior (user, `WFI_Quantum_efficiency.ecsv`, 18 "SCU N" columns, 0.48-2.7 µm;
   SCU → SCA mapping not checked, only the median is used): `--ice-qe ECSV`
   caps R0(λ) at min(1 − median QE, --ice-max-r0-lambda) (`qe_r0_cap`).
   1 − QE: 56 % at 0.45, 27 % at 0.65, 18 % at 0.85, 9 % at 1.04, 13-14 % at
   1.2-1.4, 10-12 % at 1.6-2.2 µm — weak in the blue (internal losses, not
   reflection), binding only near 1.05 µm and > 1.8 µm, where the fit is
   already lower. User: QE has ~5 % uncertainty → `--ice-qe-err` (default 5,
   relative): cap = 1 − QE × (1 − err), still an upper bound only (internal
   losses unknown). Cap then ≥ 13.5 % everywhere (13.5 at 1.04, 14-19 red,
   31-58 blue): with the flat 15 % it only bites near 1.04 and 2.2 µm.
   17336/17337 (no QE error) cancelled; resubmitted 17338 spline_qe15_sys
   (QE + 15 %), 17339 spline_qe_sys (QE only, flat cap off), `s3-nexus/01043/analysis/ice_fits/ep34/`.
   Results: spline_qe15_sys = spline_cap15_sys exactly (6.92 ± 0.23 nm/d,
   floor 0.45 %): QE cap not binding. spline_qe_sys: 6.19 ± 0.19 nm/d,
   floor 0.42 % (slightly better), F062 band R0 13 %, mean R0 7.6 %.
   EP3+EP4 field rate across reasonable models: 5.8 (free) - 6.2 (QE cap) -
   6.9 (15 % cap) nm/d. Cell chain 16840-16844 still PENDING (Priority) at this point.
   User: the PHASE of r0 stays unknown even with the QE (QE bounds |r0| only).
   The phase sets each band's sensitivity to added ice and trades against the
   rate; only the curvature (F062 turnover ~day 6, F129/F184 flattening) pins
   it → model spread ~1 nm/d. Quote ~6.3 ± 0.6 nm/d (systematic). Ways to pin
   the phase: (a) physical 2-3 layer coating with d0 = 0 + QE bound (amplitude
   and phase tied by the layers; needs --ice-layers 3 + QE in coating mode),
   (b) RCS LED photodiode trends (6 narrow λ, 24-min cadence in APT 1063),
   (c) longer baseline (more turnovers). Asked the user: (a) or the per-cell joint fit first.
   Cell trend 16840 sat PENDING in mem-med (full with another user's jobs);
   moved to idle mem-lg with `scontrol update JobId=16840 Partition=mem-lg`,
   started ~09:45; 16841-16844 follow via afterok.
   Cell results (EP3+EP4, `s3-nexus/01043/analysis/ice_fits/ep34_cell/`; stage 1 identical to no-cell runs):

   | run | cell median | 5-95 % | within-SCA std | cell chi2r med |
   |---|---|---|---|---|
   | default | 3.56 | 2.7-4.3 | 0.24 | 49 |
   | free_sys | 5.80 | 4.3-8.8 | 0.49 | 0.82 |
   | spline_cap15_sys | 6.69 | 4.8-9.5 | 0.58 | 0.83 |

   Gradient confirmed and stronger with the better models: top row (SCA 1,
   10, 18, 7) 8.2-10.1, bottom row (3, 6, 15, 12) 5.1-6.7 nm/d (spline);
   smooth gradients inside SCAs too (WFI01 ~10 everywhere, WFI07/04/10
   decreasing left→right). Spline/free cell rates: ratio 1.16, corr 0.48.
   BUG: 5 WFI18 cells (2,2) (2,3) (3,1) (3,2) (3,3) in spline at −2.8 to −3.7
   nm/d, chi2r 20-24 = stage-2 start in the wrong alias. Fix: fit_rates
   retries from STAGE2_RATE_STARTS (-8, 0, 4, 8, 12) and keeps the best
   (stage 2 ~6× slower). Resubmitted 17361 spline_cap15_sys_v2, 17362 spline_qe_sys (cells, mem-lg).
   Residual plots: `s3-nexus/01043/analysis/ice_fits/plot_cell_resid.py RUN_DIR` →
   `RUN_DIR/cell_resid/` (resid_vs_time.png, resid_rms_cells.png,
   resid_last_{filter}.png). spline_cap15_sys (bad WFI18 cells marked):
   per-filter rms 0.23 (F146) - 0.65 % (F087); epoch medians within ±0.5 %;
   scatter grows with time. KEY: at the last epoch the residual is coherent
   over whole SCAs, not cell to cell (F087: WFI17/08/13 ≈ −1.5 %,
   WFI01/12/04 ≈ +1 %) → a per-SCA, per-filter response the shared r0 can't
   give (each detector's own coating/QE). WFI01 (fastest, ~10 nm/d) has the
   largest rms (0.7-0.9 %). Next model to try: r0 per SCA (spline per SCA,
   cells pin the rates), or shared r0 + per-SCA perturbation.
   NOTE: until now r0 was ALWAYS shared by all SCAs (only rates and the stpsf
   throughput weighting were per SCA; QE only as the median cap). User
   committed the earlier work as 8b12209.
   Per-SCA r0 (2026-10-19): new `--ice-joint sca|cells` (cells = stage 1 on
   the cell points, one rate per cell; SCA rates from stage 2; with --scas N
   no field fit) + sparse Jacobian in _solve (`_Problem.sparsity`, ≥ 8 regions).
   User asked first for per-SCA r0 WITHOUT cells: array job 17363 (18 tasks,
   `roman-ice <user trend> --scas N --ice-substrate spline --ice-qe
   WFI_Quantum_efficiency.ecsv --ice-sys-pct auto`), outputs `s3-nexus/01043/analysis/ice_fits/ep34_persca/scaNN/`.
   Only 48 points / 17 params per SCA → phase-rate degeneracy; the cells
   version (--ice-joint cells --scas N on the cell1024 trend) is next.
   Shared-r0 cell runs fixed: 17361 spline_cap15_sys_v2 — no negative cells
   (min 4.1), WFI18 now 7.8 → 9.9 smooth, but its chi2r 1.5 → 4 across the
   SCA (real shared-r0 misfit). 17362 spline_qe_sys cells: median 5.93.
   Per-SCA r0 WITH cells: array 17381 (`--ice-joint cells --scas N`, cell1024
   trend), `s3-nexus/01043/analysis/ice_fits/ep34_persca_cells/scaNN/`, ~5-25 min per SCA.
   Summary table `s3-nexus/01043/analysis/ice_fits/persca_summary.csv`:
   - per-SCA no cells (17363): median 7.83 nm/d, err ~0.8, floor 0.20 %.
   - per-SCA with cells (17381): median 7.37, err ~0.11, floor 0.23 %, cell
     chi2r ~0.93, within-SCA cell std ~0.6.
   - Shared-r0 floor was 0.45 % → per-SCA r0 halves it.
   - The shared-r0 focal-plane gradient (SCA1 10.1, SCA6 5.1) mostly GOES
     AWAY: 13 SCAs at 6.6-8.2 nm/d. It came from forcing one r0.
   - BUT 5 SCAs (1, 5, 8, 11, 13) land at 3.5-5.0 nm/d with mean R0 7-8.6 %
     (others 3.9-5.6 %) and larger floors (0.26-0.39 vs their no-cell
     0.17-0.24 %); their no-cell rates were 6.1-8.7. Looks like a second
     branch (higher |r0| ↔ lower rate). Next: multi-start stage 1 (from the
     no-cell per-SCA solution and from the shared solution), keep lowest chi2.
   Multi-start (code): `--ice-start FIT_JSON` (repeatable, spline only): the
   knots of an earlier ice_fit.json as an extra stage-1 start, rates from the
   linear model; lowest chi2 kept, each start logged ("start N: chi2 ...").
   Array 17609 = SCAs 1, 5, 8, 11, 13 + 3 (control, should not change), the
   17381 command + `--ice-start ep34_persca/scaNN/...fit.json --ice-start
   ep34/spline_qe_sys/...fit.json`, outputs `s3-nexus/01043/analysis/ice_fits/ep34_persca_cells_ms/scaNN/`.
   Note: the sys-pct auto refits start from p (no restarts), so the branch is
   chosen at floor 0. If the new starts win, the chi2 gap says how sure the
   choice is; if they lose, the low-rate branch is preferred by the data.
   Results 17609 (stage-1 chi2 at floor 0; `persca_summary.csv` cel_ms* columns):

   | SCA | default start | no-cell start | shared start | rate before → after | floor |
   |---|---|---|---|---|---|
   | 1 | 11009 | **7418** | 25353 | 5.01 → 5.79 | 0.385 → 0.343 % |
   | 8 | 5017 | **3614** | 6939 | 4.47 → 5.13 | 0.259 → 0.233 % |
   | 3 (control) | **2445** | 8732 | 7984 | 7.29 (same) | 0.176 % |
   | 5 | **6123** | 15086 | 11162 | 4.25 (same) | 0.323 % |
   | 11 | **5979** | 6808 | 7181 | 3.50 (same) | 0.289 % |
   | 13 | **5799** | 16081 | 6052 | 4.24 (same) | 0.322 % |

   - SCAs 1 and 8 were stuck: the no-cell start is much better (Δchi2 1400-3600)
     but still lands at 5.1-5.8, below the 6.6-8.2 group.
   - SCAs 5, 11 and 13: the default start wins by a wide margin. Started from
     the no-cell knots (6-8.7 nm/d), the fits slide to 2.5-4 nm/d, so the
     cell data on their own prefer the slow, high-|r0| branch (mean R0 7.1-8.6 %
     vs 3.9-5.6 % elsewhere): not a start problem.
   - The median per-SCA cell rate stays 7.37 nm/d (slow SCAs now 3.5-5.8).
   - Reading: with r0 free per SCA, rate and |r0| trade within one SCA's cell
     data (phase-rate degeneracy again). A shared r0 + small per-SCA
     perturbation (or a prior pulling each SCA's r0 toward the shared one)
     would decide it with the other SCAs' information. Next candidate.

   NEXT ROUND (user, 2026-10-19): new catalog with EP3 + EP4,
   `s3-nexus/01043/catalog_ep3_ep4/` (roman-catalog --select EP3 --select EP4
   --exclude 'EP4 O1'; 5.8 GB detections, has aper_dumo). Pointing per pass:
   EP3 P1-P6 and EP4 P1 (2026-10-18 08:17) same V1/PA (276.65°); EP4 P2 one
   hour later at PA 250.88° → second segment, linked at EP4 P1. Trend table
   USE THE USER'S TREND: `s3-nexus/01043/analysis/trend_ep3_ep4_dumo/01043_aper_dumo_trend.csv`
   (their run: `roman-trend s3-nexus/01043/catalog_ep3_ep4 --flux aper_dumo
   --drop-exposures 'F062:1:EP3 P1,...,F062:1:EP3 P6'`, no --cell, segments
   auto → EP4 P2 = segment 2, one epoch, = EP4 P1 + link: no ice information).
   My duplicate trend job 16835 was cancelled. The user wants the ice fit on
   it. Submitted 2026-10-19 (outputs/logs `s3-nexus/01043/analysis/ice_fits/ep34/`):
   16836 default (= --ice), 16837 free, 16838 free_sys, 16839 spline_cap15_sys.
   With cells (user asked): trend job 16840 = the user's command + `--cell 1024`
   → `s3-nexus/01043/analysis/trend_ep3_ep4_dumo_cell1024/` (mem-med 58G);
   ice fits 16841 default, 16842 free, 16843 free_sys, 16844 spline_cap15_sys
   (`--cell 1024`, `--dependency=afterok:16840`), outputs/logs `s3-nexus/01043/analysis/ice_fits/ep34_cell/`.

   Old nohup runs (for reference; were 3 at once on 1 CPU):
   - `/tmp/ice_free_sca`: free + per-SCA throughputs (isolates step 3)
   - `/tmp/ice_spline`: spline 8 knots + per-SCA
   - `/tmp/ice_spline_sys`: spline + `--ice-sys-pct auto`
   ```bash
   export STPSF_PATH=/home/mrizzo/stpsf-data; T=s3-nexus/01043/analysis/trend/01043_aper_dumo_trend.csv
   roman-ice $T --cell 1024 --ice-substrate free   --out-dir /tmp/ice_free_sca
   roman-ice $T --cell 1024 --ice-substrate spline --out-dir /tmp/ice_spline
   roman-ice $T --cell 1024 --ice-substrate spline --ice-sys-pct auto --out-dir /tmp/ice_spline_sys
   ```
   STAR SPECTRA (2026-10-19): the model band-averaged for flat F_nu, but the
   stars are red (F062−F213 AB medians 1.09 / 2.34 / 3.00 for the 3 colour
   groups; Gaia G−RP 0.64-1.17). roman-trend's own colour outputs (in the
   user's trend folder) show large colour terms in the blue: slope per mag
   F062−F213 at EP4 P1 F062 −0.47 ± 0.02 %, F087 −0.29 ± 0.01 % (×2 mag
   spread = 1 % / 0.65 %), F106+ ≤ 0.07 %; F062 slope flips sign around P4-P5
   (follows the quarter-wave turnover → ice, not PSF); SCA-to-SCA std 0.38 %/mag
   in F062. Field change per group at EP4 P1: F062 −2.26 / −2.85 / −2.92 %.
   spline_qe_sys evaluated with the measured SEDs predicts F062 −0.92 (g1) vs
   +1.48 % (g3) (flat: −2.49): its blue r0 only works for a flat spectrum.
   Code (roman_ice.py): `--ice-sed flat|bb|stars` (bb = blackbody matched to
   the colour, `bb_temp_for_color`; 1.09/2.34/3.00 → 3580/2780/2480 K, too
   cool for reddened K stars; stars = median SED per colour group from
   `{prefix}_star_colors.csv`, `star_seds` / `PivotSED`, log F_nu linear in log λ
   between pivots, F146 left out); weights = band_weights × F_nu
   (`IceModel(seds=...)`, `sed` key per row = colour group). Fed the
   `{prefix}_trend_color.csv`, every colour group is its own set of points
   with its own SED, sharing the rates; writes `ice_color.{csv,png}` (red −
   blue, data vs model). The free substrate (r0 constant in a band) can hardly make
   a colour term (2-SCA test /tmp/ice_sedtest: F087 model −0.06 vs data
   −0.65 %): use spline.
   CATALOG ISSUE: F146 mags ~1.35 mag fainter than F129/F158 for every colour
   group (star_colors.csv) → F146 zeropoint off in the catalog; tell the user.
   Submitted 17623-17626 (spline + QE + sys auto, `s3-nexus/01043/analysis/ice_fits/ep34_sed/`):
   field_stars (plain trend, field SED), groups_stars, groups_bb, groups_flat (control).
3. [ ] Compare per filter × epoch field residuals with PSF/zeropoint changes in
   `01043_aper_dumo_repeat_exposures.csv` (per exposure, not per SCA:
   zp_offset_mmag, epsf_ee80, psf_flux_scale) — aperture-correction drift vs ice.
4. [ ] `--ice-joint cells` (user request): stage 1 on the 288 cell points
   (shared r0 + one rate per cell) instead of the 18 SCA averages; use
   least_squares `jac_sparsity` (each rate touches only its cell's rows) to
   keep it fast. Later: smooth focal-plane rate map (low-order polynomial).
5. [ ] Docs: docs/workflows/ice.md + reference page for the new options (ask
   the user before opening them — CLAUDE.md "ask first" rule).
6. [ ] Ideas not started: quadratic growth (acceleration), RCS LED photodiode
   trends as a monochromatic constraint (roman_telem_ice), `--flux aper` vs
   `aper_dumo` comparison.
