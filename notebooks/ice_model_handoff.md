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
   Results 17623-17626 (EP3+EP4, spline + QE + sys auto):

   | run | field nm/d | floor | mean R0 | F062 colour term g3−g1 at P4/P5, data vs model |
   |---|---|---|---|---|
   | field_stars (plain trend, field SED) | 6.96 ± 0.22 | 0.45 % | 5.7 % | — |
   | groups_stars (measured SEDs) | 7.37 ± 0.13 | 0.48 % | 5.5 % | +1.20/+1.11 vs +1.96/+2.50 % (P2, P3, EP4 P1 match; F087 matches) |
   | groups_flat (control) | 3.72 ± 0.07 | 0.56 % | 9.0 % | model 0 by construction |
   | groups_bb | (job 17625 still running at writing) | 0.52 % | | |

   SEDs matter: with flat SEDs the colour groups pull the rate to 3.7 nm/d;
   with measured SEDs it is 7.4, close to the plain field fit. The model now
   produces the colour term with the right sign and timing, but overshoots it
   in F062 at P4-P5 by ~2×.

## Public RCS ice model (car-190, 2026-10-19)

`~/RST_commissioning/activities/car-190-rcs-spectro-trending/ice_response_model.py`
+ `ice_response_core.py`; release v1
`/mnt/smdc-rom-com-ops/rrn-ops/activities/car-190-rcs-spectro-trending/ice_response_model/v1/ice_response_model_v1.h5`
(released 2026-10-19T19:42Z). Fitted to 205 RCS epochs 2026-09-12 → 10-14 in two
episodes (decon between hours 271 and 310 = 2026-09-23/25); 1043 EP3 P1 (MJD
61311.24 = 2026-09-27) is in episode 2, EP3 P6 is 18 h after its last epoch,
EP4 P1 3.5 d after it (extrapolated at the last rate block).

Physics vs roman_ice:

| | public model | roman_ice |
|---|---|---|
| film | same Airy formula, S(d)/S(0) with absorption term (κ = 0 in v1) | thin-film characteristic matrix, normal incidence (equivalent for one layer) |
| ice n | n(λ) 1.242 (0.48 µm) → 1.207 (2.35 µm), vacuum-ice Fresnel b ≈ −0.10 | constant 1.29 |
| angle | cos θ 0.963-0.985 per superpixel, chromatic Snell (n_ref 1.25) | none |
| substrate r0 | complex, per 64×64-px superpixel: mean + 6 SVD modes on a 1 nm grid 475-2350 nm | shared spline (8 knots), or per SCA |
| growth | per superpixel amplitude × 9 shared rate blocks (piecewise linear), per-episode offset | linear (or sqrt) per SCA/cell |
| gray | per-decon achromatic step (one, at episode 2 start) | optional grey per epoch |
| constraints | RCS LED bands at 622, 845, 1032, 1260, 1482, 1658 nm (`led_lambda_nm` attr) | the 8 WFI filters through stars |

So the public model has no RCS constraint redward of ~1.7 µm: F184/F213 are
extrapolations of the modes there.

Comparison (`s3-nexus/01043/analysis/ice_fits/compare_public_model.py TREND OUT`
→ `public_model/public_vs_trend.csv`, `public_model_scas.csv`): public model
band-averaged with the per-SCA stpsf throughput (flat F_nu), mean over a 16×16
sample of reportable superpixels per SCA, change since EP3 P1 at each trend
epoch's own MJD, vs the user's EP3+EP4 trend (segment 1, no cells). No fitting.

- Public rates during EP3: 9.7-11.7 nm/d physical (median ~10.8), thickness at
  EP3 P1 33-39 nm, grown 170-206 nm by EP4 P1. Gradient: SCAs 1, 10 fastest
  (11.7, 11.6), 12, 6, 18, 3 slowest (9.7-9.9): the same top-row-fast /
  bottom-row-slow pattern our shared-r0 cell maps showed.
- Field medians (data vs public model, %, EP4 P1): F062 −2.51/−1.67, F087
  4.55/5.23, F106 −1.19/−1.09, F129 4.20/3.96, F146 0.97/0.90, F158 2.13/2.51,
  F184 −2.06/−2.46, F213 −2.68/−4.40. Shapes over time match in every band,
  including the F062 rise-and-fall (public peak at P4 1.68 vs data 1.00).
- Per SCA × epoch: corr 0.95-1.00 in F087-F213, 0.70 in F062; rms resid
  F106/F129/F146 0.12-0.14 %, F158 0.21, F184 0.32, F087 0.37, F213 1.02, F062 1.24 %.
- Growth scale (`public_model_scale.py`, d − d(P1) × k, 0.45 % floor): best k 0.90
  overall (chi2 1433 / 864 points; k = 1: 1589, chi2r 1.84 with zero free
  parameters, better than our own shared-r0 fits). Per filter: F062 1.06, F087
  0.90, F106 0.94, F129 1.00, F146 1.06, F158 0.94, F184 0.74, F213 0.62; without
  F062/F213 0.92. Per SCA 0.76-1.02, SCA 18 1.24.

- Figures (`plot_public_model.py public_model`): `public_vs_trend_field.png`
  (per filter, SCA-median data + 16-84 % band vs model k = 1 and k = 0.90),
  `public_vs_trend_scas.png` (filter × SCA grid with rms), `public_scale_k.png`
  (best k per SCA, chi2(k) per filter). By eye: F129/F158 lines through the
  points; F062 last epoch (EP4 P1, extrapolated 3.5 d past the release) is
  0.85 % below; F184 data flatten after day 10 while the model keeps falling;
  F213 data at ~60 % of the model throughout; F087 model ~0.6 % high late.

SED-weighted comparison (2026-10-19). The numbers above are for a flat F_nu
source. Scripts now take roman-trend's `01043_aper_dumo_star_colors.csv` as a
3rd argument (`public_model_common.py`: band weight × the stars' median SED,
roman_ice's `PivotSED`; all stars for the plain trend, 31635 stars, per colour
group for `*_trend_color.csv`). Outputs `public_model_sed/` (plain trend) and
`public_model_sed_groups/` (3 colour groups, + `public_color_term.{csv,png}`);
`public_model/` stays the flat version.

| | flat F_nu | star SED (field) | star SED (3 groups) |
|---|---|---|---|
| chi2r at k = 1 (0.45 % floor) | 1.84 | 1.12 | 1.15 |
| best k all / without F062, F213 | 0.90 / 0.92 | 0.92 / 1.04 | 0.92 / 1.02 |
| rms resid F062 / F087 / F146 / F213 (%) | 1.24 / 0.37 / 0.13 / 1.02 | 0.64 / 0.29 / 0.23 / 1.03 | 0.59-0.85 / 0.19-0.26 / 0.22-0.24 / 1.03 |
| corr F062 | 0.70 | 0.94 | 0.87-0.94 |
| best k per colour group | | | 0.94 / 0.94 / 0.90 |

- With the SED the public growth needs no scaling outside F062/F213
  (k 1.02-1.04): the stars confirm the public rate (~10.8 nm/d) in 0.8-1.7 µm.
- F062 field (data / model): P4 1.00 / 1.87, P6 −1.37 / −2.28, EP4 P1 −2.51 / −3.09
  → the model's quarter-wave turnover is still too strong in F062.
- F087 now right late (EP4 P1 4.55 / 4.50) but low mid-way (P5 2.52 / 1.90).
- F146 gets worse with the SED (0.97 / 0.68 at EP4 P1, best k 1.2). F146 is
  not in the SED pivots (catalog zeropoint problem) but spans F106-F184, so
  its weight comes from the interpolated SED. Not understood.
- F184/F213 unchanged (the red SED is nearly flat in F_nu there): the misfit
  belongs to the public model's red r0 (no LED there), not the weighting.
- Colour term group 3 − 1 (`public_color_term.png`): the model has the right
  sign and shape in F062, F087, F106, but F062 is ~½ of the data (P4 0.58 vs
  1.39 %, P5 0.80 vs 1.38 %); F087 matches (P5 −0.74 vs −0.84); F129+ are
  ≤ 0.1 % in both (noise level). The blue end of the public r0 changes too
  slowly with λ to give the full F062 colour term.

Reading:
- CONSISTENT: the stars confirm the public model in 0.8-1.7 µm, with no
  tuning, to ~0.1-0.2 % rms. The ~10 nm/d is right (flat F_nu: × 0.9-0.95;
  with the star SEDs × 1.02-1.04 outside F062/F213); our 6-7.4 nm/d is low. In optical thickness n·d our 7.4 × 1.29 =
  9.5 vs their ~9.7 × 1.22 = 11.9 nm/d: n accounts for ~5 %, the rest is the
  phase-rate degeneracy of r0 that our star-only fit cannot break (see
  "PHASE" above) and that the RCS spectra pin.
- F184/F213 overpredicted by 1.3-1.6×: outside the RCS LED range; the stars
  constrain r0 there and the public model doesn't. Worth reporting to the
  car-190 authors (the stars could add a red constraint).
- F062: overshoot at P4 and undershoot at EP4 P1: timing of the quarter-wave
  turnover, sensitive to the stellar SED (flat F_nu used here; the stars are red,
  colour term up to 1.2 % at P4) and the blue r0.
- Next: (a) use the public r0 (per superpixel, phase included) as a fixed
  substrate in roman-ice and fit only rates → star-based rate map in the
  same frame; (b) [done, above] measured star SEDs: F062 better, F213 unchanged;
  (c) per-SCA k map vs the public rate map (SCA 18 at 1.24).

   Money plot: `plot_public_model.py` → `public_money.png` (per filter: SCA
   dots + median data, model line, residual panel with SCA 16-84 % band and
   rms) in `public_model/`, `public_model_sed/`, `public_model_sed_groups/`.

   Per-SCA gray on top of the public model (`public_model_gray.py IN OUT
   epoch|linear`; model' = (1+P)(1+g) − 1, g fitted on F087-F184 only with
   weight 1/(err² + 0.1²), applied to all bands; star-SED version as input →
   `public_model_sed_gray_epoch/`, `public_model_sed_gray_linear/`, same plots
   + `public_gray.csv`):

   | rms resid (% of flux) | F062 | F087 | F106 | F129 | F146 | F158 | F184 | F213 | chi2r |
   |---|---|---|---|---|---|---|---|---|---|
   | no gray | 0.64 | 0.29 | 0.12 | 0.13 | 0.23 | 0.15 | 0.34 | 1.03 | 1.08 |
   | gray per SCA × epoch | 0.67 | 0.18 | 0.17 | 0.15 | 0.12 | 0.11 | 0.22 | 0.93 | 0.89 |
   | linear gray per SCA | 0.65 | 0.21 | 0.17 | 0.15 | 0.13 | 0.13 | 0.24 | 0.94 | 0.90 |

   - Gray per SCA × epoch: ≤ 0.1 % through P4, then a step between P4
     (10-02) and P5 (10-07), roughly flat after: SCAs 6 +0.50, 3 +0.41, 9 +0.35,
     12 +0.28, 15 +0.22 % (bottom row), 1/4/7/10/13/16 −0.1 to 0 %. Linear
     version: 3, 6, 9, 12 at +0.016 to +0.029 %/day (± 0.0015).
   - Not purely gray: it helps F087, F146, F184 (and F158) but makes F106/F129
     worse (0.12 → 0.17), and the per-filter scatter around each SCA × epoch
     gray is 0.12 %. F087/F146/F184 want more positive offset than
     F106/F129: an alternating, ice-like pattern. So part of it is less ice
     on those SCAs than the public model says (cf. their slower public rates),
     not just a zeropoint.
   - To check: what changed between 10-02 and 10-07. The public model's rate
     block boundary at hour 500.6 = 2026-10-02 ~22:00 UTC falls in that
     gap (shared multipliers 1.009 → 0.929), as does whatever the step is.

   `public_money_scas.png` (every folder): per filter, one residual line per
   SCA. Star-SED version: the SCAs fan out between P4 (day 5) and P5 (day 10)
   and keep that order after. In F129/F158/F184, 3, 6, 9 jump up (+0.3 to
   +0.85 %) and 10, 13, 16 down (−0.15 to −0.35 %). The SCA order differs
   from band to band, so not pure gray. F213: every SCA climbs steadily, with
   SCA 18 the flattest.

## Public model as a prior: `roman-ice --ice-prior H5` (2026-10-19)

New module `roman_ice_prior.py` (in pyproject py-modules, installed), from
roman_ice's `run_from_args` when `--ice-prior` is given (so roman-trend --ice
too). Uses the car-190 code (`--ice-prior-code`, `$ICE_RESPONSE_DIR`, default
the activity folder) and the public model's own physics at normal incidence.
Per region (SCA, or cell with --cell): growth scale k on the public d(t) (keeps
its rate blocks), complex spline δr0 at `--ice-knots` (8, log λ 0.45-2.4 µm)
with prior 0 ± σ, `--ice-prior-sigma IN,OUT` (0.01 inside the LED range
0.6-1.7 µm, 0.1 outside; 0 = public r0 fixed, k only), optional
`--ice-prior-gray` (offset per epoch), `--ice-sed stars`, `--ice-sys-pct
auto` (dof = points − k − gray). `--ice-prior-sample` superpixels per SCA side
(16; 8 for cells). Outputs `{prefix}_iceprior_{rates,model,r0}.csv`, `_fit.json`,
`_fit.png` (data / public as is / refit + field and per-region residuals).
`public_rate_nm_day` = the public mean rate over the trend span (EP3 P1 →
EP4 P1, ~8.5 nm/d; its EP3-start rate was ~10.8, the blocks slow down).

2-SCA test (/tmp/iceprior_test, SCAs 3 + 18, sample 8, no floor, 20 s): k
1.008 ± 0.048 / 1.015 ± 0.019; rms per filter public → refit: F062 1.00 →
0.07, F087 0.25 → 0.06, F184 0.47 → 0.10, F213 1.10 → 0.16 %; chi2r 9.3 / 3.0.

Submitted (outputs/logs `s3-nexus/01043/analysis/ice_fits/ep34_prior/`):
17689 stars, 17690 stars_sys, 17691 stars_gray_sys, 17692 fixed_sys (σ 0),
17693 loose_sys (σ 0.03,0.1), 17694 groups_sys (colour-group trend),
17696 cells_sys (cell1024 trend, mem-med).

Results (all per SCA, star SEDs, 8 knots; rms in % of flux):

| run | floor | chi2r | k median (range) | rate nm/d median | rms F062 / F087 / F106 / F129 / F146 / F158 / F184 / F213 |
|---|---|---|---|---|---|
| public as is (no fit) | — | — | 1 | ~9.2 | 0.64 / 0.29 / 0.12 / 0.13 / 0.23 / 0.15 / 0.34 / 1.03 |
| fixed_sys (σ 0, k only) | 0.42 % | 0.98 | 0.88 (0.83-1.06) | 8.12 | 0.48 / 0.46 / 0.18 / 0.19 / 0.27 / 0.23 / 0.29 / 0.82 |
| stars (no floor) | — | 8.55 | 1.003 | 9.42 | |
| **stars_sys** | **0.085 %** | 1.04 | **0.996 (0.97-1.03)** | **9.29** | 0.10 / 0.05 / 0.05 / 0.05 / 0.12 / 0.07 / 0.10 / 0.14 |
| loose_sys (σ_in 0.03) | 0.082 % | 1.01 | 0.996 | 9.23 | |
| stars_gray_sys | 0.070 % | 1.02 | 0.988 | 9.24 | 0.07 / 0.05 / 0.05 / 0.05 / 0.12 / 0.06 / 0.06 / 0.09 |
| groups_sys (3 colour groups) | 0.104 % | 0.97 | 0.956 (0.93-0.99) | 9.00 | 0.34 / 0.08 / 0.06 / 0.07 / 0.12 / 0.08 / 0.11 / 0.15 |

- The floor goes from 0.42-0.45 % (shared r0, our own fits and the public r0
  fixed) and 0.20 % (per-SCA free r0) to **0.085 %**. With the RCS phase
  pinned, a small per-SCA r0 correction fits every band to ~0.05-0.14 %.
- **k = 1.00 ± 0.02**: the stars confirm the public growth exactly once the
  r0 can adjust (k only, with the public r0 fixed, gives 0.88: k was making
  up for the r0 error). Per-SCA rates 8.5-10.2 nm/d (± 0.15-0.3) over EP3 P1 →
  EP4 P1, same gradient as the public map (1, 10 fastest; 6, 12, 15 slowest).
  The answer to "realistic rate" is **~9.3 nm/d on average over the 20 days,
  ~10.8 at the start, slowing down** (public rate blocks).
- The stars' r0 change, median over SCAs: inside the LED range |δ| ≤ 0.007
  (R0 at the knots 0.7-1.5 µm unchanged to 0.1 %). Red end: R0 at 2.4 µm
  6.1 → 1.5 %, 1.89 µm 2.9 → 1.7 %; band R0 F213 4.3 → 1.65 %, F184 2.9 →
  1.8 %. This is the red constraint the RCS lacks: worth sending to car-190.
  Blue: R0 at 0.57 µm 20 → 31 % (Re/Im δ 0.07/0.10, under the loose prior)
  and band F062 15.3 → 16.5 %. Under the QE cap there (1 − QE ≈ 30 %), but
  the blue knot is the least trustworthy part.
- Gray (stars_gray_sys): the P4→P5 step again, even with the r0 free: SCAs
  6 +0.47, 9 +0.34/+0.23, 3 +0.28/+0.24 %; 13, 16, 10 −0.39 to −0.44 %; then
  flat. Sizes as in the gray run without the prior, so the stars'
  r0 correction doesn't make it go away. Something achromatic changed per
  SCA between 10-02 and 10-07 (zeropoint? a public-model rate block?).
  To check against the exposures (step 3 below).
- fit.png (stars_sys): field residuals ≤ 0.1 % everywhere except F146
  (+0.14 % from day 10, the same on every SCA: F146 weighting / zeropoint,
  F146 isn't in the SED pivots). The per-SCA residuals in F062, F184, F213 move
  together epoch by epoch (all +0.1-0.25 % at day 10, −0.1 to −0.3 % at day
  5): a common-mode per-epoch term; the gray run takes part of it out.
- Colour groups: still half the F062 colour term (group 3 − 1 at P4: data
  1.39, refit 0.65, public 0.58 %; P5 1.38 / 0.51 / 0.78). A smooth r0 can't
  make it while fitting the field: the F062 colour term is probably not (all)
  ice. Candidates: colour-dependent PSF / aperture correction in F062, or the
  pivot SEDs being too crude inside F062 (real SEDs plan below). F087 matches.
- Cells (17696, cell1024 trend, 288 cells, sample 8, `cells_sys/`): floor
  **0.053 %**, chi2r 1.01 (cell chi2r median 0.92, 5-95 % 0.56-1.81).
  k median 0.995, 5-95 % 0.955-1.041 (min 0.918, max 1.073; none off by > 0.1),
  k_err ~0.03. Rate median 9.23 nm/d, 5-95 % 8.2-10.1 (± 0.27), corr 0.92 with
  the public per-cell rate. Within-SCA std: rate 0.24 nm/d (public 0.20), k
  0.02, i.e. the stars see the public within-SCA structure and add ~0.15 nm/d.
  Per SCA (cell median): 1 10.2, 10 9.8, 4 9.8 … 6 8.5, 15 8.35 nm/d. k map
  (`01043_aper_dumo_iceprior_cells_k.png`, made with roman_ice.plot_rate_map,
  whose colourbar label still says "error of the ice growth rate (nm/day)": a
  label bug for value='k'; `_cells_rate_nm_day.png` is right): k ≈ 1.03-1.05 on
  the bottom edges of WFI12/03/09 and most of WFI18, 0.95-0.97 on WFI13, 15,
  16: a few % on top of the public map, smooth over the focal plane.

Spectrum plot (2026-10-20): `{prefix}_iceprior_spectrum.{png,csv}`, written
by every prior run (`spectra` / `plot_spectrum`; `Region.spectrum` = the
public film response at one λ with the fitted k and δr0, mean over the
region's superpixels, reference → last epoch). Field panel (median over
regions: smears fringes, the SCAs have different d) + one panel per SCA,
line = refit monochromatic, dashed = public as is, squares = data, rings =
band model. Finished folders: `roman_ice_prior.replot(FIT_DIR, TREND_CSV,
star_colors=...)` (k from rates.csv, δ from r0.csv knots; ~10 s). Done for
`ep34_prior/stars_sys`.

Why the refit residuals look so small: 17 params / 48 points per SCA, the
prior is loose (0.1) outside 0.6-1.7 µm (F062 blue, F184, F213: where the
public model is % off), and the auto floor forces chi2r = 1. The real
test is prediction. `--ice-prior-holdout 'EP4 P1'|F213|...` (roman_ice_prior
`holdout_mask`, `_fit_rows`; `held_out` column in model.csv,
`rms_heldout*_pct` in fit.json). Leave-one-out jobs 17715-17731 (stars SED,
sys auto, no gray; `ice_fits/ep34_holdout/`): ep_* (each of EP3 P2-P6, EP4
P1), f_* (each filter), fc_P3/P4/P5 (fit up to that pass, forecast the
rest). Collector: `ice_fits/holdout_summary.py ep34_holdout` →
holdout_points.csv, holdout_summary.{csv,png}.
RESULTS (all 17 done): held-out rms refit / public: one epoch 0.10 / 0.18 %,
one filter 0.19 / 0.18, forecast 0.34 / 0.28 (worse). Forecast k 1.054
(P3), 1.002 (P4), 0.998 (P5): fine; the red knots aren't: F213 field bias at
EP4 P1 +1.21 / +0.60 / −0.92 % (public +1.69), F184 down to −0.49. Floors
0 / 0.024 / 0.049 % with fewer points (overweights the short fits). F158
reads −0.23 to −0.33 % at EP4 P1 in every forecast and in public as is
(common: PSF?). Next: tighter red prior or one δr0 shared by all SCAs, then
re-run fc_*; table in docs/workflows/ice.md §5.

DO WE NEED δr0? (2026-10-20) Inside the LED range the public r0 alone is
0.12-0.15 % (F106/F129/F158) and forecasts to 0.16-0.22 %; the k-only fit
over all bands (k 0.88) was biased by F062/F184/F213. Test: k only
(`--ice-prior-sigma 0`), fitted on F087-F158, F062/F184/F213 ALWAYS held out
(predicted from k + public r0), + the usual hold-outs. Jobs 17733-17747 →
`ice_fits/ep34_konly/{base,ep_*,f_*,fc_*}` (holdout_summary.py now also
reads `base`). If the red bands then need only a constant per-band offset,
skip δr0; else one δr0 shared by the whole focal plane (new code). Then
cells (1024, ≥ 7 bands no Gaia = 45,033 stars, --ee-correct, maybe
--max-mag-err 0.04).
RESULTS (2026-10-20, all 15 done): k 1.001 (base), 0.98-1.03 in every
hold-out; floor 0.14-0.17 %. Held-out rms in F087-F158: k-only = public as
is to ~0.03 % (epoch 0.15 vs 0.16, filter 0.20 vs 0.17, forecast 0.25 vs
0.22): fitting k adds nothing. Red bands predicted at the public's own
errors (F062 0.73, F184 0.35, F213 1.12). Per-band scale on the public
change (data ≈ s·public, field): s F062 0.73, F087 1.02, F106 1.07, F129
0.97, F146 1.23, F158 0.92, F184 0.84, F213 0.60; F213 rms 1.10 → 0.33
(0.15 per SCA), F184 0.34 → 0.20. Forecast with s fitted to P3/P4/P5: F213
s 0.71/0.68/0.59, rms 0.53/0.55/0.42 vs public 1.34/1.53/1.69; F184 s
0.89/0.87/0.85, 0.27/0.29/0.23 vs 0.41-0.47. F087/F146 s unstable early
(F146 0.24 from P3): keep 1. F062 not a scale. RECIPE: public as is +
F184 × 0.84 + F213 × 0.60; F062 open. Computed ad hoc from
ep34_konly/base model.csv. Tables in docs/workflows/ice.md §5.
CODE: `--ice-prior-band-scale F184,F213[=S]` (`parse_band_scale`,
`fit_band_scales`, `Region.scale` / `scale_fitted`; fitted bands' rows
leave the k fit (`_fit_rows(skip_filters)`), alternate k ↔ scales ≤ 6×,
floor dof counts their rows; `model_unscaled` column, `band_scale` in json).
Test SCAs 3+18: k 1.065/1.025 = base; without --ice-sed stars k 0.93: flat
SED biases k ~12 % low.
CELL RUNS (2026-10-20): `trend_cell7_ee/` (job 17748: 45,033 stars ≥ 7
bands class star no Gaia, `seven_band_sources.csv`, --ee-correct, --cell
1024), then 17749-17762 → `ice_fits/cell7_ee/{sca_base, cell_base,
cell_ep_*, cell_fc_P3/4/5, sca_fc_P3/4/5}` (k only, F184/F213 scale fitted,
F062 held out, sample 8 for cells). Question: k ≈ 1 per cell?
RESULTS (2026-10-20, all 15 done; fit.json numbers, holdout_summary.py's
per-run table came out empty for the cell_* / sca_* names, needs a fix):
- cell_base: 288 cells, k median 0.979 (5-95 % 0.91-1.045, min 0.86, max
  1.14), k_err ~0.02, rate 9.14 nm/d (8.1-10.1); within-SCA k std 0.01-0.04
  except SCA 3 (0.07). SCA 16 lowest (k 0.90), 13 0.95, 4 0.96. floor 0.17 %,
  chi2r 0.87. Band scales F184 0.90, F213 0.74 (all-star k-only: 0.84/0.60;
  clean stars + EE pull them toward 1).
- sca_base: k 0.982 (0.90-1.03), rate 9.19, floor 0.16 %, same scales.
- Fit rms cell vs public as is: F213 0.31 vs 0.79, F158 0.19 vs 0.27, F184
  0.24 vs 0.29; F087/F106/F146 equal (~0.2). F062 held out: 0.90 vs 0.93
  (cells), 0.79 vs 0.83 (SCA): F062 still unexplained.
- Leave-one-epoch-out (cells): held-out rms = public to ~0.02 % in
  F087-F158 for P2-P4; F213 always much better (0.15-0.44 vs 0.16-1.33),
  F158 better late (EP4 P1 0.29 vs 0.42). k stable 0.970-0.983, scales
  F184 0.90-0.92, F213 0.73-0.74 in every hold-out.
- Forecasts: from P4 and P5 fine (k 0.96-1.00); FROM P3 BAD: k 1.12 (cell) /
  1.14 (SCA), F213 scale 0.57, held-out F087 1.07, F158 1.31, F129 0.76 %
  vs public 0.27/0.31/0.24. Through P3 (~day 3) the k/scale aren't pinned;
  the public d(t) alone forecasts better. Floor shrinks with fewer points
  (0.04 % at P3) and overweights the short fit.
- Answer: k ≈ 1 per cell at the 2-4 % level (median 0.98, a few % below the
  public growth), no cell off by > 0.14; the stars' cell map mostly
  reproduces the public map with a mild low-k patch on SCAs 13/16.
ISSUE #165 merged into master locally (fast-forward to 11dadad, not
pushed; `pip install -e .[seds]`). Submitted 2026-10-20:
- 17837 `roman-seds` catalog_ep3_ep4 for all 56,552 EP3+EP4 trend stars
  (star_colors; cell7_ee's 45k are a subset) → `analysis/seds/`, log
  `analysis/seds.log` (first line = Gaia reachability from the node).
- 17838-17841 `roman-ice-rcs` (digests_v4_10_17_26), trend_ep3_ep4_dumo and
  trend_cell7_ee, LED and `--column tgcorr` → `analysis/rcs/<trend>[_tgcorr]/`.
- afterok 17837: 17842 sca_base, 17843 cell_base (= cell7_ee commands with
  `--ice-sed measured --ice-seds analysis/seds/01043_seds.npz`), 17844
  groups_sys (ep34_prior/groups_sys + measured: F062 colour term) →
  `ice_fits/measured_sed/`.
RCS RESULTS (17838-17841, 21 s each; tgcorr = LED to 1e-4, no difference):
digests end MJD 61329.59 (10-16), so EP4 P1 has no LED within 12 h: n = 90
= 18 SCAs × 5 epochs (P2-P6), no test past the v1 release. Star vs LED
per SCA × epoch (cell7_ee trend): F087 slope 0.58 corr 0.99, F106 0.46 /
0.87, F129 0.84 / 1.00, F158 0.48 / 0.91. Slope < 1 = band average over a
fringe vs a monochromatic LED (the public model does that conversion and
fits); the high corr says the per-SCA ordering of the change is the same in
stars and LEDs: the SCA-to-SCA rate differences are real ice. F062: LED1
(624 nm) −10 to −16 % vs the band +1 → −2 %: no direct comparison (corr
−0.24). F184: LED6 (1670 nm, blue edge of F184) flat at 0 to −1 % after
day 5 while the stars keep falling to −2/−3 %: the LED doesn't see F184's
red part, consistent with the public model being unconstrained there.
BUG (fixed, uncommitted, roman_trend.py): `--drop-exposures` was not
repeatable (the 2nd flag replaced the 1st) and `FILTER:N:EPOCH` needed the
exact epoch. trend_cell7_ee was run with `--drop-exposures F062:1:EP3
--drop-exposures 'EP4 O1'` → nothing dropped, F062 exposure 1 kept in
every EP3 pass (F062 err 0.55 %, 8.7 % at EP3 P6). Now append + 'EP3' =
every EP3 pass. Only F062 affected (held out in every cell7_ee fit; its
F062 held-out 0.90 % is wrong). Re-run 17849 → `trend_cell7_ee_v2/`, then
17850/17851 stars-SED sca/cell base → `ice_fits/cell7_ee_v2/`, 17852 rcs,
17853/17854 measured-SED sca/cell (also afterok seds, now 17848 on mem-lg;
17837/17842/17843 cancelled; 17844 groups re-pointed to 17848).
RCS plot redrawn: `analysis/rcs/plot_rcs_diff.py RCS_CSV` →
`*_rcs_diff.{png,csv}` (field median on twin axes + SCA − median scatter).
EP3+EP4 trend, SCA-to-SCA differences stars vs LED: F087 slope 0.61 corr
0.96, F106 0.82/0.97, F129 0.69/0.95, F158 0.64/0.81, F184 0.35/0.47, F062
−0.11/−0.52. Star SCA spread 0.3-0.9 %, LED 0.4-1.5 %.
V2 RESULTS (2026-10-20, 17848-17854 done; 17844 groups_sys still running):
- trend_cell7_ee_v2: drop fix works ("dropped 6 exposure(s)" = F062 exp 1
  of EP3 P1-P6). F062 held-out rms 0.90 → 0.80 % (cells, public 0.82),
  0.79 → 0.71 (SCA, public 0.73): still no better than public as is.
  Every other number unchanged (k 0.979 cells / 0.982 SCA, rate 9.14 /
  9.19, scales F184 0.90 F213 0.735, floor 0.17 / 0.16 %).
- RCS on v2: only F062 changes (slope −0.06 → −0.03, corr −0.24 → −0.19).
- roman-seds (17848, 14 min): 56,411 of 56,552 stars got an SED, but only
  13,031 have a Gaia id; optical piece = Roman 43,884, PS1 12,181, XP 344;
  near-IR = Roman 56,054, 2MASS 313. So "measured" ≈ the Roman pivot SED
  for ~80 % of stars. catalog − synthetic (indep stars): F062 +0.64 (MAD
  0.11, N 12,470), F087 +0.34, F106 +0.40, F129 +0.37, F146 +1.57, F158
  +0.42, F184 +0.02, F213 +0.10 mag (N ~260-300 in the near-IR). Offsets of
  0.3-0.6 mag are too large for zeropoints alone: check the synthetic
  normalisation (F_nu units / AB zero) before reading them as catalog
  errors; F146 is still ~1.2 mag worse than its neighbours (cf. CATALOG ISSUE).
- measured-SED fits (`ice_fits/measured_sed/`, v2 trend): sca k 0.977
  (0.89-1.02), rate 9.15, floor 0.158 %, chi2r 0.84; cells k 0.975
  (5-95 % 0.907-1.037), rate 9.08, floor 0.168 %; scales F184 0.905, F213
  0.74; F062 held out 0.71 (SCA) / 0.82 % (cells) vs public 0.73 / 0.83.
  Versus stars SED: k −0.005, floor −0.005 %, F062 unchanged. Expected,
  given how few stars have a non-Roman optical piece.
- 17844 groups_sys measured (13 min): k 0.958, rate 8.98, floor 0.100 %
  (stars SED 0.104), refit rms F062 0.32 / F213 0.15 %. F062 colour term
  g3 − g1 (median over SCAs, data / refit / public): P4 1.39 / 0.77 / 0.77
  (stars SED 0.65 / 0.58), P5 1.38 / 0.62 / 1.01 (0.51 / 0.78), P6 0.27 /
  −0.28. Measured SEDs close ~15 % of the gap; still ~½ of the data at P4,
  and P6 has the wrong sign. F087 matches (P5 −0.84 / −0.86). Conclusion
  stands: the F062 colour term is mostly not ice (or not the SED weighting).
- Focal-plane residual maps: `ice_fits/plot_resid_mpa.py FIT_DIR [EPOCH]` →
  `FIT_DIR/resid_mpa/` (RdBu_r, one range per filter; roman_phot
  make_bkg_mosaic_png got `cmap=`/`vlim=`, uncommitted). Residuals are per
  SCA blocks (F062 WFI18 −3 %, F087 WFI06 +1 %, F184 WFI14 +0.8 %).
- F062 IN THE FIT (user: LED1 at 624 nm constrains it; held out so far only
  because k-only over all bands gave k 0.88). Jobs 17858-17863 →
  `ice_fits/f062_in/{sca,cell}_{konly,scale,dr0blue}` (v2 trend, measured
  SEDs, no holdout): konly = k only; scale = + F062 band scale; dr0blue =
  `--ice-prior-sigma 0,0.1` (δr0 only outside 0.6-1.7 µm: blue + red knots,
  red band scales kept, may trade with them). Read: does k move from 0.98,
  does F062 rms / colour term improve?
  F062-IN RESULTS (2026-10-20; konly + scale done, dr0blue crashed):

  | run | k median | rate nm/d | floor | chi2r | F062 rms fit / public | scales F062 / F184 / F213 |
  |---|---|---|---|---|---|---|
  | sca_konly | 0.947 | 8.72 | 0.27 % | 1.13 | 0.61 / 0.73 | — / 0.92 / 0.76 |
  | cell_konly | 0.946 | 8.80 | 0.27 % | 1.08 | 0.71 / 0.83 | — / 0.92 / 0.76 |
  | sca_scale | 0.977 | 9.15 | 0.24 % | 0.38 | 0.57 / 0.73 | 0.735 / 0.91 / 0.74 |
  | cell_scale | 0.975 | 9.10 | 0.23 % | 0.53 | 0.67 / 0.83 | 0.705 / 0.90 / 0.74 |

  - With F062 in the k fit, k falls 0.98 → 0.95 (F062 pulls it, as the
    old all-band k 0.88 did); F087 gets worse than public (0.25 vs 0.15 SCA).
    One F062 band scale (~0.72, = the k-only all-star 0.73) restores k
    0.977 and the F184/F213 scales: F062 behaves like a band scale
    on the public change, but its rms stays 0.57-0.67 % (the per-SCA /
    colour part is not a scale).
  - scale runs: chi2r 0.38 / 0.53 at the auto floor. The floor is set on
    dof_data, but rows of scale-fitted bands are left out of the k fit and
    the totals: chi2r_total probably uses a different row count. To check
    before quoting floors for band-scale runs.
  - BUG (fixed, uncommitted, roman_ice_prior.fit_region): a zero σ for
    only some knots (`--ice-prior-sigma 0,0.1`) gave 0/0 = NaN in the prior
    term ("Residuals are not finite"). Now δr0 is fitted only at knots
    with σ > 0. 2-SCA test (3+18, sample 8, /tmp/dr0blue_test): k 0.991,
    F062 rms 0.07 %, floor 0.11 %, but the red δr0 trades with the band
    scales (F184 1.07, F213 1.18 vs 0.91/0.74): drop the band scale when
    the red knots are free. Resubmitted 17867 sca_dr0blue, 17868
    cell_dr0blue (mem-lg), same folders.
- ZEROPOINT BUG (2026-10-20, fixed, uncommitted, roman_phot.py
  `_phot_sca_core`): the MJy/sr zeropoint (`kw` with `zp_ab_mjysr`, 014d995,
  Oct 12) was built but `phot_kwargs` passed on (merges of the dumo and
  zoo-label branches, 065656c / dde66d3, put it back) → CRDS DN/s zp on
  MJy/sr data: every L2 roman-phot magnitude/µJy faint by
  −2.5 log10(PHOTMJSR): F062 +0.69, F087 +0.39, F106 +0.43, F129 +0.42,
  F146 +1.66, F158 +0.45, F184 −0.01, F213 −0.06 mag. Found from 2MASS
  (1,100-1,200 AAA bright stars: +0.36/+0.30/+1.54/+0.29/0.00/−0.15 in
  F106/F129/F146/F158/F184/F213) and roman-seds' catalog − synthetic (same
  pattern); raw aperture flux = 0.658 × own aperture sum on the L2 image
  (F158 SCA 3, PHOTMJSR 0.659); own 10-30 px apertures agree with 2MASS H.
  Explains the "F146 catalog issue". Ice trends unaffected (ratios; PHOTMJSR
  constant in time); backgrounds unaffected (fitted on the DN/s copy).
  Fixed run on SCA 3: zp_ab 25.803 → 25.350. That test overwrote
  exposures/0104303004001004001_0001_f158 with SCA 3 only (roman-phot ignored
  ROMAN_PHOT_OUTPUT_ROOT=/tmp/...). Rerun of all 1043 roman-phot submitted
  (`slurm/submit.sh --program 1043 --reprocess`, PARTITION=cpun-2xlg, same
  options as before: --crowdphot auto --gaia --epsf-lib-add), then
  roman-catalog catalog_ep3_ep4 (afterok report). Trends/ice fits will need
  re-running only if absolute mags matter (seds Roman pieces, star_colors).
- Next: fix holdout_summary.py
  for the cell_*/sca_* names; check the roman-seds synthetic offsets.

Clean-star results (17709-17714, `ice_fits/clean7/`; all three spectrum
plots per folder): floor 0.085 (all stars) → 0.076 (clean) → 0.057 %
(clean + EE); rate 9.2-9.3 throughout; gray-step spread over SCAs 0.23 →
0.20 → 0.13 % (SCA 3 +0.36 → +0.09, 9 +0.41 → +0.12, 6 +0.58 → +0.37, 16
unchanged −0.19). Public as is with EE: F146 0.21 → 0.14, F184 0.32 → 0.23,
F213 1.09 → 0.76 %, but F129/F158 0.13 → 0.16 / 0.16 → 0.20 %. Clean stars
are worse in F062 (refit 0.49 %, 0.37 with EE, vs 0.10 all stars): mostly
blue → the colour-dependent F062 effect. EE factor max 1.105 = exposure 1 of
EP3 P6 F062 (dropped anyway). Documented in docs/workflows/ice.md section 5
and docs/reference/program-tools.md (roman-trend --sources/--ee-correct,
roman-ice substrate/SED/prior options).

## Plan: real SEDs for the 1043 stars (not started, 2026-10-19)

Why: the band weight today is a median SED per colour group built from our
own 7 Roman magnitudes (log-linear between pivots). F062/F087 are the bands
where the SED matters and where the ice term disagrees most. The interpolation
is crude inside a band, and F146 (no pivot) got worse with it. A real
spectrum per star gives each star its own weight, so the model can be compared
star by star (or binned by Teff) instead of over 3 broad groups.

Sources, cheapest first (all public, cross-matched through the Gaia DR3
source_id roman-catalog already stores):
1. **Gaia DR3 XP sampled spectra** (BP/RP, 336-1020 nm, `gaiaxpy.calibrate`
   or the `xp_sampled_mean_spectrum` table / Datalink, on 2 nm sampling in
   W m⁻² nm⁻¹). These cover F062 and F087 directly and most of F106. They are
   only published for G ≲ 17.65, so they won't reach the faint end. Check the
   count first: how many trend stars have `has_xp_sampled`.
2. **Gaia DR3 astrophysical parameters** (`gaiadr3.astrophysical_parameters`:
   GSP-Phot teff/logg/mh/ag, distance) for every star with XP, used to choose
   a model atmosphere.
3. **2MASS J/H/Ks** (`gaiadr3.tmass_psc_xsc_best_neighbour`) for G ≲ 16, as a
   check on the red end (F129-F213). Also UKIDSS/VISTA if the field is
   covered, which needs checking.
4. **Model atmospheres**: BOSZ or PHOENIX (via stsynphot / `$PYSYN_CDBS`, or
   the STScI grids) at the GSP-Phot parameters × Fitzpatrick extinction at
   A0. Scale each to the star's Roman magnitudes (fit the scale only, with
   per-filter residuals as a check, F146 included: this also tests the F146
   zeropoint). This gives a 0.48-2.35 µm spectrum per star, the range the
   public model needs.

Steps:
- a. List the trend stars (the point sources in
  `01043_aper_dumo_detections.csv` used by roman-trend) with
  `gaia_source_id`; count XP / GSP-Phot / 2MASS coverage per magnitude bin.
- b. Pull XP spectra and APs (astroquery.gaia, batches ≤ 5000 ids, cached
  next to the catalog in `analysis/seds/`).
- c. Per star: model spectrum from the APs, scaled to the Roman mags; where
  there's XP, check it against the model below 1 µm. Flag bad fits (χ²,
  binaries, M dwarfs where GSP-Phot is unreliable).
- d. Synthetic Roman colours from the spectra vs the catalog colours (per
  filter offset = zeropoint check, F146 especially).
- e. Ice comparison with per-star weights: either a per-star weighted model
  averaged over the same stars roman-trend averages (needs per-star
  changes: re-run roman-trend's per-star step, or bin stars by Teff into
  ~6 groups with `--color-edges` on Teff), or `--ice-sed` from these
  spectra in roman_ice (new option `--ice-sed file:SEDS.h5`).
- f. Re-run compare_public_model / public_model_scale and the colour-term
  plot: does F062's 2× colour-term deficit and F146 close?

Costs and limits: XP ~ 30 kB per star, so ~0.5 GB for ~15k stars. Network
access to the Gaia archive is needed (check from the compute nodes).
GSP-Phot Teff has known biases for reddened stars. The faint stars (G > 17.6)
have no XP and stay on the Roman-colour SED.

3. [ ] Compare per filter × epoch field residuals with PSF/zeropoint changes in
   `01043_aper_dumo_repeat_exposures.csv` (per exposure, not per SCA:
   zp_offset_mmag, epsf_ee80, psf_flux_scale) — aperture-correction drift vs ice.
   [~] Field level done (2026-10-20, `trend_ep3_ep4_dumo/..._repeat_exposures.csv`
   vs `ep34_prior/stars_sys` field residuals, median over SCAs):
   - PSF STEP between P4 (MJD 61316.4, 10-02) and P5 (61321.2, 10-07) in EVERY
     filter, flat after: fwhm_psf −0.11 (F184) to −0.21 px (F158) vs P1,
     epsf_ee50 −0.04 to −0.11 px, ee80 −0.02 to −0.06 px. P1-P4 change ≤ 0.05 px.
     Same window as the per-SCA gray step → focus/PSF change, not ice.
   - zp_offset (within-visit) and psf_flux_scale flat (≤ 0.005); bkg drifts
     slowly (F087 +0.013 MJy/sr), no step.
   - Field residual vs ΔPSF: no overall correlation (r ≈ −0.1 to −0.2), the
     field gray step is ~0 (median over SCAs −0.006 %). EXCEPT F146: residual
     0.01 → 0.12-0.14 % at P5+, r = −0.98 with Δee50/Δfwhm: the F146 excess
     is the PSF step, not the SED/zeropoint.
   - Gray step (stars_gray_sys, mean P5-EP4P1 − mean P2-P4) per SCA: +0.48 (6),
     +0.29 (9), +0.28 (3), +0.14 (12); −0.38 (13), −0.35 (16), −0.30 (10),
     −0.21 (14), −0.15 (4, 11): sums to ~0 over the field, so a focal-plane
     PATTERN of the PSF change (aperture correction changes differently per
     SCA), as expected from a focus/tilt change.
   - Per SCA (2026-10-20; roman-phot `exposures/{exp}/{exp}_summary.csv` of
     every kept exposure, median per filter × SCA × epoch →
     `analysis/ice_fits/psf_per_sca_epoch.csv`): PSF step (P5-EP4P1 − P2-P4,
     median over filters) vs the gray step: corr −0.81 (fwhm_psf), −0.87
     (epsf_ee50), −0.90 (epsf_ee80); slope −6.7 %/px EE50, −11 %/px EE80.
     SCAs 3, 6, 9 sharpen most (fwhm −0.18, ee50 −0.11 px) and get brighter
     (+0.28-0.48 %); 13, 16, 7 hardly change (−0.02 to −0.06 px) and read
     −0.35 to −0.38 % against the field. CONFIRMED: the gray step is the PSF
     (focus) change through a fixed aperture correction, not ice.
     Per filter × SCA the residual step of stars_sys (no gray) also tracks
     Δfwhm in F106/F158/F184/F213 (r −0.7 to −0.8), weakly in F062/F087/F129/F146.
   - WHY (code, 2026-10-20): roman-phot's aperture radius is fixed, 2.5 ×
     `--fwhm` (default 1.5 → 3.75 px; the measured FWHM is reset after
     classification, `roman_pointext_demo.py` finally block), annulus
     10-15 × 1.5 px. ap_corr = 1/EE(r_ap) from a STATIC STPSF model per
     filter/SCA (`roman_photometry.make_aperture_correction`, 3x3 grid,
     disk-cached). So the correction never follows the real PSF: a sharper
     PSF puts more light inside 3.75 px and reads brighter.
     The ePSF flux won't avoid it: `psf_flux_scale` ties the ePSF flux to
     the aperture `flux_corrected` per SCA and exposure (roman_phot.py ~952).
   - DONE (2026-10-20, roman_trend.py): `--ee-correct [--ee-radius 3.75]`
     = flux × median EE / own-ePSF EE(r_ap) per exposure × SCA
     (`ee_corrections`, `{prefix}_ee_corr.csv`; no ePSF file → detections
     dropped), and `--sources FILE` (roman_source_id list). F158 check: EE(3.75)
     SCA 6 0.8648 → 0.8681 at P5+ (+0.38 %), SCA 13 −0.1 %, within-visit std
     0.1 %: explains ~0.5 of the 0.86 % gray-step difference between them.
     CLEAN STARS: ≥ 7 bands + Gaia + class star = 8755
     (`analysis/trend_clean7/clean7_sources.csv`). Jobs: trend 17709 plain
     (`trend_clean7/plain`), 17712 `--ee-correct` (`trend_clean7/ee`); prior
     fits (stars SED, sys auto, ± gray) 17710/17711 and 17713/17714 →
     `ice_fits/clean7/{plain,ee}_{sys,gray_sys}`.
   - Other ways to correct the trend before the ice fit: per SCA × epoch
     aperture-correction change (from the ePSF EE at the aperture radius, or
     a regression on Δee80), or use the ePSF flux (`--flux psf_dumo`), which
     follows the PSF, and refit (expect the gray term to drop out).
4. [ ] `--ice-joint cells` (user request): stage 1 on the 288 cell points
   (shared r0 + one rate per cell) instead of the 18 SCA averages; use
   least_squares `jac_sparsity` (each rate touches only its cell's rows) to
   keep it fast. Later: smooth focal-plane rate map (low-order polynomial).
5. [ ] Docs: docs/workflows/ice.md + reference page for the new options (ask
   the user before opening them — CLAUDE.md "ask first" rule).
6. [ ] Ideas not started: quadratic growth (acceleration), RCS LED photodiode
   trends as a monochromatic constraint (roman_telem_ice), `--flux aper` vs
   `aper_dumo` comparison.

## Clean re-run on the fixed photometry (2026-10-20)

- roman-phot rerun of all 323 1043 exposures done (17876-17898, no failures;
  "missing" in timing_report = no timing files only). zp_ab SCA 3 F158 25.350.
- AB check (`analysis/ab_check/`, all-star SEDs in `analysis/seds_allstars/`,
  `--xp none`): the per-filter offsets are gone (F146 +1.31 → −0.14), but all
  bands are 0.15-0.19 mag bright vs Gaia/2MASS and vs synthetic (grey; aper =
  psf to 0.001). Next suspect: ap_corr to total flux. Kepler-style CMD in
  `ab_check/field_cmd_kepler_style.png`.
- New folder `analysis/clean/` (README there): trend → seds → ice_prior
  {sca,cell}_{konly,scale,dr0blue}, jobs 17952-17959,
  `clean/scripts/submit_clean.sh`; Hess diagrams `clean/hess_*.png`.
- CLEAN RESULTS (all done): trend unchanged (≤ 0.003 %), but k drops with the
  fixed-zp measured SEDs: sca_konly 0.947 → 0.919 (8.72 → 8.49 nm/d),
  scale 0.977 → 0.943, dr0blue 0.970 → 0.957; cells the same. Test
  (`clean/tests/`): clean trend + pre-fix SEDs = old k exactly, so it is the
  SED shape (Roman near-IR pieces). dr0blue fits F146/F158 better (0.07/0.10 %
  SCA). Table: `clean/ice_prior/compare_before_after.csv`, README.
