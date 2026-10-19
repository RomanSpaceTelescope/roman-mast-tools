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
   in `/home/mrizzo/ice_runs/` (compute-node /tmp is node-local). Submitted
   2026-10-19 as jobs 16828-16831 (`squeue -u mrizzo`; logs `/home/mrizzo/ice_runs/<name>.log`):
   spline, spline_sys, spline_smooth (`--ice-smooth 5`), spline_smooth_sys.
   ```bash
   RI=/home/mrizzo/.conda/envs/roman-mast-tools/bin/roman-ice
   sbatch -J ice_spline -c 1 --mem=2G -t 04:00:00 -o /home/mrizzo/ice_runs/spline.log \
     --export=ALL,STPSF_PATH=/home/mrizzo/stpsf-data \
     --wrap "cd /home/mrizzo/roman-mast-tools && $RI $T --cell 1024 --ice-substrate spline --out-dir /home/mrizzo/ice_runs/spline"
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
   (QE + 15 %), 17339 spline_qe_sys (QE only, flat cap off), `/home/mrizzo/ice_runs/ep34/`.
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
   it. Submitted 2026-10-19 (outputs/logs `/home/mrizzo/ice_runs/ep34/`):
   16836 default (= --ice), 16837 free, 16838 free_sys, 16839 spline_cap15_sys.
   With cells (user asked): trend job 16840 = the user's command + `--cell 1024`
   → `s3-nexus/01043/analysis/trend_ep3_ep4_dumo_cell1024/` (mem-med 58G);
   ice fits 16841 default, 16842 free, 16843 free_sys, 16844 spline_cap15_sys
   (`--cell 1024`, `--dependency=afterok:16840`), outputs/logs `/home/mrizzo/ice_runs/ep34_cell/`.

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
