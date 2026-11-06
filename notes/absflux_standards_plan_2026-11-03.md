# Plan: Roman photometry vs. external standards (WDs / CALSPEC, Gaia, 2MASS) — 2026-11-03

## What exists
- `s3-nexus/analysis/stars_strict/` (= /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/analysis/stars_strict):
  `roman-stars --max-chi2r 3 --no-saturated --no-zp-fallback --no-crowded`, run 2026-10-23 (SLURM 33977).
  27.6 M stars, 83.5 M detections, 4254 exposures. It has Gaia (G/BP/RP, plx, RUWE, GSP-Phot teff/logg),
  2MASS (J/H/Ks + AB), PS1, W1 for each star. `stars_color_terms.csv` = median Roman − ref vs colour per filter
  (refs: gaia_g, ps1 for F062–F106, 2mass for F106–F213).
- **Program 1009 is not in it.** It was observed 2026-10-27 to 31 (2697 exposures under `s3-nexus/01009/exposures`, all 8 filters).
- 1009 pointings (one row per observation, from `*_metadata.csv` src centre):

| obs | RA, Dec (deg) | possible target (check) |
|---|---|---|
| 02 001–008 | 120.01, −10.89 | ? |
| 02 009–013 | 164.93, +71.55 | ? |
| 02 014–018 | 239.26, +55.81 | ? |
| 02 019–026 | 244.75, +55.62 | SNAP-2 (16:19:46 +55:34) |
| 02 027–034, 03 035–042 | 254.63, +34.39 / 254.66, +34.25 | **WD 1657+343** (CALSPEC DA WD, 16:58:51 +34:18) |
| 03 043–050 | 74.72, −56.69 | ? |

  It looks like an absolute-flux standards program. The targets should be checked against the CALSPEC table, not guessed.

## Update 2026-11-03 (user answers)
- The 1009 targets are a subset of: WD1657+343, WD1057+719, WDFS0458-56, SNAP-2, C26202, SF1615+001A, NGC2506-G31, WDFS1557+55.
  Matched to the pointings: 120.0 −10.9 = NGC2506-G31, 164.9 +71.6 = WD1057+719, 239.3 +55.8 = WDFS1557+55,
  244.75 +55.6 = SNAP-2, 254.6 +34.3 = WD1657+343, 74.7 −56.7 = WDFS0458-56. C26202 and SF1615+001A are not in the
  50 observations on disk (01009 obs 02 001 to 03 050). Search the other programs for them too.
- Unsaturated detections only (strict cuts stay). Standards that saturate in a filter are reported as such, not measured.
- No preference between Gaia XP synthetic photometry and colour terms: do both, XP as the main route where it covers the band.
- Two analyses: (a) the field Gaia stars, (b) just the standards. **Only exposures from 2026-10-01 on.**
- stars_strict is out of date: on disk vs in stars_strict, 1009 2697 vs 0, 1043 433 vs 162, 1054 867 vs 588, 1055 796 vs 615.
  Programs with ≥ 2026-10-01 exposures in stars_strict (exposures, summed Gaia-matched detections): 1054 (588, 2.1 M),
  1055 (615, 0.94 M), 1093 (156, 0.49 M), 1043 (162, 0.49 M), 1028 (100), 1053 (54, 0.11 M), 1024 (34, 0.17 M),
  1087, 1035, 1083, 1084, 1088, 1086, 1036, 1022, 1062 and a few small ones.
- Ice: the zeropoint drifts by up to a few % per filter over October (1043 trend). So: (i) each comparison is made per exposure
  (or per day) × SCA, never pooled over time first; (ii) the zp offset vs Gaia is fitted as a function of time per filter × SCA,
  and its ice-free value is the extrapolation to the decontamination / first-epoch time, or the 1043 / roman-ice-public
  correction is applied first (`icecorr`) and the residual drift checked to be flat; (iii) the standards are compared at their
  own epoch against the field Gaia zp of the same day.

## Plan
1. **Find the standards (no streaming).** Get the CALSPEC target list with coordinates and proper motions (STScI CALSPEC page),
   plus a WD list (Gentile Fusillo 2021 Gaia EDR3 WD catalog, VizieR J/MNRAS/508/3877, P_WD > 0.75).
   Propagate each one to the epoch of every exposure. Test it against the SCA footprints from the roman-phot point-source
   sky→pixel maps (as roman-catalog-force plans files), over **all** programs in the root, not only 1009.
   Output: a table of (star, exposure, SCA, x, y, expected mag, saturated?).
   Caveat: CALSPEC stars are V ≈ 11–13, so their cores probably saturate in most filters. Check `psf_masked_frac`/`nsat` for each one.
   The `--no-saturated` cut would drop them from stars_strict.
2. **Add 1009 to the star catalog.** Run `roman-catalog s3-nexus/01009`, or re-run roman-stars on SLURM with `--count`/array
   (the cache only reads new exposures). Also make a second, non-strict run that keeps saturated stars, so the bright standards survive.
3. **Photometry of each standard.**
   - Unsaturated: catalog ePSF mags, repeatability over all detections, per SCA.
   - Saturated: the ePSF wing fit (epsf-lib wings, issue #191) or a large aperture on data + dumo. Compare the two.
   - Prediction: CALSPEC SED (or a TLUSTY/Koester DA model for the WDs) × per-SCA stpsf throughput (same machinery as roman_ice/roman_seds),
     AB synthetic mags. Residual = measured − synthetic, per filter × SCA. This gives an absolute zeropoint check
     that doesn't depend on colour terms.
4. **Statistical comparison to Gaia / 2MASS with colour terms**, on stars_strict + 1009.
   - Better than one median offset: synthetic Roman mags from Gaia XP spectra (roman_seds already fetches XP and computes `syn_{f}`)
     for F062/F087 (and F106 where XP covers it), and SED fits for F106–F213 (XP + 2MASS).
   - Otherwise fit Roman − ref = a + b·c + c2·c² against G−RP / J−Ks, per filter and SCA. Use low extinction (|b| > 20 or E(B−V) cut),
     RUWE < 1.4, not variable, 2MASS ph_qual A, 0.1–0.5 mag away from saturation in both surveys.
     Report the offset at a fixed colour (as roman-catalog-plots does at G−RP 0.8) and the scatter.
   - Split by program, epoch (before/after ice, 1043 trend) and SCA. The ice and flat errors reach ~1 %, so state the epoch with every zp.
   - Cross-check: WD zeropoints vs Gaia/2MASS colour-term zeropoints. Two independent routes that should agree to a few %.
5. **Deliverables:** `analysis/absflux/` with standards table, per-filter × SCA zp offsets (WD/CALSPEC, Gaia-XP, 2MASS),
   colour-term fits, plots; a docs page. If it turns out reusable, a small `roman-standards` tool.

## Open questions for the user
- Do you have the 1009 APT target list? It would replace step 1's guessing.
- Should saturated standards be measured (more work: wings / dumo), or only stars unsaturated in Roman?
- Which reference to prefer: Gaia XP synthetic photometry or plain colour terms?

## Log
- 2026-11-03: job 40778 (cpun-2xlg, 16 CPU, 100G, 10 h): copy stars_strict/cache → analysis/stars_absflux/cache
  (cache is per exposure, `--after` filters after it, so it is reused), then
  `roman-stars ROOT --after 2026-10-01 --max-chi2r 3 --no-saturated --no-zp-fallback --no-crowded --out-dir analysis/stars_absflux --workers 16`.
- 2026-11-03: job 40780 = `notes/work_absflux/standards.py` (CALSPEC files now in `analysis/absflux/calspec/` (moved from ~/absflux/calspec 2026-11-04), model + STIS) →
  `analysis/absflux/standards_{detections,summary,synthetic}.csv`; `notes/work_absflux/sca_table.py` for the tables.
  Found 6 standards (C26202, SF1615+001A not observed since Oct 1). WD1657+343 also in 1093 (Oct 15). All 18 SCAs × 4 exposures each,
  SNR 200-400, unsaturated (ePSF; psf_masked_frac mostly < 0.3).

## Findings: standards (exposures ≥ 2026-10-01)
- Roman reads **bright** vs CALSPEC in every filter, the same for WDs and G stars, so it's a zeropoint, not a colour term.
  Median over standards and SCAs (mmag): F062 −67, F087 −82, F106 −103, F129 −154, F146 −121, F158 −141, F184 −156, F213 −125.
  Model vs STIS SED differ by ≤ 15 mmag (WD1057 F184/F213: STIS is NICMOS-limited).
- **Per-SCA pattern of ±0.18 mag, identical for all 6 standards** (pattern correlation 0.99). Relative to the median SCA:
  SCA 17 +0.18, 18 +0.17, 6 +0.05, 8 +0.04; SCA 1 −0.12, 15 −0.09, 3 −0.06, 7 −0.05. Same sign in every filter, size varies with filter.
  zp_ab varies only through the pixel area (25.28-25.35), so this is the L2 PHOTMJSR / flat per SCA (CRDS photom), not roman-phot.
- Within one SCA, 4 back-to-back exposures scatter by 13.7 mmag (median), against a quoted error of 4.0 mmag. Some is position on the SCA (flat), some is not explained.
- Ice should make stars fainter with time, but WD1657 reads 6-30 mmag *brighter* on Oct 31 than on Oct 29 (different pointing,
  SCA mix differs). Not explained yet. Its Oct 15 (1093) F087/F146 values are wrong matches (to check);
- data + dumo (job 40783, `mag_psf_dumo`): 0-4 mmag brighter than data alone (median −1.6, F062 −3.7, F184/F213 −0.5); SCA pattern unchanged.
  Exposure-to-exposure scatter within an SCA drops from 13.5 to 8.7 mmag (median 5 JUMP_DET px per star).
  Plots `standards_ratio_sca_dumo_{grid,filters}.png` (`plot_ratio_all.py SRC OUT dmag_model_dumo`).

## Log (added 2026-11-04: catch-up, the earlier entries were incomplete)
- Job 40778 (`roman-stars --after 2026-10-01`, strict cuts, 16 workers, 100 G): read 7834 exposures (43 from cache), matched
  154.5 M detections → 34.8 M stars (194 s), Gaia 1.94 M matched within 0.3″ (837 s), archive queries done (gaia 1.98 M,
  2MASS 289 k, PS1 1.20 M, WISE 71 k). **Then OOM-killed** (`oom_kill event`, the archive/merge stage). No `stars_catalog.csv`
  was written; `analysis/stars_absflux/` holds only the cache and the log. Rerun needs more memory (≥ 200 G on a bigger node) or
  `--no-plots`/fewer workers; not yet resubmitted.
- Jobs 40782, 40784, 40785, 40787, 40788: plotting only (`plot_ratio_all.py`, `plot_seds.py`), outputs in `analysis/absflux/`:
  `standards_ratio_sca_{grid,filters}.png`, `standards_ratio_sca_dumo_{grid,filters}.png`, `standards_seds{,_dumo}.png`.
- `plot_seds.py` fixes (2026-11-04): top/bottom panels separated per star; bottom-row legends moved to lower right (single
  column) for the G stars; model smoothed to R≈300; `np.trapz` → `np.trapezoid`.
- EE/COG question (not decided): the offset is a zeropoint offset from `ap_corr` (1/EE(3.75 px) from STPSF) plus the per-SCA
  pattern. Proposed check: `roman-cog` on 1009 vs STPSF EE, plus a large-aperture standard measurement. Not submitted.
- Gaia/field comparison: blocked on a successful catalog rebuild.
- 2026-11-04: resubmitted the catalog rebuild with more memory (partition mem-big-st, 32 CPU, 500 G, 12 h), same command as
  job 40778, reusing `analysis/stars_absflux/cache`. Log: `analysis/stars_absflux/slurm-rerun-*.out`.

## Own zeropoints from the published effective areas (2026-11-04)
- Inputs: roman-technical-information `WideFieldInstrument/Imaging/EffectiveAreas/Roman_effarea_v8_SCA*_20240301.ecsv`
  (m², per SCA) and, for the flight-QE variant, `FPSPerformance/WFI_Quantum_efficiency.ecsv` (pre-flight DCL QE, SCU n = WFIn)
  + the ice-work flight QE `/mnt/roman-science-internal/eswitzer/QE_reference/QE2a_flight_qe_sca256_v3.h5` (`qe_median`):
  A_flight = A_v8 × QE_flight / QE_preflight. Local copies in `analysis/absflux/effarea_v8/` (moved from ~/absflux 2026-11-04).
- Script `notes/work_absflux/effarea_zp.py` (jobs 40845/40846; 40837/40841 failed: astropy can't parse the ecsv YAML, blank `sca` rows,
  then a missing Ω term). Per SCA × filter: R0 = 3631 Jy/h ∫A dλ/λ (e⁻/s at AB 0), zp_e = 2.5 log R0;
  dzp = mag_own − mag_roman-phot = zp_e − zp_ab + 2.5 log(photmjsr/gain), CRDS photom (operational, 0080-0083) and the median CRDS gain;
  `gain_implied` = gain that would make dzp = 0. Standards' synthetic mags redone with the same effective-area band.
  Outputs in `analysis/absflux/`: `effarea_zp_{v8,v8qe}.csv`, `effarea_standards_sca_{v8,v8qe}.csv`, `effarea_standards_detections_{v8,v8qe}.csv`.

### Findings
- **v8: dzp = −0.103 mag for every SCA and filter (rms 0.000).** So the CRDS photom is v8 effective area × the CRDS gain × one
  constant: gain_implied / gain = 0.909 everywhere. Our own v8 zeropoint therefore does not remove the per-SCA pattern, and
  makes the standards read 0.10 mag *more* bright (median residual −0.18 to −0.25 mag instead of −0.08 to −0.15).
  Where the 10 % comes from (photom gain/area convention, a 1.1 factor?) is not known; ask whoever made photom 0080+.
- Flight QE: dzp −0.13 (F062) to −0.075 (F184), per-SCA spread 1-2 % (rms 0.009-0.021 mag). It lowers the standards' per-SCA
  rms only a little (F158 0.071 → 0.068, F106 0.074 → 0.069). The QE is not what causes the ±0.18 mag pattern.
- **The per-SCA pattern follows the CRDS gain.** Regressing the standards' per-SCA residual (old, CRDS zp) on −2.5 log10(gain_median):
  corr +0.71 (F062) to +0.90 (F213), slope 0.80-1.10 (≈ 1), rms 0.071-0.085 → 0.035-0.058 mag after the gain term.
  SCA 1 (gain 2.10) reads brightest, SCAs 17/18 (1.63/1.65) faintest. A slope of 1 is what you'd get if the gain entered the flux
  scale twice, or if the gain reference's SCA-to-SCA level is wrong (e.g. it doesn't match the gain the flats/L1 → L2 actually used). To check:
  the gain in the L2 `meta.ref_file.gain` vs CRDS 0038/0044; the gain in the photom derivation; how romancal applies gain (DN/s L2).
- Next: measure the gain ourselves from flats. Formalism: [gain_from_flats_formalism_2026-11-04.md](gain_from_flats_formalism_2026-11-04.md)
  (resultant-averaged photon transfer, A − B differencing, IPC/BFE via the covariance sum, linearised-DN gain, Δzp = 2.5 log g_CRDS/g_true).
  Program: 1027 pass 18. Result: measured gain = 0.908 × CRDS (IPC), = the photom 0.909; the per-SCA pattern tracks the gain itself (see that note).
- 2026-11-04: job 40835 (500 G) got through the matching (161.4 M good detections → 39.2 M stars, 147 s), then crashed in the
  Gaia stage: `Table.read` of a cached cone (`cache/gaia_cones/*.ecsv`) raised InconsistentTableError ("# %ECSV not found").
  Checked afterwards: all 2486 cached cones read back fine (SLURM job 40885, `notes/work_absflux/check_cones.py`), so the bad read
  was probably a cone being written by another thread at the same moment (cell shared by two tasks). Resubmitted the same command
  as job stars-absflux3 (the cones are reused). The MAST Gaia cone failed here and the run fell back to the ESA archive.

## Per-SCA pattern = CRDS flat level (2026-11-04)
The ±0.18 mag per-SCA pattern of the standards is the CRDS flats' per-SCA median level (flats not normalised to 1 per SCA, photom
doesn't account for it): corr 0.88–0.95 in every filter, rms 71–85 → 22–42 mmag after dmag − 2.5 log10(flat median). F146 flats = F158's,
F213 = F184's. Not a gain problem (the gain refs are right SCA to SCA to ~3 %). Plots: `analysis/absflux/flatcorr/`. Details, tables
and caveats: `gain_from_flats_formalism_2026-11-04.md` (last sections).
- Grey level (2026-11-04): v8 effective areas = the EOL CBE throughput (to 1–4 %); with the BOL CBE the standards go from 1.07–1.16 to
  0.95–1.08 (mean 1.027). Ice (v3 public model) doesn't remove the rest. Details: `gain_from_flats_formalism_2026-11-04.md`, last section.
- 2026-11-04: Gaia field offsets from the new catalog (job 41106, `notes/work_absflux/gaia_offsets.py`, output
  `analysis/absflux/gaia/`). Cuts: Gaia G/BP/RP present, RUWE < 1.4, |b| > 20, not variable, f_mag_err < 0.02.
  Cubic colour term in BP−RP, 3σ clip. Results (mmag, median Roman − Gaia-G-residual): F062 −19, F087 −11, F106 −7,
  F129 +16, F146 −148 (few stars, unreliable), F158 −14, F184 +14, F213 +13. Scatter after clip 98–650 mmag, far above the
  4–6 mmag error. Interpretation (not yet checked): the catalog star mean combines exposures from every SCA, and the
  standards show a ±0.18 mag SCA-to-SCA pattern, so the scatter is mostly that pattern (plus mismatches). Next: fit per SCA
  and per exposure using the detection caches (sca per detection) matched to Gaia positions, not the star means.

## WD-to-WD consistency on the same SCA (2026-11-04)

Scripts: `notes/work_absflux/plot_wd_ratio.py SRC OUT [col] [A] [B]` (ratio of two standards' Roman/CALSPEC per SCA),
`plot_wd_norm.py SRC OUT [col] [F1,F2]` (WDs only, each SCA ÷ its median over WDs). Jobs 41134-41136, outputs in
`analysis/absflux/wd_ratio_343_55*`, `wd_ratio_343_0458*`, `wd_norm_F062_F213*` (.png/.csv; `_dumo` = dmag_model_dumo).
WDs with all 8 filters: WD1657+343 (18 SCAs) and WDFS0458-56 (5 SCAs). WDFS1557+55 = F062-F146, WD1057+719 = F106-F213.

Pairwise same-SCA differences (data + dumo): offsets between WDs ≤ 9 mmag in every filter and pair except WDFS0458-56
in F213 (−53 / −66 mmag vs 343 / 1057; 72 mmag errors: faint in F213, 5 SCAs) and 1057 vs 0458 in F158 (+11).
SCA-to-SCA scatter of the difference 6–17 mmag, chi2r 1–3 (errors ~ std/√4 per star underestimate, or a ~5 mmag
per-SCA term); F146 the worst (14–17 mmag, chi2r 4–8). Data alone: F087 343−1557 85 mmag rms (outlier SCA), fixed by dumo.
- Per-visit version (`BY_VISIT=1 plot_wd_norm.py ... F062,F213 WDFS0458-56`, job 41139, `wd_norm_F062_F213_no0458_byvisit*`):
  error = std/√n over one visit's 4 back-to-back dithers (~1 px apart), not pooled over days. Each SCA is its own visit
  (the star is put on each SCA in turn); WD1657+343 F062 = 10-29 (18 SCAs) + 10-31 (5), F213 = 10-28 (11) + 10-29 (7) + 10-31 (5).
  On SCAs with two 343 visits the SCA median is over 3 star-visits. Per-day medians agree to ≤ 0.3 % (343 F213 10-31 vs 10-28/29).
  Job 41140: markers = observing session per standard (new session after a > 12 h gap, label = session's first UTC day),
  so WD1657+343's 10-28 22:56 → 10-29 visits are one session (F213: 18 SCAs, median 0.9974; F062 also in it).
  Job 41141 (`REF=WD1657+343@2026-10-28`, `wd_norm_F062_F213_no0458_ref343*`): each SCA ÷ WD1657+343's 10-28-session
  value. dumo: F062 WDFS1557+55 −0.27 % (SCA 7 +3.7 %, SCA 13 −2.2 %), 343 10-31 −0.4 %; F213 WD1057+719 +0.65 %
  (16/18 SCAs > 1; SCA 7 +2.5 %, 9 +1.7 %), 343 10-31 SCAs 2, 7 at −1.1 / −0.8 %.

## Personal WD-only per-SCA correction table (2026-11-04)
`notes/work_absflux/make_wd_sca_table.py` (job 41159) → `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/analysis/absflux/wd_sca_correction_2026-11-04.ecsv`.
Not for distribution (the release table stays `calib/wfi_zp_correction_2026-11-04.ecsv`). DA WDs only, data+dumo PSF mags vs CALSPEC,
median per WD × filter × SCA, then median over WDs (WDFS0458-56 dropped in F213). Applies to the uncorrected L2:
flux × k, mag_AB + dmag; `k_rel`/`dmag_rel` = per-SCA part only. Median k per filter 0.87–0.94 (Roman reads 6–15 % bright vs WDs);
per-SCA robust rms 38–68 mmag (largest F184/F213).

## Release table from the standards (2026-11-06)
The WD-only calibration (previous section) is now the release table read by roman-mosaic (newest `calib/wfi_zp_correction_*.ecsv`):
`notes/work_absflux/make_std_zp_table.py STANDARDS_DETECTIONS MODEL_TABLE OUT` (job 41354) → `calib/wfi_zp_correction_2026-11-06.ecsv`.
k = 1 / median over WDs of (median Roman/CALSPEC per WD × filter × SCA), dmag_model_dumo, WDFS0458-56 out in F213; all 144 rows have ≥ 1 WD
(fallback `k_source = model` never used). Columns: k, dmag, k_err, n_wd, n_det, wds, k_model (old table), held-out check on NGC2506-G31 + SNAP-2.
- Median k per filter: F062 0.938, F087 0.919, F106 0.906, F129 0.869, F146 0.893, F158 0.879, F184 0.872, F213 0.898 (model: 0.88–0.97).
- Held-out non-WD standards, Roman/CALSPEC before → after: F062 1.102→1.027, F087 1.075→0.987, F106 1.121→1.010, F129 1.146→0.993,
  F146 1.126→1.006, F158 1.142→1.005, F184 1.163→1.005, F213 1.129→1.013.
- dmag − dmag_model, median per filter (mmag): F062 −65, F087 +1, F106 +16, F129 +76, F146 +31, F158 +56, F184 +34, F213 +81; per-SCA rms 22–45.
- 1084 F158 SCA 1/2 sky step (from the mosaic check's sky levels): 1.3 % with the model k → 0.4 % with the standards k.
- The 2026-11-04 model table stays in calib/ (older date, so no longer the default); pass it with `--zp-correction` to reproduce old mosaics.
