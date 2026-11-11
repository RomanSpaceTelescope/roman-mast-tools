# Plan: model-atmosphere SEDs with field-appropriate extinction for the 1043 ice stars (2026-11-06)

Goal: replace the per-star SEDs used by `roman-ice-public factors` (now: pivot lines, or
Pickles x CCM89 with a free A_V in 0-2) with stellar-atmosphere models fitted to each star's
Roman photometry. The extinction is not left free: it follows the dust along this line of sight.
Output = the same npz layout (`roman_source_id`, `lam_um`, `logfnu`), so factors / apply /
roman-trend / score run unchanged. Follows notes/ice_sed_extinction_2026-11-06.md.

## Why

- Field: RA 294.4, Dec +46.4, **l = 79.3, b = +12.0** (Kepler field, next to NGC 6811), 0.8 x 1.3 deg.
- Stars are faint (F158 median 20.8, 16-25) and mostly M (57 %) and K (33 %) types from the
  Pickles fit. For 82 % of them Roman is the only optical photometry (8 bands).
- The Pickles fits put A_V anywhere in 0-2 (median 0.40, 75th percentile 0.75), the same for
  stars with or without PS1. A total line-of-sight extinction of order A_V ~ 0.3-0.6 is expected
  at b = 12 (to be confirmed in step 1). So many fits trade temperature for A_V. That changes the
  SED shape inside F062/F087, where the ice correction is most sensitive to it.
- Pickles is a library of 131 spectra with one metallicity per type. A model grid gives
  continuous Teff / logg / [M/H] and lets the physics (isochrones, distance) constrain the fit.

## Steps

### 1. Extinction along this line of sight
- 3D dust map **Bayestar19** (Green et al. 2019; covers Dec > -30): E(g-r) vs distance on a
  ~0.1 deg grid over the field, via the `dustmaps` web API (no 3 GB download). Converted to
  A_V with the Bayestar coefficients (Green 2019, Table 1 / Schlafly & Finkbeiner 2011).
- Checks: the Bayestar value at large distance vs SFD / Planck total (should agree to ~10-20 %);
  NGC 6811 (1.1 kpc, literature E(B-V) ~ 0.07-0.08) as a point on the curve.
- Extinction curve: **Gordon et al. 2023** (`dust_extinction`, R_V = 3.1), which covers
  0.09-32 µm smoothly (CCM89 is fitted only to 3.3 µm and is old in the near-IR). A check with
  R_V = 2.8 and 3.4 gives the systematic.
- Output: `A_V(d)` per sky cell + its uncertainty (the map's samples).

### 2. Model library
- **BOSZ 2024** (Mészáros et al. 2024, MAST HLSP): ATLAS9 and MARCS, Teff 2800-16000 K,
  logg -0.5..5.5, [M/H] -2.5..+0.75, 0.1-32 µm. The NGC 6811 touchstone catalogue already uses
  it (`/mnt/roman-science/touchstone_fields_catalog_specs/`, tpal), which keeps the two
  comparable. Subset: Teff 2800-8000 K, logg 2-5.5, [M/H] -2..+0.5, [α/M] 0 (~600 spectra),
  resampled to R ~ 1000, cached in `$ROMAN_SED_LIB/bosz2024/` on the S3 mount.
- Cool-star check: PHOENIX-ACES (Husser et al. 2013) for Teff < 4000 K. Most of these stars
  are M dwarfs, where model molecular bands (TiO, VO in F062/F087) differ most between codes.
  Compare the synthetic F062-F087 colours of the two grids at the same parameters. If they
  differ by more than the ice signal, carry both and treat the difference as a systematic.
- Restrict the grid to physical combinations with **MIST isochrones** (Choi et al. 2016),
  ages 1-12 Gyr: each node gets a mass, radius and absolute magnitudes. This removes
  impossible stars (e.g. a 3000 K giant at 21 mag) and links each model to a distance.

### 3. Fit
Per star, a grid posterior over (isochrone point, [M/H], distance d):
- model mags = synthetic AB mags through the **per-SCA** Roman throughput (as factors uses)
  for the SCAs the star was detected on, with A_V = A_V,map(d) +- its scatter;
- the distance follows from the flux scale and the isochrone radius, so A_V is not free;
- photometry: Roman 8 bands (ice-corrected means as now + the 2026-11-06 zp correction), PS1,
  Gaia G/BP/RP, 2MASS where available; error floors 0.02 (Roman), 0.03 (external);
- priors: Galactic thin/thick-disc density + IMF (simple exponential disc model; Gaia
  parallax where it is significant: few stars this faint);
- result: the posterior-mean SED in log F_nu on the roman-seds grid (`lam_um`), plus the
  posterior spread of the SED inside each band, so the factor's SED uncertainty is known.
  Saved like fit_seds.py: `{prefix}_seds.npz`, `sed_fit.csv` (Teff, logg, [M/H], d, A_V,
  chi2, per-band residuals), `sed_fit_zp.csv`.
Implementation: `--library bosz|pickles` and `--av-prior map|free` in
`notebooks/ice_public/fit_seds.py` (same vectorised grid search; the grid is ~600 models x
~40 distances, precomputed synthetic mags per SCA x A_V step). Ice circularity as now: the
Roman means are corrected with a first-pass factor; repeat once with the new SEDs and check
the change.

### 4. Validation (before using it for factors)
1. **PS1 held out**: fit the 8,467 PS1 stars with Roman only, predict PS1 g/r/i/z/y and Gaia
   BP/RP, and compare (median and scatter per band and per Teff bin). This is the test that
   matters for the 82 % Roman-only stars.
2. **Gaia GSP-Phot** (Teff, A_G for ~9k stars) and the **touchstone NGC 6811** catalogue
   (Gaia Teff/logg/[M/H]/A_G, BOSZ spectra for 2,270 stars): parameters and synthetic Roman
   colours vs ours.
3. A_V vs distance against the Bayestar curve; Teff/logg/[M/H] distributions vs a Galactic
   model at this (l, b).
4. Sample SED plots (`plot_sed_samples.py`): BOSZ fit vs Pickles vs pivot with Roman points,
   rows Roman-only / PS1 / reddest / M dwarfs.
5. Effect on the ice result: factors -> apply -> roman-trend (auto/none, EE on/off, colour
   groups) -> scorecard vs pivot / Pickles / Pickles + zp, all stars and the PS1 subset; F062
   colour slope (%/mag of F062-F213) is the key number.

### 5. Adopt or not
Adopt as the default SEDs in submit_pipeline.sh (`SED_KIND=models`) if test 4.1 beats Pickles
(PS1 residuals) and the scorecard is no worse. Otherwise keep it as a systematic
(factor difference between SED sets per filter x epoch).

## Costs
- Downloads: BOSZ subset ~1-2 GB, MIST ~0.5 GB, Bayestar via web queries (a few hundred).
- Fit: 49k stars x ~25k grid points x a few bands: minutes to ~1 h on mem-lg (chunked like
  fit_seds). Factors / apply / trends / score as for every SED run (~3-4 h wall with the queue).
- New packages in the roman-mast-tools env: `dustmaps`, `dust_extinction` (pip).

## Open questions for the user
- OK to install `dustmaps` and `dust_extinction` into the roman-mast-tools env?
- BOSZ only, or carry PHOENIX for M dwarfs from the start?
- Should the Roman-only fits use PS1 / Gaia where available (best SEDs), or Roman only for
  every star (one homogeneous method; PS1 then only validates)?

## Log

- 2026-11-06 downloads (user OK): BOSZ 2024 r500, a+0.00 c+0.00, Teff <= 8000, log g >= 1, [M/H] -2.0..+0.5,
  MARCS mp v1 / ms v2, ATLAS9 v2: 3,125 spectra, 136 MB, `$ROMAN_SED_LIB/bosz2024/r500/`
  (= /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/sed_lib). MIST v1.2 basic isochrones (vvcrit 0.4), `mist/`.
  Bayestar19 file from Harvard Dataverse (doi:10.7910/DVN/2EJ9TX, 728 MB), `dustmaps/bayestar/`: the
  argonaut web API is unreachable from this cluster (port 80 and 443 time out). `pip install dustmaps
  dust_extinction` in the roman-mast-tools env.
- Code: `notebooks/ice_public/fit_seds_models.py` (docstring = method). Grid: 67,432 MIST points with a
  BOSZ spectrum x 45 DM x 3 A_V scales.
- Line of sight (Bayestar19, 0.1 deg cells): A_V = 3.04 x Bayestar unit; field median A_V 0.15 at 630 pc,
  0.33 at 1.6 kpc, 0.395 from ~4 kpc on (cell 16-84 %: ~ +-0.03). The Pickles fits' free A_V (up to 2,
  median 0.40, 75th pct 0.75) is mostly temperature-extinction trade.
- Test (300 random stars, job 41394, `analysis/ice_public/model_seds/test/`): median MAP chi2r 1.21
  (Pickles + zp 1.63); posterior means Teff 3540 K median (M/K dwarfs), log g 4.95, [Fe/H] -0.22,
  distance 3.1 kpc, A_V 0.37 +- 0.06; zp steps converge to <= 9 mmag. ~6 min per pass, dominated by
  building the prediction table per (cell, SCA) group.
- Runs: full fit 41396 -> `model_seds/full/`; held-out (PS1 stars, Roman only) 41397 ->
  `model_seds/ps1_roman_only/`; then `AFTER=41396 SEDS=model_seds/full/01043_seds.npz SEDTAG=bosz
  QE_SPECS="noS0:" NO_SCORE=1 submit_qe.sh`: factors 41398 -> merge 41399 -> apply 41400
  (`icecorr_v3boszqe_noS0_factor`) -> trends 41401-41404 (`trends/R1_v3boszqe_noS0_*`) + colour-group
  trends all / PS1 41405-41406 (`sed_checks/trends/`) -> scores 41407 (`sed_checks/score/`,
  `sed_compare.png`) and 41408 (`score/`).
- Held-out test done (41397, `model_seds/ps1_roman_only/sed_fit.csv`): 8,467 PS1 stars fitted with the 8
  Roman bands only, PS1 / Gaia / 2MASS predicted. 7,887 have chi2r < 3 (median 0.71). Teff median 4800 K
  (brighter than the whole sample), A_V 0.36 +- 0.06, distance 3.9 kpc. Obs - predicted, median / robust
  sigma (mmag): PS1 g +52 / 96, r +15 / 52, i +5 / 40, z -5 / 53, y -43 / 78; Gaia G +34 / 36, BP +9 / 160,
  RP +28 / 71. PS1 median errors 27 / 17 / 15 / 26 / 36, so i, z and r are predicted to within the PS1 +
  Roman noise (excess ~35-45 mmag), offsets <= 15 mmag. By F062 - F213 quintile, g goes +19 (bluest) ->
  +128 mmag (0.83-1.46): the models are too bright below 0.55 µm for K/M stars (outside F062's main part).
  The 2MASS stars (105, F158 median 17.7) are at the 2MASS limit: observed 0.4-0.7 mag brighter than
  predicted = Eddington bias of a flux-limited detection, not the models. (Same reason for the large
  2MASS zp steps in the full fit, which also apply to only ~40 stars.)
- Scorecard done (41407 PS1 subset, 41408 all; `sed_checks/score/scorecard_summary.csv`). Field bias rms (%)
  per filter, all stars, BOSZ / Pickles+zp / Pickles / pivot:
  F062 0.342 / 0.409 / 0.420 / 0.322; F087 0.122 / 0.122 / 0.123 / 0.134; F106 0.156 / 0.153 / 0.158 / 0.164;
  F129 0.044 / 0.043 / 0.044 / 0.045; F146 0.071 / 0.049 / 0.051 / 0.077; F158 0.067 / 0.085 / 0.084 / 0.102;
  F184 0.112 / 0.133 / 0.133 / 0.130; F213 0.578 / 0.588 / 0.587 / 0.583. SCA rms median: same to <= 0.02 %
  for all three model SED sets (F062 0.93-0.96, F213 0.66). BOSZ is no worse anywhere except F146
  (+0.02 %), better in F062 (vs Pickles) / F158 / F184; pivot still lowest in F062 bias. F062 and F213 fail
  the 0.2 / 0.5 % targets with every SED set: the remaining error there is not the SEDs.
- Test 4.1 baseline: `fit_seds.py --no-external` now writes the held-out (external) residuals against the
  Roman-only best fit (before: NaN). Pickles Roman-only run 41634 -> `model_seds/ps1_roman_only_pickles/`.
- Test 4.1 result (41634; same 8,467 PS1 stars, chi2r < 3: BOSZ 7,887, Pickles 7,727). Obs - predicted,
  median / robust sigma (mmag), BOSZ vs Pickles: PS1 g +52/96 vs -19/112, r +15/52 vs +17/58, i +5/40 vs -3/45,
  z -5/53 vs +1/58, y -43/78 vs -61/85; Gaia G +34/36 vs +12/38, BP +9/160 vs -36/172, RP +28/71 vs +25/72.
  BOSZ scatter lower in every band (5-16 mmag); offsets similar except g (BOSZ too bright below 0.55 µm for
  K/M) and Gaia G (+22 mmag worse), y better. Verdict per step 5: test 4.1 passes (scatter), scorecard no
  worse (F146 +0.02 % only) -> adopt BOSZ as default; keep Pickles+zp as the SED systematic.
  Not yet wired: `SED_KIND=models` in submit_pipeline.sh.
- `money/v3_aper_dumo_cog10` had no spectrum plots: it was made on 2026-11-02 by `plots --no-maps` only, and
  spectra come from a separate `roman-ice-public spectrum` call (which does not take `--model-last-utc`).
  Ran it (same flags as `money/v3_aper_dumo`, cog10 trends) -> money_spectrum{,_resid}_EP4_P{1,3,5}.png.
