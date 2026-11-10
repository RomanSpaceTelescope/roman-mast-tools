# Replicating the CAR-201 stellar-photometry modulation fit (2026-11-10)

A colleague's method: [notebooks/ice_public/stellar_photometry_fit_methodology.md](../notebooks/ice_public/stellar_photometry_fit_methodology.md).
New script: [notebooks/ice_public/stellar_modfit.py](../notebooks/ice_public/stellar_modfit.py) (run with `python -I`, not a console script).
Outputs: `s3-nexus/01043/analysis/ice_public/stellar_modfit/{bundle,bundle_gray,refit}/`.

## 1. How their process differs from ours

| step | ours (`roman-ice-public` R1 v3, `roman_ice_prior`) | theirs (CAR-201) |
|---|---|---|
| photometry | our roman-phot aperture-dumo, roman-catalog detections | Zane's 20261106 EP3-v2 + EP4 catalogs, matched by Gaia id |
| tiles | v3 16 px superpixel at the star | 256 px tile (16 x 16 per SCA) |
| ice d(t) | v3 release (or k x public d(t) in `roman_ice_prior`) | 20261106 per-tile LED spline fits, **fixed** |
| clean optics | v3 r0(λ) (prior route: + complex spline δr0 per SCA/cell) | per-tile TMM r_clean × exp(Σ(a_j + iφ_j)B_j), a, φ per **detector** |
| basis | spline knots (`--ice-knots`) | 7 sin² bumps between LED wavelengths, **zero at the LEDs** (the RCS fixes r there) |
| what is fitted to | roman-trend's trend table: median change per SCA/cell × epoch | **every individual measurement**, one profiled constant mag per star/filter |
| roll | segments stitched at EP4 P1 → P2 (same ice) | one fitted offset Z per detector × filter after the roll |
| regularisation | Gaussian prior σ on δr0 | amplitude ("maxent") weight 1000, phase smoothness weight 100 |
| normalisation | S(d)/S(0), weight S0 or flight QE | P_mod(d) / P_clean,**unmod**(0), reference effective area |

The two biggest differences are the likelihood and the basis. Their likelihood uses star-level residuals, so stars seen only after the roll still count. Their basis is pinned at the LED wavelengths, so the stars only change the reflection where the RCS cannot measure it.

## 2. What we had to substitute

- Their SEDs (faint-v2 posteriors) are not available. We use their per-star **Teff and A_V** (`car201_modulation_fit_stars.csv`, repo root) on the nearest BOSZ+MIST library point, with G23 reddening, for all 9,702 Gaia stars. logg and [Fe/H] come from our fits for 3,779 stars; the rest use 4.4 and 0.
- Their complex r_clean per tile is not in the bundle. So `refit` mode uses the v3 release's complex r and its film optics, averaged over each tile's 256 superpixels.
- Regularisation: only the weights are known. We assume R_amp = 1000 Σa_j² and R_phase = 100 Σ(φ_{j+1} − φ_j)². Their a_j sit at ±0.3, so we use the same bound.
- Repeat outliers: their rule is unknown. We clip at |z| > 5 for two rounds, about 13 % of rows.
- Our copy of Zane's parquets has EP4 P1–P4 only. Their list also uses an EP4 pass 5.

## 3. What the bundle contains (useful lesson)

`/mnt/roman-s3-romcom/rges-pit/ice_model/wfi_all_2nm_rank16_modulated.npz` is the output of this very method: fit sources `car201_zane_wfiNN_ep3v2_ep4_faint_v2_tile_matched`, `maxent_weight 1000`, `phase_smoothness_weight 100`. It stores their a_j and φ_j (`modulation_*_coefficients`, 18 × 7) and the complex ratio M(λ). From those we recovered the basis exactly (residual 1e-7): B_j = sin²(π(λ − λ_lo)/(λ_hi − λ_lo)), with edges 400, 624, 853, 1039, 1270, 1481, 1670, 2321 nm. Their a_7 (1670–2321 nm, F213) is at the −0.3 bound on 17 of 18 detectors.

## 4. Flow

```mermaid
flowchart LR
  L[car201_modulation_fit_stars.csv] --> S[seds -> car201all_seds.npz]
  Z[Zane ep3/ep4 parquets] --> C[cuts per detector]
  S --> W[weights A_f F_nu/lam, 5 nm]
  C --> W
  B[bundles mod + unmod] -->|bundle mode| F
  V[v3 release r, optics + bundle d t] -->|refit mode| F
  W --> F[least squares: a, phi?, Z; M profiled; 5 sigma clip x2]
  F --> O[fit_scaNN.json, meas_scaNN.parquet] --> P[plots: cumulative_F*.png, scorecard, coefficients]
```

Cuts, in order (their section 1): drop a star on a detector if any of its rows has DQ bit 2 (SATURATED), which removes about 40 % of rows because the bright stars go; drop rows with DQ bit 1 (DO_NOT_USE); keep star × detector pairs in their list; require an SED; require ≥ 2 rows per star/filter. This leaves 555–887 stars per detector (they quote 560–900).

The reference visit cancels out of the fit: a constant per star/filter is absorbed by M_sf. It only matters for the plots, where each star is compared with its own EP3 P1, as in their section 8.

## 5. Commands (from the repo root, `source ~/env.sh`, env python `~/.conda/envs/roman-mast-tools/bin/python`)

| job | what | SLURM |
|---|---|---|
| 43533 | `stellar_modfit.py seds --list car201_modulation_fit_stars.csv --lib model_seds/full/model_lib.npz --sed-fit model_seds/full/sed_fit.csv --catalog catalog_ice/01043_catalog.csv --out stellar_modfit/car201all_seds.npz` (`_runs/smf_seds.sh`) | `-p cpu-lg -c 1 --mem=20G -t 00:30:00` |
| 43534 / 43535, 43540 | one-detector tests (bundle; refit, rerun after a bug fix: v3 amplitudes are complex and were cast to real) | `--array=1` |
| 43541 | `fit --mode bundle` (`_runs/smf_fit.sh bundle --mode bundle`) | `--array=1-18 -p cpu-lg -c 2 --mem=30G -t 02:00:00` |
| 43542 | same + `--gray` (the bundle's grey tile offsets) | same |
| 43580 | `fit --mode refit` (v3 optics, bundle d(t), fit a, φ, Z) | same, ~100–200 s per detector |
| (plots) | `plots --out-dir …/{bundle,bundle_gray,refit}` (`_runs/smf_plots.sh`) | `-p cpu-lg -c 1 --mem=16G` |

`_runs/smf_fit.sh` passes `--zane-dir s3-nexus/01043/analysis/zane_photometry --list car201_modulation_fit_stars.csv --seds …/car201all_seds.npz`.

## 6. Results

χ² per used row (median over the 18 detectors; per detector in `*/fits_summary.csv`):

| run | no ice | unmodulated | modulated |
|---|---|---|---|
| bundle (their model and coefficients) | 18.8 | 2.36 | 2.17 |
| refit (v3 optics, our a, φ) | 18.7 | 1.99 | **1.69** |
| refit, their a, φ in v3 optics | | | 2.13 |

Scorecard (`*/scorecard.csv`): pre-roll visits EP3 P2 to EP4 P1 relative to each star's EP3 P1. "bias" is the maximum over visits of the median of the 18 detector medians; "rms" is the mean over visits of the rms of the detector medians. Units are %.

| filter | none bias | bundle unmod | bundle mod | refit mod | bundle mod rms | refit mod rms |
|---|---|---|---|---|---|---|
| F062 | 2.42 | 0.38 | 0.27 | 0.65 | 0.14 | 0.42 |
| F087 | 4.78 | 0.32 | 0.45 | 0.18 | 0.14 | 0.08 |
| F106 | 1.17 | 0.25 | 0.09 | 0.05 | 0.07 | 0.05 |
| F129 | 4.12 | 0.07 | 0.05 | 0.09 | 0.09 | 0.05 |
| F146 | 0.93 | 0.19 | 0.23 | 0.07 | 0.07 | 0.04 |
| F158 | 2.12 | 0.41 | 0.65 | 0.01 | 0.12 | 0.05 |
| F184 | 2.21 | 1.05 | 0.73 | 0.09 | 0.18 | 0.11 |
| F213 | 2.94 | 1.50 | 1.10 | 0.15 | 0.23 | 0.12 |

- **Their method replicates**. With their own model on Zane's photometry, the ice correction takes χ²/row from about 19 to about 2.4. Their modulation improves χ² further on 16 of 18 detectors (not WFI13 or WFI16), so the modulation does real work.
- **Their bundle coefficients leave a field bias of 0.65–1.1 % in F158, F184 and F213** in our replication. In F087 and F158 that is worse than their unmodulated model. Likely causes: different SEDs, a different reference throughput, and the extra EP4 P5 data in their fit.
- **Refitting a and φ in v3 optics gives the lowest χ² on all 18 detectors**, with bias < 0.2 % in every band except F062 (0.65 %), and detector rms ≤ 0.12 %.
- **The coefficients are not portable.** Ours and theirs barely correlate (r = −0.36 to 0.67 per basis; `refit/coefficients.png`). Their a, φ placed in v3 optics give χ² 2.13, against 1.69 refitted. Our phases reach ±1 rad: with χ² ≈ 3·10⁴ per detector, weights of 1000 and 100 are weak, so the modulation can absorb SED, throughput or flat-field errors. Treat a and φ as nuisance parameters tied to the optics model, not as a measurement of the detector.
- **Roll offsets**: no star links the pre- and post-roll sides on WFI06–09 and WFI16–18, matching their list (07–09, 16–18) plus WFI06. We fix Z = 0 there (`roll_fitted` in the json) and do not report a value.
- **Grey** (`bundle_gray`) changes nothing measurable. The third decon falls between EP4 P2 and P3, after the roll, so it never enters the pre-roll scorecard.

## 7. Caveats

- All of this is **in-sample**: the same rows are fitted and scored. The refit has 14 + 8 free parameters per detector, against about 30k rows. A holdout test is still needed (fit EP3 and predict EP4, or fit on half the stars).
- The SEDs are an approximation of theirs: library point at their Teff and A_V.
- refit mode mixes v3 optics with the 20261106 d(t). Those d values were derived with their TMM optics (ice index, AR stack), so they are not strictly consistent with v3's film.
