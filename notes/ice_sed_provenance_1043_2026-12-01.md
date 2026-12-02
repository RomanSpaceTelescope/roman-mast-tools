# Which SEDs went into the v3 and v4 ice corrections of program 1043 (2026-12-01)

**Question.** The corrected catalogs `icecorr_v3boszqe_noS0_factor/` and
`icecorr_v4boszqe_noS0_ep5_factor/` use "bosz" SEDs. Which file is that, and how was it made?
It matters before the SEDs are shared with outside users.

**Answer.** Both use `analysis/ice_public/model_seds/full/01043_seds.npz`. That file is a
BOSZ 2024 + MIST v1.2 + Bayestar19 grid fit (SLURM job 41396, 2026-11-06) to 49,480 stars,
using 19 bands: the 8 Roman bands, PS1 grizy, Gaia G/BP/RP and 2MASS JHK. The Roman magnitudes in
that fit had **already been ice-corrected with an earlier v3 run** (`v3qe_noS0`), and that run in
turn used the first-pass "pivot" SEDs from `roman-seds`. So the chain is iterative, not circular in
a harmful way, but an outside user should know the SEDs are not independent of the ice model.

All paths below are relative to `s3://smdc-rom-com-ops/rrn-ops/mrizzo/01043/`
(= `s3-nexus/01043/` in the repo, = `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01043/`).

## The chain

```mermaid
flowchart TD
  C[catalog_ice/01043_catalog.csv] --> S0[roman-seds<br/>snapshot/seds/01043_seds.npz<br/>first-pass SEDs, 2026-11-02]
  ST[snapshot/stars.csv<br/>49,480 stars] --> S0
  S0 --> F1[roman-ice-public factors --version v3<br/>v3qe_noS0/factors/factors.parquet]
  F1 -->|"--factors: Roman mags ice-corrected"| B[fit_seds_models.py, job 41396<br/>BOSZ + MIST + Bayestar19, 19 bands<br/>model_seds/full/01043_seds.npz]
  ZP[calib/wfi_zp_correction_2026-11-06.ecsv] --> B
  S0 -->|"input SED_SOURCES.csv / layout"| B
  B --> V3[v3boszqe_noS0/factors<br/>→ icecorr_v3boszqe_noS0_factor/]
  B --> V4[v4boszqe_noS0_ep5/factors<br/>→ icecorr_v4boszqe_noS0_ep5_factor/]
```

## Commands, as recorded

How each one was found: `roman_commands.log` in each output folder, `factors.json`, and
`sacct -j 41396 --format=SubmitLine` for the SED fit (which is a notebook script, so roman-cmdlog
did not log it).

1. First-pass SEDs (`snapshot/seds/roman_commands.log`):
   ```
   roman-seds s3-nexus/01043/catalog_ice/01043_catalog.csv --stars s3-nexus/01043/analysis/ice_public/snapshot/stars.csv \
     --out-dir s3-nexus/01043/analysis/ice_public/snapshot/seds
   ```
2. Upstream v3 factors (`analysis/ice_public/v3qe_noS0/factors/roman_commands.log`):
   ```
   roman-ice-public factors s3-nexus/01043/catalog_ice --version v3 --qe .../QE2a_flight_qe_sca256_v3.h5 --qe-mode noS0 \
     --seds .../snapshot/seds/01043_seds.npz --sources .../snapshot/stars.csv --out-dir .../v3qe_noS0/factors
   ```
3. Model-atmosphere SED fit, job 41396. SLURM: `-p mem-lg -c 8 --mem=110G -t 16:00:00 -J sedmod-full --export=ALL`
   ran on `mem-lg-dy-r6i-4xlarge-2`, start 2026-11-06 05:21, elapsed 4 h 53 min, COMPLETED.
   Log: `analysis/ice_public/logs/sedmod-full-41396.out`.
   ```
   python -I notebooks/ice_public/fit_seds_models.py \
     .../snapshot/seds/01043_sed_sources.csv .../snapshot/seds/01043_seds.npz .../model_seds/full \
     --factors .../v3qe_noS0/factors/factors.parquet \
     --zp-correction calib/wfi_zp_correction_2026-11-06.ecsv --zp-stars 3000
   ```
   The log reports the zp correction (median dmag f062 +0.069 … f213 +0.100) and
   "49480 stars, 67432 models x 45 DM x 3 A_V scales" with all 19 fit bands.
4. v3 and v4 factors (`v3boszqe_noS0/factors/` and `v4boszqe_noS0_ep5/factors/`, both
   `factors.json` → `"seds": ".../model_seds/full/01043_seds.npz"`):
   ```
   roman-ice-public factors s3-nexus/01043/catalog_ice     --version v3 ... --seds .../model_seds/full/01043_seds.npz --sources .../snapshot/stars.csv
   roman-ice-public factors s3-nexus/01043/catalog_ice_ep5 --version v4 ... --seds .../model_seds/full/01043_seds.npz --sources .../snapshot/stars.csv
   ```
   Both used `--qe QE2a_flight_qe_sca256_v3.h5 --qe-mode noS0`, as a SLURM array (`--sca N`) then `--merge`.

## What the fit is (from the docstring of `fit_seds_models.py`)

A per-star grid posterior over a MIST isochrone point ([Fe/H] −2.0…+0.5, log age 9.0…10.1),
distance modulus 7…18 and an extinction scale s ∈ {0.7, 1.0, 1.3} × Bayestar19 A_V(d) along the
star's 0.1° cell (Gordon 2023 curve, R_V 3.1). Each point gets the BOSZ r500 spectrum at its Teff,
log g, [Fe/H]. Priors: Kroupa IMF × thin/thick disc/halo densities. Error floors are 0.02 mag
(Roman) and 0.03 mag (external), with a per-band zp self-calibration. The outputs are `01043_seds.npz`
(SED + posterior spread), `sed_fit.csv` (Teff, log g, [Fe/H], age, mass, DM, A_V, χ², predicted mags
and residuals per band), `sed_fit_zp.csv`, `bayestar_field.csv` and `model_lib.npz`.
Validation (held-out Roman-only fit of 8,467 PS1 stars, job 41397): notes/ice_model_seds_plan_2026-11-06.md.

## Things to know before sharing

- **The SEDs depend on the ice model.** The Roman photometry in the fit was corrected with v3
  (pivot-SED version). The 11 external bands anchor the shape, but the Roman bands are not raw.
- **The star list is the pre-P6 snapshot** (`snapshot/stars.csv`). The v4 EP5 run applies
  factors only to these stars: `icecorr_v4boszqe_noS0_ep5_factor/icecorr.json` reports
  31,891,169 rows in, 17,322,998 out.
- The zp correction table used is the 2026-11-06 one. EP5 was reduced under a different zp
  convention (notes/ice_v4_scorecard_1043_2026-12-01.md), which the SEDs never saw.
- Other SED folders (`snapshot/seds`, `snapshot/seds_pickleszp`, `model_seds/ps1_roman_only`,
  `model_seds/car201`, `seds_pickles`) are earlier or comparison versions. They are not used by the
  public v3/v4 corrections.
