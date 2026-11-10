# Per-SCA, per-epoch star changes with the latest ice model (2026-11-09)

Replicates an external "Corrected star changes by epoch and detector" figure with our
latest correction: release v3 (newest on the mount), BOSZ SEDs, through EP4 P7,
aper_dumo fluxes, roman-cog 10 px factor (= trend `R1_v3boszqe_noS0_p7_aper_dumo_cog10_auto`).

```mermaid
flowchart LR
  A[icecorr_v3boszqe_noS0_p7_factor detections] --> B[point rows, snapshot star list, drop EP3 F062 exp 1]
  F[v3boszqe_noS0_p7 factors] --> B
  C[cog_corr.csv per exp x SCA] --> B
  B --> D[per star x SCA x epoch mean flux / own segment reference]
  T[trend.csv: SCA stitched change at EP4 P1] --> E[shift segment 2]
  D --> E --> G[median + 16/84 pct per SCA x epoch] --> P[sca_epoch_corrected.png / _raw.png]
```

Script: `notebooks/ice_public/plot_sca_epoch_changes.py`. Job script `_runs/sca_epoch.sh`,
`sbatch` job 43092: `-p cpu-lg -c 4 --mem=50G -t 01:00:00`.
Outputs: `s3-nexus/01043/analysis/ice_public/money/v3boszqe_noS0_p7_aper_dumo_cog10/sca_epoch/`
(PNGs, per-SCA quantile CSVs, `star_changes_cog.parquet`).

Differences from the reference figure: all list stars, not only bright ones, so the
16-84 % bars are wider (F062 ±3 %, F213 ±2 %); the time axis runs to EP4 P7 (2026-11-06).
Raw (uncorrected) uses the raw trend `R0_aper_dumo_cog10_auto_p7` for its stitch.

## Split by BOSZ fit quality (chi2r terciles)

`notebooks/ice_public/plot_sca_epoch_by_sedfit.py` on `star_changes_cog.parquet` +
`model_seds/full/sed_fit.csv`; `_runs/sca_epoch_sed.sh`, sbatch job 43094
(`-p cpu-lg -c 2 --mem=30G -t 00:30:00`). Outputs in `sca_epoch/by_sedfit/`
(`sca_epoch_corrected_chi2r{1,2,3}.png`, CSVs, `sedfit_groups_summary.csv`).
chi2r edges 0.05 / 0.84 / 1.81 / 3915. Result: SCA-median scatter is the same in all three
groups (F062 1.06-1.09 %, others 0.09-0.32 %); fit quality does not drive the residuals.
Caveat: chi2r grows with brightness (smaller errors), and the worst-fit group has more
non-Roman optical data (Roman-only 56 % vs 92 %).

## car201 modulation-fit star list

`notebooks/ice_public/plot_sca_epoch_subset.py` with `car201_modulation_fit_stars.csv`
(13,196 star x detector rows, 9,702 Gaia DR3 ids); Gaia -> roman_source_id via
`catalog_ice/01043_catalog.csv` (`gaia_source_id`). `_runs/sca_epoch_car201.sh`, sbatch job
43095 (`-p cpu-lg -c 2 --mem=30G -t 00:30:00`). Outputs `sca_epoch/car201_stars/`.
Only 4,190 of 9,702 Gaia ids are in our catalog (5,255 star x SCA pairs with data,
~160 stars per SCA point). Star spread drops ~3x (F087 +-0.54 %, F158 +-0.43 %), SCA-median
scatter unchanged (F062 0.93 %, F213 0.26 %, others 0.10-0.18 %).

## car201 stars with CAR-201's SEDs

```mermaid
flowchart LR
  L[car201 list: Teff, A_V per Gaia id] --> S[make_car201_seds.py: nearest BOSZ+MIST lib point, our logg/FeH, G23 A_V]
  S --> F[roman-ice-public factors v3, 18-task array] --> M[merge] --> P[plot_sca_epoch_subset.py --new-factors]
```

Jobs (`sbatch --export=ALL`, logs `_runs/car201-*`): 43096 SEDs (`-p cpu-lg -c 1 --mem=20G -t 00:30:00`),
43097 factors `--array=1-18 -p cpu-lg -c 1 --mem=30G -t 02:00:00`
(`roman-ice-public factors s3-nexus/01043/catalog_ice --version v3 --qe QE2a_flight_qe_sca256_v3.h5
--qe-mode noS0 --sca $SLURM_ARRAY_TASK_ID --seds model_seds/car201/01043_seds.npz --sources
model_seds/car201/stars.csv --out-dir v3car201qe_noS0_p7/factors`), 43098 merge, 43099 plot.
Outputs `sca_epoch/car201_stars_car201sed/`. Segment-2 link kept from the old factors.
3,860 stars. CAR-201 is 1,150 K hotter and 1.09 mag more A_V than our fits (median), yet the
per-detection factor changes by ≤ 0.17 % (16-84 %), and the corrected trends are unchanged
(F062 SCA rms 0.93 → 1.01 %, F087 0.15 → 0.12 %, others within 0.01 %).

## Paterson model (CAR-201 modulated bundle) as an alternate check

Bundle `/mnt/roman-s3-romcom/rges-pit/ice_model/wfi_all_2nm_rank16_modulated.npz` (version 3,
20261106 product; per SCA x 256 px tile: clean power, rank-16 log response in (d, lambda), d(t),
grey offsets after ice reset day 12.9 and third decon day 38.8). Script
`notebooks/ice_public/paterson_factors.py`: same band weight as v3 (stpsf throughput, our BOSZ
SED, flight QE noS0); tile = ((y+4)//256)*16 + (x+4)//256; d(t) extrapolated at the last rate
after 2026-11-05 04:58 (EP4 P6/P7, 15 % of detections).

```mermaid
flowchart LR
  B[bundle npz] --> F[paterson_factors.py --sca N, array 1-18] --> M[--merge]
  M --> A[roman-ice-public apply --column factor] --> T[roman-trend, same flags as R1 v3] --> P[plot_sca_epoch_changes + _subset]
```

Jobs: 43121 factors `--array=2-18` (+ test task for SCA 1) `-p cpu-lg -c 1 --mem=30G -t 01:00:00`,
43122 merge, 43123 apply (`--mem=50G`), 43124 roman-trend (`-p mem-lg -c 8 --mem=100G`,
`--flux aper_dumo --drop-exposures F062:1:EP3 --sources snapshot/stars.csv --cell 1024
--cog-correct --cog-radius 10 --segments auto`), 43142 plots. Outputs: factors
`paterson_qe_noS0_p7/factors/`, table `s3-nexus/01043/icecorr_paterson_qe_noS0_p7_factor`, trend
`trends/R1_paterson_qe_noS0_p7_aper_dumo_cog10_auto`, plots
`money/paterson_qe_noS0_p7_aper_dumo_cog10/sca_epoch/`.

car201 stars, corrected (Paterson vs v3), SCA-median rms / field bias %: F062 0.38/0.63 vs
0.93/0.63; F087 0.27/0.62 vs 0.15/0.12; F106 0.12/0.09 vs 0.10/0.18; F129 0.12/0.08 vs 0.11/0.09;
F146 0.14/0.10 vs 0.13/0.11; F158 0.18/0.18 vs 0.11/0.14; F184 0.23/0.17 vs 0.18/0.10;
F213 0.28/0.24 vs 0.26/0.18. Paterson fixes the F062 SCA-to-SCA scatter (SCA 1 no longer low)
but leaves a common F062/F087 dip of 1-2.5 % at 10-03/10-08 and 10-27/11-01.
