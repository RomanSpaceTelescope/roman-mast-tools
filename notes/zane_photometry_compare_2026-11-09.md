# Zane's 1043 photometry vs ours (2026-11-09)

Data: `s3-nexus/01043/analysis/zane_photometry/ep{3,4}_pass*_master.parquet` (10 passes: EP3 P1-6, EP4 P1-4;
one row per Gaia star x filter x SCA x pass; `mag_obs`, `mag_err`, `mjd`, `dq_flag`). Looks like **uncorrected** (no ice) photometry.

```mermaid
flowchart LR
  Z[Zane parquet] --> K[key gaia, filter, SCA, pass]
  C[catalog_ice 01043_catalog.csv: gaia -> roman_source_id] --> O
  R[raw detections csv] --> O[our point rows, ivar-mean mag per pass, aper_dumo / psf_dumo / aper]
  V[icecorr_v3boszqe_noS0_p7 detections] --> O
  K --> M[matched.csv] --> A[abs offsets] & D[change vs EP3 P1: Zane vs raw vs v3]
```

Script `notebooks/ice_public/compare_zane_phot.py`; `sbatch _runs/zane_cmp.sh` job 43412
(`-p mem-lg -c 4 --mem=120G -t 01:00:00`). Outputs in `.../zane_photometry/compare/`
(`matched.csv`, `abs_offsets.csv`, `change_compare_by_{sca,filter_pass}.csv`, `change_vs_pass.png`, `zane_minus_ours_by_sca.png`).

Cuts for stats: Zane mag_obs < 21, mag_err < 0.02; no dq_flag cut. Pass id = exp_label[5:10] (EP*100+pass).

Results: see chat summary. Caveats: EP4 P2-4 per-SCA differences are ±1.5 % with SCA-dependent sign (few stars per SCA, repointing);
our raw table here has no roman-cog correction and includes the bad F062 exposure 1 of EP3 P6 (trend drops it).
