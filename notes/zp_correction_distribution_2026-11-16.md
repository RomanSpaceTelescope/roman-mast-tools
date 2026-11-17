# Distributable WFI zp-correction package (2026-11-16)

Packaged `calib/wfi_zp_correction_2026-11-06.ecsv` for people outside roman-mast-tools:
`dist/wfi_zp_correction/` (README recipe + `wfi_zp.py` stdlib-only loader + table copy),
tarball `dist/wfi_zp_correction_2026-11-06.tar.gz`.

```mermaid
flowchart LR
  T[calib/...2026-11-06.ecsv] --> P[dist/wfi_zp_correction/]
  P --> R[README.md: recipe] & L[wfi_zp.py: loader] & G[tar.gz]
```

Checks run (`python -I` from the folder): 144 rows load (8 filters x 18 SCAs, all `k_source=wd`);
`dmag = -2.5 log10 k` to 1e-4 on every row; scalar/array/broadcast forms of `correct_mag`;
`check_crds` warns on a mismatched flat; astropy `Table.read` gives the same 144 rows.
No plots: this is a packaging task, the table's own validation is in notes/absflux_standards_plan_2026-11-03.md.
- 2026-11-16: BOL/v8 factors exported to `calib/wfi_bol_over_v8_2026-11-04.ecsv` (from `s3-nexus/analysis/absflux/flatcorr/standards_bol_summary.csv`).
