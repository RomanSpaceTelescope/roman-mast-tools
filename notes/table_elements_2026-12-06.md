# Commissioning-datasets table: filling Elements and Target/field (2026-12-06)

## What was done
For each program with a `--` in the LaTeX table, one MAST search (`MastMissions.query_criteria`,
program=PID, detector=WFI01 so each exposure counts once, `product_type='l2'`, falling back to no
product type), reading `optical_element`, `exposure_type`, `program_title`, `ra`, `dec`.
Script: `scripts/table_elements/query.py <PID...>`; raw output `table_elements_raw_2026-12-06.txt`,
`table_elements_full_2026-12-06.txt`. Run on the login node (metadata only, no data streamed), after
`source ~/env.sh; export MAST_API_TOKEN=$(cat mast_api_token.txt)`.

```mermaid
flowchart LR
  A[PID list] --> B[query_criteria per PID, WFI01 only]
  B --> C[optical_element set]
  B --> D[program_title, exposure_type, median RA/Dec]
  C --> E[Elements column]
  D --> F[Target/field column]
```

## Results
| PID | MAST elements | MAST title / position |
|---|---|---|
| 1018 | F146 | LMC (RA 80.5, Dec -69.5) |
| 1019 | F106 F158 F184 GRISM PRISM | CAR-167, (177.6, -62.0) |
| 1048 | GRISM | CAR-197, (272.6, +65.4) |
| 1007 | all 8 filters | Bandpass Uniformity, (294.2, +46.3) |
| 1008 | all 8 filters | CAR-140, LMC (80.6, -69.4) |
| 1027, 1011, 1025, 1010 | DARK (RCS flats/darks, WFI_FLAT, WFI_IM_DARK, WFI_SP_DARK) | internal |
| 1024 | F106 (LOLO) | (68.4, -61.5) |
| 1020 | 7 filters F062-F213 (no F146) | many pointings |
| 1022 | 8 filters + GRISM + PRISM | many pointings |
| 1023 | 8 filters | many pointings |
| 1033 / 1034 | GRISM, PRISM, F146 / PRISM, F146 | (269.0, +65.3) |
| 1014 / 1017 | GRISM (+F158) / PRISM | (14.4, -70.4) = SMC |
| 1016 / 1013 | PRISM (+F158) / GRISM (+F158) | (205, +70.5), CAR-148/145 flux stability |
| 1085 | PRISM, F129, DARK | (159.5, -13.0) |
| 1012, 1015 | **no rows in MAST** | left as GRISM, PRISM from the old table |

## Traps
- MAST has no target-name column; targets above are from `program_title` and sky position only.
- 1016 is a prism *absolute-flux* program (CAR-148), not a dispersion solution as the table row says.
- 1011/1025 positions are just the pointing at the time of RCS flats, not a science field.
