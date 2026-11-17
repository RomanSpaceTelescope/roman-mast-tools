# Default L-flats for roman-mosaic

`roman-mosaic` applies `lflat_<FILTER>.json` from this folder to every group
of that filter (unless `--flat-correction PATH` or `--no-flat-correction`).
Filters without a file (GRISM, PRISM) get no L-flat.

| Installed 2026-11-17 | |
|---|---|
| Source | `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/lflat_1006_cp59/lflat/dumo_<filter>_both/` |
| Data | program 1006, CrowdPhot.jl #59, dumo photometry, "both" grid, all 18 SCAs, degree 4 |
| Filters | F062 F087 F106 F129 F146 F158 F184 F213 |
| Files | `lflat_F.json` (used), `_scas.csv` (for reference; `_model.png` in the source folder) |
| Exact `roman-lflat fit` commands | `roman_commands.log` in each source folder |

To replace one: copy the new `lflat_F.json` here (same name) and note it in this table.
