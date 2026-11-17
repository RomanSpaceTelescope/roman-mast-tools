# roman-mosaic now finds its L-flat on its own (2026-11-17)

**Request:** make `roman-mosaic` pick the right L-flat automatically, kept in `calib/`.
The best L-flats for now are the 1006 `dumo_*_both` fits.

## What was done

1. **Installed** the 8 fits into `calib/lflat/` (3.9 MB). For each filter
   `F ∈ {F062, F087, F106, F129, F146, F158, F184, F213}`:
   ```bash
   S=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/lflat_1006_cp59/lflat
   cp $S/dumo_f158_both/lflat_F158.json $S/dumo_f158_both/lflat_F158_{scas.csv,model.png} calib/lflat/
   ```
   Only the JSON is used: it holds the degree-4 polynomial S(x, y) per SCA, and the
   correction is 1/S. The CSV and PNG are kept for reference. Provenance is in
   `calib/lflat/README.md`; the exact `roman-lflat fit` commands (SLURM job 48467) are in each
   source folder's `roman_commands.log`.
2. **Code** (`roman_mosaic.py`):
   - `find_flat_correction(spec, filter)`: the flat is chosen **per group**, from that group's filter.
   - New `--no-flat-correction`.
   - The flux-scale (zp) correction mode is chosen per group (see the correction below).

```mermaid
flowchart TD
  G[group of exposures, filter F] --> A{--no-flat-correction?}
  A -- yes --> N[no L-flat; zp mode 'sca' = k per filter x SCA]
  A -- no --> B{--flat-correction PATH given?}
  B -- no --> C[calib/lflat/lflat_F.json]
  B -- folder of lflat_*.json --> D[PATH/lflat_F.json]
  B -- JSON or merge folder --> E[PATH as is; other filters refused]
  C --> X{file exists?}
  D --> X
  X -- no, e.g. GRISM --> N
  X -- yes --> Y[multiply data & err by 1/S per SCA]
  E --> Y
  Y --> Z{L-flat fitted on zp-corrected mags?<br/>mag_zp_correction.applied}
  Z -- yes: calib 1006 fits --> S2[zp mode 'sca': full k per SCA + full L-flat]
  Z -- no: L4 catalogs, old JSONs --> L2[zp mode 'level': filter mean k only]
```

The run log prints one line per group: `<group>: flat correction: L-flat .../lflat_F158.json (...)`.
The FITS header keyword `MOSFLAT` records the file used, and `MOSZPMOD` records the zp mode.

## Checks

- Resolver: F158 → `calib/lflat/lflat_F158.json`; GRISM → none; `calib/lflat` + f213 → F213 file;
  an explicit JSON is used as given.
- Loaded `FlatCorrection` for F158 SCA 7: full 4088² array, 1/99 percentiles 0.979 / 1.013.
- `roman-mosaic --help` shows the new option. **No full mosaic was run** (that needs a SLURM job).

## Money plot: what the default L-flats do

![](figures/lflat_default_mosaic_2026-11-17.png)

Left: the per-SCA offset each L-flat carries (mostly within ±2 %; F062 SCA 7 at −4.4 %).
Right: star repeatability in the 1006 fit, before (open) and after (filled) the L-flat.

| Filter | SCA offsets | Median within-SCA rms | Star scatter before → after (mmag) |
|---|---|---|---|
| F062 | −4.36 … +1.61 % | 0.80 % | 19.1 → 14.0 |
| F087 | −2.07 … +1.73 % | 0.99 % | 17.9 → 14.1 |
| F106 | −1.13 … +2.06 % | 0.38 % | 12.5 → 11.2 |
| F129 | −1.48 … +0.79 % | 0.50 % | 10.6 → 8.5 |
| F146 | −1.80 … +1.80 % | 0.58 % | 13.5 → 9.8 |
| F158 | −0.99 … +1.31 % | 0.70 % | 10.7 → 7.2 |
| F184 | −1.57 … +1.93 % | 1.23 % | 16.2 → 6.6 |
| F213 | −1.41 … +1.76 % | 1.24 % | 16.5 → 6.8 |

## Caveat

This **changes the default output** of every new mosaic, `roman-group-batch` runs included.
Mosaics made before today used the per-SCA zp table and no L-flat. To reproduce them, add `--no-flat-correction`.

## Correction (same day): apply the zero points AND the full L-flat

The first version applied only the filter-mean k whenever an L-flat was used.
That is wrong for these L-flats. Why:

- `roman-lflat fit` uses star magnitudes `mag = zp_ab − 2.5 log10(flux)` (`roman_lflat.py`, `load`).
- In the 1006 roman-phot summaries, `zp_ab` already contains the per-SCA WFI correction
  (`zp_correction_dmag` = 0.26, 0.15, 0.21, … mag, table `wfi_zp_correction_2026-11-06.ecsv`).
- So the L-flat measures only the residual after k[filter, SCA]. To reproduce the photometric
  system the L-flat was fitted in, the mosaic needs `image × k[filter, SCA] / S`.
  Using only the mean k would have put the 3–20 % per-SCA steps back.

The "mean k only" rule is correct only for L-flats fitted on magnitudes *without* k,
e.g. the 1059 run on MAST L4 catalogs. There the L-flat's SCA steps match k (correlation 0.95),
and applying both would count them twice.

**Fix:**
- `roman-lflat fit` now writes `mag_zp_correction` into its JSON: `applied`, the counts and the
  table names, taken from the summaries of the (exposure, SCA) pairs that gave stars.
- `roman-mosaic` (`flat_has_zp`) applies the full per-SCA k when `applied` is true. Otherwise
  (L4 catalogs, merge folders, JSONs without the field) it applies the filter-mean k.
- If the L-flat's zp table isn't the one the mosaic uses, a warning is logged.
- The 8 calib JSONs were given the field after the fact, from the 1006 summaries:

```python
# for each calib/lflat/lflat_F*.json: read <E>/<label>/<label>_summary.csv for every fitted exposure
E = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/lflat_1006_cp59/dumo/01006/exposures'
```

| Filter | SCA-exposures | with correction | table |
|---|---|---|---|
| F062 … F213 (each) | 1674 | 1674 | wfi_zp_correction_2026-11-06.ecsv (also the mosaic's default) |

Checked: `flat_has_zp(calib F158)` = True; the mosaic's default table is 2026-11-06, in `sca` mode;
`tests/` pass (23).
