# Do L2s after 2026-11-28 still need the WFI zp correction? (2026-12-01)

**Request.** "Datasets after 11/28 do not need the zeropoint correction; re-run them all on SLURM without it."

**Answer (so far): the MAST L2s after 11/28 were made with exactly the flat/photom files the
correction table was measured on, so by the table's own validity rule they still need it.
Re-run NOT submitted; waiting for the user.**

## What the correction depends on

The table `calib/wfi_zp_correction_2026-11-06.ecsv` is valid only for the CRDS `flat_file` /
`photom_file` named in each row. It depends on the **reference files that made the L2**, not
on the observation date.

```mermaid
flowchart LR
  L2["L2 *_cal.asdf<br/>meta.ref_file.flat / photom"] --> M{"same files as the<br/>table row (filter, SCA)?"}
  T["wfi_zp_correction_2026-11-06.ecsv<br/>flat_file / photom_file"] --> M
  M -- yes --> A["apply dmag (as before)"]
  M -- "no (newer CRDS refs)" --> B["dmag = 0, table ''"]
  M -- "unknown (no ref_file)" --> A
```

## Checks

1. Current CRDS (`roman_0104.pmap`, server default) gives new refs for **every** date
   (2026-11-20, 11-29, 11-30): WFI01 F062 `flat_0500`/`photom_0098`, WFI02 F158 `flat_0613`/`photom_0108`.
   Table rows: e.g. F062/1 `flat_0303`/`photom_0080`. So once MAST reprocesses with 0104, the table is invalid.
2. Real L2s after 11/28 (`roman-metadata --visit-id V --exposure 1 --scas 1,6`):

| visit | start | context | flat | photom | table row |
|---|---|---|---|---|---|
| 0101802001001002030 (F146) | 2026-11-30 | roman_0077 | flat_0261 | photom_0080 | F146/1: flat_0261, photom_0080, dmag 0.241 |
| 0109602006001028001 (F184) | 2026-11-29 | roman_0077 | flat_0317 | photom_0080 | F184/1: flat_0317, photom_0080, dmag 0.295 |

These match, so the correction applies.

3. Dry-run plan (not submitted):
   `roman-phot-batch plan --manifest _scratch/rerun1128/dry.jsonl --output-root $ROMAN_PHOT_OUTPUT_ROOT --start-date 2026-11-28 --reprocess`
   → 1277 exposures (11-28: 147, 11-29: 351, 11-30: 675, 12-01: 104).

## Code change (in the working tree, live for the watch cycles)

- `roman_zp_correct.lookup(..., l2_refs=(flat, photom))` returns dmag 0 when the L2's files differ
  from the table row's; the spec now carries the rows' files (`refs`).
- `roman_view_sca.l2_ref_files(dm)`; roman-phot passes the L2's `meta.ref_file.flat/photom`
  through `_phot_sca_core(ref_files=...)` on the streaming and pre-fetch paths.
- No change for the current data (refs match). L2s reprocessed by MAST with roman_0104 will
  automatically get no correction.

---

## Update (same day): rule from the pipeline team, re-run submitted

The pipeline team: MAST is reprocessing with **romancal 1.2.0** and CRDS **roman_0102**; check
`meta.calibration_software_version` and `meta.ref_file.crds.context` (MAST columns
`calibration_software_version`, `crds_context`). User rule: **no zp correction for romancal ≥ 1.2.0 with
context ≥ roman_0102**; everything else keeps it. This *replaces* the ref-file check above.

```mermaid
flowchart LR
  L2["L2 SCA<br/>calibration_software_version<br/>ref_file.crds.context"] --> Q{"version ≥ 1.2.0<br/>and context ≥ roman_0102?"}
  Q -- yes --> N["dmag = 0 (summary: zp_correction_table '')"]
  Q -- "no / unknown" --> Y["dmag from wfi_zp_correction_2026-11-06.ecsv"]
```

Decided **per SCA** (`roman_zp_correct.needs_correction`, fed by `roman_view_sca.l2_cal_info` through
`_phot_sca_core(cal_info=...)`), because 14 exposures of 1018 are mixed (1–2 SCAs at 1.2.0/roman_0104, the rest 1.0.3).

### MAST listing (1-h windows of exposure_start_time, 2026-11-28 → 12-02; 49 738 rows, L3 skycells dropped)

Full per-exposure list: [zp_post1128_exposures_versions_2026-12-01.csv](zp_post1128_exposures_versions_2026-12-01.csv).
MAST leaves `crds_context` empty for 1.0.3 rows (the L2 meta says roman_0077).

| prog | date | romancal | context | n_exp |
|---|---|---|---|---|
| 1018 | 11-29/30 | 1.0.3 | (0077) | 19 + 367 |
| 1018 | 11-30 | 1.2.0 | 0102 | 248 |
| 1018 | 11-30 | mixed 1.0.3 + 1.2.0 | 0104 on 1–2 SCAs | 14 |
| 1020 | 11-29 | 1.0.3 | | 140 |
| 1027 | 12-01 | 1.2.0 | 0102 | 80 (darks) |
| 1028 | 11-28/29 | 1.0.3 | | 24 |
| 1037 | 12-01 | 1.2.0 | 0102 | 27 |
| 1039 | 11-29 / 11-30 | 1.0.3 / 1.2.0 | / 0102 | 12 / 12 (darks) |
| 1042 | 11-30/12-01 | 1.2.0 | 0102 | 20 |
| 1043 | 11-30 | 1.2.0 | 0102 | 33 |
| 1063 | 11-28/29 | 1.0.3 | | 140 |
| 1084 | 12-01 | 1.2.0 | 0102 | 76 |
| 1096 | 11-28/29 | 1.0.3 | | 259 |

### Commands (login node, then SLURM)

```bash
cd ~/roman-mast-tools; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
RUN=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/_runs/20261201T185904Z_zp120
roman-phot-batch plan --manifest $RUN/all.jsonl --chunk 1 --output-root "$ROMAN_PHOT_OUTPUT_ROOT" \
    --start-date 2026-11-30 --no-dark --reprocess -- --crowdphot auto --gaia \
    --epsf-lib-add /home/mrizzo/roman-mast-tools/s3-nexus/analysis/epsf_lib      # 727 exposures
# keep only exposures with a 1.2.0 / >=0102 SCA in the MAST list, chunk 2 -> manifest.jsonl (367 exp, 184 tasks)
sbatch --parsable --partition=cpun-2xlg --array=0-183%20 --output="$RUN/logs/%x-%A_%a.out" \
    --export=ALL,MANIFEST=$RUN/manifest.jsonl,ROMAN_PHOT_ENV=$HOME/env.sh slurm/phot_array.sbatch   # job 70497
sbatch --partition=cpun-2xlg --dependency=afterany:70497 ... slurm/phot_report.sbatch                 # job 70498
```
phot_array.sbatch: 18 CPUs, 120 GB, 4 h, --requeue. Kept: 1018 211, 1084 76, 1043 33, 1037 27, 1042 20.

Not in this run: 51 eligible 1018 F146 exposures that MAST's search currently returns no L2 for
(being re-made; no output folder yet). The watch cycle (working tree = new rule) will take them when they appear.

### Follow-ups
- `roman-zp-correct` (in place) and `roman-mosaic`'s zp step don't know this rule yet: don't run them on 1.2.0 outputs.

## Update 2: roman-zp-correct and roman-mosaic follow the rule

```mermaid
flowchart TD
  L2["L2 meta: calibration_software_version, crds.context"] --> P["roman-phot<br/>summary columns calibration_software_version, crds_context"]
  L2 --> S["roman_stack reader<br/>header CALVER, CRDSCTX"]
  P --> Z["roman-zp-correct: needs_correction(row)?<br/>no → status new_cal (or removed if it had a dmag)"]
  S --> M["roman-mosaic _prepare: _needs_zp(inp)?<br/>no → k = 1"]
  B["scripts/zp_backfill_cal_columns.py<br/>(summaries without the columns, from MAST listing)"] --> P
```

- Tests: `tests/test_zp_new_cal.py` (13), full suite 77 passed.
- Backfill dry run on the eligible exposures' existing folders: 307 summaries, 5457 SCA rows, all found
  (`python3 scripts/zp_backfill_cal_columns.py _scratch/rerun1128/mast_versions.csv <folders> --dry-run`).
  To run for real after job 70497 ends (its first tasks started before the summary columns existed).
- Caveat: roman-mosaic's default L-flat (calib/lflat, 1006, built on corrected data) still holds the
  per-SCA level → use `--no-flat-correction` on 1.2.0 inputs until a 1.2.0 flat exists.
