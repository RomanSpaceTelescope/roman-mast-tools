# Tracking MAST reprocessing of program 1043 (2026-12-02)

`scripts/track_reprocessing.py --program 1043` asks MAST once for every per-SCA L2 row of the
program (~150 s, 11 754 rows) and labels each exposure by its `calibration_software_version`
and `crds_context`:

```mermaid
flowchart LR
  Q["MAST query_criteria<br/>program 1043, L2 rows"] --> G["group 18 SCAs per exposure"]
  G --> T{"romancal >= 1.2.0<br/>and CRDS >= roman_0102?"}
  T -- all SCAs --> N[new]
  T -- some --> M[mixed]
  T -- none --> O["old (1.0.3)"]
  N --> C{"our roman-phot summary<br/>has the new version?"}
  C -- no --> S["new_not_yet_in_our_output"]
  N & M & O --> H["reproc_1043_history.csv + .png"]
```

Command (login node; one light query):
```bash
cd ~/roman-mast-tools; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
python scripts/track_reprocessing.py --program 1043
```
Output: `$ROMAN_PHOT_OUTPUT_ROOT/reprocessing/` (per-exposure CSV per run, a history CSV with one
line per run, history PNG). Re-run it whenever you want a new point.

First run (2026-12-02 19:20 UTC): 653 exposures, **33 new, 0 mixed, 620 old**; latest fully
reprocessed = `0104305005001009001_0004_f213` (2026-11-30 22:40). All 33 were already
re-reduced by roman-phot job 70497.
