# 1061 F158-ish overlap-anchor mosaic via submit_groups.sh (no --no-hips)

Converted the last direct `roman-mosaic` run (job 12201, `--sky overlap --sky-anchor quad`,
`--groups 1-3,5`, `--no-hips`) to one SLURM array per group.

## Command (run from the repo root)

```bash
cd /efs/roman_shared/mrizzo/roman-mast-tools
ROMAN_PHOT_ENV=/home/mrizzo/env.sh CPUS=8 slurm/submit_groups.sh \
    roman-mosaic --program 1061 --group-by filter --optical-element '!= GRISM' \
    --grid-from /efs/roman_shared/mrizzo/roman-mast-tools/roman-grids/p1061.json \
    --destripe --bin 1 --no-png --max-mpix 1000 --groups 1-3,5 \
    --scratch-dir /scratch --workers 8 \
    --out-dir /mnt/roman-science-east-2/mrizzo/scratch3/mosaics/overlap_anchor \
    --sky overlap --sky-anchor quad
```

## Notes

- `--no-hips` removed: mosaics get their `<label>_hips/` folder again (the default). The
  HiPS export runs in the task after the mosaic is written; a failure is logged, not fatal.
- `--groups 1-3,5` stays in the tool arguments. `plan` lists only those groups, so the
  manifest has 4 array tasks (0-3). Each task appends its own `--groups N`, which overrides
  the earlier value, so no conflict.
- `CPUS=8` matches `--workers 8`; the array default is 4 CPUs.
- `--grid-from` uses an absolute path so the array tasks do not depend on the submit directory.
- `--sky overlap` is not combined with `--split` (submit_groups `--split` not used here).
- Not submitted. Check the plan with `roman-group-batch plan` output first (task list in the log).
- Retry a failed run with `slurm/submit_groups.sh --retry <RUN_DIR>`.
