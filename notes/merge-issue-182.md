# Merge of the ePSF sweep work (issue #182)

Request: merge issue-184 into master and repeat the steps listed in the PR.

## What was merged

- No `issue-184` branch exists locally or on origin. The PR text says "Refs #182", and
  `origin/issue-182` holds the matching work (4 commits, 12 files).
- Merged with `--no-ff` into local `master` as `c371413`. Not pushed.
- The uncommitted changes in `plot_wfi_background.py` and the untracked
  `ice_timeline.html`, `thickness-261023.txt` were left alone.

## Checks run

- `py_compile` on roman_epsf_compare.py, roman_epsf_lib.py, roman_epsf_lib_batch.py, roman_epsf.py: OK.
- `bash -n` on scripts/epsf_sweep.sh and scripts/epsf_compare.sh: OK.
- `roman-epsf-lib --help` lists build/status/compare/inspect/crds.
- `roman_epsf_compare` is in `py-modules` in pyproject.toml.

## Not run

- The "How to try it" steps. They need MAST (8 observations of 1059 through roman-phot),
  a library build (10–130 s per SCA and filter, ~20 min per SCA and filter for the sweep),
  and compare/inspect runs. That is hours of work and should go to SLURM (`sbatch`), not the login node.
- `roman-epsf-lib status` on the existing `analysis/epsf_lib` (an early-October library, not 1059)
  hung on the shared mount for >4 min and was killed. Lesson: status on a large
  library on the rrn-ops mount is slow; run it through sbatch or read `epsf/` directly.

## Open

- Confirm the branch name (issue-182 vs issue-184).
- Decide whether to push master, and whether to submit the 1059 collect/build/sweep as SLURM jobs.

## Step 2 scope (2026-10-26)

- Library: `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/analysis/epsf_lib`.
- Step 1 1059 stars: 24 exposures (obs 1–8, 3 per obs), 2592 star files in 8 filters, all written 2026-10-23.
  No earlier 1059 star files exist in the library, so `--programs 1059` is exactly step 1's stars.
- Build not yet run. Plan: `roman-epsf-lib build LIB --programs 1059 --max-stars 600 --oversampling 4 --zone-smooth 1`
  through `slurm/submit_epsf_lib.sh`. Open: without `--out` it overwrites `LIB/epsf` (built from all programs).

- 2026-10-26 03:58 UTC: output folder `analysis/epsf_lib_1059` created. Submitted with
  `slurm/submit_epsf_lib.sh $LIB --programs 1059 --max-stars 600 --oversampling 4 --zone-smooth 1 --out $OUT`
  → array job 35724 (144 tasks, one per filter × SCA), report job 35725, run dir `_runs/epsf-lib-20261026T035820Z`.
  Stars: F158 5527 files, F106 3931, F184 3081, F129 2979, F213 2778, F146 2371, F062 2238, F087 1834.
