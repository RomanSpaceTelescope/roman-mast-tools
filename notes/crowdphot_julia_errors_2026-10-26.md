# CrowdPhot failures in roman-phot job 36093 (2026-10-26)

Log examined: `s3-nexus/_runs/20261026T161015Z/logs/roman-phot-36093_0.out` (and the other 35 task logs).

## What happened

- Every crowded SCA (`crowding: 100% of 256 px boxes >= 1500 stars/arcmin2`) was sent to CrowdPhot, and every CrowdPhot call failed. roman-phot then fell back to its own pipeline, so the SCAs were measured the old way, not with CrowdPhot.
- 13 task logs contain `CrowdPhot failed (exit 1)`, with 1816 `Julia launcher` errors in total.
- Failing message, identical every time:

  ```
  Error: The Julia launcher failed to load a configuration file.
  Caused by:
      Could not open self configuration file
      "/home/mrizzo/.juliaup/.juliaup-backup-NTStmP/juliaupself.json": No such file or directory
  ```

## Cause

`roman_crowdphot.find_julia()` returns the first existing executable among `$ROMAN_JULIA`, `shutil.which('julia')`, then `~/.juliaup/bin/julia`.

In this shell `julia` resolves to `/home/mrizzo/.juliaup/.juliaup-backup-NTStmP/old/julia`, a leftover backup of the juliaup launcher. The backup has no `juliaupself.json`, so the launcher exits before running anything. `find_julia` accepts it because the file exists and is executable.

The working install is `~/.juliaup/bin/julia` (julia 1.13.1). It loads CrowdPhot 0.1.0 from `julia/crowdphot` with `--startup-file=no`, checked just now.

## Other noise in the logs (not CrowdPhot)

- 60 `FileNotFoundError: ... sem_unlink` tracebacks from `multiprocessing/synchronize.py` at worker exit. These come from the spawn pool's semaphore cleanup, not from CrowdPhot. Not investigated further.

## Fix options

1. Immediate: `export ROMAN_JULIA=/home/mrizzo/.juliaup/bin/julia` in the submitting shell, before `sbatch` (SLURM jobs inherit it), or remove the stale `.juliaup-backup-*` directories.
2. Code: in `find_julia`, check `~/.juliaup/bin/julia` before `shutil.which`, or have it run `julia -e ''`-style probe and skip launchers that fail. The probe is cheap and catches this whole class of problem.
3. Docs: docs/reference/crowdphot.md could say to check `which julia` points at the juliaup shim.

## Status

Not fixed yet. Waiting for a decision on option 1 vs 2.

## Resolution (2026-10-26)

- `~/env.sh`: added `export ROMAN_JULIA=$HOME/.juliaup/bin/julia`.
- `roman_crowdphot.find_julia()`: each candidate (`$ROMAN_JULIA`, `~/.juliaup/bin/julia`, PATH `julia`) must answer `julia --version` before it is returned. Checked: default → juliaup 1.13.1; stale backup in `ROMAN_JULIA` or first on PATH → skipped, juliaup used; `check_install()` passes.
- `docs/reference/crowdphot.md`: documents the probe order and the stale backup.
- Not re-run on the cluster yet; the 36093 SCAs need a new roman-phot run to get CrowdPhot results.
