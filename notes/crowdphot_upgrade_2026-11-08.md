# CrowdPhot upgrade + 01008 failures (2026-11-08)

Question: did CrowdPhot run on `s3-nexus/01008/exposures`? Result of the audit:
161 exposures; 20 not attempted (F213, not crowded); ~110 failed on every SCA;
~25 mixed; ~20 fully OK. 1825 `stage: crowdphot` errors in `*_errors.json`.
Two causes seen:
1. `Could not open self configuration file ".../.juliaup-backup-*/juliaupself.json"`
   (juliaup launcher picked a stale backup; transient env problem).
2. `_fit_all_stars_multipass` (multipass.jl:1727) exception, `sources::Nothing`.

Pinned CrowdPhot was f0b7254 (version 0.1.0); upstream HEAD is 8aabb6a.
Old Manifest saved in `notes/crowdphot_Manifest_before_upgrade.toml`.

## Log
- Project.toml rev bumped to 8aabb6a; Manifest to be re-resolved on SLURM.
- Manifest re-resolved (job 42767): CrowdPhot repo-rev 8aabb6a, tree 59451de.
- Cause split of 1825 failures: 1816 = juliaup launcher race (`failed to load a
  configuration file`, many parallel tasks started julia while juliaup was being
  updated), 9 = fitter exception at multipass.jl:1727 (the stored 15-line tail
  never showed the message).
- Repro job 42769 (0100801001001002003_0001_f062 SCA 18, `--crowdphot on`,
  `_runs/cp_repro/`): succeeds on 8aabb6a, 384196 sources, 83 s. The old
  exception no longer occurs.
- roman_crowdphot.py: `_run_julia` retries the launcher error (4 tries, 20/40/60 s
  waits); `_error_summary` keeps the first ERROR line + last 12 lines.
- Re-running the other 8 real-failure SCAs: `_runs/cp_repro/rerun.sh` (job below).

## ePSF from the crowded fields (user request)
- No CRDS ePSF and no roman-phot ePSF as seed (contaminated in crowded SCAs).
- Route 4 (done reading): CrowdPhot 8aabb6a has `CrowdPhot.PSF.fit_psf(ImagePSF, ...)`
  = Anderson & King single-image residual stacking (`build_epsf`, Tukey reweighting,
  sigma-clipped stack, optional `fit_bkg`) + `pick_psf_stars`. Needs no starting PSF.
  Its docs: no neighbour subtraction; edge-median sky "biased in crowded fields".
- `julia/crowdphot/build_epsf.jl`: matched filter -> morphology -> pick_psf_stars ->
  isolation cut (neighbours `iso_ratio`x fainter within psf_rad+1.5) -> fit_psf.
  Test SCA: 1008 0100801001001002003_0001_f062 SCA 18 (`_runs/cp_repro/keep/crowdphot_sca18`),
  out `_runs/cp_repro/psf_build/`.
- Next: route 1 (neighbour-subtracted rebuild, roman_crowd_check) seeded by that ePSF.
