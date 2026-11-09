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

## Results
- Rerun of all 9 real-failure SCAs (job 42777, `_runs/cp_repro/rerun.out`): all complete on 8aabb6a.
- build_epsf.jl on 1008 F062 SCA 18 (job 42785, 200858 peaks, 1872 isolated stars, 1838
  used, 8 iterations, 5 s): seed ePSF 65x65 at 4x; EE50 0.90, EE80 2.25, EE90 4.51 px, FWHM ~1.4 px.
- roman-crowd-check rebuild from 400 neighbour-subtracted stars (job 42786, seed above, 2 cycles,
  384196-star catalog refit 3 passes): `psf_build/crowd_check/*_sca18_crowd_epsf_rebuilt.fits`
  (101x101): EE50 0.90, EE80 2.00, EE90 3.88, EE(3 px) 0.844 -> 0.866. Core unchanged, wings
  tighter: the CrowdPhot seed's wings carried neighbour light.
- roman-crowd-check crashed after the rebuild in `plot_refit` (empty `mag_ab` selection:
  CrowdPhot rows have psf_flux_scale nan); the rebuilt FITS and missed-peak CSVs were written
  before it. Not fixed.
- Not done: re-run CrowdPhot with the rebuilt ePSF (runner supports `psf_file`) to see whether
  chi2/residuals improve.

## ePSF estimated systematically with --crowdphot (user request)
- New: `roman_crowd_epsf.py` (rebuild), `julia/crowdphot/epsf_seed.jl` (shared seed builder,
  called from `run_crowdphot.jl` when job.toml has `epsf_seed`), `roman_phot._crowdphot_epsf`,
  options `--no-crowdphot-epsf`, `--crowdphot-epsf-cycles`, `--crowdphot-epsf-stars`;
  docs/reference/crowdphot.md updated; `roman_crowd_epsf` added to pyproject py-modules.
- Test (job 42794, 1008 F062 SCA 18, `--crowdphot on`): sca18_epsf.fits + ePSF mosaic written,
  summary epsf_source=crowdphot, EE50 0.91 / EE80 2.02 px, 300 stars, FWHM 1.32 px;
  crowd_epsf stage ~115 s.
- Full 1008 reprocess in place: `slurm/submit.sh --program 1008 --reprocess -- --crowdphot auto --gaia`
  (original args minus `--epsf-lib-add`). SCAs not judged crowded keep the standard ePSF.
- Submitted 2026-11-08 06:30 UTC: 160 exposures, array 42795 (20 tasks x 8), report 42796,
  run dir /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/_runs/20261108T062950Z. Resume a partial redo
  with `--reprocess 2026-11-08T06:29:53Z`. Outputs overwritten in place under 01008/exposures/.
- To look at the result: `*_epsf_mosaic.png` per exposure (all SCAs), `epsf_*` columns in
  `*_summary.csv` (epsf_source crowdphot / crowdphot-seed / exposure), then compare by filter.

## Missing ePSFs in the 1008 reprocess (array 42795): OOM, fix (user request)
- Finding: 48 of 160 exposures still held 2026-10-26 outputs (no `epsf_source`): OOM kills
  in 16 of 20 tasks (18 workers x 120 GB; `--mem-per-worker` 3 GB is sized for ordinary SCAs,
  a CrowdPhot SCA + ePSF rebuild takes several times that). The report said
  "0 with timing, 160 missing": its glob was `<root>/*/<label>`, not `<root>/<prog>/exposures/<label>`.
  Separately: 3 SCAs SingularException in the Julia seed, ~9 with 0 stars after the isolation cut.
- Fix 1, node-wide CrowdPhot slots: `roman_crowdphot.heavy_slot` (flock on N files in
  `$ROMAN_CROWD_SLOT_DIR`, set by `roman_phot._setup_crowd_slots` before the spawn pool;
  released by the kernel if a worker dies) around CrowdPhot + ePSF rebuild.
  N = `crowd_slots`: k*C + (n-k)*w <= 0.9*M (`--crowdphot-mem` C, default 10 GB until measured;
  `--crowdphot-slots N` overrides, 0 = off). 18 workers / 120 GB / C=10 -> 7 slots.
- Fix 2, measurement: Julia child peak RSS via os.wait4 (`_run_measured`) -> summary
  `crowdphot_julia_rss_mb`, `crowdphot_slot_wait_s`, timing.json stage `crowdphot_julia`.
- Fix 3, report: finds timing files via `exposure_output_dir`; with `--reprocess`, timing older
  than the plan = stale (killed mid-run); writes `retry.txt` (missing + failed) and the resume hint.
- Test job 42860 (cpun-2xlg): report on 42795, lock/RSS unit check, one crowded 1008 exposure
  (visit 0100801001001002003 exp 3, F062) to `_tests/crowd_slots/out`.
- Lesson: run even "small" checks via sbatch; the login node has few resources.
- Test job 42872 (1008 visit 0100801001001002003 exp 3 F062, all 18 SCAs crowded, 7 slots): 33 min,
  no OOM, slot waits 0-634 s. Measured per crowded SCA: Julia child 4.2-5.2 GB, Python worker
  high-water 5.8-13.3 GB -> up to ~18 GB, not 3. `--crowdphot-mem` default set to 16 GB (4 slots
  on an 18-CPU / 120 GB node). SCA 9 still hits the Julia SingularException (item 4, not fixed).
  (42860/42871 were broken test harnesses: stdin script under spawn, wrong output flag.)
- Resume submitted 2026-11-08 21:50 UTC: 102 exposures, CHUNK=2, array 42896 (51 tasks),
  report 42897, run dir _runs/20261108T215031Z, `--reprocess 2026-11-08T06:29:53Z`.
- Not done yet: item 4 (singular seed matrix -> retry with fewer stars; 0 isolated stars ->
  relax the isolation radius), an `{exp}_in_progress` marker.
