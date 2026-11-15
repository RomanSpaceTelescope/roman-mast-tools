# CrowdPhot.jl #59 vs the old pin: CrowdPhot ePSF and L-flat, 1006 F106 SCA01 (2026-11-14)

**Written for:** the group, to decide whether to move the CrowdPhot pin from `8aabb6a` to the merged #59 head (`ef2bbbc`).

## Question

Does the newer CrowdPhot.jl release change the photometry, the ePSF, or the large-scale flat for program 1006, F106, SCA01?

## What was run

```mermaid
flowchart LR
  A[L2 exposures<br/>MAST, visit 0100601001001003 tight 49<br/>visit 0100601002001003 wide 44] --> B[roman-phot --crowdphot on<br/>own-ePSF refit, 3000 stars, SNR 50]
  B -->|old pin 8aabb6a| C[experiments/crowd_epsf_movie]
  B -->|new pin ef2bbbc| D[experiments/crowd_epsf_cp59]
  C --> E[roman-lflat fit F106 --flux corrected]
  D --> E
  E --> F[compare flats, scatter, chi2r]
```

Commands (one array task per exposure; `IMG` = `data` or `dumo`):

```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
# Julia project with CrowdPhot at ef2bbbc (setup job)
sbatch slurm/cp59_setup.sbatch                       # job 46385, cpun-2xlg, 4 CPU, 32 GB, 1 h
# tight grid: 49 exposures
IMG=data sbatch --export=ALL slurm/cp59_phot.sbatch  # job 46386 (array 1-49%12), 8 CPU, 64 GB, 6 h, cpun-2xlg
IMG=dumo sbatch --export=ALL slurm/cp59_phot.sbatch  # job 46387
# wide grid: 44 exposures
PFX=0100601002001003 IMG=data sbatch --export=ALL --array=1-44%12 slurm/cp59_phot.sbatch   # job 46523
PFX=0100601002001003 IMG=dumo sbatch --export=ALL --array=1-44%12 slurm/cp59_phot.sbatch   # job 46524
# reruns of the wide exposures that failed (see "Problems" below)
PFX=0100601002001003 IMG=data sbatch --export=ALL --array=26,27,28,32,33,34 slurm/cp59_phot.sbatch   # job 46873
PFX=0100601002001003 IMG=dumo sbatch --export=ALL --array=20,21,30,32,34,38,43,44 slurm/cp59_phot.sbatch   # job 46874
# six L-flats (tight, wide, both x data, dumo) + ePSF comparison, after the reruns
sbatch --dependency=afterok:46873:46874 slurm/cp59_post.sbatch   # job 46875, mem-lg, 8 CPU, 100 GB, 3 h
```

The old full-ramp runs (`experiments/crowd_epsf_movie`) use the same `roman-phot` options, so the only intended change is the CrowdPhot pin.

Changes needed to run #59 through our wrapper (in the experiment's own project only, not in `julia/crowdphot/`):

- `min_iter` and `few_sources` were removed upstream. The wrapper passed them, and the run fell back to the roman-phot pipeline (`MethodError`). Both keys are dropped from `run_crowdphot.jl` in `experiments/crowd_epsf_cp59/julia_project/`. The release stops by its relative `min_growth` rule (default 0.01) instead.
- The fallback is silent in the job exit code, so every log is grepped for `falling back` / `MethodError`. Zero hits in the final runs.

## Problems

- **Wide grid, first attempt (jobs 46523/46524):** 14 tasks failed with out-of-memory kills. The cause was in my job script: a `sed` edit left one line of the `#SBATCH` block without `#`, so Slurm ignored the directives after it and the tasks got default resources. Fixed on line 3 (`# PFX=...`). The 38 data and 36 dumo wide exposures that finished were fine.
- **Reruns (46873/46874):** all 14 completed. The 8 CPU / 64 GB setting was confirmed in `scontrol show job`.
- **Earlier L-flats** (job 46525) used only 38 data and 36 dumo wide exposures. They are superseded by the job 46875 results below.

## Results

### Photometry

- SCA01, F106, tight grid: about 0.2% more sources per exposure with #59 (data median 499.4k → 500.9k; dumo 506.3k → 507.7k). Run time for one exposure (the smoke test, job 46412): 840 s with #59 against 907 s for the old pin. This is one exposure, not a timing study.
- Fallbacks: 0 of 98 tight and 88 wide exposures.

### L-flat (roman-lflat, `--flux corrected`, degree 4, pam on)

| image | grid | exposures | stars (final) | scatter before → after (mmag) | held-out A / B after (mmag) | chi2r |
|---|---|---|---|---|---|---|
| data | tight | 49 | 8936 | 18.2 → 17.7 | 18.7 / 18.8 | 12.5 |
| data | wide | 44 | 9429 | 16.3 → 15.8 | 16.7 / 16.6 | 12.1 |
| data | both | 93 | 17857 | 17.8 → 17.4 | 18.4 / 18.5 | 12.3 |
| dumo | tight | 49 | 8267 | 11.3 → 10.7 | 13.3 / 13.2 | 4.0 |
| dumo | wide | 44 | 8036 | 10.6 → 9.8 | 11.4 / 11.3 | 4.1 |
| dumo | both | 93 | 16002 | 11.2 → 10.6 | 12.8 / 13.0 | 4.0 |

### Flat map comparison: new (#59) minus old (8aabb6a)

Each flat was divided by its median, then the ratio new/old was taken on the SCA01 128×128 grid (`lflat_F106.fits`, extension 1).

![new minus old flat maps](figures/cp59_vs_old_lflat_1006_f106.png)

*Money plot.* Six panels, colour = (new/old − 1) in units of 10⁻³ (±3 scale). Data tight, wide and both are on the top row, dumo below.

| image | grid | exposures old → new | rms diff (1e-3) | peak-to-peak diff (1e-3) | flat p2p old (%) | flat p2p new (%) |
|---|---|---|---|---|---|---|
| data | tight | 46 → 49 | 0.17 | 1.20 | 2.88 | 2.87 |
| data | wide | 41 → 44 | 0.39 | 3.30 | 3.15 | 3.03 |
| data | both | 87 → 93 | 0.13 | 0.90 | 2.73 | 2.73 |
| dumo | tight | 45 → 49 | 0.26 | 1.54 | 2.92 | 2.97 |
| dumo | wide | 41 → 44 | 0.31 | 1.49 | 3.12 | 3.11 |
| dumo | both | 86 → 93 | 0.10 | 0.47 | 2.59 | 2.60 |

## Reading

- The flat shape is unchanged by #59. The rms difference is 0.1–0.4 × 10⁻³, against a flat range of 2.6–3.1%. That is about 1 part in 10³ of the flat amplitude.
- Largest differences are on the wide grid (up to 3.3 × 10⁻³ peak-to-peak for data). The wide grid also has the most exposure-count change (41 → 44), so I can't yet say whether this is #59 or the extra exposures.
- The scatter improves by 0.4–0.8 mmag in every set, and the held-out values move the same way. chi2r is unchanged.

## Caveats

- **Not like-for-like.** The old full-ramp flats used 46/41/87/45/41/86 exposures; the new flats use 49/44/93/49/44/93. The three extra exposures per grid are in the new flats. Part of the flat difference may come from the exposure set, not from #59. The clean test is to refit both with the same exposure list. Not done yet.
- Star-selection differences from the new `min_growth` stopping rule are also possible.
- One SCA, one filter (F106). The other detectors and filters are untested.
- The flat change is far below the ~17 mmag star scatter, so the flat itself is not sensitive to this choice.

## Next

1. Refit the old and new flats on the identical exposure list (the 46/41/87 old-run set, and the common subset) and redo the table.
2. If the difference stays below ~1 × 10⁻³, move the pin to `ef2bbbc` and update `julia/crowdphot/Project.toml` and the two script keys.
3. Tell the CrowdPhot developers that `min_iter` and `few_sources` were removed from `fit_all_stars_simultaneous_multipass` without a deprecation path, which broke our wrapper (see `notes/crowdphot_local_mods_for_devs_2026-11-13.md`).

## Files

- Flats: `experiments/crowd_epsf_cp59/lflat/new_{data,dumo}_{tight,wide,both}/`
- Old flats: `experiments/crowd_epsf_movie/lflat*` and `experiments/crowd_epsf_skip2/lflat/full_*`
- ePSF comparison: `notes/figures/crowd_epsf_cp59_vs_old_1006_f106.{png,csv}`
- Flat comparison figure: `notes/figures/cp59_vs_old_lflat_1006_f106.png`
- Logs: `slurm/_runs/sbatch/cp59_*`, `cp59_post_46875.out`
