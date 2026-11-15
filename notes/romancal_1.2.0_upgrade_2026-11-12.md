# romancal 1.1.0 -> 1.2.0 (2026-11-12)

**Written for:** whoever next touches the env or `roman-l1-batch`.

```
pip install -U romancal==1.2.0   (in place; ~/.conda/envs/roman-mast-tools)
   moved: roman_datamodels 1.2.0, rad 1.2.1, stcal 1.21.0, stpipe 2.0.0, drizzle 3.0.0, photutils 3.1.1, tweakwcs 0.9.3
pyproject.toml / environment.yml: romancal>=1.2.0, roman_datamodels>=1.2.0, rad>=1.2.1
pytest tests: 23 passed; module imports ok (the repo has its own drizzle code, so drizzle 3 is not used)
```

## Smoke test: one 1006 F106 WFI01 ramp through roman-l1-batch

`sbatch slurm/romancal_120_smoke.sbatch` (4 CPUs, 48 GB, 2 h, cpun-2xlg): `roman-l1-batch plan --program 1006
--visit-id 0100601001001003001 --filter F106 --scas 1 --include-mast-l2 --limit 1 --force --skip source_catalog,tweakreg`,
then `run`, `report`. Output root `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/romancal_120_smoke`.

| job | result |
|---|---|
| 45849 | plan failed: whole-program MAST query -> InvalidQueryError (MAST, not romancal). Narrow with `--visit-id`. |
| 45852 | pipeline ran 20 min, then save failed: `wfi_acm_z_defocus_size` required (nothing written) |
| 45854 | after adding that key: `bam` required |
| 45857 | after `_fill_missing_keys` (defocus size + 4 ref_file keys): `_cal.asdf` and `_wcs.asdf` written |

Not yet checked: `source_catalog`/`tweakreg` saving under 1.2.0 (skipped in the last run; the first run spent
20 min in PSF photometry on 142k sources), and `_cal` values against MAST's L2.

## `--skip-resultants N` (2026-11-13)

`roman-l1-batch plan|calibrate --skip-resultants N` flags the first N resultants DO_NOT_USE (DQInitStep by hand, `groupdq[:N] |= 1`,
pipeline `dq_init` skipped; recipe from a colleague, `|=` instead of `+= 1`). Use a separate `--output-root`.
Test job 46006 (`slurm/romancal_skip2_test.sbatch`, same ramp as the smoke test, `--skip source_catalog,tweakreg`): 1.9 min, 2.7 GB.
Versus the full-ramp `_cal` (good pixels, 95 %): median rate 0.6596 -> 0.6694 DN/s (+1.5 %, the sky), bright pixels (>50 DN/s) ratio 1.0005,
error x1.18, robust sd of the pixel difference 0.078 DN/s.

### Trap: `dumo` ignores the dropped resultants (found 2026-11-13)

`romancal.ramp_fitting.ramp_fit_step.slopes_uniform_weights` weights every resultant ("all flags ... will be ignored"), so with the first
2 resultants flagged DO_NOT_USE only `data` drops them; `data + dumo` stayed the full-ramp slope (test job 46006: corr(dumo, data_full - data_skip2)
= 0.96, robust sd of dumo 0.072 vs 0.007 DN/s). `roman_l1_batch._drop_resultants_from_dumo` swaps in the same formula over resultants N.. only
(zero weights for the dropped ones; refpix keeps its own copy). Test job 46041 (`experiments/romancal_skip2b_test`): dumo robust sd 0.0038, corr 0.12,
sky of data+dumo 0.6695 = data 0.6694.

## Rerun of the 1006 F106 SCA01 close dithers with the first 2 resultants dropped (2026-11-13)

```mermaid
flowchart LR
  A[skip2_plan 46050<br/>2 manifests: tight 49, wide 44 visits] --> B[skip2_l1 46051<br/>roman-l1-batch run, array 0-92%20<br/>--skip-resultants 2, no source_catalog/tweakreg]
  B --> C[skip2_phot data 46052 / dumo 46053<br/>roman-phot --l2-dir, CrowdPhot own-ePSF, array 1-93%12]
  C --> D[skip2_post 46054: roman-lflat x12, 3 movies,<br/>EE50 full vs skip2]
```
Driver `bash slurm/skip2_submit.sh`. Roots under `experiments/crowd_epsf_skip2/` (`l2root`, `data`, `dumo`, `lflat/<tag>_<img>_<set>`, `lists`).
L-flat sets: tight (49), wide (44), both; skip2 and full-ramp (`crowd_epsf_movie`), each for data and dumo.
Caveat: no tweakreg, so the L2 WCS is the guide-star WCS; `roman-lflat` matches stars within 0.2" - check the star counts against the full-ramp fits (8.9k / 8.5k stars on the tight grid).

### Results of the skip2 rerun (read from `lflat/<tag>_<img>_<set>/lflat_F106.json`, 2026-11-13)

Jobs 46050-46054 all produced output (93 `_cal.asdf`; 12 L-flat folders). `rstd` = robust scatter of a star's repeat measurements
before the fit (mmag); `chi2r` = reduced chi-square of the fit; `n_star` = stars matched in at least 2 exposures.

| set | image | exposures (full / skip2) | n_star full -> skip2 | rstd before, full -> skip2 | chi2r full -> skip2 |
|---|---|---|---|---|---|
| tight | data | 46 / 47 | 8841 -> 7288 | 18.1 -> 9.8 | 12.4 -> 2.8 |
| tight | dumo | 45 / 45 | 8020 -> 7227 | 11.1 -> 9.9 | 3.9 -> 2.9 |
| wide  | data | 41 / 39 | 8444 -> 4465 | 16.3 -> 9.2 | 12.1 -> 2.9 |
| wide  | dumo | 41 / 37 | 7138 -> 4088 | 10.7 -> 9.1 | 4.2 -> 2.8 |
| both  | data | 87 / 86 | 17267 -> 11828 | 17.9 -> 9.8 | 12.4 -> 2.8 |
| both  | dumo | 86 / 82 | 14939 -> 11536 | 11.1 -> 9.9 | 4.0 -> 2.9 |

What it says:
- Dropping the first 2 resultants roughly halves the data-image scatter (18 -> 9.8 mmag) and brings chi2r from ~12 to ~2.8. The full-ramp `data` was the worst of the four; skip2 `data` is now as good as dumo, which gains only ~1 mmag.
- After the L-flat fit, skip2 reaches 9.1 mmag (both) and 8.1 mmag (wide); the fit improves things by ~0.7 mmag (tight/both) and ~1 mmag (wide).
- Cost: fewer stars. Tight lost 18 % (data), wide lost 47 %. This is the caveat from above: no tweakreg, so the guide-star WCS only matches within 0.2" for some of the wide dithers. The wide set, with its larger offsets, suffers most. skip2 also has a few missing exposures in dumo (82 vs 86 in `both`).
- The full-ramp tight fit is 8.9k stars, as expected; the skip2 tight fit finds 7.3k.

Not done: tweakreg on the skip2 L2 to recover the wide-set stars; the EE50 comparison and the three movies were not inspected.
