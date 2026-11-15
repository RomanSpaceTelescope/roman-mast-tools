# Proposal: good L-flats for 1006 from CrowdPhot on data+dumo — 2026-11-12

**Starting point** (notes/lflat_1006_l4_2026-11-12.md, F213, 53 tight-grid exposures):
aperture + dumo reaches 7.3 mmag after the flat. The PSF flux (CrowdPhot, data or dumo) stalls at 20.4 mmag.
In crowded fields the aperture flux will not hold up. We need a PSF flux that is as stable as the aperture flux.

**Diagnosis.** A PSF flux has two kinds of error. Both can damage an L-flat:
1. *Bright-star mismatch* (psf_gof grows with SNR): the ePSF core is wrong at the 1e-3 level, so the error grows with flux.
2. *ePSF varies with position*: there is one ePSF per SCA, but the true PSF changes across the SCA. The PSF-to-total
   flux ratio then depends on (x, y), **which looks exactly like a flat error**. This is a likely source of the
   left–right F213 gradient.

The plan separates the two before trusting any flat.

```mermaid
flowchart TD
  A[dumo image per exposure] --> B[CrowdPhot with 9-zone ePSF<br/>library built on dumo, 3000 stars]
  B --> C[per star: flux_psf_dumo, flux_aper_dumo, gof]
  C --> D[isolated stars: r = aper/psf<br/>fit r x,y per SCA = PSF-aperture map]
  D --> E[psf_dumo_corr = flux_psf_dumo x r x,y]
  E --> F[roman-lflat fit --flux psf_dumo_corr<br/>SNR 50-500, gof cut]
  F --> G{scatter close to aper_dumo 7.3 mmag?<br/>flat equal to aper_dumo flat?}
  G -->|yes| H[run all 8 filters, wide + tight grid]
  G -->|no| I[go back to the ePSF: more zones, wings]
```

## Step 0 (amended): F106, SCA01 only, before scaling up

What already exists (notes/crowd_epsf_dumo_1006_f106_2026-11-12.md):
- CrowdPhot ePSF on **data and dumo** for **one** exposure (visit 0100601001001003, exp 1, SCA01; 300 vs 3000 stars).
  This compares the ePSF *shape* only. The dumo − data difference is in the core, ~1e-3.
- The 49-exposure "movie" run on data (`slurm/crowd_epsf_movie_1006.sbatch`, job 45799) **failed**: all 49 tasks
  stopped at the MAST search ("query_criteria returned 0 rows" for `visit_id 0100601001001003`, the 16-digit id; the
  working single-exposure run used the 19-digit `0100601001001003001`). No outputs exist.

What is missing: the 49 exposures on **both data and dumo**, and any test of **flux** repeatability (the thing an L-flat needs).

| 0a | `slurm/crowd_epsf_movie_1006.sbatch` with `--crowdphot-image dumo`, output `experiments/crowd_epsf_movie/dumo/` (array 1-49%12, 8 CPU, 64 G, 6 h, cpun-2xlg) | fix the visit id first; run both data and dumo |
|---|---|---|
| 0b | match stars across the 49 exposures; repeat scatter vs SNR for flux_psf / psf_dumo / aper / aper_dumo | does dumo + 3000-star ePSF remove the bright-star rise (error 1)? |
| 0c | ratio aper/psf vs (x, y) on SCA01, data vs dumo; ePSF stability through the movie | is there a position dependence (error 2) inside one SCA? |
| 0d | `roman-lflat fit` restricted to SCA01 for each flux | the single-SCA L-flat and its scatter, PSF vs aperture |

Go / no-go: if psf_dumo on SCA01 gets within ~1.5× of aper_dumo's scatter and has no SNR rise, continue to the steps below.
If not, fix the ePSF first (spatially varying ePSF in CrowdPhot: check whether it supports one).

## Steps after step 0 (F213 first, then F184; the other six filters after dumo reprocessing)

| # | What | Why | Cost |
|---|---|---|---|
| 0 | Reprocess the 53 tight-grid F213 exposures: `--crowdphot on --crowdphot-image dumo --crowdphot-epsf-stars 0` and the 9-zone ePSF library (`roman_epsf_lib`) built on dumo | removes error 2 at the source; 3000 stars give a stable core (EE50 dumo−data gap went from 0.032 to 0.007 px) | `roman-phot-batch` array, about 1 night |
| 1 | `roman-lflat fit --flux psf_dumo --snr-max 500 --gof-max <p90>` | checks how much of the 20.4 mmag comes from error 1 alone | 1 job, mem-lg 100 G |
| 2 | Per SCA, fit an aperture/PSF ratio map r(x,y) (degree 2) on isolated stars | measures error 2 directly; if the map has the left–right gradient, the gradient was not a flat error | new `roman-lflat psfcorr` subcommand |
| 3 | `--flux psf_dumo_corr` = psf_dumo × r(x,y) | a PSF flux tied to the aperture scale | 1 job |
| 4 | Acceptance: the flat must agree with the `aper_dumo` flat to < 0.3 % rms; split-half and `--degree 2/3/4` stable; `--zp exposure` makes no difference | proves the flat is real and independent of the flux method | 4 small jobs |
| 5 | Extend to F184, then the other filters after the dumo rerun; add the wide grid for leverage across SCAs | | |

## Money plots to make
- scatter vs SNR for psf / psf_dumo / psf_dumo_corr / aper_dumo (the floor should become flat)
- r(x,y) maps per SCA next to the L-flat model (same colour scale)
- psf_dumo_corr flat minus aper_dumo flat, focal-plane view

## Risks
- r(x,y) comes from isolated stars only; in very crowded SCAs it is noisy. Fall back to a degree-1 map or borrow it from the same SCA in a sparser exposure.
- If the 9-zone ePSF already removes the gradient, step 2 shows r flat, and that is the result.
