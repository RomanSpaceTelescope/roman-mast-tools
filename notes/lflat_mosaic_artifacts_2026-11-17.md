# Why the L-flats don't clean the 1060 mosaics (2026-11-17)

**Question:** the default L-flats (`calib/lflat/`, from 1006 stars) leave SCA-shaped artifacts in
`s3-nexus/scratch2/mosaics/filter_*` (program 1060). Is the flat not good enough? Is it ice?

**Short answer:** neither the L-flat nor ice is the main problem. The artifacts are in the
**background**, and two things the L-flat was never meant to fix put them there:

1. **Additive per-SCA sky pedestals** of ±0.01–0.07 MJy/sr (5–30 % of a 0.13–0.25 MJy/sr sky).
   They are the same in MJy/sr in every filter F062–F184 and stable over the day of 1006.
   A flat is multiplicative and cannot remove them.
2. **The point-source zp correction k** (0.80–1.19 per SCA) is multiplied into the whole image, sky included.
   k is unrelated to the sky response (|r| < 0.2), so it **adds** SCA-to-SCA sky steps
   (F213: 2.8 % → 9.6 % rms).

The mosaics were made with `--sky keep` (`MOSSKY`), so nothing removed either of these.

Ice: 1006 (2026-11-09/10) and 1060 (2026-11-10/11) are about a day apart. At the ~5 nm/day
growth measured in 1043, that is a sub-percent, smooth change, far smaller than what we see.

## What was run

```mermaid
flowchart LR
  M[4 mosaics, 4.8 GB each] -->|SLURM 50854: 16x16 block median| N[binned .npy]
  N --> P1[relative-sky maps]
  S[roman-phot *_summary.csv<br/>1006 + 1060, every exposure] --> R[per exposure: bkg per SCA / median over SCAs]
  R --> A[scatter: raw, x k, x k / L-flat]
  R --> B[corr with k; corr across filters; 1st vs 2nd half]
```

```bash
sbatch --parsable -J binmos -t 01:00:00 -o _scratch/lflat_mosaic_diag/binmos_%j.out \
  --wrap "source ~/env.sh; conda activate roman-mast-tools; python -I _scratch/lflat_mosaic_diag/binmos.py _scratch/lflat_mosaic_diag $M/filter_*/filter_*_bin1.fits"
python -I _scratch/lflat_mosaic_diag/skyresp.py   # login node, reads ~1500 small CSVs
```
(job 50854, default partition and resources.) The scripts are in `_scratch/lflat_mosaic_diag/`, which isn't committed.

How it works: within one exposure the 18 SCAs see nearly the same zodi (the focal plane spans 0.8°), so
`bkg_level_mjysr / median over SCAs` measures each SCA's sky calibration error directly.
Multiplying it by k (and 1/S) shows what the mosaic does to the sky.

## Results

![](figures/lflat_mosaic_1060_relsky_2026-11-17.png)

1060 mosaics, sky / median, ±3 %: steps the size of an SCA and of a dither footprint.

![](figures/lflat_mosaic_sky_diag_2026-11-17.png)

| Test | Result |
|---|---|
| SCA-to-SCA sky rms, as calibrated → × k → × k/S | 1006 F146 8.8 → 12.2 → 12.0 %; F213 2.8 → 9.6 → 9.2 % (all 12 program × filter cases get worse) |
| corr(raw sky pattern, k) | −0.22 … +0.14 |
| Raw pattern, filter vs filter (1006) | r = 0.85–0.99 for F062–F184; 0.4–0.8 for F213 (5× brighter thermal sky dilutes it) |
| Raw pattern, 1st vs 2nd half of 1006 | r = 0.69 (F062) … 0.96 (F213) |
| 1006 vs 1060 | r ≈ 0 (except F213 0.5); 1060's large galaxy contaminates its per-SCA background, so this test can't tell |

## How to improve (in order of payoff)

1. **Remove the additive part from the data, not with the flat.** Re-run 1060 with
   `--sky overlap --sky-anchor plane` (one offset per input SCA from the overlaps; keeps the galaxy,
   unlike `match`). Any sky·(k−1) step is also a constant per input on a smooth sky, so this absorbs it too.
   `overlap-gain --sky-gain-per sca --sky-gain-prior 0.01` if steps remain that scale with brightness.
2. **Fixed within-SCA pattern:** `--selfcal` (needs ≥ 5 distinct pointings per SCA; check 1060's dithers),
   or a pattern measured on 1006 and applied with `--selfcal-from`.
3. **Separate the two flats.** The star L-flat + k describe *point-source* response (they include
   PSF/aperture terms). The sky needs a *sky flat*: fit the same degree-4 surface + per-SCA offset to
   source-masked background in dithered overlaps (sparse fields such as 1006). A tool option could
   apply k/S to sources only, or use a sky flat for the background.
4. Ice is a later-order term here. To test it anyway: fit an L-flat on 1060's own stars (if its dithers
   constrain it) and compare it with 1006.
