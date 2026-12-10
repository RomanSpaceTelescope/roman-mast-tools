# 5σ AB depth near zero pitch (2026-12-01)

Question: aperture-photometry 5σ AB limit for targets at pitch ≈ 0.

Method (login node, no SLURM, ~200 small CSVs):
1. `analysis/backgrounds/wfi_bkg_vs_pitch.csv` (roman-background output, 2026-11-13) → exposures with |pitch| < 1°.
2. For each, roman-phot `summary.csv` → median over SCAs of `depth_ap` / `depth_psf` (rows with empty `depth_flag`);
   duration = `exp_end − exp_start` from `metadata.csv`. zp_ab = 25.31 (all filters).
3. Table saved in `_scratch/depth_zero_pitch.csv`.

```
roman-background CSV ──► |pitch|<1° labels ──► summary.csv depth_ap/psf ──► median per program×filter
```

| filter | 1020 (310 s) ap / psf | 1043 (70 s) ap / psf | 1087 (32 s) ap / psf |
|---|---|---|---|
| F062 | 25.96 / 27.18 | 24.53 / 25.74 | |
| F087 | 25.68 / 26.83 | 24.21 / 25.34 | |
| F106 | 25.63 / 26.73 | 24.22 / 25.30 | |
| F129 | 25.62 / 26.65 | 24.15 / 25.18 | |
| F146 | | 24.93 / 25.89 | 23.98 / 24.64 |
| F158 | 25.59 / 26.51 | 24.13 / 25.06 | |
| F184 | 25.21 / 25.94 | 23.71 / 24.46 | |
| F213 | 24.31 / 24.96 | 23.26 / 23.91 | |

Caveats: wall-clock durations include overheads (not effective exposure time); 1022 at pitch 0 has no depth columns
(processed before depth was added); measured/quoted error ratio 0.83–0.95; aperture depth ≈ 1 mag shallower than PSF depth.

## Depth vs pitch, exposures since 2026-11-17 (added same day)

Source list: roman-phot digest `~/.roman-mast-tools/roman_phot_digest.jsonl` (status ok, `exposure_start` ≥ 2026-11-17, 850 exposures, 760 imaging with depth).
Script `scripts/depth/depth_vs_pitch.py`; SLURM:
`sbatch -p cpun-2xlg -c 8 --mem=16G -t 01:00:00 -J depthpitch --wrap "python scripts/depth/depth_vs_pitch.py --since 2026-11-17 --out <root>/analysis/depth_vs_pitch_2026-12-01"`
(job 69760 failed in plotting on `o.filter`; 69761 OK).

```
digest.jsonl ─► since 2026-11-17 ─► per exposure: metadata.csv (pitch, duration) + summary.csv (depth_ap, unflagged SCAs) ─► CSV + 2 figures
```

![depth vs pitch](figures/depth_pitch/depth_vs_pitch.png)
![scaled to 100 s](figures/depth_pitch/depth_vs_pitch_100s.png)

Latest 1020: 140 exposures, 2026-11-29 13:39–22:28 UTC, pitch −20.5°, 123 s: depth_ap 25.02 (F062), 24.77–24.79 (F087–F158), 24.55 (F184), 24.04 (F213).
Pitch is sampled at only ~5 values (−20.5, −4.8, −2.3, −1.1, +23.5) and each is one field, so field (crowding, sky) is not separated from pitch.
1018 (LMC, F146) at 22.95 is confusion-limited even on SCAs without the `crowded` flag.

## Scaled to 1 h (same day)
depth_1h = depth + 1.25 log10(3600 s / duration) (√N stack of identical exposures; ignores confusion, systematics, and overheads in duration).
F087–F158 aperture 1 h: 26.6 AB (1020, 1043, 1089 agree to ±0.05 at pitch −20.5, −4.8, +23.5); F062 26.85–26.97; F146 27.4–27.8; F184 26.1–26.4; F213 25.8–25.9. PSF ≈ +0.7–1.15 mag. 1018 (LMC) 25.1: confusion.

## Correction: these runs had no aperture correction (same day)
Every exposure since 2026-11-15 was reduced with `--no-stpsf` (watch manifests `phot_args: ["--no-stpsf","--gaia"]`;
`ap_corr` = 1.000 for all sources in all 14 catalogs checked; see notes/ice_v4_scorecard_1043_2026-12-01.md §5–6.1).
So `depth_ap` is the depth of the flux *inside* the 2.5×FWHM aperture, and `depth_psf` is on the same scale (via `psf_flux_scale`).
That note measures flux_aper ~17 % low → total-flux depths are ~0.2 mag brighter (shallower) than all tables above.
1 h total-flux, approx.: F087–F158 aperture ≈ 26.4, PSF ≈ 27.3–27.5 AB. Exact per-filter values need the STPSF EE at 2.5×FWHM (the reruns of the watch, job 69792 on, will have it).

## Versus the pre-flight goal: 27.5 AB, 5σ, 1 h, ~1.5 µm (2026-12-02)
No new runs; arithmetic on the tables above. Total-flux = table − 0.2 mag (missing aperture correction).
- F158 PSF, 1 h, total flux: ≈ 27.3–27.5 (notes estimate); per program: 1020 26.51+1.33−0.2 = 27.6, 1043 25.06+2.14−0.2 = 27.0.
- F146 (wide, centred ~1.46 µm): aperture 1 h 27.4–27.8 → ≈ 27.2–27.6 total; PSF ≈ +0.7–1 mag deeper → ≈ 28+.
- Durations are wall clock (with overheads), so true per-hour-of-exposure depth is somewhat deeper than quoted.
Verdict: at the goal for PSF photometry in F158, at or above it in F146; aperture photometry in F158 (~26.4) is ~1 mag short, as expected for a non-optimal estimator.
Open: rerun with STPSF aperture correction (job 69792 on) and effective exposure time to pin this to ±0.1 mag.
