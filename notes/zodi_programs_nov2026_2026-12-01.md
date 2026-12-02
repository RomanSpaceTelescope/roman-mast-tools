# Which November 2026 programs point at the faintest zodiacal sky? (2026-12-01)

Input: roman-phot digest (`~/.roman-mast-tools/roman_phot_digest.jsonl`), status ok, exposure_start 2026-11-01 → 2026-12-01: 5853 exposures, 4857 imaging with a zodipy value.
Per exposure: `metadata.csv` (ecl lat/lon, pitch, `zodi_exp_mjysr` = zodipy, `bkg_over_zodi_exp`) + `summary.csv` (`depth_ap`).
`zodi_rel` = zodi / 2nd percentile of zodi in the same filter (removes the filter dependence).

```
digest ─► Nov exposures ─► metadata.csv + summary.csv (32 threads) ─► per-exposure CSV ─► per-program medians, 2 figures
```

Command (SLURM job 69806, 44 s):
`sbatch -p cpun-2xlg -c 16 --mem=32G -t 02:00:00 -J zodiprog --wrap "python scripts/depth/zodi_programs.py --since 2026-11-01 --until 2026-12-01 --out /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/analysis/zodi_programs_2026-11"`
Outputs: `zodi_programs.csv` (per program), `zodi_programs_exposures.csv`, `zodi_vs_ecllat.png`, `zodi_skymap.png`.

![zodi vs ecliptic latitude and pitch](figures/zodi_nov/zodi_vs_ecllat.png)
![sky map](figures/zodi_nov/zodi_skymap.png)

## Result
Minimum-zodi programs (zodi_rel ≤ 1.05, |β| ≳ 80°, near the ecliptic poles): 1033, 1084, 1037 (NEP, β = +83.7°), 1042, 1096 (β = +87.5°), 1028 (β = +83.7°), 1024 (SEP, β = −79.8°, LOLO lamp data: sky/zodi meaningless).
Within 10 %: 1023 (multi-filter, β = −74.5°), 1087, 1040, 1043, 1018/1006 (LMC, β ≈ −86°, but sky/zodi ≈ 2.7: Galactic/LMC light), 1013, 1007, 1089, 1016.
High zodi: 1020 (β ≈ −8°, 3.8×), 1049 (β = −9°, 3.7×), 1019 (2×), 1055 (1.6×).
Above |β| ≈ 60° zodi is within ~20 % of the minimum; pitch matters less (sky/zodi measured 1.4–1.8 for clean fields).

## Calibration state of these outputs (checked per program, first + last exposure)
- WFI zp correction (`wfi_zp_correction_2026-11-06.ecsv`, +0.07…+0.26 mag by filter) is applied from ~2026-11-07 on; exposures reduced before that (1016, 1033, 1040, 1084, 1087, early 1020/1028/1037/1042/1043/1089) have zp_ab = 25.315 and no correction.
- From 2026-11-15 to 12-01 the watch ran `--no-stpsf` (no aperture correction, ~0.2 mag too deep).
- Zodi ranking uses zodipy only and is not affected. `sky_over_zodi` and depths are: mixed conventions.

## Depth of PID 1023 after 2026-11-07 (fully calibrated: zp table + STPSF ap_corr 1.14 (F062) … 1.30 (F213))
Two fields: F146 at β = −75.5° (262 exp, 196 s) and F062–F213 at β = +54.8°, pitch −22° (12–24 exp each, 174 s). (Figure title says β −74.5°: that is the program median.)
5σ aperture / ePSF depth per exposure → scaled to 1 h (+1.25 log10(3600/t)):
F062 25.38/26.51 → 27.02/28.16; F087 25.08/26.18 → 26.72/27.82; F106 25.06/26.13 → 26.71/27.77; F129 25.03/26.04 → 26.68/27.68;
F146 26.06/27.04 → 27.64/28.62; F158 25.02/25.92 → 26.66/27.57; F184 24.81/25.55 → 26.46/27.19; F213 24.07/24.72 → 25.72/26.37.
F146 at fixed time tracks measured sky (0.13→0.7 MJy/sr: 25.75→24.9 per 100 s). F213 sky = 12× zodi (thermal).
![1023 depth](figures/zodi_nov/depth_1023.png)

## 1023 is a stray-light test (user) → PID 1043 EP5 instead
Candidates after 11-07 checked for STPSF ap_corr in point_sources.csv: 1007 and 1089 = 1.00 (no ap corr); 1043: 66 exposures on 2026-11-11 with ap_corr (11-15 and 11-18 visits: none, excluded).
1043 EP5 11-11: β = +65.6°, pitch −2.0°, zodi 1.03–1.12× minimum, zp table on (F062 dmag 0.177), ~70 s.
5σ aperture / ePSF, one exposure → 1 h:
F062 24.63/25.79 → 26.77/27.93; F087 24.32/25.44 → 26.46/27.58; F106 24.32/25.42 → 26.47/27.56; F129 24.29/25.32 → 26.44/27.47;
F146 25.03/26.02 → 27.23/28.21; F158 24.26/25.20 → 26.40/27.34; F184 23.84/24.60 → 25.98/26.74; F213 23.34/24.00 → 25.49/26.14.
Exposure-to-exposure scatter 0.006–0.011 mag. F213 sky = 14.6× zodi (thermal).
![1043 EP5 depth](figures/zodi_nov/depth_1043_ep5.png)
