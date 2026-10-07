# Workflow: photometric trends in a revisited field

Is the throughput of each filter stable from one visit to the next? For
programs that return to the same field (the 1043 ice monitor: per pass one
visit per filter, 4 back-to-back exposures, same pointing and roll), run
photometry on every visit, merge, and trend. Real 1043 EP3 data, passes 1–4
(2026-09-28 to 10-03), SCAs 1 and 10, filters F062/F158/F184/F213.
Catalog-level steps re-run on 2026-10-07 with identical results. Reference:
[program-tools.md](../reference/program-tools.md).

```
roman-phot (every visit)  → exposures/<exp_label>/
roman-catalog             → catalog/01043_detections.csv
roman-catalog-plots       → analysis/catalog_plots/   (depth, repeatability, Gaia check)
roman-trend               → analysis/trend/           (repeatability + trend per filter, SCA, cell)
```

## 1. Photometry of every visit

```bash
# one visit = one filter; repeat per pass and observation (--scas to limit)
roman-phot --program 1043 --execution-plan 3 --pass 1 --observation 8 --no-zoo
```

52 exposures here. On a cluster, `slurm/submit.sh --program 1043` runs them
as a job array ([slurm/README.md](../../slurm/README.md)).

## 2. One catalog, every source kept

```bash
roman-catalog /data/phot/01043 --execution-plan 3 --max-sources 0
```

`--max-sources 0` matters: the default keeps only the 10,000 brightest
sources, which removes most of the stars a trend needs. Check
`catalog/01043_exposures.csv` first: every 1043 EP3 exposure recovered
≥ 82 % of Gaia stars with offsets ≤ 13 mas, so the WCS is good enough to
merge.

## 3. Optional: catalog diagnostics

```bash
roman-catalog-plots /data/phot/01043
```

Hess and colour-colour diagrams, number counts, depth (SNR 5 and 10
crossings), repeatability, and Roman − Gaia RP. Seconds; no MAST.
Re-run on 1062 on 2026-10-07: 4 s, numbers identical to PR #39.

## 4. The trend

```bash
roman-trend /data/phot/01043 --max-zp-offset 20 --cell 512
```

4 s. Two things come out.

**Repeatability of back-to-back exposures** (`01043_repeat_filters.csv`):

| filter | per-star floor (mmag) | expected from errors | faint pull σ | exposure zp rms (mmag) |
|---|---|---|---|---|
| F062 | 36.4 | 9.9 | 1.37 | 32.9 |
| F158 | 13.0 | 9.2 | 1.23 | 0.6 |
| F184 | 12.7 | 10.0 | 1.15 | 0.7 |
| F213 | 11.5 | 10.0 | 1.09 | 0.6 |

Apart from F062, exposures repeat to ~12 mmag per star and < 1 mmag per
exposure. F062 is the first visit after the slew. In 3 of 4 passes its
exposure 1 sits 54–86 mmag faint with a broader PSF (EE80 2.0–2.25 px vs
1.8–1.9), which looks like the telescope still settling.
`--max-zp-offset 20` drops such exposures from the trend (only from the
trend; they stay in the repeatability table).

**Trend vs the first pass** (`01043_trend.csv`, `01043_trend.png`):

<p align="center"><img src="../img/trend_1043.jpg" width="560" alt="1043 trend per filter"></p>

| filter | P2 (+0.8 d) | P3 (+1.5 d) | P4 (+5.2 d) |
|---|---|---|---|
| F062 | +0.50 ± 0.16 % | +0.88 ± 0.13 % | +1.08 ± 0.13 % |
| F158 | −0.01 ± 0.04 % | −0.05 ± 0.06 % | – |
| F184 | −0.17 ± 0.06 % | −0.33 ± 0.03 % | – |
| F213 | −0.12 ± 0.03 % | −0.37 ± 0.06 % | – |

- F184 and F213 lose ~0.35 % in 1.5 days at every magnitude and on both
  SCAs, with an unchanged PSF and background: that looks like throughput.
- The F062 "brightening" depends on magnitude (+1.6 % at mag 20, +0.5 % at
  23) and the reference pass is still slightly broad, so it is probably PSF
  width in a fixed aperture, not throughput.
- `--cell 512` maps the change on 512-px cells (~25 good stars each); no cell
  stood out beyond 5σ. `--region 10:1024:2048:1024:2048` trends one box.

For an interactive version, open `notebooks/photometry_trending.ipynb` and
set `PROGRAM_DIR` in its first cell.

## Things to know

- Trends need the **same pointing and roll** in every epoch, as in 1043.
  Dithered programs mix detector position into the change.
- Without `crds`, every `zp_ab` is 27.5. Trends are relative, so they still
  work; absolute fluxes and colours do not.
- `--epoch-by day` groups by calendar day instead of pass.
