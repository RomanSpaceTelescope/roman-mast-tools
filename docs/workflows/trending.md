# Workflow: photometric trends in a revisited field

Is the throughput of each filter stable from one visit to the next? For
programs that return to the same field (the 1043 ice monitor: per pass one
visit per filter, 4 back-to-back exposures, same pointing and roll), run
photometry on every visit, merge, and trend. Real 1043 EP3 data, passes 1–4
(2026-09-28 to 10-03), SCAs 1 and 10, filters F062/F158/F184/F213.
Catalog-level steps re-run on 2026-10-07 with identical results; pass 4 of
F158/F184/F213 added on 2026-10-11 (64 exposures, catalog with
`--max-sources 0`). Reference:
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
roman-trend /data/phot/01043 --drop-exposures F062:1 --cell 512
```

6 s. Three things come out.

**Repeatability of back-to-back exposures** (with every exposure; passes
1–3 only, before pass 4 was added):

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
`--drop-exposures F062:1` leaves exposure 1 of every F062 visit out (the
other filters keep theirs); the F062 floor falls from 36.4 to 17.5 mmag and
its exposure zp rms from 32.9 to 1.4 mmag. Dropped exposures leave the
repeatability tables and the trend but stay in `01043_repeat_exposures.*`,
marked. `--max-zp-offset 20` instead drops only the visits where exposure 1
is more than 20 mmag off (3 of 4 here); dropping it every time keeps the
epochs comparable.

**Trend vs the first pass** (`01043_trend.csv`, `01043_trend.png`):

<p align="center"><img src="../img/trend_1043.jpg" width="560" alt="1043 trend per filter"></p>

| filter | P2 (+0.8 d) | P3 (+1.5 d) | P4 (+5.2 d) |
|---|---|---|---|
| F062 | +0.53 ± 0.18 % | +0.88 ± 0.13 % | +1.08 ± 0.13 % |
| F158 | −0.01 ± 0.04 % | −0.05 ± 0.06 % | +0.22 ± 0.05 % |
| F184 | −0.17 ± 0.06 % | −0.33 ± 0.03 % | −1.04 ± 0.03 % |
| F213 | −0.12 ± 0.03 % | −0.37 ± 0.06 % | −0.99 ± 0.03 % |

- F184 and F213 lose ~0.35 % in 1.5 days and ~1 % in 5.2 days, at every
  magnitude and on both SCAs (P4: F184 −0.98 / −1.10 %, F213 −1.04 /
  −0.95 % on SCA 1 / 10), with an unchanged PSF (EE80 within 0.02 px) and
  background: that looks like throughput.
- The F062 "brightening" depends on magnitude (+1.6 % at mag 20, +0.5 % at
  23) and the reference pass is still slightly broad, so it is probably PSF
  width in a fixed aperture, not throughput.
- F158 P4 reads +0.22 %, all of it on SCA 1 (+0.41 % vs +0.02 % on SCA 10).
- `--cell 512` maps the change on 512-px cells (~27 good stars each). The
  only cell beyond 5σ is F158 P4, SCA 1 cell (3, 5): +0.58 % vs the field.
  `--region 10:1024:2048:1024:2048` trends one box.

**Trend by stellar colour.** A filter's median mixes stars of every colour.
By default the stars get a colour from their bluest and reddest filter
(here F062 − F213; 3333 of the 4854 trend stars have one with an error
< 0.05 mag, the rest are red stars too faint in F062) and are split into
three groups of equal size. `01043_population.png` shows who they are: the
colour-colour diagram is a clean stellar locus, F062 − F213 follows Gaia
G − RP with a 0.21 mag scatter, and the blue third is about 0.8 mag
brighter in F213 than the rest. The change per group (`01043_trend_color.png`)
at P4:

| filter | blue third | middle | red third | colour term (% per mag) |
|---|---|---|---|---|
| F062 | +1.13 ± 0.14 % | +0.61 ± 0.14 % | +1.60 ± 0.15 % | +0.01 ± 0.04 |
| F158 | +0.22 ± 0.06 % | +0.24 ± 0.06 % | +0.19 ± 0.06 % | −0.02 ± 0.02 |
| F184 | −1.03 ± 0.04 % | −1.01 ± 0.04 % | −1.08 ± 0.04 % | −0.04 ± 0.02 |
| F213 | −0.94 ± 0.04 % | −0.98 ± 0.04 % | −1.05 ± 0.05 % | −0.03 ± 0.02 |

<p align="center"><img src="../img/trend_color_1043.jpg" width="560" alt="1043 change by magnitude and colour group, pass 4"></p>

- The F184 and F213 losses are grey: red stars fade at most ~0.1 % more
  than blue ones across 2.5 mag of colour (2σ).
- F062 is not grey. At the same F062 magnitude the red third gained ~1 %
  more than the blue and middle thirds (above), which agree with each
  other; the blue stars, being the bright ones, carry the magnitude
  dependence. The straight-line colour term misses this (the blue stars'
  magnitude effect cancels it), which is why
  `01043_trend_color_mag.png` plots change vs magnitude per group. A PSF
  that narrowed after the reference pass (EE80 1.90 → 1.83 px) gains more
  aperture flux for red stars, whose F062 PSF is broader; that fits.
- `--color gaia` uses only the ~1100 Gaia-matched (bright) trend stars;
  `--color F158-F213` spans only ~0.2 mag of colour, so its colour term is
  noisy (± 0.2 % per mag). A wide colour baseline works best.

For an interactive version, open `notebooks/photometry_trending.ipynb` and
set `PROGRAM_DIR` in its first cell.

All eight filters, data + dumo photometry and an ice model fitted to the
trend (growth rate per SCA and cell): [ice.md](ice.md).

## Things to know

- Trends need the **same pointing and roll** in every epoch, as in 1043.
  Dithered programs mix detector position into the change.
- Without `crds`, every `zp_ab` is 27.5. Trends are relative, so they still
  work; absolute fluxes and colours do not.
- `--epoch-by day` groups by calendar day instead of pass.
