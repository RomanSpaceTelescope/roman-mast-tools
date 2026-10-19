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

## 5. Several execution plans and a roll change (1043 EP3 + EP4)

On 2026-10-18 1043 moved on to execution plan 4. Each EP4 pass opens with
one extra F062 visit of a single exposure (observation 1), then the usual
eight filters at 4 exposures each (observations 2–9, so the observation
numbers are one higher than in EP3). Pass 1 kept the EP3 roll (PA_V3
276.65); pass 2, an hour later, had to use PA_V3 250.88 because the old
roll was no longer available, and the V1 pointing moved 0.25°. This can
happen again every ~30 days. Real data below: EP3 passes 1, 3–6 and EP4
passes 1–2, SCAs 1 and 10, exposures 2–3 of every visit, all 8 filters
(112 exposures; roman-phot ~3.7 min per visit with 1 worker).

**Pick the visits.** The visit-ID options (`--execution-plan`, `--pass`, …)
must all match, so they can't say "all of EP3 plus pass 1 of EP4".
`--select` can (repeat it for a union), and `--exclude` drops a visit:

```bash
# old roll only: all of EP3 + EP4 pass 1, without EP4's single-exposure F062 visit
roman-catalog /data/phot/01043 --select EP3 --select "EP4 P1" --exclude "EP4 O1" --list
roman-catalog /data/phot/01043 --select EP3 --select "EP4 P1" --exclude "EP4 O1" --max-sources 0
# both rolls in one catalog (matching is on the sky, so the roll doesn't matter here)
roman-catalog /data/phot/01043 --select EP3 --select EP4 --exclude "EP4 O1" --max-sources 0
```

`--list` now shows EP, pass, observation and PA_V3 of each exposure and
warns when a selection spans two rolls. Old roll: 96 exposures, 19,647
sources, 11 s; both rolls: 112 exposures, 24,192 sources.

**Trend through the roll change.** Nothing new to type: `roman-trend`
reads PA_V3 and the pointing of every exposure and splits the epochs into
segments (`01043_segments.csv`):

```bash
roman-trend /data/phot/01043 --cell 1024        # --segments auto (default)
```

```
 epoch    pa_v3_deg  v1_ra_deg  v1_dec_deg  segment
 EP3 P1    276.649    293.836     45.957       1
 ...
 EP4 P1    276.649    293.836     45.957       1
 EP4 P2    250.881    294.157     45.853       2
```

Segment 2 is trended against EP4 P2, star by star on the SCA it falls on
now, and stitched to segment 1 at EP4 P1: per filter, SCA and cell, its
changes are shifted by the stitched change at EP4 P1, whose error is
added. That rests on one assumption: passes 1 and 2, taken back to back,
see the same ice. EP4 P2 itself then gets no trend point (it would just
repeat EP4 P1), so the stitched trend gains its first new-roll point
from the next pass.

Why not compare each star with itself across the roll? The stars moved
~1250 px on the detectors (most stay on SCA 1 or 10, at other pixels).
With `--segments none` (the old behaviour) the EP4 P2 point per SCA jumps
by up to 2 % from EP4 P1, an hour earlier, with opposite signs on the two
SCAs, while the whole field barely moves:

| filter | SCA | EP4 P1 | EP4 P2, `--segments none` | EP4 P2, stitched |
|---|---|---|---|---|
| F129 | 1 | +3.53 % | +1.50 % | (= EP4 P1) |
| F129 | 10 | +3.90 % | +5.18 % | |
| F158 | 1 | +4.08 % | +2.69 % | |
| F158 | 10 | +2.88 % | +4.22 % | |
| F213 | 1 | −3.09 % | −4.67 % | |
| F213 | 10 | −3.61 % | −2.47 % | |

That is the change across each SCA (ice that has built up unevenly, flat
field), not throughput over an hour. Star by star (mag errors < 5 mmag),
the same stars agree to 7–12 mmag between EP3 P6 and EP4 P1 at the same
pixels (F129–F213), but only to 21–28 mmag between EP4 P1 and EP4 P2.
`01043_segment_links.csv` keeps this check per filter: across the link,
the common stars' median changes by +2.4 to +5.5 mmag (F087–F213; F062
−13 mmag) with a per-star scatter of 24–34 mmag. The stitch doesn't use
it.

Stitched trend vs EP3 P1 (whole field, ePSF fluxes), through EP4 P1 at
+20.1 days: F087 +5.6 %, F106 −0.6 %, F129 +3.7 %, F146 +1.7 %, F158
+3.5 %, F184 −1.6 %, F213 −3.4 %. The stitched table keeps the usual
columns plus `segment`, `seg_ref_epoch`, `link_epoch`, `link_mmag`,
`link_err_mmag`, and `ref_epoch` stays EP3 P1, so fits over time (the
ice model of PR #157) read it as before: on `--flux aper_dumo` it gives
4.4 ± 0.4 nm/day for the field (SCA 1 5.0, SCA 10 4.3). From the
old-roll catalog alone it gives 4.8 ± 0.5: adding the new-roll exposures
to the catalog moves the old trend points by ≤ 0.03 % (it changes which
detections match), and that fit (χ²ᵣ ~500) is sensitive to it.

- To say where a roll changed, or tie to another epoch:
  `--segments "EP4 P2=EP4 P1"`. The tool warns when a link is more than a
  day from the segment it ties (anything that changed in between ends up
  in the stitch).
- Each stitch adds the link's error to every later point.
- `--drop-exposures "EP4 O1"` takes the same visit specs, if the F062
  settling visit is in the catalog.
- The notebook does the same (section 3a, `SEGMENTS = 'auto'`).
All eight filters, data + dumo photometry and an ice model fitted to the
trend (growth rate per SCA and cell): [ice.md](ice.md).

## Things to know

- Trends need the **same pointing and roll** within each segment. A roll
  or pointing change starts a new segment, which is stitched to the one
  before (section 5). Dithered programs mix detector position into the
  change.
- Without `crds`, every `zp_ab` is 27.5. Trends are relative, so they still
  work; absolute fluxes and colours do not.
- `--epoch-by day` groups by calendar day instead of pass. Two rolls on one
  day (1043 EP4 passes 1 and 2) then share an epoch; the tool warns.
