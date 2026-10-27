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

## 6. Every ~30 days: the recipe for the next roll change

1043 will keep changing roll about once a month, and each time the plan
so far has been: pass 1 of the new execution plan at the old roll, the
next passes at the new one. Nothing in the trend has to be edited for
that; re-run the same three steps with the new plan added.

```bash
# 1. photometry of the new passes (one call per pass and filter; or slurm/submit.sh)
roman-phot --program 1043 --execution-plan 5 --pass 1 --optical-element F158 --no-zoo
# 2. one catalog over every plan; drop each plan's single-exposure F062 settling visit
roman-catalog /data/phot/01043 --select EP3 --select EP4 --select EP5 \
    --exclude "EP4 O1" --exclude "EP5 O1" --max-sources 0
# 3. the trend: segments found from PA_V3 / V1, stitched at the pass before each change
roman-trend /data/phot/01043 --cell 1024
roman-trend /data/phot/01043 --cell 1024 --stitch stars --out-dir /data/phot/01043/analysis/trend_stars
```

**Steps 2 and 3 in one go, without redoing the old passes.** Once the
catalog exists, `--update-catalog` adds only the new exposures to it
(`roman-catalog --update`: old sources keep their IDs, the selection is the
one stored with the catalog) and then runs the trend:

```bash
# a new pass of a plan already in the selection
roman-trend /data/phot/01043 --update-catalog --cell 1024 --stitch stars
# a new execution plan: give the whole selection once (it replaces the stored one)
roman-trend /data/phot/01043 --update-catalog --cell 1024 --stitch stars \
    --catalog-args "--select EP3 --select EP4 --select EP5 --exclude 'EP4 O1' --exclude 'EP5 O1'"
```

`roman-catalog /data/phot/01043 --update --list` shows beforehand which
exposures are new, changed (`roman-phot` re-run) or would be dropped. See
[the reference](../reference/program-tools.md#roman-catalog-one-catalog-per-program)
for what an update keeps and how it differs from a rebuild.

Then check three files before trusting the plot:

- `01043_segments.csv`: one new segment per roll change, starting at the
  first pass at the new roll. If a pass mixes two rolls (`pa_range_deg`
  > 0), split the epochs with `--epoch-by visit`.
- `01043_segment_links.csv`: `link_gap_days` should be ~0.04 (the old-roll
  pass right before). If a plan starts straight at a new roll, the link is
  the previous plan's last pass, days earlier: the tool warns, and
  whatever changed in between is lost into the stitch (no fix for that
  yet). With `--stitch stars`, `n_carried` says how
  many of the new segment's stars were measured at the link.
- The plot: one line per SCA through the roll change, the first pass at
  the new roll drawn hollow on top of the link pass (it repeats the link
  by construction and is not in `trend.csv`).

**Two ways to stitch.** `--stitch region` (default) shifts the new
segment's trend per filter and region (field, SCA, cell) by that region's
stitched change at the link. `--stitch stars` takes the stars seen on both
sides of the roll change and carries each through on its own: its change
since the first new-roll pass (same pixels) plus its own change at the
link (old pixels). Neither compares a star at two detector positions, so
the flat field cancels in both. Stars mode follows one set of stars
through the change, but per SCA it keeps only the stars that stayed on
that SCA (a star that moved SCA would carry another SCA's history), and
cells stay stitched by region (a star moved ~1250 px is never in its old
cell). After several roll changes a star needs every link, so the star set
shrinks; region mode doesn't have that problem.

**EP4 pass 3 (2026-10-23), the first new-roll point.** EP3 passes 1, 4, 6
and EP4 passes 1–3, SCAs 1 and 10, F062/F158/F213, exposures 2–3 (36
exposures, catalog 14,444 sources). Change vs EP3 P1, whole field:

| filter | EP4 P1 (+20.1 d) | EP4 P3 (+25.7 d), region | EP4 P3, stars | EP4 P3, `--segments none` |
|---|---|---|---|---|
| F062 | −3.91 % | −0.54 ± 0.28 % | −0.44 ± 0.28 % | +0.70 % |
| F158 | +3.46 % | −0.36 ± 0.16 % | −0.27 ± 0.16 % | −0.42 % |
| F213 | −3.34 % | −0.25 ± 0.11 % | −0.26 ± 0.11 % | −0.50 % |

The two stitches agree to ≤ 0.1 % on the field (most of the error is the
shared zeropoint error of the epochs). Per SCA they differ by up to 0.23 %
(F158 SCA 1: −0.38 % region, −0.61 % stars), more than the stars' scatter
allows: stars mode samples only the part of each SCA the field overlaps
in both rolls, and the ice is not uniform across an SCA (the F158 cell
map spans ±1 %). Without stitching, SCA 1 and SCA 10 split by 2.1–2.9 %
with opposite signs at EP4 P3 (F158 −1.85 / +1.01 %, F213 −1.88 /
+0.98 %); region-stitched they agree within 0.07 %, star-stitched within
0.5 %. Stars mode carried 66–68 % of
the new segment's stars (only SCAs 1 and 10 were processed, so stars that
moved to another SCA were lost).

Note the size of the EP4 P1 → P3 change: all three filters move back by
3.1–3.8 % in 5.6 days, most of the way to EP3 P1. P2 → P3 is at one roll and
on the same pixels, so this is not the stitch; the L2 files of P1, P2 and
P3 have the same calibration (romancal 1.0.2, CRDS 0077, flat 0181,
photom 0080, dark 0627).

## Things to know

- **roman-catalog needs memory for a big field.** The EP3+EP4 pass-3 catalog
  (339,118 sources, 288 exposures) was OOM-killed at 28 GB (SLURM job 35811).
  Its `01043_catalog.csv` was complete, but `*_detections.csv` was never
  written, and roman-trend stops with "no *_detections table". Run the catalog
  with `--mem=100G`, and only queue the trend after it finishes:

  ```bash
  source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
  P=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01043; O=$P/catalog_ep3_ep4_p3
  CAT=$(sbatch --parsable --mem=100G --cpus-per-task=8 slurm/run_tool.sbatch \
      roman-catalog $P --select EP3 --select EP4 --exclude "EP4 O1" --max-sources 0 --out-dir $O)
  sbatch --dependency=afterok:$CAT slurm/run_tool.sbatch \
      roman-trend $O --flux aper_dumo --drop-exposures "F062:1:EP3" \
      --out-dir $P/analysis/trend_ep3_ep4_p3
  ```

  Jobs 35873 (catalog) and 35874 (trend) are that run, queued 2026-10-26.
  `afterok` means a failed catalog leaves the trend pending; check
  `scontrol show job` if the trend doesn't start.
- Trends need the **same pointing and roll** within each segment. A roll
  or pointing change starts a new segment, which is stitched to the one
  before (sections 5 and 6). A roll that lasts only one pass is passed
  through to the next segment. Dithered programs mix detector position into the
  change.
- Without `crds`, every `zp_ab` is 27.5. Trends are relative, so they still
  work; absolute fluxes and colours do not.
- `--epoch-by day` groups by calendar day instead of pass. Two rolls on one
  day (1043 EP4 passes 1 and 2) then share an epoch; the tool warns.

## 6. Large dithers in a crowded field (1008, LMC)

1008 (2026-10-24, one pass) points at five places in the LMC bar region
per filter, 0.3–0.7° apart, four sub-pixel-dithered exposures each. A star
therefore lands on different SCAs from one visit to the next. `roman-trend`
measures both scales on its own (`--dither auto`). There is one epoch, so
there is no trend; only the repeatability.

Test set (2026-10-26): F158 only, exposures 2–3 of three pointings, chosen
so that the same stars fall on two SCAs. Pointing B's SCAs 11/12 sit about
1′ from pointing C's SCAs 7/8, and C's 11/12 from pointing D's 7/8.
roman-phot ran one process per SCA (~100k detections and 1.7 GB each).

```bash
roman-catalog /data/phot/01008 --max-sources 0          # 672k sources, 1.9M detections, 29 s
roman-trend /data/phot/01008 --no-psf-cut --no-dither-visit-term --dither-cell 1024
```

| F158, stars with error < 10 mmag | scatter (mmag) | expected from errors |
| --- | --- | --- |
| back-to-back, one detection | 163 | 8 |
| across pointings, one visit mean, raw | 119 | 9 |
| across pointings, after SCA zeropoints | 115 | 9 |

- **Both scales are far above the errors, at every magnitude.** Matching is
  not the cause: the median match separation is 8 mas. Crowding by
  *catalogued* neighbours is not the cause either: stars with neighbour
  flux < 1 % of their own scatter just as much (`01008_crowding.png`). The
  photometry is the cause. roman-phot builds its ePSF per exposure from
  isolated stars (no detection within 17 px). With one detection every
  ~13 px only 9–19 of 41k candidates pass. SCA 8 got no ePSF at all
  (aperture fluxes), and SCA 7's ePSF has EE80 = 7.5 px (normal is ~1.8).
  An ePSF that bad gives each star a flux error that depends on its
  sub-pixel phase, so it changes between dithered exposures. For crowded
  fields, try an ePSF library from a sparse field (`--epsf-lib`) or
  `--crowdphot on`.
- **SCA zeropoints.** SCA 7 reads 30 mmag brighter than SCA 11, and SCA 8
  38 mmag fainter than SCA 12 (88–91k shared stars, bootstrap error
  0.3–0.5 mmag). In this subset no star links {7, 11} to {8, 12}, so
  they form two groups. Per 1024-px cell, SCA 7 also shows a 30 mmag
  gradient top to bottom.
- `--no-psf-cut` keeps SCA 8, whose stars have no ePSF fit (the default cut
  drops them). With the per-visit grey term on, this 3-pointing subset can't
  separate SCA from visit offsets, and the tool says so. With all 18 SCAs
  in every visit (the full program) it can.
- Memory: roman-trend held 1.8M detections in ~2.2 GB here. The run above
  used `--sources` with the 323k stars brighter than F158 = 22 to fit in a
  7 GB container shared with other jobs. The full program (18 SCAs × 160
  exposures, ~50M detections) needs a large node, or one filter at a time.

