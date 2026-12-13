# Workflow: are these extended sources real? (ext-vet → zoo-force → zoo-align)

`roman-phot` decides "extended source" one exposure at a time. Detector
defects, persistence from earlier bright stars, cosmic-ray debris and pieces
of bright-star halos can all look like small galaxies. This workflow checks
every extended detection against the program's other exposures, and then
lets you look at the same objects in every exposure side by side.

```
roman-phot (every exposure)
    └─ roman-ext-vet      catalogs only, seconds      → analysis/ext_vet/
         ├─ roman-zoo-force   re-streams covering SCAs  → analysis/forced/fieldNN/
         └─ roman-zoo-align   aligned + difference zoos → analysis/zoos/, zoos_forced/
```

The example is the same 1084 F158 set as in
[program-catalog.md](program-catalog.md): the 4 exposures of visit
0108404003001008001, all 18 SCAs, at 4 dither positions about 3′ apart with
the same roll (to 0.24°). Every number below is from a run on 2026-12-13 with
no MAST token. Reference: [program-tools.md](../reference/program-tools.md).

## 0. What you need from `roman-phot`

- Every exposure of the program processed by `roman-phot`. Only
  `roman-zoo-align` (step 3) needs more: the per-exposure
  `zoo_stamps.fits`, which `roman-phot` writes only with
  `--zoo-stamps-fits` (about 300 MB per exposure; off by default since
  2026-10-02). `roman-ext-vet` and `roman-zoo-force` read the CSVs only.
- At least two exposures. To separate sky from detector you need two
  **pointings**. Repeats at one pointing land on the same pixels to
  ~0.2 px, in any filter.

## 1. `roman-ext-vet`: verdicts from the catalogs alone

```bash
roman-ext-vet /data/phot/01084
```

```
[roman_ext_vet] vetted 166867 extended detections from 4 exposures in 1.9s
[roman_ext_vet] transient magnitude limit (same-filter recovery >= 99%): F158 nan
[roman_ext_vet] verdicts: detector=0, persistence=110, screened=2025, transient=0, unseen_faint=4478,
                blend_split=504, confirmed=148847, same_pixel=1294, single=9609
[roman_ext_vet] 0 detector hotspot(s) (0 detections); ~0 expected by chance with these settings
[roman_ext_vet] 110 persistence candidates; ~25 expected by chance
[roman_ext_vet] wrote 01084_ext_vet*.csv to /data/phot/01084/analysis/ext_vet
```

It took 12 s. What the verdicts say here:

- **89 % `confirmed`**: seen again in another exposure on different pixels.
  With four dither positions, 94 % of the detections were covered somewhere
  else on moved pixels.
- **6 % `single`**: nothing else covers that spot (field edges, chip gaps).
- **2025 `screened`** (1.2 %): in roman-phot's artifact table in another
  exposure; the screen let them through here.
- **4478 `unseen_faint`**: covered elsewhere, nothing there, but too faint
  for that to mean anything.
- **504 `blend_split`**: the deblender cut a blend differently in one
  exposure.
- **110 `persistence`**: on pixels where an earlier exposure had a bright
  star; ~25 would land there by chance, so most are real persistence.
- **No detector hotspots**, and **no transients**, for the reason below.

**`transient` needs a magnitude limit.** A source missing from a repeat only
counts as a transient where repeats recover at least `--recovery` (default
99 %) of the sources they cover. Here recovery levels off at 97.5–98.5 %
from mag 17 to 24, so no magnitude qualifies (`nan`) and nothing is called
transient. On a field like this one, lower it:

```bash
roman-ext-vet /data/phot/01084 --recovery 0.97 --out-dir /data/phot/01084/analysis/ext_vet_r097
```

```
[roman_ext_vet] transient magnitude limit (same-filter recovery >= 97%): F158 24.25
[roman_ext_vet] verdicts: detector=0, persistence=110, screened=2025, transient=775, unseen_faint=3703, ...
```

`analysis/ext_vet/01084_ext_vet_detector.png` shows the flagged detections
in detector coordinates, 18 SCA panels. Clusters at one spot across
exposures would point to a detector feature.

`01084_ext_vet.csv` has one row per extended detection with its `verdict`
and the counts behind it (`n_cover_*`, `n_seen_*`, …).
`01084_ext_vet_exposures.csv` has the counts per exposure.

## 2. `roman-zoo-force`: look at the same position in every exposure

```bash
roman-zoo-force /data/phot/01084 --plan --n-objects 20     # what it would stream
roman-zoo-force /data/phot/01084 --n-objects 20 --workers 4
```

```
[roman_zoo_force] 20 targets (mag 14.7-16.8) -> 53 cutouts from 36 SCA files in 4 exposures
[roman_zoo_force] streaming 36 SCA file(s) with 4 download thread(s)
[roman_zoo_force] streamed 36/36 SCA files in 61s
[roman_zoo_force] 4 exposures split into 1 field(s) (split=0.35°)
[roman_zoo_force] wrote /data/phot/01084/analysis/forced/field01/01084_field01_forced_zoo_p01.png
[roman_zoo_force] wrote 01084_forced.csv, 01084_forced_targets.csv and 4 stamp file(s) across 1 field(s) in /data/phot/01084/analysis/forced
```

It took 77 s. The stamps and zoo pages go to one sub-folder per pointing
group, `analysis/forced/fieldNN/`, with same-filter difference zoos in
`fieldNN/diff/`; the two CSVs stay in `analysis/forced/`.

By default the targets are the brightest clean extended sources. In
`01084_forced.csv`:

- 52 of the 53 cutouts are `ok`, 1 `off` (that pointing missed the
  source). 49 were also in the catalogs.
- In this star-rich field the brightest "extended" sources are mostly
  stars blended with a neighbour: `phot_class` is `extended:star_blend` for
  21 cutouts and plain `extended` for 18.
- The DQ columns show where cosmic rays (`frac_jump_det` > 0 in 46
  cutouts), HOT/WARM pixels (4/4) and saturation (3) touch the 0.5"
  aperture.

The zoo page (`field01/01084_field01_forced_zoo_p01.png`) has one row per
target and one column per exposure, grouped by filter. Tile letters: `f` not
in that exposure's catalog, `J` cosmic-ray jump, `P` persistence flag; the
number is the forced SNR. Galaxies look the same in all four columns. Empty
diagonal tiles are "not covered".

### Checking what ext-vet flagged

```bash
roman-zoo-force /data/phot/01084 --vet /data/phot/01084/analysis/ext_vet_r097/01084_ext_vet.csv \
    --verdicts transient --n-objects 6 --out-dir /data/phot/01084/analysis/forced_transient
```

```
[roman_zoo_force] 6 targets (mag 18.2-20.1) -> 23 cutouts from 12 SCA files in 4 exposures
[roman_zoo_force] streamed 12/12 SCA files in 25s
```

(`--vet` points at the `--recovery 0.97` run above; with the default
ext-vet output there are no transients, and zoo-force says
`no targets with verdicts ['transient']`.) It took 41 s. None of the six
"transients" is real:

- One is a compact source at forced SNR ~510 and mag 19.09–19.11 in all four
  exposures; the catalogs simply dropped it in three of them
  (`extended:masked`, next to a bright star).
- Two are long straight streaks (diffraction spikes) that are there in
  every exposure.
- Two sit on the edge of a large bright halo, at forced SNR 6–12 in every
  exposure.
- One is a streak in exposures 2 and 3 only.

This is the usual result: most "transients" are catalog differences around
bright objects, so look before believing one.

### A zoo of one `roman-phot` label (pairs, size_locus, ...)

`roman-phot` moves some extended detections out of the extended list and
says why in `psf_flag`: `pair` (a close double), `size_locus`, `star_fan`,
`too_sharp`, ... To look at all of one kind for a program or one execution
plan, pick the targets by that label instead of by ext-vet verdict (no
ext-vet run needed):

```bash
roman-zoo-force /data/phot/01084 --classification pair --execution-plan 4 --plan   # count + files
roman-zoo-force /data/phot/01084 --classification pair --execution-plan 4 --n-objects 0
```

```
[roman_zoo_force] point:pair: 51 detection(s) in 4 of 4 exposure(s) plan 4
[roman_zoo_force] 28 targets (mag 18.2-23.6) -> 88 cutouts from 42 SCA files in 4 exposures
[roman_zoo_force] FAILED: r0108404003001008001_0002_wfi16_f158_cal.asdf
[roman_zoo_force] FAILED: r0108404003001008001_0004_wfi16_f158_cal.asdf
[roman_zoo_force] streamed 40/42 SCA files in 44s
...
[roman_zoo_force] wrote .../analysis/forced_pair_plan04/01084_pair_plan04_zoo_p01.png
```

It took 62 s. The two failures were the SIP fit of the WCS on WFI16
(`SIP WCS failed for SCA 16: LinAlgWarning: Failed to achieve requested SIP
approximation accuracy`); the same files streamed fine in the run above, so
run it again if this happens.

`01084_pair_plan04_zoo_p01.png` has one tile per target, from the exposure
that called it a pair; the `field01/` strip pages show the same targets in
every exposure. In `01084_forced.csv`, `phot_class` says what each exposure
called it. Here 8 of the 28 targets were a `pair` in every exposure that
covers them; the other 20 were a pair in only some: the pair test is not
stable from one exposure to the next. The labels are listed in
[program-tools.md](../reference/program-tools.md#zoo-of-one-classification---classification).

## 3. `roman-zoo-align`: the same objects in the same tiles, and differences

```bash
# --nexus-dir is the roman-phot output root (the folder holding 01084/);
# it defaults to $ROMAN_PHOT_OUTPUT_ROOT
roman-zoo-align --program 1084 --nexus-dir /data/phot --list
roman-zoo-align --program 1084 --nexus-dir /data/phot --n-objects 60
```

```
[roman_zoo_align] 4 exposures split into 1 field(s) (split=0.35°)
[roman_zoo_align] marking tiles from .../analysis/ext_vet/01084_ext_vet.csv
[roman_zoo_align] field01: reference=0108404003001008001_0001_f158 (60 anchors, 4 exposures in this field)
[roman_zoo_align]   [1/4] 0108404003001008001_0001_f158 (F158): matched 60/60
[roman_zoo_align]   [2/4] 0108404003001008001_0002_f158 (F158): matched 38/60
[roman_zoo_align]   [3/4] 0108404003001008001_0003_f158 (F158): matched 31/60
[roman_zoo_align]   [4/4] 0108404003001008001_0004_f158 (F158): matched 37/60
```

It took 12 s. 22–29 of the 60 anchors fall outside the other dither
positions' footprints. Output in `analysis/zoos/field01/`:

- `png/{exp}_aligned_zoo.png`: one per exposure. Tile (r, c) is the same
  object in all four, so flip between them or make a GIF.
- `diff/F158_{later}_minus_{earliest}.png`: one per later same-filter
  exposure. Exposure 3 minus exposure 1 is titled `wcs-reprojected 31/31,
  Δroll -0.17°; registration offset median (dy,dx)=(+0.05,+0.04) px`. What
  is left in the tiles of these mag 15–18 objects is dipoles and core
  residuals (the PSF and sub-pixel position differ between dithers),
  cosmic rays and hot pixels. A variable source would stand out as a clean
  point in a diff tile.
- Tiles that ext-vet flagged carry a corner letter (D/P/S/T).
  `--drop-artifacts` keeps them out of the reference set.

The same grids from the **forced** stamps, so that every covered target has a
tile even where it wasn't detected:

```bash
roman-zoo-align --program 1084 --nexus-dir /data/phot --forced
```

`roman-zoo-force` already writes its own difference zoos in
`analysis/forced/fieldNN/diff/` (the run above wrote three), so for a quick
look you may not need this step. It reads the forced stamps from
`analysis/forced/`; if `roman-zoo-force` wrote them into `fieldNN/`
sub-folders only, link them up one level first
(`cd /data/phot/01084/analysis/forced && ln -s field*/*_forced_stamps.fits .`).

## 4. `roman-zoo-label`: say which are galaxies, and make roman-phot use it

Every `roman-phot` run with the zoo on also writes
`zoo/{exp_label}_zoo.html`. Open it (straight from disk, or under the
server below so clicks are saved as you go), and mark stamps:

```bash
roman-zoo-label serve /data/phot          # prints http://127.0.0.1:8144/01084/exposures/.../zoo/..._zoo.html
```

- **Extended** tab (every extended source, brightest first): click what is
  not a galaxy (key 2 for a star). Right-click a stamp to ask SIMBAD what
  is there.
- **Screened out** tab: what the screens removed or hid; click real galaxies.
- **Borderline points** tab: point sources near the extended cut; click
  galaxies. Faint elongated galaxies (mag 24–26) catalogued as points with
  `psf_flag` `unmeasured` show up here.

Then:

```bash
roman-phot --visit-id 0108404003001008001 --zoo-labels /data/phot/01084   # the labelled objects, any exposure
roman-zoo-label train /data/phot/01084 -o 01084_f158.json --threshold 0.3 # learn from them
roman-phot --visit-id 0108404003001009001 --class-model 01084_f158.json   # flag what the model doubts
```

The model is only as good as the labels. In a first test (2026-10-16, 145
labels on two SCAs) every labelled object came out in its labelled class,
but doubtful "artifact" labels on diffuse patches made it flag 605 faint
extended rows, most of them diffuse galaxies by eye. Look at the
flagged rows (Screened tab of the next page) before removing anything.
Reference: [program-tools.md](../reference/program-tools.md#roman-zoo-label-mark-galaxies-in-the-zoo-and-feed-it-back).

## Things to know

- **Only a dither separates sky from detector.** In this 1084 visit every
  exposure is its own dither position; repeats at one pointing would land on
  the same pixels to ~0.2 px.
- **zoo-force cost** follows the number of SCA files, not targets: here 36
  files took 61 s with 4 download threads. On a full program, 100 targets
  spread over the focal plane can mean 100+ files.
- **`transient` is off on fields where repeats recover < 99 %** of the
  extended sources (section 1); set `--recovery` to what the field allows.
- `roman-zoo-align --nexus-dir` defaults to `$ROMAN_PHOT_OUTPUT_ROOT`;
  pass it when that is not set.
- The forced-zoo column headers show `observation.visit.exposure` but not
  the pass, so columns from two passes of one observation look the same.
  They are in time order.
