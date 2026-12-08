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

The example is the same 1062 F158 set as in
[program-catalog.md](program-catalog.md): 4 exposures, 2 pointings (passes 1
and 2, ≈55" and 4.6° of roll apart), SCAs 1 and 10. Reference:
[program-tools.md](../reference/program-tools.md).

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
roman-ext-vet /data/phot/01062
```

```
[roman_ext_vet] vetted 18301 extended detections from 4 exposures in 0.4s
[roman_ext_vet] transient magnitude limit (same-filter recovery >= 99%): F158 26.00
[roman_ext_vet] verdicts: detector=0, persistence=0, screened=97, transient=30, unseen_faint=332,
                blend_split=56, confirmed=14685, same_pixel=2955, single=146
[roman_ext_vet] 0 detector hotspot(s) (0 detections); ~0 expected by chance with these settings
[roman_ext_vet] 0 persistence candidates; ~0 expected by chance
[roman_ext_vet] wrote 01062_ext_vet*.csv to /data/phot/01062/analysis/ext_vet
```

It took 2 s. What the verdicts say here:

- **80 % `confirmed`**: seen again at the other pointing on different
  pixels.
- **16 % `same_pixel`**: seen again, but only in the repeat at the same
  pointing (the other pointing didn't cover them).
- **97 `screened`**: in roman-phot's artifact table in another exposure; the
  screen let them through here.
- **30 `transient`, 332 `unseen_faint`**: covered elsewhere, but nothing
  there.
- **56 `blend_split`**: the deblender cut a blend differently in one
  exposure.
- No detector hotspots and no persistence in this small set. On the full
  1062 run (8 exposures, 18 SCAs) both turned up: persistence after mag < 19
  stars, and a HOT/WARM-flagged defect on WFI11.

`analysis/ext_vet/01062_ext_vet_detector.png` shows the flagged detections
in detector coordinates, 18 SCA panels. Here: 68 screened and 17 transient
on WFI01, 29 and 13 on WFI10. Clusters at one spot across exposures would
point to a detector feature.

`01062_ext_vet.csv` has one row per extended detection with its `verdict`
and the counts behind it (`n_cover_*`, `n_seen_*`, …).
`01062_ext_vet_exposures.csv` has the counts per exposure.

## 2. `roman-zoo-force`: look at the same position in every exposure

```bash
roman-zoo-force /data/phot/01062 --plan --n-objects 20     # what it would stream
roman-zoo-force /data/phot/01062 --n-objects 20 --workers 4
```

```
[roman_zoo_force] 20 targets (mag 19.1-20.5) -> 72 cutouts from 8 SCA files in 4 exposures
[roman_zoo_force] streaming 8 SCA file(s) with 4 download thread(s)
[roman_zoo_force] streamed 8/8 SCA files in 49s
[roman_zoo_force] wrote 01062_forced.csv, 01062_forced_targets.csv and 4 stamp file(s) to .../analysis/forced
[roman_zoo_force] wrote .../analysis/forced/01062_forced_zoo_p01.png
```

(Output from 2026-10-01. Since then the stamps and zoo pages go to one
sub-folder per pointing, `analysis/forced/fieldNN/`, with same-filter
difference zoos in `fieldNN/diff/`; the two CSVs stay in
`analysis/forced/`.)

By default the targets are the brightest clean extended sources. In
`01062_forced.csv`:

- 66 of the 72 cutouts are `ok`, 2 `edge`, 4 `off` (that pointing missed
  the source).
- 67 were also in the catalogs.
- The DQ columns show where cosmic rays (`frac_jump_det` > 0 in 20
  cutouts), persistence (6) and HOT/WARM pixels (12/6) touch the 0.5"
  aperture.

The zoo page (`fieldNN/01062_fieldNN_forced_zoo_p01.png` now) has one row per target and one column per
exposure, grouped by filter. Tile letters: `f` not in that exposure's
catalog, `J` cosmic-ray jump, `P` persistence flag; the number is the forced
SNR. Galaxies look the same in all four columns. Empty diagonal tiles are
"not covered".

### Checking what ext-vet flagged

```bash
roman-zoo-force /data/phot/01062 --verdicts transient --n-objects 6 \
    --out-dir /data/phot/01062/analysis/forced_transient
```

This took 37 s for 6 files. None of the six "transients" looks real. Each is
a faint (mag 24–25) piece sitting on the halo of a bright neighbour. The
stamps of the two exposures at that pointing look the same: forced SNR 4–10
in both for five targets, and the same offset blob in both for the sixth.
The catalogs simply split the halo differently. This is the usual result:
most "transients" are deblending differences, so look before believing one.

### A zoo of one `roman-phot` label (pairs, size_locus, ...)

`roman-phot` moves some extended detections out of the extended list and
says why in `psf_flag`: `pair` (a close double), `size_locus`, `star_fan`,
`too_sharp`, ... To look at all of one kind for a program or one execution
plan, pick the targets by that label instead of by ext-vet verdict (no
ext-vet run needed):

```bash
roman-zoo-force /data/phot/01062 --classification pair --execution-plan 1 --plan   # count + files
roman-zoo-force /data/phot/01062 --classification pair --execution-plan 1 --n-objects 0
```

```
[roman_zoo_force] point:pair: 81 detection(s) in 12 of 12 exposure(s) plan 1
[roman_zoo_force] 31 targets (mag 20.6-25.0) -> 186 cutouts from 108 SCA files in 12 exposures
...
[roman_zoo_force] wrote .../analysis/forced_pair_plan01/01062_pair_plan01_zoo_p01.png
```

`01062_pair_plan01_zoo_p01.png` has one tile per target, from the exposure
that called it a pair; the `fieldNN/` strip pages show the same targets in
every exposure, with `c` where that exposure also called it a pair. In
`01062_forced.csv`, `phot_class` says what each exposure called it. Here no
target was a `pair` in all six exposures that cover it: the pair test is
not stable from one exposure to the next. The labels are listed in
[program-tools.md](../reference/program-tools.md#zoo-of-one-classification---classification).

## 3. `roman-zoo-align`: the same objects in the same tiles, and differences

```bash
# --nexus-dir is the roman-phot output root (the folder holding 01062/);
# it defaults to $ROMAN_PHOT_OUTPUT_ROOT
roman-zoo-align --program 1062 --nexus-dir /data/phot --list
roman-zoo-align --program 1062 --nexus-dir /data/phot --n-objects 60
```

```
[roman_zoo_align] 4 exposures split into 1 field(s) (split=0.35°)
[roman_zoo_align] marking tiles from .../analysis/ext_vet/01062_ext_vet.csv
[roman_zoo_align] field01: reference=0106201001001005001_0001_f158 (60 anchors, 4 exposures in this field)
[roman_zoo_align]   [1/4] 0106201001001005001_0001_f158 (F158): matched 60/60
[roman_zoo_align]   [2/4] 0106201001001005001_0002_f158 (F158): matched 57/60
[roman_zoo_align]   [3/4] 0106201002001005001_0001_f158 (F158): matched 47/60
[roman_zoo_align]   [4/4] 0106201002001005001_0002_f158 (F158): matched 46/60
```

It took 4 s. Output in `analysis/zoos/field01/`:

- `png/{exp}_aligned_zoo.png`: one per exposure. Tile (r, c) is the same
  object in all four, so flip between them or make a GIF.
- `diff/F158_{later}_minus_{earliest}.png`: one per later same-filter
  exposure. The pass-2 minus pass-1 difference is titled
  `wcs-reprojected 47/47, Δroll +4.57°; registration offset median
  (dy,dx)=(-0.02,+0.03) px`. The roll was removed by reprojecting through
  each stamp's WCS. What is left in the tiles is cosmic rays, hot pixels
  and the diffraction spikes of bright stars, which turn with the
  telescope. A variable source would stand out as a clean point in a
  diff tile.
- Tiles that ext-vet flagged carry a corner letter (D/P/S/T).
  `--drop-artifacts` keeps them out of the reference set.

The same grids from the **forced** stamps, so that every covered target has a
tile even where it wasn't detected:

```bash
# roman-zoo-force now writes its stamps into fieldNN/, where --forced doesn't
# look (known problem, 2026-10-07); link them up one level first
cd /data/phot/01062/analysis/forced && ln -s field*/*_forced_stamps.fits . && cd -
roman-zoo-align --program 1062 --nexus-dir /data/phot --forced
```

On 2026-10-01 (before the stamps moved) this matched 20/20/16/16 (pass 2
doesn't cover 4 of the targets) and wrote to
`analysis/zoos_forced/field01/`. `roman-zoo-force` now also writes its
own difference zoos in `analysis/forced/fieldNN/diff/`, so for a quick
look you may not need this step.

## 4. `roman-zoo-label`: say which are galaxies, and make roman-phot use it

Every `roman-phot` run with the zoo on also writes
`zoo/{exp_label}_zoo.html`. Open it (straight from disk, or under the
server below so clicks are saved as you go), and mark stamps:

```bash
roman-zoo-label serve /data/phot          # prints http://127.0.0.1:8144/01062/exposures/.../zoo/..._zoo.html
```

- **Extended** tab (every extended source, brightest first): click what is
  not a galaxy (key 2 for a star). Right-click a stamp to ask SIMBAD what
  is there.
- **Screened out** tab: what the screens removed or hid; click real galaxies.
- **Borderline points** tab: point sources near the extended cut; click
  galaxies. On 1062 WFI01/WFI10 this tab showed many elongated galaxies at
  mag 24–26 catalogued as points with `psf_flag` `unmeasured`.

Then:

```bash
roman-phot --visit-id 0106201001001005001 --zoo-labels /data/phot/01062   # the labelled objects, any exposure
roman-zoo-label train /data/phot/01062 -o 01062_f158.json --threshold 0.3 # learn from them
roman-phot --visit-id 0106201002001005001 --class-model 01062_f158.json   # flag what the model doubts
```

On 1062 (2026-10-16, 145 test labels on WFI01 + WFI10) every labelled
object came out in its labelled class. The model is only as good as the
labels: with doubtful "artifact" labels on diffuse patches it flagged 605
faint extended rows, most of them diffuse galaxies by eye. Look at the
flagged rows (Screened tab of the next page) before removing anything.
Reference: [program-tools.md](../reference/program-tools.md#roman-zoo-label-mark-galaxies-in-the-zoo-and-feed-it-back).

## Things to know

- **Only a dither separates sky from detector.** For 1062 the two passes
  give that; repeats inside a visit don't.
- **zoo-force cost** follows the number of SCA files, not targets: here 8
  files took 49 s, about 5 s of MAST URL wait plus the download each. On a
  full program, 100 targets spread over the focal plane can mean 100+
  files.
- `roman-zoo-align --nexus-dir` defaults to `$ROMAN_PHOT_OUTPUT_ROOT`;
  pass it when that is not set.
- The forced-zoo column headers show `observation.visit.exposure` but not
  the pass, so pass 1 and pass 2 columns look the same. They are in time
  order.
