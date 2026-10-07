# Program-level tools: `roman-catalog`, `roman-ext-vet`, `roman-zoo-force`, `roman-zoo-align`, `roman-phot-batch`

`roman-phot` works one exposure at a time. These tools read the outputs of
many exposures of one program and combine them: a merged source catalog,
artifact vetting across exposures, forced cutouts, and aligned/difference
zoos.

They all take the **program folder** that `roman-phot` wrote,
`<output_root>/<PPPPP>` (e.g. `/data/phot/01062`). Only `roman-zoo-force`
(MAST) and the Gaia step of `roman-catalog` need the network.

Walk-throughs on real data:
[workflows/program-catalog.md](../workflows/program-catalog.md) and
[workflows/zoo-artifacts.md](../workflows/zoo-artifacts.md).

```
<output_root>/<PPPPP>/
    exposures/<exp_label>/...        roman-phot (one folder per exposure)
    catalog/                         roman-catalog
    analysis/ext_vet/                roman-ext-vet
    analysis/forced/                 roman-zoo-force
    analysis/zoos/fieldNN/           roman-zoo-align
    analysis/zoos_forced/fieldNN/    roman-zoo-align --forced
```

---

## `roman-catalog`: one catalog per program

In a dithered or tiled program a source appears in only some exposures, and
in several filters. `roman-catalog` cross-matches every detection on the sky
and writes one row per source: a Roman source ID, a star/galaxy class, a Gaia
DR3 name when there is one, and its flux and error in every exposure and
filter.

```bash
roman-catalog /data/phot/01062 --list                 # which exposures would be merged
roman-catalog /data/phot/01062                        # -> /data/phot/01062/catalog/
roman-catalog /data/phot/01062 --pass 1-2 --filter F106,F158
roman-catalog /data/phot/01062 --format parquet --no-gaia
```

The selection flags (`--execution-plan`, `--pass`, `--segment`,
`--observation`, `--visit`, `--filter`; `N`, `N-M`, `N,M`) filter the
exposure folders on disk by their visit ID. They don't query MAST.

**Only merge exposures with a good WCS.** A WCS error larger than the match
radius splits each source into several. Check `gaia_recovered_frac` in the
exposures table (about 0.85 for a good WCS); the tool warns when it is low.
1062 EP1 (2026-09-29) is good. 1031 EP3 pass 3 recovered 1–2 % of Gaia
stars, with no coherent offset.

### How it works

1. **Collect.** The point-source, bright-star and extended catalogs of every
   finished exposure; artifacts are left out. A folder without
   `{exp_label}_summary.csv` is an unfinished run and is skipped.
2. **Calibrate.** Every flux is converted to µJy with that SCA's `zp_ab`. If
   `roman-phot` fell back to 27.5 (no CRDS), the tool warns that those fluxes
   are not calibrated.
3. **Match.** Exposure by exposure, deepest first, against the running mean
   positions. Detections closer than `--match-radius` (0.25") are one source,
   with at most one detection per source per exposure.
4. **Classify.** `class` is the majority vote: `star` (point or bright
   star), `galaxy` (extended), or `ambiguous` (a tie).
5. **Name with Gaia DR3.** Gaia is queried in ~0.3° cells (cached in
   `catalog/gaia_cache/`) and moved to the program's median epoch. Matches
   are within `--gaia-radius` (0.3"), or `--gaia-radius-bright` (1") for
   saturated stars. A failed Gaia query is a warning, not an error: the
   catalog is written without names.
6. **Combine per filter.** Inverse-variance mean flux, error, AB mag, number
   of detections, and reduced χ² (a variability flag). Bright stars count
   only with an ePSF flux.

### Outputs (`catalog/`, prefix = 5-digit program or `--name`)

| File | One row per | Contents |
| --- | --- | --- |
| `{prefix}_catalog.{csv,fits,parquet}` | source | `roman_source_id` (e.g. `ROMAN J035453.43-495300.1`), `ra`, `dec`, `pos_rms_arcsec`, `class`, `n_det`, `n_point`/`n_bright_star`/`n_extended`, Gaia `source_id`/name/separation/G. Per filter: `{F}_flux`, `_flux_err`, `_mag`, `_mag_err`, `_nobs`, `_chi2nu`. Per exposure: `{F}_{visit}_{exp}_flux`, `_flux_err` |
| `{prefix}_detections.*` | detection | Source ID, exposure, SCA, kind, catalog id, x/y, ra/dec, offset from the mean, flux (µJy), mag, flux method (`--no-detections` skips it) |
| `{prefix}_exposures.csv` | exposure | Detection counts, median offset vs merged positions and vs Gaia (mas), `gaia_recovered_frac` |

Fluxes are µJy. NaN means either not detected or not covered. `--format fits`
allows at most 999 columns (about 450 exposures); use CSV or parquet beyond
that.

---

## `roman-ext-vet`: flag extended-source artifacts across exposures

`roman-phot` finds extended sources one exposure at a time, so detector
features, persistence and cosmic-ray debris can pass as galaxies.
`roman-ext-vet` checks every extended detection against the program's
other exposures, using only the CSVs on disk.

```bash
roman-ext-vet /data/phot/01062 --list
roman-ext-vet /data/phot/01062                 # -> 01062/analysis/ext_vet/
roman-ext-vet /data/phot/01062 --filter F106,F158
```

It needs at least two exposures. Per exposure it reads
`extended_sources.csv`, `point_sources.csv`, `bright_stars.csv`,
`artifacts.csv` and `metadata.csv` (for the time order).

| Verdict | What it means |
| --- | --- |
| `detector` | The same SCA pixel (≤ 0.3 px) has an extended source in ≥ 3 exposures at ≥ 2 sky positions, equally bright (≤ 0.5 mag) in one filter: it follows the detector |
| `persistence` | A star brighter than mag 19 sat on this pixel (≤ 2 px, +1 px per mag brighter than 17) in one of the previous 3 exposures (≤ 2 h), at a different sky position |
| `screened` | Nothing real nearby elsewhere, but `roman-phot` put it in the artifact table (within 1") in another exposure: it escaped the screen here |
| `transient` | A same-filter exposure covers the position and has nothing within 1", and the source is brighter than the magnitude where same-filter repeats recover ≥ 99 % of sources |
| `unseen_faint` | As `transient`, but fainter than that limit (a near-threshold miss) |
| `blend_split` | Nothing within 1" elsewhere, but inside the bounding box of a larger extended detection there: the deblender split this blend in one exposure only (it does so even between identical repeats) |
| `confirmed` | Detected again at the same sky position on different pixels |
| `same_pixel` | Detected again, but only on the same pixels: undithered repeats can't separate sky from detector |
| `single` | No other exposure covers the position |

Coverage comes from a cubic sky→pixel map fitted per exposure and SCA to its
point sources, so chip gaps, edges and failed SCAs count as not covered. The
log also says how many hotspots and persistence hits to expect by chance (the
same search with each pointing group shifted by 20–80 px).

**Only a dither separates sky from detector.** Repeats at one pointing (in
any filter) land on the same pixels to ~0.2 px, so what they share ends up
`same_pixel`.

Outputs (`analysis/ext_vet/`):

- `{prog}_ext_vet.csv`: one row per extended detection, with its verdict and
  the revisit counts behind it.
- `_ext_vet_hotspots.csv`
- `_ext_vet_exposures.csv`: verdict counts, transient magnitude limit, map
  quality.
- `_ext_vet_detector.png`: the flagged detections on the 18 SCAs.

With a non-default `--out-dir`, pass `--vet PATH` to `roman-zoo-force` and
`roman-zoo-align`; they look in `analysis/ext_vet/` by default.

Options:

- Revisits: `--match-radius` (0.3"), `--min-shift` (3 px), `--edge-margin`
  (16 px), `--miss-radius` (1"), `--recovery` (0.99).
- Hotspots: `--det-radius`, `--min-exp`, `--min-sky`, `--max-dmag`.
- Persistence: `--persist-star-mag`, `--persist-window` (120 min),
  `--persist-max-prev` (3).

---

## `roman-zoo-force`: forced cutouts wherever a source is covered

`roman-phot` cuts zoo stamps only where it detected a source, so a galaxy
seen in F062 but not in F158 has no F158 tile. `roman-zoo-force` works from
the `roman-ext-vet` CSV:

1. It picks targets: by default the brightest 100 whose detections are all
   `confirmed`, `same_pixel`, `blend_split`, `single` or `unseen_faint`.
2. It finds every exposure and SCA that covers each target.
3. It re-streams **only those SCA files** from MAST.
4. At each target position, detected or not, it cuts a stamp and measures a
   forced 0.5" aperture flux. This is a core flux for "is anything there",
   not a total.
5. It reports the fraction of the aperture that the pipeline DQ flags as
   `JUMP_DET` (cosmic ray), `PERSISTENCE`, `HOT`, `WARM`, saturated or
   unusable.

```bash
roman-zoo-force /data/phot/01062 --plan                     # targets and the SCA files it would stream
roman-zoo-force /data/phot/01062 --n-objects 100            # -> 01062/analysis/forced/
roman-zoo-force /data/phot/01062 --verdicts transient       # look at what ext-vet flagged
roman-zoo-force /data/phot/01062 --target-filter F062 --filter F062,F158
```

Outputs (`analysis/forced/`):

- `{prog}_forced.csv`: one row per target × exposure. It holds:
  - `status`: `ok`, `edge`, `masked` (more than half of the aperture bad),
    `off` (outside the SCA) or `stream_failed`.
  - The forced flux, SNR and mag.
  - `detected`: whether a catalog entry lies within `--detect-radius`.
  - The DQ fractions.
- `_forced_targets.csv`
- `_forced_zoo_pNN.png`: rows are targets, columns are exposures grouped by
  filter. Each row has one stretch, so a non-detection looks as empty as it
  is.
- `{exp_label}_forced_stamps.fits`, one per exposure, in the layout
  `roman-zoo-align --forced` reads.

**Cost** follows the number of distinct SCA files, not targets. Each file
takes about 5 s to get a MAST signed URL plus the download, and the work is
network-bound. `--workers` (default 8) download threads share one MAST login
and hold one SCA each (~0.2 GB). A file that fails is retried with backoff,
then marked `stream_failed`. On 2026-09-30, 110 files took 334 s with 8
threads.

---

## `roman-zoo-align`: the same objects in the same tiles, every exposure

`roman-zoo-align` reads the `zoo_stamps.fits` of every exposure of a
program (or the forced stamps), picks a reference exposure, and
cross-matches its brightest sources in every other exposure by RA/Dec. Each
source gets a fixed grid slot, so tile (r, c) is the same object in every
PNG: blink them, or make a GIF, to hunt for variability. Same-filter repeats
also get **difference** zoos (later minus earliest). Each later stamp is
reprojected onto the earlier stamp's pixels through its WCS, which removes a
roll change between passes. The small offset left over is then measured by
cross-correlation and removed.

```bash
# --nexus-dir is the roman-phot output_root (the folder that holds 01062/)
roman-zoo-align --program 1062 --nexus-dir /data/phot --list
roman-zoo-align --program 1062 --nexus-dir /data/phot
roman-zoo-align --program 1062 --nexus-dir /data/phot --forced          # from roman-zoo-force
roman-zoo-align --program 1062 --nexus-dir /data/phot --drop-artifacts --n-objects 200
```

**Always pass `--nexus-dir`.** Its default is a path on one developer's
machine.

- Exposures are grouped into **fields** by pointing (`--field-split-deg`,
  0.35°). Each field has its own reference (`--reference`, 1-based by start
  time) and grid.
- If `roman-ext-vet` has run, flagged tiles get a corner letter: **D**
  detector, **P** persistence, **S** screened, **T** transient.
  `--drop-artifacts` leaves all four out of the reference anchors.
  `--vet none` turns the marks off.
- Inputs: `exposures/*/*_zoo_stamps.fits`, or with `--forced`
  `analysis/forced/*_forced_stamps.fits`, plus each exposure's
  `metadata.csv` for the pointing. `roman-phot` writes zoo stamps only when
  image mosaics are on (no `--no-image-mosaic`, no `--no-zoo`).

Outputs (`analysis/zoos/` or `analysis/zoos_forced/`):

```
fieldNN/png/{exp_label}_aligned_zoo.png
fieldNN/diff/{filter}_{later}_minus_{earliest}.png       same-filter repeats
fieldNN/fits/{exp_label}_aligned_zoo.fits                with --save-fits
```

| Option | Default | What it means |
| --- | --- | --- |
| `--n-objects` | 400 | Brightest reference sources to track |
| `--tile` | 64 | Output tile size, px |
| `--match-arcsec` | 0.3 | Cross-match radius |
| `--ncols`, `--aspect` | 16:9 | Grid shape |
| `--field`, `--only` | all | Which fields / exposures to render |
| `--register sca\|tile\|none` | sca | Difference zoos: remove the residual offset per SCA pair, per tile, or not at all (`--no-register`) |

---

## `roman-phot-batch`: many exposures on SLURM

`roman-phot-batch` runs `roman-phot` over a list of exposures as a SLURM job
array, in four steps:

- `plan`: find exposures and drop the ones already done.
- `run`: one array task.
- `report`: timing statistics.
- `warm-cache`: build the STPSF cache once.

Everything after `--` in `plan` is passed to `roman-phot`. See
[`slurm/README.md`](../../slurm/README.md) for setup, sizing and the
`submit.sh` wrapper.

```bash
export ROMAN_PHOT_ENV=/shared/roman/env.sh            # see slurm/env.sh.example
slurm/submit.sh --visit-id '01062*'                   # plan + array + report, one cycle
slurm/submit.sh --days 2 -- --no-stpsf                # recent data; roman-phot options after --

# The steps by hand:
roman-phot-batch plan --manifest runs/1062/manifest.jsonl --chunk 2 --visit-id '01062*'
roman-phot-batch run --manifest runs/1062/manifest.jsonl --index 0
roman-phot-batch report --manifest runs/1062/manifest.jsonl
```

Known issues (2026-10-01):

- `plan` always adds `--gaia`.
- `report` looks for outputs one folder too high, so its tables come out
  empty.
- `plan` passes `--snr-threshold 5.0` to `roman-phot` as one argument, which
  `roman-phot` rejects.
