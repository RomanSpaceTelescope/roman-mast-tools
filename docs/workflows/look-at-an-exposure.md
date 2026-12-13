# Workflow: find an exposure and look at it

From "what was taken yesterday?" to pixels on screen, with real program 1059
data (Carina, observed on 2026-10-23). Every command and number here is from
a run on 2026-12-13 **without a MAST token** (4 CPUs, 16 GB). Reference: [data-access.md](../reference/data-access.md),
[roman-color.md](../reference/roman-color.md).

```bash
roman-mast --check-token     # optional: no token is needed (Roman data on MAST are public)
```

## 1. What is on MAST?

```bash
roman-mast --days 3 --no-dark                  # everything from the last 3 days
roman-mast --program 1059                      # one program
roman-mast --visit-id '01059010010010*'        # pass 1 of program 1059
```

The last command lists 144 exposures in 38 s (abridged; the table prints
the first 100):

```
  #  Visit ID              Prog  EP  Pass  Seg  Obs  Vis   Exp  Filter   SCAs  RA         Dec        ...  Start (UTC)
  1  0105901001001001001   1059   1     1    1    1    1     1  F062       18  159.21259  -58.11781  ...  2026-10-23T06:07:41
  7  0105901001001001002   1059   1     1    1    1    2     1  F062       18  159.35156  -58.53311  ...  2026-10-23T06:38:02
 13  0105901001001001003   1059   1     1    1    1    3     1  F062       18  159.49379  -58.94825  ...  2026-10-23T07:08:10
 73  0105901001001005001   1059   1     1    1    5    1     1  F158       18  159.21260  -58.11781  ...  2026-10-23T12:04:04
 ...
```

How to read it:

- The 19-digit visit ID is program / execution plan / pass / segment /
  observation / visit.
- Each observation is one filter (obs 1 F062, 2 F087, 3 F106, 4 F129,
  5 F158, 6 F184, 7 F213, 8 F146).
- Each has three visits at three pointings ~0.42° apart in Dec, with 6
  dithered exposures each (250 s): 8 × 3 × 6 = 144 exposures.

1059 has one pass and one epoch, so pass 1 is the whole program, taken
between 06:07 and 17:18 UTC. The visit order alternates (obs 1 goes
north → south, obs 2 south → north), so visit 1 is not always the same
pointing: check RA/Dec before combining visits.

Save the table with `--csv recent.csv` if you want it in a spreadsheet.

## 2. Pixels on disk: FITS

```bash
roman-fits --visit-id 0105901001001005001 --exposures 1 --scas 1,10 \
    --to fits --out-dir /data/wfi
```

This took 29 s for 2 SCAs:

```
[roman_mast] No MAST token: anonymous access (public data only). ...
[roman_mast]   SCA 01: wrote /data/wfi/v0105901001001005001_exp01/sca_01.fits  (4088x4088, 67 MB)
[roman_mast]   SCA 10: wrote /data/wfi/v0105901001001005001_exp01/sca_10.fits  (4088x4088, 67 MB)
✓ Wrote /data/wfi/v0105901001001005001_exp01/metadata_0105901001001005001_exp01.csv
```

- Drop `--scas` for all 18 SCAs (about 1.2 GB on disk; `--compress` makes it
  smaller).
- The images are in DN/s. The metadata CSV next to them has
  `meta.photometry.conversion_megajanskys` for MJy/sr.
- Open the FITS in any FITS viewer. Each file has a SIP WCS.

## 3. A picture

```bash
# Full-resolution grayscale PNG of one SCA (63 s, 4088 x 5097 px, 13 MB)
roman-color --sca 10 --program 1059 --pass 1 \
    --gray observation=5,visit=1,exposure=1 --out-dir /data/color

# Color: F062 / F106 / F158 at the same pointing (86 s, three FITS + PNG)
roman-color --sca 10 --program 1059 --pass 1 --visit 1 --exposure 1 \
    --blue observation=1 --green observation=3 --red observation=5 \
    --save-png --png-bin 4 --out-dir /data/color/rgb
```

The grayscale PNG has a title block: visit, exposure, filter, exposure time
(249.8 s), RA/Dec, start time, ecliptic and galactic coordinates, pitch and
roll. The 1059 field is in the Galactic plane (b = +0.7°): SCA 10 is packed
with stars, dozens of them saturated with diffraction spikes, over faint
patchy nebulosity. The colour image (1022 × 1237 px at `--png-bin 4`) shows
red, dust-reddened stars next to blue foreground ones.

For the color image, the logged pixel shifts between filters were (0, 0):
obs 1, 3 and 5 visit 1 are at the same pointing (159.213, −58.118), so they
land on the same pixels. Different pointings
(visit 1 vs 2, pass 1 vs 2) will **not** align, because roman-color aligns
in pixel space.

For the whole focal plane, use `roman-color --mosaic --gray ... --png-bin 4`,
or look at the `image/` mosaics that `roman-phot` writes.

## 4. Every header keyword

```bash
roman-metadata --visit-id 0105901001001005001 --exposures 1 --scas 1-4 -o meta_f158.csv
```

This took 14 s and wrote 4 rows × 175 columns: `meta.exposure.start_time`
2026-10-23T12:04:04.187, `effective_exposure_time` 249.84 s,
`meta.instrument.optical_element` F158, … In pandas, read it with
`dtype={'visit_id': str}`.

## 5. One SCA, interactively

```bash
roman-view-sca --program 1059 --pass 1 --observation 5 --visit 1 \
    --exposure 1 --sca 10 --channels --grid
```

This opens a matplotlib window with RA/Dec, pixel, value and DQ under the
cursor, and the 32 readout channels and 8 sections drawn. Add
`--save-png sca10.png` to write the figure to a file.

Add `--phot --phot-out sca10.csv` for a quick DAOStarFinder list (33847
detections, 17653 at SNR ≥ 5; 72 s with `--save-png` and the download).
In this crowded field many faint "detections" are blends and noise. Add
`--cache-dir ./cache` so the next run skips the download. Use `roman-phot`
for real photometry.

The pre-launch simulated tutorial set is public too:

```bash
roman-view-sca s3://stpubdata/roman/nexus/soc_simulations/tutorial_data/roman-2026.2/ \
    r0003201001001001004_0001_wfi11_f106_cal.asdf
```

## 6. The same in Python

```python
from roman_mast import list_data
from roman_fits import stream_materialized

res = list_data(visit_id='0105901001001005001', sca_only=True)
exp = res.select(('0105901001001005001', 1))          # visit, exposure number
dms = stream_materialized(exp, res.missions, scas=[10])
img = dms[10].data * dms[10].meta.photometry.conversion_megajanskys   # MJy/sr
ra, dec = dms[10].meta.wcs(2044, 2044)                # (159.466, -58.094)
```

Streaming one SCA takes 5–15 s (13 s for this one, search included). Read the arrays straight away: `res.stream()`
gives lazy files whose MAST URLs expire after about 60 s, and
`stream_materialized` avoids that.

## If something fails

- `401 Only authorized users…` with "token accepted" in the log: MAST had a
  temporary outage on 2026-10-01. Wait and retry.
- `InvalidQueryError`: more than four search filters. MAST rejects those;
  use `--visit-id` (exact or wildcard) or fewer fields.
- Thousands of unrelated rows: `--visit-id` together with `--detector`.
  MAST ignores the visit ID then; drop `--detector` and use `--scas`.
- `'MastMissionsClass' object has no attribute 'read_product'`: the wrong
  astroquery is installed; see [INSTALL.md](../../INSTALL.md).
