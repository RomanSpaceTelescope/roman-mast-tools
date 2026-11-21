# Workflow: find an exposure and look at it

From "what was taken yesterday?" to pixels on screen, with real program 1062
data. Every command and number here is from a run on 2026-10-01 in an
8 GB container. Reference: [data-access.md](../reference/data-access.md),
[roman-color.md](../reference/roman-color.md).

```bash
export MAST_API_TOKEN=$(cat ~/.mast_token)     # see the README for getting a token
```

## 1. What is on MAST?

```bash
roman-mast --days 3 --no-dark                  # everything from the last 3 days
roman-mast --program 1062                      # one program
roman-mast --visit-id '01062010010010*'        # pass 1 of program 1062
```

The last command lists 24 exposures in 9 s (abridged):

```
  #  Visit ID              Prog  EP  Pass  Seg  Obs  Vis   Exp  Filter   SCAs  RA        Dec        ...  Start (UTC)
  1  0106201001001001001   1062   1     1    1    1    1     1  F062       18  58.62018  -49.36295  ...  2026-09-29T02:31:31
  3  0106201001001001002   1062   1     1    1    1    2     1  F062       18  59.14956  -49.12430  ...  2026-09-29T02:42:57
  5  0106201001001002001   1062   1     1    1    2    1     1  F106       18  59.14956  -49.12430  ...  2026-09-29T02:54:17
 13  0106201001001005001   1062   1     1    1    5    1     1  F158       18  58.62018  -49.36296  ...  2026-09-29T04:13:10
 ...
```

How to read it:

- The 19-digit visit ID is program / execution plan / pass / segment /
  observation / visit.
- Each observation is one filter (obs 1 F062, 2 F106, 3 F129, 5 F158,
  6 F184, 7 F087).
- Each has two visits at two pointings ~0.4° apart, with 2 exposures each.

Pass 2 (`0106201002*`) repeats the pattern ~3 h later, offset ≈55" and
rolled +4.6°.

Save the table with `--csv recent.csv` if you want it in a spreadsheet.

## 2. Pixels on disk: FITS

```bash
roman-fits --visit-id 0106201001001005001 --exposures 1 --scas 1,10 \
    --to fits --out-dir /data/wfi
```

This took 23 s for 2 SCAs:

```
[roman_mast]   SCA 01: wrote /data/wfi/v0106201001001005001_exp01/sca_01.fits  (4088x4088, 67 MB)
[roman_mast]   SCA 10: wrote /data/wfi/v0106201001001005001_exp01/sca_10.fits  (4088x4088, 67 MB)
[roman_mast]   Open in DS9:  ds9 -mosaic /data/wfi/v0106201001001005001_exp01/sca_*.fits
✓ Wrote /data/wfi/v0106201001001005001_exp01/metadata_0106201001001005001_exp01.csv
```

- Drop `--scas` for all 18 SCAs (about 1.2 GB on disk; `--compress` makes it
  smaller).
- The images are in DN/s. The metadata CSV next to them has
  `meta.photometry.conversion_megajanskys` for MJy/sr.

With DS9 running (`ds9 &`), stream straight into it instead:

```bash
roman-fits --visit-id 0106201001001005001 --exposures 1 --to ds9 --dq-flags default
```

This gives all 18 SCAs as one WCS mosaic, the MAST L4 catalog as green
(point) and yellow (extended) circles, and DQ bits as coloured layers.

## 2b. Download once, then work locally (`roman-asdf`, `--l2-dir`)

Streaming is fine for one look. If you will read the same files several
times (several tools, several settings), download the `_cal.asdf` files as
they are on MAST, then point any tool at the folder with `--l2-dir`. No
MAST login is needed after that. Run on 2026-11-21, program 1084:

```bash
roman-asdf --visit-id 0108410003001001001 --exposures 1 \
    --output-root ~/runs/data --workers 6
# [roman_asdf] downloaded 18 file(s), 3.86 GB in 104s (37 MB/s)
# → ~/runs/data/01084/l2/r0108410003001001001_0001_wfiNN_f158_cal.asdf

# The whole focal plane from the local files (18 s), as a PNG
roman-color --mosaic --no-ds9 --save-png --png-bin 8 --workers 4 \
    --l2-dir ~/runs/data/01084/l2 --program 1084 --execution-plan 10 --pass 3 \
    --exposure 1 --gray F158 --out-dir ~/runs/color
```

<p align="center"><img src="../img/focal_plane_1084_f158_gray.jpg" width="900" alt="1084 F158 exposure 1, all 18 SCAs, roman-color --mosaic --gray"></p>

*All 18 SCAs of one 294 s F158 exposure (1084, a high-latitude field),
binned 8×, in their focal-plane layout. `--gray` puts every SCA's sky on
the median (here it moved the skies by −0.018 … +0.023 MJy/sr: mostly
the per-SCA flux-scale error that `roman-zp-correct` fixes, see
[mosaic-sky-and-l3.md](mosaic-sky-and-l3.md)).*

- `--scas 1,2,4,5` downloads only some SCAs (~214 MB each).
- Files already on disk are skipped, so re-running a download is cheap.
- Positional `EXPOSURE_DIR` arguments put the files inside existing
  `roman-phot` exposure folders instead (`<exposure>/l2/`).
- Every tool that takes the MAST search flags takes `--l2-dir`
  (`roman-mosaic`, `roman-phot`, `roman-color`, `roman-fits`, ...). The
  flags then select among the local files.

## 3. A picture without DS9

```bash
# Full-resolution grayscale PNG of one SCA (23 s, 4088 x 4846 px, 15 MB)
roman-color --sca 10 --program 1062 --pass 1 \
    --gray observation=5,visit=1,exposure=1 --no-ds9 --out-dir /data/color

# Colour: F062 / F129 / F158 at the same pointing (78 s, three FITS + PNG)
roman-color --sca 10 --program 1062 --pass 1 --visit 1 --exposure 1 \
    --blue observation=1 --green observation=3 --red observation=5 \
    --no-ds9 --save-png --png-bin 4 --out-dir /data/color/rgb
```

The grayscale PNG has a title block: visit, exposure, filter, exposure time
(306.8 s), RA/Dec, start time, ecliptic and galactic coordinates. The
1062 field is high-latitude (b = −48°): a few bright stars with
diffraction spikes, many galaxies, a faint horizontal banding pattern, and a
glow in the top-left corner of SCA 10.

For the colour image, the logged pixel shifts between filters were (0, 0):
exposures at the same pointing land on the same pixels. Different pointings
(visit 1 vs 2, pass 1 vs 2) will **not** align, because roman-color aligns
in pixel space.

For the whole focal plane, use `roman-color --mosaic --gray ... --png-bin 4`,
or look at the `image/` mosaics that `roman-phot` writes.

## 4. Every header keyword

```bash
roman-metadata --visit-id 0106201001001005001 --exposures 1 --scas 1-4 -o meta_f158.csv
```

This took 29 s and wrote 4 rows × 166 columns: `meta.exposure.start_time`
2026-09-29T04:13:10.391, `effective_exposure_time` 306.76 s,
`meta.instrument.optical_element` F158, … In pandas, read it with
`dtype={'visit_id': str}`.

## 5. One SCA, interactively

```bash
roman-view-sca --program 1062 --pass 1 --observation 5 --visit 1 \
    --exposure 1 --sca 10 --display mpl --channels --grid
```

This opens a matplotlib window with RA/Dec, pixel, value and DQ under the
cursor, and the 32 readout channels and 8 sections drawn.

Add `--phot --phot-out sca10.csv` for a quick DAOStarFinder list (3390
detections, 415 at SNR ≥ 5, 31 s). Add `--cache-dir ./cache` so the next run
skips the download. Use `roman-phot` for real photometry.

No token? The pre-launch simulated tutorial set is still public:

```bash
roman-view-sca --display mpl s3://stpubdata/roman/nexus/soc_simulations/tutorial_data/roman-2026.2/ \
    r0003201001001001004_0001_wfi11_f106_cal.asdf
```

## 6. The same in Python

```python
from roman_mast import list_data
from roman_fits import stream_materialized

res = list_data(visit_id='0106201001001005001', sca_only=True)
exp = res.select(('0106201001001005001', 1))          # visit, exposure number
dms = stream_materialized(exp, res.missions, scas=[10])
img = dms[10].data * dms[10].meta.photometry.conversion_megajanskys   # MJy/sr
ra, dec = dms[10].meta.wcs(2044, 2044)                # (58.738, -49.475)
```

Streaming one SCA takes 5–15 s. Read the arrays straight away: `res.stream()`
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
- A hang with no output: check you are not pointing at `mastint` (`--server`).
