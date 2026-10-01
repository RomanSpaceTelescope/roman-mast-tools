# `roman-color`: colour composites and full-resolution grayscale PNGs

`roman-color` makes pictures:

- **RGB**: three exposures in three filters, one SCA (`--sca N`) or the
  whole focal plane (`--mosaic`). Shown in DS9 and/or saved as a PNG.
- **Gray**: one exposure in one filter (`--gray`), as a full-resolution
  PNG with the same title block as the `roman-phot` image mosaics.

Images are converted to MJy/sr (`meta.photometry.conversion_megajanskys`)
and shown with an asinh stretch.

Walk-through: [workflows/look-at-an-exposure.md](../workflows/look-at-an-exposure.md).

---

## Choosing the three exposures

Each layer (`--blue`, `--green`, `--red`) is a `key=value,...` spec. Allowed
keys: `program`, `pass`, `execution_plan`, `segment`, `observation`, `visit`,
`filter` (or `optical_element`), `detector`, `data_level`, and `exposure`.
`visit_id` is **not** accepted in a spec (it is silently ignored), and there
is no `--visit-id` flag; use the separate fields.

The top-level `--program`, `--pass`, `--execution-plan`, `--segment`,
`--observation`, `--visit` and `--exposure` are inherited by every layer
that doesn't set them itself. `--filters BLUE,GREEN,RED` is shorthand for
three `filter=` specs.

Each layer must resolve to one exposure **at the same pointing** (alignment
is in pixel space; see below). In 1062 the two visits of each observation
are at different pointings, so pin the visit:

```bash
# SCA 10, pass 1, visit 1, exposure 1: F062 (obs 1) / F129 (obs 3) / F158 (obs 5)
roman-color --sca 10 --program 1062 --pass 1 --visit 1 --exposure 1 \
    --blue observation=1 --green observation=3 --red observation=5 \
    --no-ds9 --save-png --png-bin 4 --out-dir /data/color

# The same by filter name
roman-color --sca 10 --program 1062 --pass 1 --visit 1 --exposure 1 \
    --filters F062,F129,F158 --save-png
```

The first command took 78 s and wrote three aligned FITS files and
`rgb_sca10.png` (1022 × 1022 px with `--png-bin 4`). The measured shifts
were (0, 0) px: repeats at one pointing land on the same pixels.

Both forms were run on 2026-10-01 and gave the same image (69–78 s). Each
layer's MAST search must stay within four filters (see
[data-access.md](data-access.md#search-flags-shared-by-all-tools)).
`exposure` is matched on our side and doesn't count, but
`program, pass, observation, visit` plus `filter` would be five, and MAST
rejects that with `InvalidQueryError`.

```bash
# Re-render from the aligned FITS already in --out-dir (no streaming):
# fast way to try other stretches
roman-color --sca 10 --program 1062 --pass 1 --visit 1 --exposure 1 \
    --blue observation=1 --green observation=3 --red observation=5 \
    --out-dir /data/color --from-cache --save-png

# Co-add exposures 1 and 2 of each filter (same SCA, inverse-variance) first
roman-color --sca 10 --program 1062 --pass 1 --visit 1 --exposure 1-2 \
    --blue observation=1 --green observation=3 --red observation=5 --save-png

# Whole focal plane into DS9 (18 RGB frames locked by WCS) and a PNG
roman-color --mosaic --program 1062 --pass 1 --visit 1 --exposure 1 \
    --blue observation=1 --green observation=3 --red observation=5 --save-png
```

**Memory.** `--mosaic` RGB holds 54 SCAs in memory and will probably not fit
on a 7–8 GB machine. Run it on a larger node.

## Grayscale (`--gray`)

```bash
# One SCA, full resolution (4088 x 4846 px PNG with the title block; 23 s)
roman-color --sca 10 --program 1062 --pass 1 \
    --gray observation=5,visit=1,exposure=1 --no-ds9 --out-dir /data/color

# The whole exposure in the WFI focal-plane layout. Full resolution is a
# ~27600 x 17500 px PNG (~270 MB); --png-bin 4 makes it 16x smaller
roman-color --mosaic --program 1062 --pass 1 \
    --gray observation=5,visit=1,exposure=1 --png-bin 4 --out-dir /data/color
```

`--gray F158` (a bare filter) uses `--exposure` and the global selection.
The file is `{visit_id}_{NNNN}_{filter}_gray_sca{NN}.png` (or `…_gray_mosaic.png`)
unless `--save-png PATH` names it. Gray mode writes no FITS and uses no DS9.
SCAs are streamed one at a time, so the full mosaic peaks around 3 GB.
The title shows pitch and roll only when `roman_opup_tools` is installed.

## Output folder

`--out-dir`, or else `<output_root>/<PPPPP>/pass{NNN}_exp{NN}_B{F}-G{F}-R{F}_sca{NN}/`
(`…_mosaic/` with `--mosaic`), where `output_root` comes from `config.ini`
as for `roman-phot` (or the current folder). Inside:

| File | When |
| --- | --- |
| `{blue,green,red}_obs{OO}_exp{NN}_{filter}_sca{SS}.fits` | RGB: aligned layers, all with the blue layer's WCS |
| `rgb_sca{NN}.png`, `rgb_mosaic.png` | `--save-png` (or the PATH you give) |
| `mosaic_{red,green,blue}.fits` | `--mosaic` with DS9: 18-extension files pushed to DS9 |
| `stitched_{red,green,blue}.fits` | `--mosaic --save-fits`: one north-up image per channel on a common WCS |

## How RGB alignment works

1. Each layer's query must match one exposure; add `observation=`/`visit=`
   if it warns about several.
2. One SCA per layer is streamed (`stream_materialized`) and converted to
   MJy/sr.
3. **Blue is the reference.** Green and red are aligned to it in pixel space
   by FFT cross-correlation. The peak is searched within ±10 px of zero:
   real offsets between repeats are small, and a wider search locks onto
   differences in source density between filters. The shift is applied with
   a cubic spline, and the edges are re-masked so NaNs don't smear.
4. Alignment uses pixels, not the WCS. Exposures at different pointings or
   roll angles will not line up; use `roman-zoo-align` or reproject the FITS
   yourself.
5. Stretch per channel: `[median − 1σ, median + gain·σ]` with
   gain = 30 (blue), 25 (green), 20 (red) and 25 for gray (`GAIN_SIGMA`,
   `LOW_SIGMA` in `roman_color.py`). In `--mosaic` one stretch per channel
   is shared by all 18 SCAs, so colours match across the focal plane.
6. DS9 (skipped with `--no-ds9`): `frame new rgb`, one channel at a time.
   If DS9 is unavailable after a PNG/FITS was written, the run warns and
   exits cleanly.

## Options

| Option | What it means |
| --- | --- |
| `--sca N` / `--mosaic` | One SCA, or all 18 |
| `--blue`, `--green`, `--red` SPEC; `--filters B,G,R` | The three layers |
| `--gray FILTER\|SPEC` | Grayscale mode |
| `--exposure N`, `1-3`, `1,3` | Exposure(s); a list or range is co-added per SCA first |
| `--save-png [PATH]` | Write the PNG (default name in `--out-dir`) |
| `--png-bin N` | Average N × N pixels per PNG pixel; 1 = full resolution. Default 1 with `--sca`/`--gray`, 4 with `--mosaic` |
| `--png-wcs` | `--mosaic`: reproject the PNG north-up instead of the fixed focal-plane layout (more RAM, blank corners) |
| `--save-fits` | `--mosaic`: `stitched_*.fits` |
| `--from-cache` | Reuse the aligned FITS in `--out-dir` |
| `--no-ds9` | PNG/FITS only |
| `--workers N` | SCAs streamed at once per filter (default 8; 4 with `--gray`) |
| `--out-dir`, `--config` | Output folder / config file |
