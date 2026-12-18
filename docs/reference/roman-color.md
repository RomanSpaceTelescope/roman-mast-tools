# `roman-color`: colour composites and grayscale PNGs

`roman-color` makes pictures of WFI data:

- **RGB**: three exposures in three filters, one SCA (`--sca N`) or the
  whole focal plane (`--mosaic`). Shown in DS9 and/or saved as a PNG.
- **Gray**: one exposure in one filter (`--gray`), as a full-resolution
  PNG with the same title block as the `roman-phot` image mosaics.

Where the pixels come from:

| Source | RGB | Gray |
| --- | --- | --- |
| MAST (default) or local L2 files (`--l2-dir`) | `--blue/--green/--red SPEC` or `--filters B,G,R` | `--gray FILTER\|SPEC` |
| The aligned FITS of an earlier RGB run | `--from-cache` | (none) |
| `roman-fits --stack` folders | `--blue-stack/--green-stack/--red-stack DIR` | `--gray ... --stack-dir DIR` |
| `roman-mosaic` folders | `--blue-mosaic/--green-mosaic/--red-mosaic DIR` | `--mosaic-dir DIR` |

Images are converted to MJy/sr (`meta.photometry.conversion_megajanskys`,
or `PHOTMJSR` for stacks) and shown with an asinh stretch unless you pick
another one for gray.

Walk-through: [workflows/look-at-an-exposure.md](../workflows/look-at-an-exposure.md).

---

## Choosing the exposures

Each layer (`--blue`, `--green`, `--red`, and `--gray` when it is not a bare
filter name) is a `key=value,...` spec. Allowed keys: `program`, `pass`,
`execution_plan`, `segment`, `observation`, `visit`, `filter` (or
`optical_element`), `detector`, `data_level`, and `exposure` (required).

- **Give the spec as its own word**: `--blue filter=F062,exposure=4`, not
  `--blue=filter=F062,...`.
- **Unknown keys are dropped without a warning.** That includes `visit_id`
  and typos such as `observaton=5`. The search then runs without that
  field. There is no `--visit-id` flag; use the separate fields.
- **Global flags fill in what a spec leaves out.** `--program`, `--pass`,
  `--execution-plan`, `--segment`, `--observation`, `--visit` and
  `--exposure` apply to every layer that does not set them itself, so the
  layers can also come from different programs or passes.
- **`--filters BLUE,GREEN,RED`** is shorthand for three `filter=` specs and
  needs `--exposure`.
- **`--exposure 1-2` (or `1,3`) co-adds** those exposures per SCA first
  (inverse-variance weighted, bad-pixel DQ bits dropped, as `roman-fits
  --stack`). Exposures are streamed one at a time, so memory does not grow
  with their number.
- **One exposure per layer.** If a layer matches several exposures with the
  same number, roman-color warns and takes the first; add `observation=` or
  `visit=` to pick.
- **`--l2-dir PATH`** picks the exposures from local `*_cal.asdf` files
  instead of MAST (a folder searched recursively, a `cal_files.txt`, or one
  file; repeatable), for example `roman-l1-batch`'s `<root>/<program>/l2`.
  The specs select among them as they would on MAST.

Each layer's MAST search must stay within four filters (see
[data-access.md](data-access.md#search-flags-shared-by-all-tools)).
`exposure` is matched on our side and doesn't count, but
`program, pass, observation, visit` plus `filter` would be five, and MAST
rejects that with `InvalidQueryError`.

In 1062 the two visits of each observation are at different pointings, so
pin the visit (alignment is in pixel space; see below):

```bash
# SCA 10, pass 1, visit 1, exposure 1: F062 (obs 1) / F129 (obs 3) / F158 (obs 5)
roman-color --sca 10 --program 1062 --pass 1 --visit 1 --exposure 1 \
    --blue observation=1 --green observation=3 --red observation=5 \
    --no-ds9 --save-png --png-bin 4 --out-dir /data/color

# The same by filter name
roman-color --sca 10 --program 1062 --pass 1 --visit 1 --exposure 1 \
    --filters F062,F129,F158 --no-ds9 --save-png

# Co-add exposures 1 and 2 of each filter (same SCA) first
roman-color --sca 10 --program 1062 --pass 1 --visit 1 --exposure 1-2 \
    --blue observation=1 --green observation=3 --red observation=5 --save-png

# A layer can override the globals: red from another program and pass
roman-color --sca 3 --program 1047 --pass 1 \
    --blue filter=F087,exposure=2 --green filter=F129,exposure=2 \
    --red program=1052,pass=3,filter=F184,exposure=1
```

On 2026-10-01 the first two commands each took 69–78 s, gave the same image
and measured shifts of (0, 0) px: repeats at one pointing land on the same
pixels.

## RGB of one SCA (`--sca N`)

1. Each layer's search is run and one SCA per layer is streamed, converted
   to MJy/sr, and its SIP WCS (degree 4) is read.
2. **Blue is the reference.** Green and red are aligned to it in pixel
   space by FFT cross-correlation. Each image is first scaled by its own
   clipped median and rms and clipped at ±10σ, so a few saturated stars
   can't pin the peak at zero. The peak is searched within ±10 px of zero:
   real offsets between repeats are small, and a wider search locks onto
   differences in source density between filters. The shift is whole
   pixels; edges shifted in from outside are masked.
3. **The WCS is not used for alignment.** Exposures at different pointings
   or roll angles will not line up. Use `roman-zoo-align`, a reprojected
   `roman-fits --stack`, or the `roman-mosaic` route below.
4. The three aligned layers are written as FITS, all with blue's WCS (see
   [Output files](#output-files)).
5. `--save-png` writes the PNG (with the title described below).
6. Unless `--no-ds9`: a new DS9 RGB frame, one channel at a time, with the
   same limits and an asinh scale, aligned on the image (not the WCS).
   Needs `pyds9` and a running `ds9 &`. If DS9 is unavailable after a PNG
   was written, the run warns and exits cleanly; with no file output asked
   for, it fails.

## RGB of the whole focal plane (`--mosaic`)

```bash
# Focal plane PNG, no DS9 (1043 EP3 pass 1, exposure 4)
roman-color --mosaic --program 1043 --execution-plan 3 --pass 1 --exposure 4 \
    --filters F062,F129,F213 --no-ds9 --save-png

# Also stitched FITS on one north-up WCS, as a single 3-extension file
roman-color --mosaic --program 1043 --execution-plan 3 --pass 1 --exposure 4 \
    --filters F062,F129,F213 --no-ds9 --save-fits --fits-layout mef
```

- All 18 SCAs of each filter are streamed (`--workers` at a time, default 8)
  and each SCA is aligned on its own, as above (also `--workers` at a time).
- **One stretch per channel** is computed from all 18 SCAs together, so
  colours match across the focal plane.
- **PNG layout.** By default the SCAs are tiled in the fixed WFI focal-plane
  layout, with no reprojection: compact, and the same orientation every run
  (+X focal plane to the left, as roman-phot's mosaics). `--png-wcs`
  reprojects them onto a common north-up sky grid instead; that holds three
  full-focal-plane arrays in memory and adds blank corners from the roll.
  `--png-bin` defaults to 4 here (1 = full resolution, about 1.3 GB of
  memory for the image).
- **`--save-fits`** stitches each channel onto one north-up WCS (the grid
  `--png-wcs` uses) as plain float32 FITS. `--fits-layout split` (default)
  writes `stitched_{red,green,blue}.fits`; `mef` writes one
  `stitched_rgb.fits` with `RED`, `GREEN`, `BLUE` extensions on the shared
  WCS, which Pixel Clarity (the VS Code FITS viewer) opens as an RGB
  composite; `both` writes both. The MEF is written one channel at a time.
- **DS9** gets one RGB frame: three 18-extension files
  (`mosaic_{red,green,blue}.fits`, also written to the output folder) loaded
  with `fits mosaicimage wcs`, so DS9 places the SCAs by their WCS.

## Re-rendering from the cache (`--from-cache`)

Every streamed RGB run writes the aligned FITS. `--from-cache` reads them
back instead of streaming, so you can try stretches and sky settings in
seconds. Use the same selection flags (the default folder is built from
them) or the same `--out-dir`.

```bash
# Re-render from the aligned FITS already in --out-dir (no streaming)
roman-color --sca 10 --program 1062 --pass 1 --visit 1 --exposure 1 \
    --blue observation=1 --green observation=3 --red observation=5 \
    --out-dir /data/color --from-cache --no-ds9 --save-png

# The whole focal plane from its 54 cached FITS
roman-color --mosaic --from-cache --program 1043 --execution-plan 3 --pass 1 \
    --exposure 4 --filters F062,F129,F213 --no-ds9 --save-png
```

With `--sca` it looks for `{channel}_obs{OO}_exp{NN}_{FILTER}_sca{NN}.fits`
built from the spec, else the first file matching `{channel}_*_sca{NN}.fits`.
`--mosaic` takes the first match per channel and SCA. Not available with
`--gray`, stacks or mosaic folders.

## Stretch

**Automatic.** Each channel runs from `bkg − 1 rms` (black) to
`bkg + gain × rms` (full colour), with bkg and rms from sigma-clipped
statistics of its pixels and gain = 30 (blue), 25 (green), 20 (red). The red
gain is lower to push the reddest (lowest-throughput) filter harder, so the
composite doesn't go blue. With `--mosaic` the statistics pool every 8th
pixel of all SCAs. The log prints each channel's numbers, e.g.
`png red: bkg=0.1755  rms=0.01711  limits=[0.1584, 0.5178]  asinh`
(1062 SCA 10, F158).

**By hand.** `--blue-limits LO HI`, `--green-limits LO HI`,
`--red-limits LO HI` set the limits in MJy/sr:

| value | what it means |
| --- | --- |
| a number, e.g. `0.6` or `-0.05` | that limit, in MJy/sr |
| `auto` | keep the automatic value for that side |

They work in every RGB mode (`--sca`, `--mosaic` with one set for all SCAs,
`--from-cache`, stacks, mosaic folders) and in DS9, and the log shows the
change, e.g. `limits=[1.206, 4.279] -> [1.25, 2.5] (--red-limits)`. LO must
be below HI; a value that is not a number or `auto` is refused, and so are
these flags with `--gray` / `--mosaic-dir` (use the `--gray-*` flags there).

```bash
# First run: the log shows bkg, rms and the automatic limits per channel
roman-color --sca 7 --program 1043 --execution-plan 3 --pass 1 --exposure 4 \
    --filters F062,F129,F213 --no-ds9 --save-png

# Rerun from the cache with hand-set limits ("auto" keeps that side)
roman-color --sca 7 --program 1043 --execution-plan 3 --pass 1 --exposure 4 \
    --filters F062,F129,F213 --no-ds9 --save-png --from-cache \
    --blue-limits -0.05 0.6 --green-limits auto 0.7 --red-limits 1.25 2.5
```

On that SCA (2026-10-05) the title weights went from 0.20/0.38/0.42 (R/G/B)
to 0.20/0.42/0.38, and a blue LO below the sky turned the sky blue. Limits
are absolute, so the same numbers won't suit another filter or sky level.

**Channel weight.** The RGB title gives each channel's weight
`1/(hi − lo)`, normalised so R + G + B = 1: the higher it is, the brighter
a given MJy/sr shows up in that colour.

**Changing the gains.** The gains and the low cut are constants at the top
of `roman_color.py`, shared by DS9 and the PNGs:

```python
GAIN_SIGMA = {'blue': 30.0, 'green': 25.0, 'red': 20.0, 'gray': 25.0}
LOW_SIGMA = 1.0
```

Raise a channel's gain if that colour is too weak, lower it if it
saturates. Raise `LOW_SIGMA` for a darker sky.

RGB is always asinh. Gray has its own flags; see [Grayscale](#grayscale---gray).

## Sky levels across SCAs (`--sky match|keep`)

Each SCA has its own sky level, a fixed per-detector pattern, so a
focal-plane picture reads as 18 panels and an RGB one gets a colour tint
per SCA.

| Option | What it means |
| --- | --- |
| `--sky match` | For each SCA (and each RGB channel), the sky is the sigma-clipped median of every 13th pixel; one offset moves it to the median of the SCA skies. An offset, not a scale, so sources keep their MJy/sr above the sky. Same estimator as `roman-mosaic --sky match`. |
| `--sky keep` | As calibrated. |
| (default) | `match` for gray focal planes, `keep` for RGB. |

- It applies to focal planes built from several SCAs: `--mosaic` (streamed,
  `--from-cache`, stacks) and `--gray --mosaic` (streamed, `--stack-dir`).
  With `--sca N` there is nothing to match (a note is printed). It is
  refused with roman-mosaic folders, whose sky was set by roman-mosaic.
- The aligned per-SCA FITS are always written as calibrated, so
  `--from-cache` can be run with either setting. `--save-fits` and the DS9
  frames get the matched data; stitched FITS then carry `MOSSKY = 'match'`
  and `SKYLEVEL` (the common level), as roman-mosaic does.
- The RGB title says `SCA skies matched`; the gray colorbar says
  `MJy/sr  (SCA sky offsets removed, sky = …)`.

Measured on 1043 EP3 pass 1, exposure 4 (2026-10-04): the SCA skies, as %
of the median of 6 SCAs, ranged from −5 % to +15 %, differently per filter.
SCA 10 was −2 % in F062 and +7 % in F213, so it came out red-tinted with
`keep` and neutral with `match`. In the 1084 F158 mosaic the per-SCA
offsets (−16 % to +11 %) were the same in all 12 exposures to within
0.002 MJy/sr.

## Grayscale (`--gray`)

```bash
# One SCA, full resolution (4088 x 4846 px PNG with the title block; 23 s)
roman-color --sca 10 --program 1062 --pass 1 \
    --gray observation=5,visit=1,exposure=1 --no-ds9 --out-dir /data/color

# The whole exposure in the WFI focal-plane layout. Full resolution is a
# ~27600 x 17500 px PNG (~270 MB); --png-bin 4 makes it 16x smaller
roman-color --mosaic --program 1062 --pass 1 \
    --gray observation=5,visit=1,exposure=1 --png-bin 4 --out-dir /data/color

# A bare filter name takes --exposure and the global selection
roman-color --gray F213 --exposure 1 --program 1043 --execution-plan 3 \
    --pass 1 --mosaic --png-bin 4

# A roman-fits --stack folder instead of MAST (the --gray value is required
# but not used; the filter comes from the stack)
roman-color --gray F184 --mosaic --stack-dir stacks/v0108402001001001001_stack02 --png-bin 4
```

- Always writes a PNG (no `--save-png` needed); no FITS, no DS9.
  `--png-bin` defaults to 1 for `--sca` and `--mosaic` alike.
- SCAs are streamed 4 at a time by default (`--workers`), each kept only as
  its image; the full focal plane peaked around 3 GB on 2026-10-01.
- The focal-plane PNG is on roman-phot's dark frame: every SCA outlined and
  labelled `WFInn` (dimmed when missing), title in the top-centre gap,
  colorbar in the corner below WFI09, logo below WFI18. A single SCA gets a
  title band above and the colorbar below.

**Stretch.** `--gray-stretch asinh|sqrt|log|linear` (default asinh) sets
the curve; sqrt and log lift the faint end. The limits depend on the source:

| Source | Black level | White level |
| --- | --- | --- |
| MAST, a roman-phot `{exp_label}_summary.csv` exists for the exposure | bkg + `--gray-lo-sigma` × rms (default +1, so the sky is black). rms is roman-phot's; bkg is roman-phot's, or the common sky after `--sky match` on a focal plane. | `--gray-hi-mjysr`, else the `--gray-hi-pct` percentile (default 99.5) of the pixels |
| MAST, no summary | bkg − 1 rms (sky dark gray) | bkg + 25 rms; the `--gray-*` limit flags are not used |
| `--stack-dir` | bkg + `--gray-lo-sigma` × rms, from the stack's own pixels | `--gray-hi-mjysr`, else `--gray-hi-pct` |
| `--mosaic-dir` | sky + `--gray-lo-sigma` × rms | `--gray-hi-mjysr`, else `--gray-hi-pct` |

If the white level ends up below the black one, it falls back to bkg + 25 rms.
The summary is looked up under
`<output_root>/<program>/exposures/<exp_label>/` (from `config.ini`).

**Stack titles.** With `--stack-dir` the title lists the stacked exposures
(`Exp: 0001,0002  F184  2×294.1s`), how they were combined (`same-SCA, no
resampling` or `reprojected onto Exp 0001, registered`) and the folder name.
Stacks written by the current roman-fits carry the V1 pointing
(`RA_V1`, `DEC_V1`, `PA_V3`) and the member list; for older ones the title shows the image
centre from the WCS, marked `(image centre)`, without pitch/roll. On 1084
SCA 1 the two were 0.5° apart (263.45/72.63 vs 264.42/73.06), because the
WFI sits off the telescope axis.

## From roman-mosaic folders (`--mosaic-dir`, `--*-mosaic`)

No MAST, PNG only, no DS9. The folders are `roman-mosaic` outputs
(`<label>/` with `tiles/`; see
[stacks-and-mosaics.md](stacks-and-mosaics.md#roman-mosaic-gap-filled-sky-mosaics)).

```bash
# Grayscale, whole mosaic, binned to stay under 8192 px
roman-color --mosaic-dir mosaics/prog01084_filter_F158_dither01_n12 \
    --gray-stretch sqrt --gray-lo-sigma -1

# RGB from three mosaics; SCA 7 of the blue mosaic's first exposure at
# full resolution, gap-filled by the other exposures
roman-color --blue-mosaic  mosaics/prog01043_filter_F062_dither01_n12 \
            --green-mosaic mosaics/prog01043_filter_F129_dither01_n12 \
            --red-mosaic   mosaics/prog01043_filter_F213_dither01_n12 --sca 7

# Only the first exposure's SCA outlines (chip gaps and dither edges blank)
roman-color --blue-mosaic <F062-dir> --green-mosaic <F129-dir> \
    --red-mosaic <F213-dir> --clip-to-scas
```

- **Area.** The whole mosaic by default, binned so the longest side stays
  under 8192 px (`--png-bin N` to choose). `--sca N` = the area of SCA N in
  the (blue) mosaic's first exposure, at full resolution, filled in from the
  other exposures, blank outside its outline. `--clip-to-scas` blanks
  everything outside the first exposure's SCA outlines. Both need the
  folder's `mosaic_footprint.csv`; mosaics made before roman-mosaic wrote
  it (2026-10-03) don't have one, so rebuild them.
- **Gray** uses roman-mosaic's renderer with the `--gray-*` flags (title,
  compass, colorbar that notes roman-mosaic's sky matching).
- **RGB.** The blue mosaic's grid is the frame. Green and red are resampled
  onto it through their WCS, then a cross-correlation on the central
  1024 × 1024 px measures any leftover shift (±10 px, whole binned pixels)
  and removes it. Pixels missing in any of the three filters are black.
  `--save-fits` also writes the three resampled channels
  (`{channel}_{label}_bin{N}.fits`).
- `--filters`, the layer specs, `--from-cache`, stacks, `--png-wcs` and
  `--sky` are refused here.

On 1043 EP3 pass 1 (2 exposures per filter, SCAs 1–6, 2026-10-03) the whole
RGB frame took 15 s and 1.1 GB, `--sca 5` 9 s and 0.7 GB. Three full 1084
F158 mosaics (28 000 × 18 000 px grids) rendered in 14 s at 1.2 GB from
their binned FITS; `--png-bin 5`, which reads all 32 tiles per mosaic, took
46 s at 0.9 GB.

## RGB from roman-fits stacks (`--blue-stack`, `--green-stack`, `--red-stack`)

All three are needed, each a `roman-fits --stack` folder (`sca_NN.fits`;
see [stacks-and-mosaics.md](stacks-and-mosaics.md#roman-fits---stack-per-sca-stacks)).
They replace the layer specs and can't be combined with `--from-cache`.
The stacks are aligned to blue in pixel space as above, so all three must
be on the same pixel grid (same pointing, or reprojected onto the same
reference). `--sca N` writes `{channel}_stack_{filter}_sca{NN}.fits` plus
the PNG; `--mosaic` writes the PNG, `--save-fits` and DS9 as for streamed
mosaics (no per-SCA FITS).

```bash
# SCA 7, two exposures stacked per filter with roman-fits beforehand
roman-color --sca 7 --no-ds9 --save-png \
    --blue-stack stacks/F062 --green-stack stacks/F129 --red-stack stacks/F213
```

## Titles, colorbar and logo

**RGB title** (on the PNG, in the top-centre gap of the focal plane, or in
a band above a single SCA or the `--png-wcs` grid):

```
RGB composite  WFI07  (pointing: B)  SCA skies matched
R: WFI 0104303001001008001  Exp: 0004  F213  <t>s  weight 0.42
G: ...
B: ...
RA: ...  |  DEC: ...  |  Start: ...
Ecl l/b: ...  |  Gal l/b: ...
Pitch / Roll line
```

The pointing lines are the blue exposure's (the alignment reference). RA/DEC
is the V1 (telescope axis) pointing, as on every roman-phot PNG, not the
image centre. With `--from-cache` the channel lines only know filter,
observation and exposure (`F062  Obs: 1  Exp: 0004  (cached)`) and there
are no pointing lines. Stacks add `(stack)`; mosaic folders list the
folder label, filter and number of exposures, then the blue mosaic's title
lines.

**Gray title**: `WFI <visit_id>  Exp: NNNN  <filter>  <t>s  [WFInn]`, then
the same pointing lines. The colorbar is labelled `MJy/sr` (or `DN/s` when
the file has no MJy/sr conversion), plus the sky note after `--sky match`.
Every gray PNG and the mosaic-folder RGB carry the date and `roman-color`
in the bottom-right corner.

**Logo.** The Roman patch (white) sits left of the title band on
single-SCA, `--png-wcs` and mosaic-folder PNGs, and in the empty bottom-left
corner under WFI18 on focal-plane PNGs (gray and RGB). There is no switch
to turn it off.

## PNG file names

`--save-png` with no PATH names an RGB file after what went into it, so runs
on different exposures or filters don't overwrite each other. The name is
built from the exposures actually used, after the search:

`p01043_ep03_pass001_seg001_obs001-003-008_v001_exp0004_f062-f129-f213_rgb_sca07.png`

| part | what it means |
| --- | --- |
| `p01043` | program |
| `ep03` | execution plan |
| `pass001` | pass |
| `seg001` | segment |
| `obs001-003-008` | observation |
| `v001` | visit |
| `exp0004` | exposure number (`0001+0002` when a channel co-adds several, `stack` for `--*-stack`) |
| `f062-f129-f213` | filters, always blue-green-red |
| `rgb_mosaic` / `rgb_sca07` | `--mosaic` / `--sca 7` |

A part is written once when all three channels share it, and as its
blue-green-red values joined by `-` when they differ (above: one
observation per filter). With `--from-cache` only observation, exposure and
filter come from the cached file names; the other parts come from the
command line, so segment and visit are missing unless you gave them.

Other modes:

| Mode | Default name |
| --- | --- |
| `--gray` (MAST) | `{visit_id}_{NNNN}_{filter}_gray_sca{NN}.png` or `..._gray_mosaic.png`, e.g. `0106201001001005001_0001_f158_gray_sca10.png` |
| `--gray --stack-dir` | `{stack folder}_gray_sca{NN}.png` / `..._gray_mosaic.png` |
| `--mosaic-dir` | `{label}_gray_mosaic.png` (`..._scas.png` with `--clip-to-scas`) or `{label}_gray_sca{NN}.png` |
| `--*-mosaic` | `{label without the filter}_{fB-fG-fR}_rgb_mosaic.png` (or `_scas`, `_sca{NN}`); the labels joined with `+` when they differ beyond the filter |

`--save-png PATH` uses your name instead: absolute, or relative to the
folder the default name would go in.

## Output files

**Where.** `--out-dir`, else:

| Mode | Folder |
| --- | --- |
| RGB (MAST), aligned FITS | `<output_root>/<PPPPP>/pass{NNN}_exp{NN}_B{F}-G{F}-R{F}_sca{NN}/` (`..._mosaic/` with `--mosaic`) |
| RGB (MAST), the PNG | `<output_root>/<PPPPP>/` when all three channels share a program, else the FITS folder |
| `--gray` (MAST) | `<output_root>/<PPPPP>/<exp_label>_gray/` |
| `--gray --stack-dir` | the stack folder |
| `--*-stack` | `<blue stack's parent>/<blue stack folder>_rgb_{sca{NN}\|mosaic}/` |
| `--mosaic-dir` | the mosaic folder |
| `--*-mosaic` | the blue mosaic's parent folder |

`output_root` comes from `[paths] output_root` in `config.ini` (`--config`,
else `~/config.ini`, else `./config.ini`), as for `roman-phot`; without
one, the current folder. `<PPPPP>` is only there when the program was given
(`--program` or `program=`). In the RGB folder name, a part is only written
when the three specs share it, and a filter picked by `observation=` shows
as `UNK`.

**What.**

| File | When |
| --- | --- |
| `{blue,green,red}_obs{OO}_exp{NN}_{FILTER}_sca{SS}.fits` | RGB from MAST: aligned layers in MJy/sr, all with the blue layer's WCS (54 with `--mosaic`) |
| `{blue,green,red}_stack_{FILTER}_sca{SS}.fits` | `--*-stack --sca N` |
| `*_rgb_sca{NN}.png`, `*_rgb_mosaic.png`, `*_gray_*.png` | the PNG (see names above) |
| `mosaic_{red,green,blue}.fits` | `--mosaic` with DS9: 18-extension files pushed to DS9 |
| `stitched_{red,green,blue}.fits` / `stitched_rgb.fits` | `--mosaic --save-fits` (`--fits-layout`) |
| `{channel}_{label}_bin{N}.fits` | `--*-mosaic --save-fits` |

## Options

| Option | What it means |
| --- | --- |
| `--sca N` / `--mosaic` | One SCA, or the whole focal plane |
| `--blue`, `--green`, `--red SPEC` | The three layers (see [Choosing the exposures](#choosing-the-exposures)) |
| `--filters B,G,R` | Three `filter=` specs in blue, green, red order; needs `--exposure` |
| `--program`, `--pass`, `--execution-plan`, `--segment`, `--observation`, `--visit` | Defaults for every layer (and for `--gray`) |
| `--exposure N`, `1-3`, `1,3` | Exposure(s) for every layer that doesn't set one; a list or range is co-added per SCA first |
| `--l2-dir PATH` | Local L2 `*_cal.asdf` files instead of MAST; repeatable |
| `--gray FILTER\|SPEC` | Grayscale mode; a bare filter uses `--exposure` |
| `--gray-stretch asinh\|sqrt\|log\|linear` | Gray curve (default asinh) |
| `--gray-lo-sigma K` | Gray black level = bkg + K × rms (default 1); see the stretch table for when it applies |
| `--gray-hi-pct P` | Gray white level = P-th percentile (default 99.5) |
| `--gray-hi-mjysr V` | Gray white level = V MJy/sr |
| `--blue-limits`, `--green-limits`, `--red-limits LO HI` | RGB limits by hand, MJy/sr; `auto` keeps one side |
| `--sky match\|keep` | Put every SCA's sky on one level, or show as calibrated (default: match for gray, keep for RGB) |
| `--from-cache` | Reuse the aligned FITS in the output folder instead of streaming |
| `--stack-dir PATH` | (`--gray`) A `roman-fits --stack` folder instead of MAST |
| `--blue-stack`, `--green-stack`, `--red-stack PATH` | RGB from three `roman-fits --stack` folders |
| `--mosaic-dir PATH` | Gray PNG of a `roman-mosaic` folder |
| `--blue-mosaic`, `--green-mosaic`, `--red-mosaic PATH` | RGB from three `roman-mosaic` folders |
| `--clip-to-scas` | (mosaic folders) Keep only the first exposure's SCA outlines |
| `--save-png [PATH]` | Write the RGB PNG (default name, or PATH). Gray and mosaic-folder modes always write one; PATH names it. |
| `--png-bin N` | Average N × N pixels per PNG pixel; 1 = full resolution. Default 1 with `--sca` and `--gray`, 4 with RGB `--mosaic`, under 8192 px for mosaic folders |
| `--png-wcs` | (`--mosaic`) PNG on a north-up sky grid instead of the focal-plane layout |
| `--save-fits` | (`--mosaic`, `--*-mosaic`) Stitched / resampled FITS per channel |
| `--fits-layout split\|mef\|both` | (`--save-fits`) One file per channel, one 3-extension file, or both |
| `--no-ds9` | No DS9; PNG/FITS only |
| `--workers N` | SCAs streamed (and aligned) at once per filter: default 8, 4 with `--gray` |
| `--out-dir PATH`, `--config PATH` | Output folder / `config.ini` with `output_root` |

## Things to know

- `--clean` masks bad pixels and fills saturated star cores on L2 input, then fills
  what it masked (one exposure has no dither to do that). For display only: [clean.md](clean.md).
- **Memory.** Streamed RGB `--mosaic` holds 54 SCAs plus a full-frame FFT
  per SCA being aligned (about 1.5 GB each, `--workers` at a time). It was
  killed for lack of memory on 7–8 GB machines even with `--workers 1` and 3
  SCAs; run it on a larger node, or build the cache SCA by SCA and use
  `--mosaic --from-cache`. `--png-wcs` and `--save-fits` add three
  full-focal-plane arrays.
- **Same pointing only.** Alignment is a whole-pixel shift within ±10 px.
  Visits at other pointings, dithers and different rolls will not line up
  (use mosaic folders or reprojected stacks for those).
- **`visit_id=` and misspelled keys in a spec are ignored** without a
  warning, and the search runs without them.
- **`--sky match` takes out unresolved light.** The clipped median of an SCA
  includes faint sources. On M13 (program 1055) about 0.22 MJy/sr of cluster
  light was removed from the SCA on the cluster. Use `--sky keep` to see
  diffuse light.
- **Cache folders are shared.** The default RGB folder name ignores
  execution plan, segment, observation and visit, and the cached FITS names
  ignore visit. Two runs that differ only there (e.g. 1062 visit 1 and
  visit 2) overwrite each other's FITS, and `--from-cache` then shows the
  last one. Give each its own `--out-dir`.
- **Gray co-adds are titled as one exposure.** `--gray ... --exposure 1-2`
  co-adds, but the title and the default file name show only the first
  exposure, so it overwrites that exposure's PNG.
- **Without a roman-phot summary, `--gray` ignores the `--gray-*` limit
  flags** (MAST source only; see the stretch table).
- **Pitch/roll** in titles come from `roman_attitude` (the JPL Sun, else astropy's offline); roman-opup-tools is not needed.
- **DS9** needs `pyds9` (not a declared dependency) and a running `ds9 &`.
