# Stacks, mosaics and browser zooms: `roman-fits --stack`, `roman-mosaic`, `roman-zoom`, `roman-hips`, `roman-group-batch`

These tools combine several exposures into one image. All of them stream the
L2 `cal` files from MAST one exposure at a time, so memory does not grow with
the number of exposures. They also read local L2 files with `--l2-dir`
(see [data-access.md](data-access.md)).

| You want... | Use |
| --- | --- |
| Repeats at the same pointing added SCA by SCA | `roman-fits --stack` (same-SCA stack) |
| A dithered group added on the first exposure's 18 SCA grids, for `roman-phot --stack-dir` | `roman-fits --stack` (reprojected stack, picked automatically) |
| A finer grid from sub-pixel dithers (0.055"/px) | `roman-fits --stack --stack-oversample 2` (drizzle) |
| The whole field on one sky grid, chip gaps filled | `roman-mosaic` |
| A different look for a finished mosaic, without MAST | `roman-mosaic --from-tiles` |
| To pan and zoom a huge mosaic or image in a web browser | `roman-zoom`, or `roman-mosaic --zoom` |
| A mosaic in Aladin, Pixel Clarity or any other HiPS viewer, filters on one sky grid | `roman-mosaic` (every new mosaic gets one), or `roman-hips` for older mosaic folders and colour |
| Many groups (a whole program) on a SLURM cluster | `slurm/submit_groups.sh` (`roman-group-batch`) |

---

## Groups: which exposures go together

`roman-fits --stack` and `roman-mosaic` first pick exposures with the usual
MAST flags (`--program`, `--pass`, `--filter`, `--exposures`, ...), then split
them into groups with `--group-by`. Each group gives one stack or one mosaic.
Check the groups with `--list` first; nothing is streamed.

```bash
# Which exposures group together, their offsets, same-SCA or reprojected
roman-fits --program 1031 --execution-plan 3 --pass 3 --sca-only --stack \
    --group-by observation,dither --list --max-rows 0

# The same for a mosaic (default --group-by dither)
roman-mosaic --program 1084 --filter F158 --list
```

| `--group-by` field | What it means |
| --- | --- |
| `program`, `execution_plan`, `pass`, `segment`, `observation`, `visit`, `visit_id`, `exposure`, `filter` (or `optical_element`), `detector` | One group per value of that field. Comma-separate several, e.g. `observation,dither` |
| `dither` | Same program and filter, and a boresight within `--dither-radius` (default 600" = 10') and a roll within `--dither-max-roll` (default 1°) of the group's **first** exposure. Finds dither patterns by itself. Mosaic tiles step by ≥ 0.4°, so they stay apart |
| `none` (roman-mosaic only) | One mosaic of everything selected |

Defaults: `roman-fits --stack` makes **one** group of everything selected
unless `--group-by` is given; `roman-mosaic` uses `--group-by dither`.

- The roll limit ignores the PA change that comes only from moving in RA at
  high Dec (0.17° for a 3' dither at Dec +73°). A negative
  `--dither-max-roll` means no limit.
- Groups anchor on their first exposure, not on neighbours. A slow drift can
  therefore split into two groups. 1062's two passes (4.6° roll apart) stay
  separate.
- `--list` numbers the groups. `--groups 2-5` makes only those, with the same
  numbers. `--groups-json PATH` (with `--list`) writes them as JSON; that is
  what `roman-group-batch` plans from.
- A group that mixes filters is an error unless `--allow-mixed-filter`.
- `roman-fits --stack --list` prints each member's offset from the first
  exposure (dx, dy, dPA), the worst-case shift in pixels anywhere in the
  field, and whether the group will be same-SCA or reprojected.

On 1031 EP3 pass 3 (F158), `--group-by observation,dither` turns the pass's
33 exposures into 12 groups: four 5-point dithers (offsets 2.4'–4.8') and
2-exposure repeats (tests for PR #42).

---

## `roman-fits --stack`: per-SCA stacks

```bash
# Two repeats of one visit, added SCA by SCA (same pointing)
roman-fits --visit-id 0106201001001005001 --exposures 1-2 --stack --out-dir /data/wfi

# The 5-point dither of 1031 observation 4, reprojected (SCA 1 only, 257 s, 1.8 GB)
roman-fits --program 1031 --execution-plan 3 --pass 3 --observation 4 --sca-only \
    --stack --group-by dither --scas 1 --out-dir stacks/

# Check the registration, then run photometry on the stack
column -s, -t < stacks/v0103103003001004001_*_stack05/stack_alignment.csv
roman-phot --stack-dir stacks/v0103103003001004001_prog01031_filter_F158_dither01_stack05

# Force a method: same-SCA for a repeat pair, reprojected for a small dither
roman-fits --program 1031 --execution-plan 3 --pass 3 --observation 2 --scas 1 \
    --stack --stack-reproject never --out-dir stacks/
roman-fits --program 1031 --execution-plan 3 --pass 3 --observation 5 --scas 1 \
    --stack --stack-reproject always --out-dir stacks/
```

### Two ways to stack

`--stack-reproject auto` (default) picks one per group from the MAST
pointings (boresight + PA_V3): if some member lands more than 0.5 px from
the first exposure anywhere in the field, the group is reprojected;
otherwise it is a same-SCA stack. A member with an unknown pointing counts
as moved.

| | Same-SCA stack | Reprojected stack |
| --- | --- | --- |
| When | Repeats at one pointing | Dithers (sub-pixel to gap-filling), small roll changes |
| How | Pixel (x, y) of SCA N added across exposures | Every input SCA resampled onto every output SCA it overlaps, then added |
| Grid | The first exposure's SCAs | The first exposure's SCAs, native 0.11" pixels, optionally padded (`--stack-pad`) |
| Weight (`ivar`) | 1 / err² per pixel | One weight per input SCA: 1 / median err² over clean pixels |
| Pixels no exposure could fill | Interpolated from neighbours (Gaussian kernel), unless `--no-stack-interpolate` | NaN, DQ = DO_NOT_USE |
| FITS extensions | Image only | Image + `ERR`, `DQ`, `NEXP` |
| Output | FITS or DS9 (one group) | FITS only |

The reprojected stack maps pixels with each file's exact gwcs, not the FITS
SIP header (which is off by up to 0.05 px inside an SCA). Resampling is
normalized bilinear. A per-pixel 1/err² weight would include each star's own
Poisson noise and pull interpolated peaks down, hence one weight per SCA.

### DQ flags (both stacks)

| Class | DQ bits | In the stack |
| --- | --- | --- |
| Bad | DO_NOT_USE, DEAD, HOT, WARM, DROPOUT, NON_SCIENCE, NONLINEAR, BAD_REF_PIXEL, NO_FLAT_FIELD, NO_GAIN_VALUE, NO_LIN_CORR, UNRELIABLE_SLOPE, UNRELIABLE_FLAT, REFERENCE_PIXEL, or a non-finite value | Weight 0; other exposures fill the pixel |
| Jump | JUMP_DET | Used only where no unflagged exposure covers the spot (weight × 1e-10). Where every exposure has it, the flagged values are averaged |
| Clean | everything else: GW_AFFECTED_DATA, PERSISTENCE, LOW_QE, OTHER_BAD_PIXEL, SATURATED without DO_NOT_USE, ... | Normal pixel |

Why the jump class: nearly every bright star has its core flagged JUMP_DET
in **every** exposure (22 of the 32 brightest peaks on 1031 SCA 1). Masking
the flag would erase them. On 1031 obs 2 (two repeats, SCA 1) this rule cut
the interpolated pixels from 3.29 % to 1.94 % of the SCA and brought the
3-px flux of 146 jump-cored stars from a median 37 % to 99 % of exposure 1.
On obs 5 (a 0.7" dither) NaN pixels dropped from 400,606 to 16,270: the
guide-window band is now filled (PR #51).

### Registration (reprojected stacks)

The WCS of different exposures can disagree by more than a pixel. After
resampling, each (input SCA, output SCA) pair is cross-correlated against
the first exposure in 1024-px tiles, a shift or affine correction is fitted
and applied, and the result is measured again.

| Case | What happens |
| --- | --- |
| Still > 0.5 px off, or the correction is > `--stack-max-shift` (50 px) | The pair is **left out**: a misregistered input would double every star |
| A sliver too small to measure (e.g. 65 px wide at an SCA edge) | Borrows the correction of its exposure's other pairs |
| `--no-stack-register` | Trust the WCS |

Every pair is a row in `stack_alignment.csv`. On 1031 obs 4, exposures 2–5
were off by up to 16.5 px (1.8") from exposure 1; after registration all 11
measured pairs were within 0.15 px (PR #42).

### Options

| Option | What it means |
| --- | --- |
| `--stack` | Co-add the selected exposures, one stack per group |
| `--group-by FIELDS`, `--dither-radius ARCSEC`, `--dither-max-roll DEG`, `--groups SPEC`, `--groups-json PATH`, `--allow-mixed-filter` | Grouping, see [above](#groups-which-exposures-go-together) |
| `--stack-reproject auto\|always\|never` | Method (default `auto`, see above) |
| `--stack-weight ivar\|uniform` | Inverse-variance (default) or plain mean |
| `--no-stack-interpolate` | Same-SCA: leave pixels bad in every exposure as NaN |
| `--stack-pad PX` | Reprojected: grow each output SCA by PX on every side so gap-filling dithers fill the chip gaps (default 0). Neighbouring padded SCAs overlap, so sources near a gap appear twice |
| `--no-stack-register`, `--stack-max-shift PX` | Registration off; largest correction accepted (default 50) |
| `--stack-destripe`, `--stack-destripe-window ROWS` | Remove row stripes from each input first, see [Row destriping](#row-destriping---stack-destripe---destripe) |
| `--clean`, `--clean-steps`, `--clean-psf`, `--clean-mask` | Mask bad pixels and fill saturated star cores first, for display: [clean.md](clean.md) |
| `--stack-dumo` | Stack (and drizzle) data + dumo, the uniform-weight ramp fit: each input SCA gets its L2 `dumo` added on its own detector grid before resampling (JUMP_DET pixels as roman-phot's `*_dumo` columns, `roman_dumo` clip). Reprojected stacks only; folder name ends in `_dumo` so it never overwrites the data stack; header `STKDUMO`. Saturated-core pixels read lower than in data (1055 F213: brightest 0.1 % of pixels −8.6 %) |
| `--stack-oversample N`, `--stack-pixfrac F`, `--stack-box X0 X1 Y0 Y1` | Drizzle onto a finer grid, see [below](#drizzle-onto-a-finer-grid---stack-oversample) |
| `--scas SPEC` | Reprojected: which **output** SCAs to make; every input SCA that overlaps them is streamed |
| `--to fits\|ds9`, `--compress`, `--sip-degree`, `--workers N` | As for plain `roman-fits` ([data-access.md](data-access.md)). Reprojected stacks stream at most 3 SCAs at once |

### Outputs

Without `--out-dir`, a stack goes where `roman-phot` puts exposures:
`<output_root>/<PPPPP>/exposures/<stack folder>/`, with `output_root` from
`config.ini` (see [roman-phot.md](roman-phot.md#where-the-outputs-go)).
With `--out-dir DIR` it goes to `DIR/<stack folder>/`.

The folder is `v{visit_id}_stack{NN}` (no `--group-by`) or
`v{visit_id}_{group label}_stack{NN}`, where the visit ID is the first
member's and **NN is the number of exposures**, not a group number. Example:
`v0103103003001004001_prog01031_filter_F158_dither01_stack05`.

| File | Contents |
| --- | --- |
| `sca_NN.fits` (`.fits.fz` with `--compress`) | DN/s, SIP header from the first exposure, `PHOTMJSR`/`PIXAR_SR`. Header: `NCOMBINE`, `STKMETH` (`same-sca` / `reproject`), `STKWGHT`, `STKDSTRP`, `STK001...` (members). Reprojected also: `ERR`, `DQ`, `NEXP` extensions and `STKPAD`, `STKREG`, `STKREF`, `NEXPMAX` |
| `stack_members.csv` | Reprojected: one row per exposure, offsets from the first (dx, dy in arcsec, dPA in degrees) |
| `stack_alignment.csv` | Reprojected: one row per (input SCA, output SCA) pair: weight, fitted shift, tiles used, residual after correction, `stripe_rms`, used or left out, note |
| `drizzle_xN/` | With `--stack-oversample N`, see below |

No metadata CSV is written for stacks. `roman-phot --stack-dir FOLDER`
runs photometry on a stack and uses ERR/DQ when they are there.
`roman-color --stack-dir` / `--blue-stack` ... make PNGs from stacks
([roman-color.md](roman-color.md)).

### Results (1031 EP3 pass 3, F158, output SCA 1; PR #42)

- 5-exposure area: pixel noise 0.0745 → 0.0262 DN/s (2.8×; √5 would be
  2.24×, the rest is bilinear smoothing). The ERR extension drops 2.24×.
- NEXP of the 5-point dither: 37 % of the SCA has 5 exposures, 29 % 4,
  28 % 3.
- `roman-phot` on the stack vs exposure 1: 1726 vs 950 point sources, S/N 10
  at mag 25.87 vs 24.75 (with the 27.5 fallback zero point in both; these
  counts predate the PR #51 DQ rule).

### Things to know

- **Sub-pixel dithers add depth, not resolution**, on the native grid. Use
  `--stack-oversample` for a finer grid.
- **Bilinear resampling smooths the noise.** Pixel-to-pixel noise in a
  reprojected stack drops faster than √N, so `roman-phot`'s background rms is
  ~20 % low for a 5-exposure stack and its S/N about that much optimistic.
  ERR ignores this correlation.
- **No outlier rejection across exposures.** Only DQ flags are removed. An
  unflagged cosmic ray, satellite trail or moving object stays at 1/N.
- **The stack inherits the first exposure's WCS.** Registration is relative:
  if the first exposure's absolute WCS is off, so is the stack's.
- **Same-SCA stacks smear small offsets.** `auto` keeps a group same-SCA
  below 0.5 px; 1031 obs 8 (MAST offset 0.04") really moved ~0.36 px.
  Use `--stack-reproject always` to resample instead.
- **The guide-window box** is DO_NOT_USE in every exposure of a
  same-pointing stack. The same-SCA stack fills it by interpolation, with
  values near 0, so it shows as a dark patch.
- **PERSISTENCE is kept** (adds ~90 single-pixel spikes per SCA in a
  2-exposure stack).
- **`--stack-pad`** is not fully `roman-phot`-ready: catalogs work, but its
  background maps assume the 4088-px grid and fail.
- **Scratch disk.** Reprojected sums live in memmaps in `TMPDIR`: about
  5 planes × 67 MB per output SCA (≈ 6 GB for all 18).
- **Memory.** The same-SCA stack keeps float64 sums per SCA. On a shared
  8 GB machine a 2-exposure, 1-SCA same-SCA stack was killed at ~1.7 GB
  (PR #85 tests); the reprojected path of 5 exposures peaked at 1.8 GB.
- When an exposure moves less than 100 px and there is no padding, only the
  same-numbered SCA can overlap (chip gaps are ≥ 340 px), so the other 17
  files are not opened (1055 SCA 2, 12 exposures: 207 s instead of 686 s).
- `--to ds9` works only for same-SCA stacks of a single group.

---

## Drizzle onto a finer grid (`--stack-oversample`)

Roman's 0.11" pixels undersample the PSF. When a group is dithered by
fractions of a pixel, `--stack-oversample N` also drizzles it onto the
reference SCA grid with every pixel split N × N (2 → 0.055"/px, 3 →
0.037"/px). Each input pixel is shrunk by `--stack-pixfrac`, placed with the
same WCS + registration as the reprojected stack (measured to 0.01 px here),
and shared among the fine pixels it overlaps (square "turbo" kernel). The
native stack is still written, so `roman-phot --stack-dir` keeps working.
It turns on the reprojected stack.

```bash
# What would go in (nothing downloaded)
roman-fits --program 1055 --filter F146 --observation 4 --exposure 1 --scas 2 --stack --list

# 1055 SCA 2 (M13 core), 12 exposures, central 1024 px at 0.055"/px (~4 min)
roman-fits --program 1055 --filter F146 --observation 4 --exposure 1 --scas 2 \
    --stack --to fits --stack-oversample 2 --stack-box 1532 2556 1532 2556

# Whole SCA 2 from one visit (6 exposures, ~2 min, a 1 GB file)
roman-fits --program 1055 --filter F146 --observation 8 --visit 10 --scas 2 \
    --stack --to fits --stack-oversample 2
```

| Option | What it means |
| --- | --- |
| `--stack-oversample N` | Fine pixels per native pixel on each axis (default 1 = off) |
| `--stack-pixfrac F` | Drop size as a fraction of the input pixel (default 0.7). Smaller is sharper but noisier, and leaves holes when the dithers miss sub-pixel positions |
| `--stack-box X0 X1 Y0 Y1` | Drizzle only this box of the reference SCA (native pixels, end-exclusive). Default: the whole SCA |

Outputs in `<stack folder>/drizzle_xN/`:

| File | Contents |
| --- | --- |
| `sca_NN.fits` | SCI in DN/s **per native pixel area** (same numbers as the native stack: sum an aperture and divide by N² for DN/s), `ERR`, `DQ` (DO_NOT_USE where nothing landed), `NEXP`, `WHT` (drizzle weight). SIP header rescaled exactly to the fine grid. Header: `OVERSAMP`, `PIXFRAC`, `DRZKERN`, `DRZBOX`, `PHASECEL` |
| `sca_NN_phases.png` | Where each input's pixel centres fall inside a native pixel, with the N × N cells drawn. **Look at this first:** an empty cell means the fine grid only interpolates there |
| `drizzle_inputs.csv` | One row per input: pixel phase, registered or not, pixels used |

JUMP_DET pixels are used at **full weight** in the drizzle (unlike the
native stack). In M13 the flag is on 44 % of pixels at 50–200 DN/s and 82 %
at 200–1000 DN/s, and whether it fires depends on the pixel phase; with the
tie-break, stars came out lumpy and aperture fluxes 16 % high.

### Results (1055 SCA 2, M13 core, F146, observation 4; PR #87)

563 isolated, unsaturated stars:

| Image | FWHM median (p16–p84) | Flux vs single exposure |
| --- | --- | --- |
| single exposure (native) | 0.184" (0.175–0.199) | 1 |
| native stack, 12 exp | 0.214" (0.192–0.230) | 1.020 |
| drizzle 12 exp, N = 2, pixfrac 0.6 | 0.199" (0.194–0.208) | 1.003 |
| drizzle 72 exp, N = 2, pixfrac 0.7 | 0.201" (0.197–0.211) | 1.004 |
| drizzle 72 exp, N = 3, pixfrac 0.7 | 0.197" (0.193–0.206) | 1.006 |

- One exposure per visit (12) fills 4/4 phase cells at N = 2; the 6
  exposures of one visit fill only 3/4. All 72 fill 9/9 at N = 3.
- Against STScI's L3 coadd of one visit (also 0.055"/px, 855 stars):
  positions agree to 9 mas; L3 star fluxes are ~22 % lower (cause not
  established).
- The 72-exposure rows were made in batches of 8 with a test harness (the
  single run was killed for memory on an 8 GB machine).

### Things to know

- **It needs real sub-pixel dithers.** Check the phase plot.
- The drizzle sharpens the stack and makes the PSF more uniform, but cannot
  beat a single exposure's PSF ⊗ pixel: it fixes the sampling, not the
  pixel blur.
- **Saturated cores** are DO_NOT_USE in every exposure, so only a few edge
  pixels land there and they look speckled. NEXP and WHT show where.
- No cosmic-ray or outlier rejection; jump-flagged pixels are kept.
- ERR ignores the correlated noise between fine pixels.
- The kernel is axis-aligned: fine within a dither group (≤ 1° roll by
  default), not for mixing rolls.
- **Disk.** 14 bytes per fine pixel per output SCA for the whole run
  (~0.9 GB per SCA at N = 2, ~2.1 GB at N = 3), and writing needs about as
  much again: ~6 GB of `TMPDIR` for one whole SCA at N = 2, ~20 GB for all
  18. The whole SCA at N = 2 is 8176 px square, a 1 GB FITS. Use `--scas`
  and `--stack-box`.
- **Time.** The native stack is computed anyway (registration needs it);
  the drizzle adds ~3 s per input per SCA at N = 2. Whole SCA, 6 exposures:
  128 s, peak RSS 1.5 GB.

---

## `roman-mosaic`: gap-filled sky mosaics

`roman-fits --stack` keeps products on detector footprints, so chip gaps
stay empty. `roman-mosaic` resamples every exposure of a group onto **one**
tangent-plane grid, so gap-filling dithers fill the gaps, and writes
products for looking at the sky.

```bash
# Groups and members, nothing streamed
roman-mosaic --program 1084 --pass 2 --filter F158 --list

# One exposure per pointing: ~11 min, ~9 GB of scratch in TMPDIR
roman-mosaic --program 1084 --pass 2 --filter F158 --exposures 1,4,7,10 --out-dir /tmp/mosaics

# Every dither group of 1084 F158, with row destriping
roman-mosaic --program 1084 --filter F158 --destripe

# A north-up crop around one position (only the SCAs that reach it are streamed)
roman-mosaic --program 1084 --pass 2 --filter F158 --exposures 1,4 \
    --near 264.35 73.184 --radius 4 --north-up --out-dir /tmp/mosaics

# The full-resolution tiles as one WCS mosaic in DS9
ds9 -mosaic wcs /tmp/mosaics/prog01084_filter_F158_dither01_n04/tiles/*.fits
```

### How it is built

- **Grid.** TAN projection at native 0.11"/px (`--pixel-scale`), turned to
  match the first exposure's detectors, so each SCA covers a ~4100-px square.
  `--north-up` gives north up, east left; a rolled SCA's box is then up to
  1.4× wider and resampling needs up to 2× the memory. The PNG has an N/E
  compass either way. The extent is the first exposure's 18 SCA outlines
  (opened for the WCS only), shifted to every member's MAST pointing.
- **Per input SCA:** the same steps as the reprojected stack (DQ rule,
  exact gwcs maps, bilinear resampling, one inverse-variance weight), plus:
  - units: DN/s × the SCA's own PHOTMJSR → **MJy/sr**, because different
    detectors land on the same pixel;
  - **flux-scale correction** (on by default): × k[filter, SCA] from the
    newest `calib/wfi_zp_correction_*.ecsv` (k = 10^(−0.4 dmag); see
    [below](#flux-scale-correction---zp-correction));
  - `--sky match` (default): subtract the SCA's sigma-clipped median and add
    back the median over all inputs, so detector outlines don't show. The
    PNG colorbar says so. `--sky keep` leaves the data as calibrated;
    `--sky overlap` fits one offset per SCA from where SCAs overlap, for
    nebulae and crowded fields (see [below](#sky-levels-on-structured-backgrounds---sky-overlap));
  - `--feather PX` (off by default) tapers each SCA's weight to 0 over its
    outer PX pixels, so whatever step is left blends in;
  - registration against what is already on the grid (the first exposure,
    then every registered input as it fills new sky), affine fit in 1024-px
    tiles; inputs still > 0.5 px off are left out. An SCA on empty sky
    borrows its exposure's median correction. So does an SCA whose own
    fit is rejected (> `--max-shift`, or still > 0.5 px off), if other SCAs
    of its exposure were measured first and the borrowed correction leaves
    ≤ 1 px (note `own fit rejected ...` in
    `mosaic_inputs.csv`); `--strict-registration` leaves it out instead;
  - SCAs that fail to stream (MAST 401 spells) are tried again after 1 and
    3 minutes.
- **Memory.** The sums live in memmaps (18 bytes per grid pixel) in `TMPDIR`
  or `--scratch-dir`. Peak RAM, ~1.5–2.5 GB, does not grow with the number
  of exposures.

### Options

| Option | What it means |
| --- | --- |
| MAST flags, `--exposures`, `--l2-dir` | Which exposures (as `roman-mast`) |
| `--scas SPEC` | Use only these input SCAs (a quick test) |
| `--group-by FIELDS`, `--dither-radius`, `--dither-max-roll`, `--groups`, `--allow-mixed-filter` | Grouping (default `dither`), see [above](#groups-which-exposures-go-together) |
| `--list`, `--groups-json PATH`, `--max-rows N` | Show the groups and stop |
| `--pixel-scale ARCSEC` | Output pixel (default 0.11). Coarser scales point-sample the inputs: fine for a look, not for photometry |
| `--north-up` | North-up, east-left grid |
| `--near RA DEC`, `--radius ARCMIN` | Crop to a box around a position (default half-width: half an SCA) |
| `--weight ivar\|uniform` | One 1/median err² weight per input SCA (default), or plain mean |
| `--sky match\|keep\|overlap\|overlap-gain` | Common sky level (default), as calibrated, one offset per SCA fitted on the overlaps, or an offset and a gain per SCA ([below](#sky-levels-on-structured-backgrounds---sky-overlap)) |
| `--feather PX` | Taper each input SCA's weight from 0 at its (trimmed) edge to full at PX px in (default 0 = off) |
| `--destripe`, `--destripe-window ROWS` | Row destriping, see [below](#row-destriping---stack-destripe---destripe) |
| `--clean`, `--clean-steps`, `--clean-psf`, `--clean-mask` | Mask bad pixels and fill saturated star cores first, for display: [clean.md](clean.md) |
| `--selfcal`, `--selfcal-save DIR`, `--selfcal-from DIR`, `--selfcal-min-pointings N` | Measure and subtract the fixed detector pattern, see [below](#fixed-detector-pattern---selfcal) |
| `--flat-correction PATH` | L-flat applied to every input SCA. **Default: `calib/lflat/lflat_<FILTER>.json` for each group's filter** (1006 dumo "both" fits, all 8 imaging filters; none for GRISM/PRISM). PATH = one JSON / `merge` folder, or a folder of `lflat_<FILTER>.json`; see [lflat.md](lflat.md) |
| `--no-flat-correction` | No L-flat (back to per-SCA zp correction k[filter, SCA]) |
| `--zp-correction PATH`, `--no-zp-correction` | WFI flux-scale correction table (default: the newest `calib/wfi_zp_correction_*.ecsv`, on), or none, see [below](#flux-scale-correction---zp-correction) |
| `--no-register`, `--max-shift PX` | Trust the WCS; largest correction accepted (default 50) |
| `--strict-registration` | Leave out an SCA whose own registration fit is rejected, instead of using the correction of its exposure's other SCAs (default) |
| `--tile-size PX` | Full-resolution FITS tiles (default 4096; 0 = no tiles, binned products only) |
| `--tiles full\|sci\|none` | What the tiles hold: SCI + ERR + NEXP (default), SCI only (enough for roman-zoom, roman-color, `--from-tiles`; ~2–3 bytes/px with `--compress`), or no tiles (`--zoom` and the HiPS still work) |
| `--write-grid PATH` | Plan one grid covering every selected group, write it as JSON and stop (reads one exposure's WCS) |
| `--grid-from PATH` | Use that grid instead of planning one, so several filters share pixels (needed by `roman-zoom --rgb`); `--near` still crops it |
| `--bin N\|auto` | Block-average factor for the binned FITS and PNGs (`auto`: under 8192 px) |
| `--no-png`, `--compress` | Skip the PNGs; RICE-compressed tiles |
| `--out-dir DIR` | Root for the group folders (default `<output_root>/<PPPPP>/mosaics/`) |
| `--scratch-dir DIR`, `--max-mpix N` | Where the memmaps go (default TMPDIR); refuse when the inputs reach more than N Mpx of the grid (default 1500 = 27 GB of scratch) |
| `--workers N` | SCAs downloading at once (default 3, ~0.25 GB each) |
| `--zoom [FMT]` | Also write a browser tile pyramid, see [roman-zoom](#roman-zoom-very-large-images-in-a-web-browser) |
| `--no-hips` | Skip the HiPS folder every new mosaic gets by default (see [roman-hips](#roman-hips-mosaics-as-hips-aladin-pixel-clarity)) |
| `--hips-format FMT[,FMT]`, `--hips-order K` | HiPS tile formats (`fits`, `png`, `jpg`; default `fits,png`) and deepest order (default: pixels no larger than the mosaic's, 12 for 0.11″), as `roman-hips --format` / `--order` |
| `--stretch`, `--lo-sigma`, `--hi-pct`, `--hi-sigma`, `--lo`, `--hi` | PNG display (and the HiPS preview tiles), see [Display flags](#display-flags) |

### Outputs

One folder per group, `<out-dir>/<label>/`, where the label is the group
label plus the number of exposures, e.g.
`prog01084_filter_F158_dither01_n12`.

| File | Contents |
| --- | --- |
| `tiles/<label>_xNNyNN.fits` | Full resolution, 4096-px tiles: SCI, ERR, NEXP (exposures per pixel), MJy/sr. Header: `MOSNX`/`MOSNY` (whole grid), `MOSSKY`, `SKYLEVEL`, `MOSDSTRP`, `MOSREF`, `MOSFLAT`, `MOSZPCOR` (correction table or `off`), `MOSZPMOD` (`sca`, `level` or `off`), ... |
| `<label>_binN.fits` | Whole mosaic, block-averaged: SCI + NEXP |
| `<label>_binN.png` | Grayscale quick look: title, colorbar, N/E compass |
| `<label>_nexp_binN.png` | Exposures per pixel, to see how well the gaps are filled |
| `mosaic_members.csv` | Exposures, pointing offsets, `missing_scas` (never streamed) |
| `mosaic_inputs.csv` | One row per input SCA: PHOTMJSR, `zp_k` / `zp_dmag` (flux-scale correction applied; 1 / 0 = none), sky subtracted, weight, registration shift, `stripe_rms`, used or left out, seconds; with `--sky overlap`: `sky_offset` (MJy/sr, subtracted), `sky_gain`, `n_overlaps` |
| `mosaic_overlaps.csv` | `--sky overlap` only: one row per overlapping pair of input SCAs: blocks used, measured difference ± error, scatter, used in the solve, residual after it |
| `mosaic_selfcal.csv` | `--selfcal` only: one row per SCA: files, pointings, pattern rms (DN/s), fraction of pixels measured and masked as sources, minutes |
| `mosaic_footprint.csv` | The first exposure's SCA outlines on the grid (written first, so it survives a crash); used by `--clip-to-scas`, `roman-color --sca` and the zoom overlay |
| `<label>_zoom/` | With `--zoom`, built straight from the accumulators (no tiles read back) |
| `<label>_hips/` | HiPS (unless `--no-hips`): the same folder `roman-hips <label>` makes, also built straight from the accumulators, so it works with `--tiles sci/none`. If it fails (e.g. no `astropy-healpix`), the log says so and the mosaic is kept; `roman-hips <label>` makes it later. Split runs make it in the merge stage |

The exit code is 1 if any group failed, so batch jobs notice.
`roman-color --mosaic-dir` (grayscale) and `--blue-mosaic/--green-mosaic/--red-mosaic`
(RGB) read these folders ([roman-color.md](roman-color.md)). The tiles are
**not** `roman-phot --stack-dir` inputs (no DQ, MJy/sr, not detector-shaped).

### Results (1084 pass 2, F158; PR #58)

- All 12 exposures (215 SCA files): a 28322 × 18070 px grid (512 Mpx,
  9.2 GB scratch), 31.8 min. All 215 SCAs used. ≥ 3 exposures on 99.9 % of
  the covered area (median 6, max 12).
- Registration: median correction 0.025 px, largest 0.155 px, residual
  ≤ 0.07 px.
- Input skies 0.121–0.161 MJy/sr (median 0.144) before matching.
- Memory peaked at 1.69 GB by exposure 4 and stayed there to exposure 12.
  Processing is ~5 s per SCA; the rest is MAST download (~12 s per SCA file
  serially, ~2.7 min per exposure with 3 workers).
- `--near ... --radius 4 --north-up`, 2 exposures: 4366 × 4366 px, only 4
  SCAs per exposure streamed, 1.6 min.

### Things to know

- **Time is MAST.** All 36 F158 exposures of 1084 would take ~1.6 h.
- **Scratch:** 18 bytes per covered grid pixel, ~9–11 GB for one WFI field
  with 3' dithers. The memmaps are sparse files: empty sky inside the grid's
  bounding box takes no disk (tmpfs, ext4, xfs, Lustre; **not** the
  Mountpoint-S3 mounts, which can't update a file in place). `--max-mpix`
  counts the pixels the inputs reach; 1054 plan 3 (84 exposures, 3.4°) is
  ~11.7 Gpx per filter, ~210 GB of scratch: raise it and give the job a disk
  (or RAM) that big.
- `ru_maxrss` can report ~3.5 GB; ~2 GB of that is memmap page cache the
  kernel can drop.
- `--sky match` replaces each SCA's absolute sky with the group median. Use
  `--sky keep` for sky-brightness work. On nebulae and crowded fields the
  median is mostly real emission, so `match` removes some of it and makes
  new steps: use `--sky overlap` there.
- No drizzle and no outlier rejection beyond the DQ flags; ERR ignores the
  correlated noise from bilinear resampling.
- **`--bin 1` is heavy.** The binned FITS is built in memory (≈ 8 bytes per
  pixel, ~4 GB for 512 Mpx), and the PNG has no size cap: a full field at
  `--bin 1` gives a ~500 Mpx PNG that Pillow (limit 179 Mpx) and browsers
  won't open, and the exposures-per-pixel PNG is drawn by matplotlib from
  the full binned map. Keep `--bin auto` (or ≥ 2) and use the tiles or
  [`roman-zoom`](#roman-zoom-very-large-images-in-a-web-browser) for full
  resolution.
- **The CSVs are written last.** `mosaic_members.csv` and
  `mosaic_inputs.csv` come after the PNGs; on small machines the
  exposures-per-pixel PNG has been killed for memory, and then the CSVs are
  missing too. `--no-png` avoids it (re-render later with `--from-tiles`).
- `--destripe-window` does nothing without `--destripe`.

### Flux-scale correction (`--zp-correction`)

L2 images read too faint or too bright, differently per filter and SCA:
the CRDS flats are not normalised to 1 per SCA (medians 0.88–1.22) while
photom already carries each SCA's level, and photom is built on the
end-of-life throughput. Uncorrected, neighbouring SCAs in a mosaic differ
by up to ~20 % in flux (sky and stars alike), and the filter's level is
6–15 % off. The table `calib/wfi_zp_correction_YYYY-MM-DD.ecsv` (one row per
filter × SCA) gives
`dmag` (add to AB magnitudes) and `k` = 10^(−0.4 dmag) (multiply fluxes and
images by it). roman-mosaic multiplies every input SCA's MJy/sr data and
err by k before resampling (its weight follows, 1/err²). It is the same
`dmag` that roman-phot adds to `zp_ab`, so a star measured on a corrected
mosaic and on the corrected L2 exposure agree.

The current table (`2026-11-06`) is measured on the CALSPEC DA white dwarfs
(WD1657+343, WDFS1557+55, WD1057+719, WDFS0458-56; programs 1009 + 1093,
October 2026): k = CALSPEC / Roman per filter × SCA (roman-phot PSF
photometry on data + dumo, median per WD, then over WDs; every SCA has at
least one WD). The two non-WD standards, held out, read Roman/CALSPEC
0.99–1.01 after k in every filter but F062 (1.027); before, 1.08–1.16.
It replaces the `2026-11-04` model table (k = CRDS flat median / BOL-over-v8
throughput, kept as column `k_model`), which left the filters' absolute
levels −5…+8 % off; the two differ by 0–80 mmag per filter (median) and
22–45 mmag rms per SCA. Script: `notes/work_absflux/make_std_zp_table.py`.

```bash
# Default: the newest table in calib/
roman-mosaic --program 1084 --filter F158 --pass 2
# A given table, or none (the L2 MJy/sr as they are)
roman-mosaic --program 1084 --filter F158 --zp-correction my_table.ecsv
roman-mosaic --program 1084 --filter F158 --no-zp-correction
```

- **With an L-flat**, what happens depends on the magnitudes it was fitted on
  (`mag_zp_correction.applied` in its JSON, written by `roman-lflat fit`):
  - **fitted on zp-corrected roman-phot catalogs** (the default
    `calib/lflat` 1006 fits): its SCA steps are what is *left* after
    k[filter, SCA], so the mosaic applies **both in full** (`MOSZPMOD = sca`).
    A warning is logged if the L-flat's zp table differs from the mosaic's.
  - **fitted without it** (MAST L4 catalogs, merge folders, JSONs older than
    2026-11-17): only the filter's focal-plane level is applied, one k per
    filter, the geometric mean of its 18 SCAs (`MOSZPMOD = level`). Such an L-flat's SCA steps are the same
  per-SCA levels (1059 F158: the L-flat's steps and the table's k agree to
  2.3 % rms over 18 SCAs, correlation 0.95, against 6–7 % spread), so
  applying both would correct them twice. The L-flat's own gauge (mean over
  its star detections = 0) is not exactly the mean over SCAs, so the level
  can differ by a few tenths of a percent.
- Filters not in the table (GRISM, PRISM, DARK) and inputs without PHOTMJSR
  (DN/s mosaics) are not corrected (`zp_k` = 1).
- The table is valid for the CRDS flat/photom files it lists; the inputs'
  own reference files are not checked.
- Split runs (`--split-stage`): every stage needs the same correction; the
  merge stage refuses parts made with another table or mode.
- `--sky match` subtracts the sky after the correction, so `SKYLEVEL` is the
  corrected sky.
- Mosaics made before this (no `MOSZPCOR` header) are uncorrected; there is
  no in-place fix: make them again.
- Check (1084 F158, 2 exposures, SCAs 1 + 2, local L2): with the correction
  the mosaic pixels are exactly k × the uncorrected ones (0.848 on SCA 1,
  0.928 on SCA 2 with the 2026-11-04 table), and the sky step between the
  two SCAs drops from 10.8 % (0.1595 vs 0.1439 MJy/sr) to 1.3 % (0.1353 vs
  0.1336); with the 2026-11-06 standards table (k 0.785 / 0.874) it is
  0.4 % (computed from the same sky levels, not re-run). `--no-zp-correction`
  reproduces the earlier mosaics byte for byte.

### Sky levels on structured backgrounds (`--sky overlap`)

Small calibration differences between detectors (a few hundredths of a
MJy/sr) show as SCA-shaped rectangles. On a sparse field `--sky match`
hides them. On a nebula (1083, Orion) or a crowded field (1054, Galactic
Centre) each SCA's median is mostly real emission, and every SCA sees a
different part of it, so `match` both removes real emission and leaves
steps. `--sky overlap` uses only the places where two input SCAs cover the
same sky: there the real sky is the same in both, so any difference is
calibration.

```bash
# One offset per input SCA (what to use first)
roman-mosaic --program 1083 --execution-plan 3 --group-by filter --groups 3 --sky overlap
# Offset and gain per SCA, and a 100-px weight taper at SCA edges
roman-mosaic ... --sky overlap-gain --feather 100
```

How it works:

1. **One streaming pass, as usual.** Each input SCA is resampled and added
   to the sums. Its resampled window is also saved to scratch, and an 8×8
   px block-averaged copy is kept in memory.
2. **Each pair of overlapping inputs** (≥ 50 common blocks with ≥ 30 %
   coverage) gives a clipped (3σ, MAD) median of their difference. Stars,
   cosmic rays and registration residuals fall to the clip. With
   `overlap-gain`, a clipped line against the local brightness first gives
   the gain difference.
3. **One weighted least-squares solve** over all pairs gives a correction
   per input (data → gain × data − offset). Pairs off the solution by more
   than 5× the typical scatter are dropped and the solve redone. The mean
   offset is 0 (and the mean gain 1) over each connected set of inputs, so
   the mosaic's overall level stays as calibrated.
4. **The correction is added to the sums** from the saved windows, then
   the normal products are written. Nothing is downloaded twice.

What to look at:

- The log line `sky overlap: 60/60 pair(s) used; pair differences rms
  0.0222 → 0.00146 MJy/sr; offsets rms 0.021`: before and after, over the
  overlaps.
- `sky_offset` per SCA in `mosaic_inputs.csv`. A real detector offset is
  about the same for one SCA in every exposure; check that with a group-by
  on `in_sca`.
- `mosaic_overlaps.csv`: pairs with `used` False, or a large `resid`, are
  where registration or a bad input disagrees.

#### Results (1083 plan 3, F106, 24 exposures, `--near 83.148 -5.7588 --radius 8`)

8729 × 8730 px, 23 input SCAs, 2.1 min per run, three runs on one grid:

| `--sky` | Pair differences rms (MJy/sr) | Offsets rms | By eye (high-pass) |
| --- | --- | --- | --- |
| `keep` | 0.0222 | — | every SCA outline visible |
| `overlap` | 0.0222 → 0.0015 | 0.021 | no outlines |
| `overlap-gain --feather 100` | 0.0108 → 0.0013 | 0.011, gains rms 0.037 | no outlines |

<p align="center"><img src="../img/mosaic_1083_sky_overlap.jpg" width="720" alt="1083 F106 crop: --sky keep, overlap, overlap-gain; top linear, bottom high-pass"></p>

- **The offsets are real:** one SCA gets about the same offset in each of
  its exposures (scatter 0.003–0.008 MJy/sr, while SCAs differ by about
  ±0.03; SCA 1 +0.042, SCA 12 −0.026).
- **The gains were not, on this faint crop:** SCA 1 came out 0.94 ± 0.05
  over its three exposures. The brightness range there is too small to
  measure a gain.
- **In the bright core they are** (F213, a 10′ crop on the Trapezium, 35
  input SCAs, 129 pairs). A gain per SCA repeats from exposure to exposure
  to 0.007, while SCAs differ by 0.078 (≈ 8 %). With offsets only, the
  same SCA's offset changes by 0.076 MJy/sr between exposures: the
  wrong model. Pair residuals after the fit:

  | `--sky` | Pair differences σ (MAD), before → after |
  | --- | --- |
  | `overlap` | 0.414 → 0.131 MJy/sr |
  | `overlap-gain` | 0.060 → 0.027 |
  | `overlap-gain --feather 100` | 0.049 → 0.018 |

  **Use `overlap-gain` on fields with bright extended emission**, and
  `overlap` on faint ones. Whether the 8 % is a flat-field/PHOTMJSR
  difference between detectors or non-linearity at high count rates is
  not known yet.
- On the full 1083 plan (432 inputs, 1705 pairs), the first version's
  error model trusted the statistical pair errors (~1e-4 MJy/sr), so a
  dozen pairs on the core differing by 3–40 MJy/sr stayed in the solve.
  The solve now adds the robust scatter of the residuals to every error
  and clips at 5σ.
- Synthetic check (9 overlapping inputs on a nebula + stars, known
  corrections): offsets recovered to 0.007 (true spread 0.25), gains to
  0.0005 (true spread 0.028).

#### Things to know

- **Scratch:** 8 more bytes per pixel of every input SCA (~134 MB per SCA):
  ~58 GB for 1083 plan 3 per filter (432 SCAs), ~200 GB for 1054 plan 3
  (1512 SCAs), on top of the 18 bytes per grid pixel. The scratch check
  counts it.
- **One job per mosaic:** the fit needs every input, so it doesn't work
  with `--split` (refused).
- **Not an absolute sky:** only differences are fitted. A level common to
  all SCAs (zodi, a calibration offset of the whole set) is left as it was.
- Inputs with no usable overlap (`n_overlaps` 0) are kept as calibrated.
- The fit needs real overlap: dithered or tiled programs have plenty. A
  single exposure has none, since chip gaps don't overlap.
- With `overlap-gain` the ERR extension is not rescaled by the gain.
- `--feather` makes pixels near SCA edges noisier where only one SCA
  covers them (lower weight there, same value). It also narrows
  the overlap the fit can use, by about a third of PX.

---

## Mosaics from MAST's L3 visit coadds (`roman-mosaic --l3`)

MAST serves each imaging visit, per filter, as an **L3 visit coadd**:
romancal's own L2 → L3 mosaic (flux, sky matching, outlier detection,
drizzle), cut into ~100 *skycell* tiles of 5000 × 5000 px at 0.055″/px.
`roman-fits --coadd` shows one visit coadd
([data-access.md](data-access.md#l3-visit-coadds---coadd)). `roman-mosaic
--l3` takes the same selection flags as an L2 mosaic, but puts the L3 tiles
on the grid instead of the L2 SCAs. Several visit coadds become one mosaic,
in the same kind of folder: tiles, binned FITS, PNG, NEXP map, HiPS,
`--zoom`. So `--from-tiles`, `roman-zoom`, `roman-color`, `roman-hips` and
Pixel Clarity read it as they read any mosaic. Workflow with side-by-side
examples: [mosaic-from-l3.md](../workflows/mosaic-from-l3.md).

```bash
# Which visit coadds cover a position, and how they would be grouped
roman-mosaic --l3 --program 1084 --pass 2 --filter F158 --near 264.286 73.050 --radius 1.5 --list
# One mosaic of the 6 visit coadds there (12 tiles, 2.2 min, 1.1 GB peak)
roman-mosaic --l3 --program 1084 --pass 2 --filter F158 --near 264.286 73.050 --radius 1.5 --out-dir l3
# L3 and L2 on the same pixels: write the grid once, use it for both
roman-mosaic --l3 --visit-id 0108402002001001001 --filter F158 --near 264.286 73.050 --radius 1.5 --write-grid grid.json
roman-mosaic --l3 --visit-id 0108402002001001001 --filter F158 --grid-from grid.json --out-dir l3
roman-mosaic      --visit-id 0108402002001001001 --filter F158 --grid-from grid.json --group-by none --out-dir l2
```

### What happens to each tile

```mermaid
flowchart LR
    S["MAST search<br/>product_type p_visit_coadd"] --> G["visit coadds → groups<br/>(--group-by dither: visit centres<br/>within --dither-radius)"]
    G --> P["north-up grid over the tiles<br/>(or --grid-from), --near crop;<br/>keep tiles that reach it"]
    P --> T["per tile: stream data + err,<br/>block-average to the grid pixel<br/>(x2 for 0.11″)"]
    T --> R["resample by the tile's TAN WCS<br/>(no registration)"]
    R --> O["offset to the visit's tiles<br/>already on the grid (shared margin)<br/>then keep only new pixels"]
    O --> A["accumulate (scalar weight)"]
    A --> V["per visit: --sky match level,<br/>or --sky overlap per visit"]
    V --> W["tiles, binned FITS, PNG,<br/>NEXP, HiPS, --zoom"]
```

| Step | What it means |
| --- | --- |
| Binning | When the grid pixel is ≥ 1.5 × the tile's, the tile is block-averaged first (b = round(ratio); 2 for 0.11″/px), on its projection cell's pixel grid, NaN-aware. Then bilinear resampling doesn't alias the noise. `--pixel-scale 0.055` keeps the native pixels. |
| Registration | None: romancal aligned each visit to Gaia, and the tiles of one visit are one image. Star centroids agree with the L2 mosaic to ~4 mas (1084). |
| Tile offsets | MAST makes **each skycell tile from the L2 files that touch it and sky-matches it on its own**. Neighbouring tiles of one visit hold the same pixels on their shared 200-px margin, up to a constant: −0.0036 MJy/sr in 1084 pass 2 visit 1, with zero scatter. Up to 0.007 MJy/sr (5 % of the sky) was seen. Each tile after the first is shifted by the median difference to the visit's tiles already on the grid (`tile_offset` in mosaic_inputs.csv). Without that, every tile edge is a sky step. |
| One copy per visit | Where the visit already has pixels on the grid (the 200-px margins, or a second projection cell), the new tile's pixels are dropped. NEXP counts visit coadds, and ERR doesn't count the same pixels twice. |
| Flux scale | MJy/sr as served, times the **filter level** of the WFI flux-scale correction (the geometric-mean k over the SCAs; `MOSZPMOD level`). A coadd mixes SCAs, so the per-SCA steps can't be taken out, and neither can the L-flat. `--no-zp-correction` keeps MAST's values. |
| Weight | One per tile: 1 / median(err²) (`--weight ivar`) or 1 (`uniform`). Not per pixel: per-pixel inverse-variance weights make stars faint (PR #132). |

### `--sky` with `--l3`

| `--sky` | What it means |
| --- | --- |
| `match` (default) | One level per visit coadd: the median of its tiles' clipped medians (after the tile offsets), subtracted; the median over visits added back. Never per tile. |
| `keep` | As served (after the tile offsets, so the visit's level is that of its first tile on the grid). |
| `overlap`, `overlap-gain` | One offset (and gain) per **visit coadd**, fitted where visit coadds overlap (`sky_overlap(groups=visit)`). Needs ≥ 2 overlapping visits; with one, the sky is kept. `--sky-anchor` works; `--sky-gain-per sca` is refused. |

### Options and outputs

Same as an L2 mosaic, plus:

| Option | What it means |
| --- | --- |
| `--l3` | Build the mosaic(s) from L3 visit coadds |
| `--max-tiles N` | Refuse a mosaic that needs more than N tiles (default 200; each is ~200 MB to stream) |
| `--group-by` | `dither` (default; also `field`: visit centres within `--dither-radius`), `filter`, `visit` (or `visit_id`: one mosaic per visit coadd), `none` |

Refused with `--l3` (they work on L2 SCAs): `--split-stage`, `--selfcal`,
`--selfcal-from`, `--destripe`, `--feather`, `--flat-correction`, `--scas`,
`--exposures`, `--l2-dir`. Ignored: `--clean`, `--edge-trim`, `--no-register`,
`--max-shift`, `--north-up` (the grid is always north up unless
`--grid-from`).

Folder name: `<label>_nNN`, where `<label>` is
`prog01084_filter_F158_l3field01` (`dither`), `prog01084_filter_F158_l3`
(`filter`), `r01084_p_v02002001001001_f158_l3` (`visit`), and NN is the
number of visit coadds that reach the grid. `mosaic_members.csv` has one row
per visit coadd (centre, tiles, sky). `mosaic_inputs.csv` has one row per
tile: skycell, file, weight, `zp_k`, `tile_offset` and its MAD, `n_common`,
`tile_sky`, `sky`. Headers: `MOSINP = 'L3'`, `NTILES`, `MOSL3BIN`. No
`mosaic_footprint.csv` (there are no SCA outlines), so `--clip-to-scas` has
nothing to clip to.

### Things to know

- **Cost:** each tile streams once: data + err, ~200 MB, ~5–10 s. Up to 3
  stream at a time. Peak RAM was 1.0–1.3 GB in the tests. Scratch is 26 bytes
  per covered grid pixel: the 18 of an L2 mosaic, plus two per-visit maps.
- **Cosmic rays:** L3 coadds have romancal's outlier detection, and roman-mosaic
  has none. In a 3′ box of 1084 the L2 mosaic had 403 sharp detections (≥ 30σ)
  that the L3 mosaic doesn't have, mostly single-pixel spikes. The L3 mosaic
  had 43 that the L2 one doesn't.
- **Star fluxes:** L3 / L2 mosaic = 0.978 ± 0.013 on 323 stars in 1084
  (r = 0.44″, both without the zp correction). That is romancal's per-pixel
  ivm weighting (PR #132), not this tool.
- **Sky level:** the L3 sky is 15 % below the L2 mosaic's in 1084: romancal's
  sky matching keeps the lowest input's level, and roman-mosaic's `match` keeps
  the median of the inputs. Both are equally flat on 64-px blocks.
- MAST lists every tile of a visit, even with `--near`. The cut to the grid
  uses the tile centres MAST gives plus a 5 % margin, so a tile whose corner
  only just reaches the grid may stream and add nothing ("does not reach the
  grid" in mosaic_inputs.csv).
- A visit that is in the selection but has no tile on the grid is dropped
  before the folder is named.

## Re-rendering a mosaic (`roman-mosaic --from-tiles`)

Reads a finished mosaic folder back, one tile at a time, and writes a new PNG
with other display settings. Nothing is streamed; MAST flags are ignored.

```bash
# New look, binned x8 (4 s from the binned FITS, 14 s from 32 tiles; < 0.7 GB)
roman-mosaic --from-tiles <out-dir>/<label> --stretch sqrt --hi-pct 99.9 --bin 8

# Full resolution around one position
roman-mosaic --from-tiles <out-dir>/<label> --near 264.35 73.18 --radius 2

# Only the first exposure's SCA outlines (chip gaps and dither edges blank)
roman-mosaic --from-tiles <out-dir>/<label> --clip-to-scas

# Also a FITS of the region at that bin, and a browser zoom
roman-mosaic --from-tiles <out-dir>/<label> --near 264.35 73.18 --radius 2 --fits --zoom
```

| Option | What it means |
| --- | --- |
| `--from-tiles DIR [DIR ...]` | One or more mosaic folders |
| `--bin N\|auto` | Any factor (`auto`: under 8192 px for the region) |
| `--near RA DEC`, `--radius ARCMIN` | Only that box |
| `--clip-to-scas` | Blank everything outside the first exposure's SCA outlines |
| `--png PATH` | PNG path (one folder only) |
| `--fits [PATH]` | Also write the loaded region at that bin as FITS (SCI only). Bare `--fits` names it like the PNG, next to the folder |
| `--out-dir DIR` | Where the PNG/FITS go (default: the mosaic folder) |
| `--zoom [FMT]` | Browser tile pyramid of the same region |
| display flags | As below |

The new PNG goes next to the old one, named after the settings, e.g.
`<label>_bin8_sqrt_hi99.9p.png`, `<label>_bin1_near264.3500+73.1800.png`,
`<label>_bin4_scas.png`.

- With all-default settings and the same bin, the name equals the original
  PNG's and overwrites it (with an essentially identical image).
- Blocks are a plain mean of covered pixels, not the weighted mean of the
  original binned FITS; they differ only where NEXP changes inside a block.
  When the whole mosaic is asked for at the bin already written, that binned
  FITS is used as is.
- `--clip-to-scas` needs `mosaic_footprint.csv` (mosaics made before
  PR #74 don't have it).
- No exposures-per-pixel PNG is re-rendered.
- A folder that can't be read is logged, but the exit code stays 0.

### Display flags

Shared by new mosaics, `--from-tiles`, `--zoom` and `roman-zoom`. Limits are
measured with sigma-clipped statistics: black = sky + LO_SIGMA × rms, white =
the HI_PCT percentile, capped at sky + HI_SIGMA × rms.

| Option | What it means |
| --- | --- |
| `--stretch asinh\|sqrt\|log\|linear` | Brightness curve (default asinh) |
| `--lo-sigma K` | Black level = sky + K × rms (default −1: the sky is dark gray) |
| `--hi-pct P` | White level = P-th percentile (default 99.5) |
| `--hi-sigma K` | Cap the white level at sky + K × rms (default 50; 0 = no cap) |
| `--lo V`, `--hi V` | Fixed black / white levels in MJy/sr |

---

## `roman-zoom`: very large images in a web browser

A full-field mosaic at native resolution is ~28000 × 18000 px, too big for
one PNG. `roman-zoom` cuts it into a pyramid of 256-px tiles, like an online
map (full resolution, then 2×, 4×, ... coarser, down to one tile), so a
viewer only loads what is on screen. It reads a roman-mosaic folder, any 2-D
FITS image (stacks, drizzles, `--fits` cut-outs, L2 SCAs as FITS) or an image
already rendered (roman-color RGB PNGs, ...).

```bash
# A finished mosaic in the browser: open <label>/<label>_zoom/index.html
roman-zoom <out-dir>/<label>

# All three formats, sqrt stretch, around one position
roman-zoom <out-dir>/<label> --format html,mbtiles,tiff --stretch sqrt \
    --near 264.35 73.18 --radius 6

# Only the first exposure's SCA outlines
roman-zoom <out-dir>/<label> --clip-to-scas

# A stack SCA (its WCS gives RA/Dec) or a big rendered PNG (used as is)
roman-zoom stack/sca_04.fits
roman-zoom rgb_full.png

# The same from roman-mosaic, plus the PNG
roman-mosaic --from-tiles <out-dir>/<label> --zoom

# Build on local disk, upload one <label>_zoom.tar to S3
roman-zoom <out-dir>/<label> --work-dir --dest s3://<bucket>/zoom/
```

| `--format` | What you get | Opens in |
| --- | --- | --- |
| `html` (default) | `<name>_zoom/index.html` + `tiles/{z}/{x}/{y}.jpg` | Any web browser, straight from disk, or copy the folder to any web server |
| `mbtiles` | `<name>.mbtiles`: the same tiles in one SQLite file | Tile servers (tileserver-gl, mbview), QGIS; one file to hand around. Not a browser |
| `tiff` | `<name>_pyramid.tif`: tiled pyramidal BigTIFF, lossless 8-bit, picture WCS in the description | QGIS/GDAL, vips, QuPath, Fiji. Needs `tifffile` (`pip install -e .[zoom]`) |

| Option | What it means |
| --- | --- |
| `PATH ...` | Mosaic folder(s), FITS file(s) or image file(s) |
| `--format FMT[,FMT]` | See above (default `html`) |
| `--out-dir DIR` | Where the products go (default: next to the input; inside the folder for a mosaic) |
| `--name NAME` | Product name (one PATH only; default from the input, region and display settings) |
| `--near RA DEC`, `--radius ARCMIN`, `--clip-to-scas` | Mosaics only: a box, or only the first exposure's SCA outlines |
| `--hdu HDU` | FITS: which HDU (default: the first 2-D image) |
| `--tile-format jpg\|png`, `--quality Q`, `--zoom-workers N` | JPEG (default, quality 90) or lossless PNG tiles (~2× bigger); encoding threads (default 4) |
| `--aladin-overlay PX` | html: the picture as a layer in the Aladin panel, binned 2×, 4×, ... to at most PX pixels a side (default 2048: one SCA at 0.22"/px, ~2 MB; a full-field mosaic at 1.8"/px). One extra file, `aladin_overlay.js`, loaded only when the panel opens. `0`: no layer. Also on `roman-mosaic --zoom` |
| `--work-dir [DIR]` | Build in a scratch folder on local disk (bare flag: `$ROMAN_SCRATCH`, `/scratch`, `$TMPDIR` or `/tmp`), pack the html folder into one `<name>_zoom.tar`, copy the files to `--dest`, then delete the scratch (kept, with its path printed, if something fails) |
| `--dest S3URI\|DIR` | Where the finished files go: `s3://bucket/prefix` (boto3) or a folder, e.g. a Mountpoint-S3 mount (an existing file of the same name is replaced). Default: the usual output folder. Implies `--work-dir` |
| `--archive tar\|tgz` | `--work-dir`: `.tar` (default; JPEG tiles barely compress) or `.tar.gz` |
| display flags | Mosaics and FITS, as [above](#display-flags); limits measured on full-resolution pixels |

The browser page pans and zooms down to single pixels, shows RA/Dec and the
pixel under the cursor (TAN + SIP, as astropy), goes to a typed position
(degrees or hh:mm:ss ±dd:mm:ss), draws the first exposure's SCA outlines
(mosaics), and has the colorbar and N/E compass. The address bar keeps the
view, so a link can point at one star.

### "What is this?" (right-click)

Right-click a spot (long press on a touch screen) on any image with a WCS:

| In the popup | What it means |
| --- | --- |
| Position | RA/Dec of the spot, sexagesimal and degrees |
| SIMBAD list | Up to 10 SIMBAD objects nearest the spot: name (links to its SIMBAD page), type, distance, Gaia G / 2MASS J, H where SIMBAD has them. Search radius = 15 screen pixels at the current zoom, at least 2", like Aladin's own right-click |
| Gaia DR3 list | Up to 5 nearest Gaia DR3 sources (VizieR `I/355/gaiadr3`): source id (links to its VizieR record), G, BP−RP, distance, parallax ϖ, total proper motion µ. Positions and distances are at Gaia's epoch 2016.0 |
| NED list | Up to 5 nearest NED objects: name (links to its NED page), NED type (G, QSO, GClstr, *, ...), distance, redshift z |
| | Each list searches the same radius; if it finds nothing, it asks once more 5× wider (up to 1′) |
| **Aladin preview** | Opens Aladin Lite in a panel on the right, centred on the spot (yellow cross), at the image's screen scale and orientation, so the two sides show the same sky the same way round |
| Aladin Lite ↗, SIMBAD ↗, Gaia ↗, NED ↗ | The same position in a new tab: Aladin Lite's website, a SIMBAD cone search, VizieR's Gaia DR3 cone search, a NED cone search |

The Aladin panel:

| Control | What it means |
| --- | --- |
| survey menu | Background: DSS2 colour (default), 2MASS JHK, Pan-STARRS DR1 (dec > −30°), Legacy Surveys DR10, unWISE. Aladin's own layer button (left) lists every HiPS |
| follow | Aladin moves and zooms with the Roman view (on by default) |
| same orientation | Aladin turned (and mirrored, if the image is) like the image; off = north up, east left |
| Roman | Show the Roman picture as a layer over the survey (on; shown once the layer has loaded) |
| opacity slider | How opaque the Roman layer is (default 0.5: both visible) |
| blink | Switch the Roman layer on and off every 0.8 s, to compare with the survey underneath; click again to stop |
| new tab ↗ | The panel's view on Aladin Lite's website |

Aladin draws the image outline (blue), the first exposure's SCA outlines,
the Roman view (dashed) and SIMBAD objects (pink circles; click one for its
details). Right-clicking inside Aladin gives Aladin's own menu, with its
"What is this?".

The Roman layer is, in this order:

1. **The mosaic's HiPS** (`<label>_hips/`, which roman-mosaic writes next
   to the zoom folder), at full resolution, when the page comes from a web
   server (`python -m http.server` in the mosaic folder, then
   `http://localhost:8000/<name>_zoom/`). Aladin cannot read HiPS tiles
   from `file://`.
2. Otherwise **the picture itself**, binned to at most `--aladin-overlay`
   pixels a side, from `aladin_overlay.js` next to `index.html`. This works
   from disk too. A picture with a TAN-SIP WCS (stacks, FITS SCAs) is
   resampled onto a plain TAN grid first, because Aladin Lite 3.8.2 draws
   nothing for SIP images. The roman-zoom log says how far SIP bends from
   plain TAN ("SIP bends up to X\"").

The tooltip of the Roman controls says which one the page uses.

![Roman layer in the Aladin panel, blinked against DSS2, and the right-click popup](../img/zoom_aladin_roman_layer.jpg)

*Synthetic SCA made from Gaia DR3 stars on COSMOS (TAN-SIP WCS), opened
from disk. Stars in the Roman layer land within 0.13″ of their Gaia
positions (15 stars; one layer pixel is 0.22″). Details:
notes/roman_zoom_gaia_ned_aladin_layer_2026-11-16.md.*

### Results (1084 pass 2 F158, 12 exposures, 28323 × 18070 px; PR #105)

- 8 zoom levels, 10579 tiles: 18 s and 1.3 GB peak for all three formats
  (0.95 GB for html alone).
- 212 MB of JPEG tiles, a 196 MB MBTiles file, a 396 MB BigTIFF.
- RA/Dec on the page matched astropy to 1e-10" for the mosaic and for a
  1055 dither stack with 4th-order SIP.

### Things to know

- The page loads Leaflet (~40 kB) from unpkg.com, so it needs internet
  access. "What is this?" asks SIMBAD, VizieR (Gaia DR3) and NED, and loads
  Aladin Lite v3.8.2 (~1.8–2.4 MB, only when the panel is first opened).
  Each has a fallback, tried when the first does not answer within 12 s:

  | Service | First | Then |
  | --- | --- | --- |
  | SIMBAD | simbad.cds.unistra.fr | simbad.cfa.harvard.edu |
  | Gaia DR3 | vizier.cds.unistra.fr | vizier.cfa.harvard.edu |
  | NED | ned.ipac.caltech.edu | the same through CDS's proxy (alasky, then alaskybis) |
  | Aladin Lite | aladin.cds.unistra.fr | the npm release on cdn.jsdelivr.net |

  Offline, each list says it did not answer and the rest of the page works.
- NED's service does not let web pages read its answers (no CORS header),
  so the NED list goes through CDS's proxy, as Aladin's own NED catalogue
  does. When CDS is down, the NED list says NED did not answer; the NED ↗
  link still works.
- The Gaia list is not corrected for proper motion: a star moving
  100 mas/yr is 1″ from its Gaia position by 2026.
- Where the picture has no data (NaN, gaps between SCAs, the corners of a
  rotated mosaic grid), the Roman layer is black in Aladin, not
  transparent: Aladin Lite ignores the alpha channel of image layers. The
  HiPS route does not have this problem.
- The binned layer of a full-field mosaic (1.8"/px at the default 2048) is
  coarser than DSS2 or 2MASS. Serve the folder over http to get the HiPS,
  or raise `--aladin-overlay` (4096: 0.9"/px; noisy sky compresses badly,
  ~4× the bytes).
- The SIMBAD list is nearest-first by catalogue position: a big galaxy or
  cluster whose centre is outside the radius is not listed (zoom out, or use
  the Aladin panel's circles). SIMBAD has nothing for most faint Roman
  sources; that is normal.
- Aladin can only turn and scale the sky, not stretch it. On a stack in
  native detector pixels (non-square on the sky by a few % near the field
  edges) the two sides agree to ~2 % in scale (1055 SCA 2: 93 vs 91–95
  screen px over 20").
- A full field is ~10,000 small files; MBTiles is the one-file option. On
  EFS or an S3 mount, use `--work-dir --dest s3://...` (also with
  `roman-mosaic --zoom`): the tiles are written on local disk and only one
  tar per product is uploaded. Scratch needs about twice the pyramid size
  (tiles + tar). Untar it to view.
- Tiles are 8-bit and display-stretched: for looking, not measuring. The
  page shows positions, not pixel values.
- Mosaic and FITS inputs are read 1024 rows at a time. Rendered PNG/JPEG
  inputs are loaded whole (about 2× their 8-bit size; 1.5 GB for a 500 Mpx
  RGB).
- SCA outlines need `mosaic_footprint.csv`.
- Above 1.5 GB the half-resolution level goes to a file in TMPDIR (3 GB
  gray, 9 GB RGB for a 12 Gpx mosaic); `--format tiff` still loads each
  level whole.

### Colour at full resolution (`roman-zoom --rgb`)

Three mosaics made on **one grid** give one RGB pyramid with no resampling:
pixel (x, y) is the same sky in every channel.

```bash
# 1. One grid for all filters of the selection
roman-mosaic --program 1054 --execution-plan 3 --group-by filter --write-grid grid.json
# 2. Each filter on it (SCI-only compressed tiles are enough)
roman-mosaic --program 1054 --execution-plan 3 --group-by filter --grid-from grid.json \
    --tiles sci --compress --zoom
# 3. Blue, green, red
roman-zoom --rgb <F062 dir> <F184 dir> <F213 dir>
```

| Option | What it means |
| --- | --- |
| `--rgb` | The three PATHs are the blue, green and red mosaic folders |
| `--red-limits LO HI` (and green, blue) | Stretch limits in MJy/sr (`auto` keeps one side), as roman-color |
| `--no-shift` | Don't measure / apply a whole-pixel offset of green and red against blue |

- Stretch = roman-color's per-channel asinh (sky − 1 rms to sky +
  30/25/20 rms for blue/green/red), measured on full-resolution pixels.
- Pixels missing in any channel are background.
- The offset between filters is measured once, on 2048 px at the first
  exposure's centre, and applied in whole pixels.

### Colours set in Pixel Clarity (`roman-zoom --color-json`)

Pick the colours in Pixel Clarity on the HiPS, export them as JSON, and
render the full-resolution mosaics with them: any number of filters, each
with its limits, stretch curve, contrast/bias and red/green/blue mix, plus
the file's saturation "look". Step by step, with the JSON fields explained:
[workflows/pixel-clarity-colour.md](../workflows/pixel-clarity-colour.md).

```bash
roman-zoom --color-json mosaic_color.json <folder holding the mosaics> --format html,tiff
roman-zoom --color-json mosaic_color.json <F184 dir> <F158 dir> <F129 dir> <F087 dir>
```

| Option | What it means |
| --- | --- |
| `--color-json JSON` | Pixel Clarity colour settings (`format: pixel-clarity-color`) |
| `PATH ...` | Mosaic folders, their `<label>_hips` folders, or folders holding mosaics. Each channel is found by the folder name in the file (`inputs[].file` = `<label>_hips`), else by its filter |
| `--near RA DEC --radius ARCMIN`, `--format`, `--out-dir`, `--name`, `--work-dir`/`--dest` | As for one mosaic |

- Mosaics on one grid (`--grid-from`) are read pixel for pixel. Others are
  resampled onto the biggest one's grid through their WCS (normalized
  bilinear). There is no cross-correlation shift, the same as the HiPS in
  Pixel Clarity.
- Product: `<json name>_<filters>_zoom/` next to the mosaic folders, with a
  copy of the JSON (`pixel_clarity_color.json`). With `tiff`, the JSON is
  also in the ImageDescription.
- The display flags (`--stretch`, ...) are ignored. Pixel Clarity's
  `mosaic.sky` / `fluxCalibrated` are not copied (a warning is printed
  when they are on).
- 48 Mpx × 4 filters: 8 s, 0.94 GB peak.

---

## `roman-hips`: mosaics as HiPS (Aladin, Pixel Clarity)

HiPS (Hierarchical Progressive Survey, IVOA HiPS 1.0) is the tiled sky
format of Aladin Desktop, Aladin Lite and ESASky, and the format Pixel
Clarity is to read for big mosaics. `roman-hips` converts a roman-mosaic
folder (its full-resolution FITS tiles) into one. Unlike `roman-zoom`, which
cuts the mosaic's own pixel grid, a HiPS resamples onto HEALPix, a grid of
the whole sky. So every HiPS shares the same pixels: mosaics of different
filters, programs or epochs line up pixel for pixel without
`--write-grid`/`--grid-from`.

`roman-mosaic` writes this HiPS for every new mosaic (`<label>/<label>_hips/`,
`--no-hips` to skip, `--hips-format`/`--hips-order` as `--format`/`--order`
here). Use `roman-hips` for mosaic folders made before that, for other
formats or display settings, and for `--rgb` (which reuses the
`<label>_hips` folders roman-mosaic made, as long as they have FITS tiles).
The two agree to one float32 rounding step (≤ 3e-6 relative): roman-mosaic
uses the grid WCS as planned, roman-hips the one stored in the tile headers.

```bash
# One mosaic: FITS tiles (MJy/sr) + PNG previews → <label>/<label>_hips/
roman-hips <out-dir>/<label>

# FITS tiles only (Pixel Clarity, your own display), several mosaics
roman-hips <F062 dir> <F129 dir> <F213 dir> --format fits

# A colour HiPS (blue, green, red); each mosaic's HiPS is made first
# unless <mosaic>/<label>_hips already exists
roman-hips --rgb <F062 dir> <F129 dir> <F213 dir>

# A colour HiPS with the colours set in Pixel Clarity (any number of filters)
roman-hips --color-json mosaic_color.json <folder holding the mosaics>

# Look at it: Aladin Lite in the browser (tiles need http, not file://)
cd <out-dir>/<label>/<label>_hips && python -m http.server   # → http://localhost:8000/
```

What is in a HiPS folder:

| File | What it is |
| --- | --- |
| `properties` | Metadata Aladin reads: order, tile size and formats, frame, initial position and field of view, `hips_pixel_cut` (the preview limits, used for the FITS tiles too), plus `roman_*` keys (program, filter, mosaic, exposures, units, sky mode) |
| `Norder{k}/Dir{D}/Npix{N}.fits` | Float32 tile, 512 × 512, in the mosaic's units (MJy/sr), NaN where there is no data. The header has the tile's HPX WCS (DS9 and astropy read it), `BUNIT`, `FILTER`, `PROGRAM` |
| `Norder{k}/Dir{D}/Npix{N}.png` (or `.jpg`) | The same tile, 8-bit, stretched like roman-mosaic's PNG; transparent (PNG) or black (JPEG) where there is no data |
| `Moc.fits` | Coverage map (which tiles have data), MOC 1.1 |
| `index.html` | Aladin Lite page: the HiPS over 2MASS, layers menu to switch survey or format |

| Option | What it means |
| --- | --- |
| `PATH ...` | roman-mosaic folder(s) (with `tiles/`) |
| `--format FMT[,FMT]` | `fits`, `png`, `jpg` (default `fits,png`). Aladin shows the image format first; FITS keeps the numbers |
| `--order K` | Deepest order (default: the first whose pixels are no larger than the mosaic's: 0.11″ → 12, 0.1006″ pixels). One order less halves the resolution |
| `--tile-width PX` | Tile size, a power of 2 (default 512, the HiPS standard) |
| `--out-dir DIR`, `--name NAME` | HiPS folder / product name (one PATH; default `<mosaic>/<label>_hips`) |
| `--workers N` | Threads (default 4) |
| display flags | Preview tiles only, as [above](#display-flags); limits from full-resolution pixels of the mosaic |
| `--rgb` | The three PATHs are blue, green, red: mosaic folders (any grids) or roman-hips folders with FITS tiles of one order |
| `--red-limits LO HI` (and green, blue) | `--rgb` stretch limits in MJy/sr (`auto` keeps one side), as roman-color |
| `--rebuild` | `--rgb` / `--color-json` with mosaic folders: remake their HiPS even if they exist |
| `--color-json JSON` | Colour HiPS with the colours set in Pixel Clarity (exported JSON): any number of channels. PATHs = the HiPS folders, their mosaic folders, or a folder holding mosaics; channels found by folder name, else filter ([workflow](../workflows/pixel-clarity-colour.md)) |

How the pixels are made: each HiPS pixel is one HEALPix cell. Its value is
a normalized bilinear interpolation of the full-resolution mosaic at the
cell centre (surface brightness, so no flux rescaling; NaN neighbours are
left out, NaN when less than half the weight is left). Each coarser order
is the 2×2 mean of the one below, NaN ignored, down to order 0. `--rgb`
stretches the three FITS tiles of every order with roman-color's
per-channel asinh limits (sky − 1 rms to sky + 30/25/20 rms for
blue/green/red, measured on the deepest tiles); pixels missing in any
channel are left out (transparent).
`--color-json` colours each order's FITS tiles with the Pixel Clarity
recipe instead. It writes a copy of the JSON into the HiPS folder.

### Results (PR #142)

- **1084 pass 2 F158, 12 exposures, 28323 × 18070 px (512 Mpx):** 2104
  tiles at order 12, 2913 in all, 3.6 GB (FITS + PNG), 82 s, 0.35 GB peak
  RAM. Every finite mosaic pixel falls in a written tile; area 0.99997 and
  total flux 1.0004 of the mosaic's.
- **1043 F062/F129/F213 (8692 × 13980 px each):** 30 s and 0.35 GB per
  filter, 790 tiles / 0.98 GB each; the colour HiPS 11 s, 417 MB. Stars
  show no colour fringes, though the three mosaics are on different grids.
- Same values as astropy reproject's own HiPS writer (its tile headers and
  `reproject_interp`): median difference 5e-9 MJy/sr.
- In Aladin Lite 3.8.2, stars land 0.01–0.05″ from where their mosaic RA/Dec
  says, with the PNG and with the FITS tiles.

### Things to know

- Tiles are plain files: ~1 MB per FITS tile, ~0.2 MB per PNG; a full field
  is ~3000 tiles per format.
- Aladin Lite can't read tiles from `file://`: serve the folder over http
  (`python -m http.server`) or copy it to a web server. Aladin Desktop
  opens the folder directly.
- No `Norder3/Allsky` file is written (optional in the standard). Aladin
  asks for it and for the empty order-0 tiles and gets a harmless 404.
- Coarser orders are for looking: next to a NaN pixel (saturated star
  cores) a 2×2 block with one finite pixel carries that value over 4× the
  area, so the total flux at order 11 is 1.8 % above order 12 on 1084.
  Measure on the deepest order.
- `--rgb` does not correct WCS offsets between filters (roman-zoom
  `--rgb` measures a whole-pixel shift); the mosaics' own WCS decides.
- The deepest-order pixels (0.1006″) are a little smaller than the mosaic's
  (0.11″), so their noise is ~20 % lower than per-pixel mosaic noise
  (bilinear smoothing); the `--rgb` limits are measured on these pixels.

---

## Row destriping (`--stack-destripe`, `--destripe`)

WFI L2 rate images carry faint horizontal stripes, one offset per detector
row. About 80 % of the pattern is the same in every exposure, so stacking
does not average it away. The destriper removes it from each input SCA on
its own detector grid, before stacking or resampling. Off by default.

```bash
# Same-pointing stack of SCA 1 with destriping
roman-fits --program 1084 --pass 2 --filter F158 --exposures 1-3 --scas 1 --stack \
    --stack-reproject always --stack-destripe --to fits --out-dir out/destriped

# Destriped mosaic; a shorter window keeps more large-scale structure
roman-mosaic --program 1084 --pass 2 --filter F158 --destripe --destripe-window 129
```

How a row offset is measured:

1. Mask sources with a local threshold (median + 3 × MAD in 64 × 128-px
   blocks) and drop bad and jump-flagged pixels.
2. Per row and readout channel (128 columns), a 3σ-clipped mean of the sky.
3. High-pass each channel along y: minus a running median over the window
   (default 513 rows). Sky gradients, cluster light and large galaxies stay.
4. Row offset = median over the 32 channels, scaled by S² / (S² + σ²) with σ
   the spread between channels. Where the scene, not the detector, varies
   row to row (M13), the scale drops to ~0 and nothing is subtracted.

| Option | What it means |
| --- | --- |
| `--stack-destripe` (roman-fits) / `--destripe` (roman-mosaic) | Turn it on |
| `--stack-destripe-window` / `--destripe-window ROWS` | Running-median length along y (default 513); slower structure is kept |

`stripe_rms` (DN/s, what was subtracted) goes to `stack_alignment.csv` /
`mosaic_inputs.csv`; header `STKDSTRP` / `MOSDSTRP` = window (0 = off).

Results (PR #89):

- 1084 pass 2 F158, one 600 s exposure: stripes 0.0018 DN/s rms vs
  0.018 DN/s pixel noise. Offsets correlate at +0.8 between exposures of a
  visit and +0.79 to +0.95 between pointings 3.4'–4.8' apart: a fixed
  detector row pattern.
- Stack of 1084 exposures 1–3, SCA 1: stripes 0.00170 → 0.00032 DN/s
  (noise 0.00035).
- Mosaic of 1084 exposures 1, 4, 7, 10: 0.00091 → 0.00031 MJy/sr (noise
  0.00030).
- M13 (1055 SCA 2): gain 0.00, nothing subtracted, up to a 769-row window;
  at 1025 rows it starts to leak cluster light, hence the 513 default.

Things to know: ~1.5 s CPU per input SCA (vs ~12 s to stream it). In
crowded fields the stripes stay. Per-channel level steps (a whole channel
slightly brighter) are a different effect and are not touched. Correcting
each channel separately added more noise than it removed, so only the
full-row correction exists.

---

## Fixed detector pattern (`--selfcal`)

Exposures repeated at the same pointing share a pattern tied to the
detector, not the sky: flat-field or dark residuals, warm pixels the DQ
doesn't flag. Stacking averages it only over *distinct* pointings, so a
mosaic built mostly from repeats stops getting deeper as √N. In 1084 F158
(91 exposures at ~24 pointings) three exposures at one pointing share a
component ≈ 0.47 × the single-exposure noise, and the mosaic noise falls as
N^-0.41 ([roman-stack-depth](#does-stacking-reach-the-expected-depth-roman-stack-depth)).
`--sky match` can't remove it: it subtracts one number per input SCA.

`roman-mosaic --selfcal` measures the pattern from the group's own inputs
and subtracts it from every input SCA on its detector grid (DN/s, before
`--destripe` and before resampling). Per SCA:

1. Each input minus its clipped sky, bad and jump-flagged pixels dropped.
2. Inputs at the same pointing (within 1") averaged, so 11 repeats count once.
3. Median over pointings: sources move between pointings, the pattern does not.
4. Sources found on each pointing average minus that median (so warm
   pixels are not taken for stars), grown by 2 px and masked; median again.
5. The pattern is shifted to median 0, so the sky level is untouched.
   Pixels (or whole SCAs) with fewer than `--selfcal-min-pointings`
   (default 5) measured pointings are not corrected.

```bash
# One group, pattern kept for reuse
roman-mosaic --program 1084 --filter F158 --group-by filter --destripe \
    --selfcal --selfcal-save patterns_F158
# Split SLURM runs can't measure it (inputs spread over tasks): reuse a saved one
slurm/submit_groups.sh --split 10 roman-mosaic --program 1084 --filter F158 \
    --group-by filter --selfcal-from patterns_F158
```

| Option | What it means |
| --- | --- |
| `--selfcal` | Measure the pattern from this group's inputs, then mosaic |
| `--selfcal-save DIR` | Also write `DIR/pattern_scaNN.fits` (pattern in DN/s + `NUSE`, pointings per pixel); one group |
| `--selfcal-from DIR` | Subtract a saved pattern instead; works with `--split-stage` |
| `--selfcal-min-pointings N` | Distinct pointings needed per SCA and per pixel (default 5) |

`mosaic_selfcal.csv` has one row per SCA; header `MOSSELF` says which
pattern was used (`off` without).

Synthetic test (512² SCA, 24 pointings of 3 or 7 exposures, a 0.47σ pattern
+ 200 warm pixels, moving stars): pattern recovered to 0.12σ rms (noise
limit 0.114σ), offset 0.0005σ; the floor that only averages over pointings
drops from 0.106σ to 0.025σ.

Things to know:

- **Every input is streamed twice** (pattern pass, then the mosaic):
  1084 F158 is ~1640 extra SCA files.
- Scratch: pointings × 4088² × 5 bytes per SCA (~2 GB at 24 pointings),
  freed SCA by SCA, plus the usual accumulators. The 18 patterns stay in
  memory while the mosaic is built (~1.2 GB).
- Needs every input in one job: not with `--split-stage` (use
  `--selfcal-from`). Also not for roman-fits `--stack`.
- Only subtractive. Within one filter the sky is about the same in every
  exposure, so a flat-field residual and a dark residual look the same; a
  multiplicative model would need groups with different sky levels.
- The pattern carries its own noise (~1.25 σ₁/√N per pixel), the same in
  every input, so it adds a small fixed term back; with 24 pointings it is
  well below what it removes.
- Dither even by a few pixels in future visits: then the pattern averages
  down without any of this.

---

## Many groups on SLURM (`roman-group-batch`, `slurm/submit_groups.sh`)

Both tools make their groups one after another in one process. On a SLURM
cluster, `slurm/submit_groups.sh` runs **one array task per group**, then a
report. Give it the tool and the arguments you would use anyway:

```bash
export ROMAN_PHOT_ENV=/shared/roman/env.sh                                       # as for roman-phot
roman-mosaic --program 1084 --filter F158 --group-by pass,dither --list          # see the groups
slurm/submit_groups.sh roman-mosaic --program 1084 --filter F158 --group-by pass,dither
slurm/submit_groups.sh roman-fits --stack --group-by observation --program 1031 --pass 3 --sca-only
cat $ROMAN_PHOT_OUTPUT_ROOT/_runs/groups-*/groups_summary.csv                    # afterwards
slurm/submit_groups.sh --retry $ROMAN_PHOT_OUTPUT_ROOT/_runs/groups-<time>       # rerun failures
```

The steps, also usable by hand without SLURM:

| Step | What it does |
| --- | --- |
| `roman-group-batch plan --manifest M TOOL ARGS...` | Runs the tool's `--list --groups-json`, writes one manifest line per group, prints the number of tasks last |
| `roman-group-batch run --manifest M --index I` | Task I: lists the groups again, finds the one whose exposures match the plan, runs the same command with `--groups N` (and `--out-dir` from the output root). `--no-verify` skips the re-listing (one MAST query fewer) |
| `roman-group-batch report --manifest M` | `groups_summary.csv` and `retry.txt` in the run folder |

| State in `groups_summary.csv` | What it means |
| --- | --- |
| `ok` | Finished; minutes, peak memory, output folder |
| `failed` | The tool stopped with an error (also out-of-memory kills, `exit -9`) |
| `missing` | The task never finished (e.g. hit its time limit) |
| `changed` | MAST now returns different exposures for this group, so it was not run; plan again |

`failed` and `missing` go to `retry.txt` for `--retry`.

- **Outputs** land where the tool puts them: without `--out-dir`, under
  `plan --output-root` (default `$ROMAN_PHOT_OUTPUT_ROOT`) as
  `<root>/<PPPPP>/mosaics/...` or `.../exposures/...`. If neither is set,
  the tool's own default applies (`config.ini`, else the job's working
  folder). The run folder `_runs/groups-<time>/` holds the manifest,
  `logs/`, `status/` and the report.
- **Not allowed** in the tool arguments: `--list`, `--groups-json`,
  `--from-tiles`, `roman-fits` without `--stack`, `roman-fits --coadd`, or
  `--to` other than `fits`.
- **Knobs** (environment): `THROTTLE` groups at once (default 6; each keeps
  3 MAST downloads going), `CPUS` / `MEM` / `TIME` per task (4 / 16G / 8 h),
  `PARTITION`, `RUN_ROOT`. Set `ROMAN_SCRATCH` in `env.sh` to put each
  task's memmap `TMPDIR` on a big disk.
- A rerun group starts over and overwrites its folder.
- Tested (PR #85) with a stand-in `sbatch` on real MAST data: a reprojected
  stack (1031 obs 13) and a mosaic group (1084 pass 3) came out
  bit-identical to running the tool by hand.

Setup and sizing: [slurm/README.md](../../slurm/README.md#stacks-and-mosaics-one-task-per-group).

## Does stacking reach the expected depth? (`roman-stack-depth`)

Measures the noise in random empty-sky apertures the same way on single
exposures and on a roman-mosaic, and compares the mosaic's noise at each
coverage (NEXP) with σ₁/√N.

```bash
# 1. Single exposures: streams the L2 SCAs of 5 exposures (spread over the list) from MAST
roman-stack-depth exposures $ROOT/01084/exposures --filter F158 --n-exp 5 --out-dir OUT
# 2. The mosaic's full-res tiles (+ roman-phot --mosaic-dir output for the ePSF encircled energy)
roman-stack-depth mosaic $ROOT/01084/mosaics/filter_F158_n91 \
    --mosaic-phot-dir 01084/mosaic_phot/filter_F158_n91 --out-dir OUT
# 3. Compare: depth_vs_nexp.csv / .png, depth_exposures.csv
roman-stack-depth report --out-dir OUT
```

- Apertures: `--r-ap` arcsec (default 0.25"), `--n-apertures` per SCA or tile
  (3000), only where a source mask (3x3-smoothed > 3 MAD over a 64-px block
  sky, grown by r_ap + 3 px) leaves the whole aperture free. Local sky = masked
  annulus mean at 3–5 r_ap. In the mosaic NEXP must be constant over the aperture.
- Fluxes in µJy from the pixels themselves (L2: DN/s × `conversion_megajanskys`,
  solid angle from the SIP WCS at each aperture; mosaic: MJy/sr × the TAN pixel
  area). roman-phot's `zp_ab` is not used.
- Noise = 1.4826 × MAD of the aperture fluxes: includes correlated noise from
  resampling and faint undetected sources. Also reported: the noise the ERR
  arrays predict for the same apertures, and the white-noise value
  (pixel MAD × √npix).
- Exposures of different depth (1084 F158: 67 × 294 s, 24 × 601 s): σ₁/√N is
  only a rough reference, bracketed by the deepest and the shallowest measured
  exposure / √N, because each NEXP value has its own mix. The tiles carry only
  SCI/ERR/NEXP, so `report` rebuilds the mix: with the mosaic folder's
  `mosaic_inputs.csv`, `mosaic_members.csv`, `mosaic_footprint.csv` and `tiles/`
  (`--mosaic-dir`, default the parent of `--out-dir`) it places every input
  SCA's outline on the grid (first exposure's outline, rotated by the member's
  roll, at the input's position) and predicts each aperture's noise from the
  inputs that cover it, σ = √(Σ w²σᵢ²) / Σ w, with σᵢ from each input's mosaic
  weight via a power law fitted to the measured single-exposure SCAs.
  Apertures where the outlines don't reproduce NEXP are left out.

  | `depth_vs_nexp.csv` column | what it means |
  |---|---|
  | `sigma_cov_ujy` | expected noise from the covering exposures (median over apertures) |
  | `meas_over_cov` | robust scatter of flux / own expected noise (1 = perfect √N) |
  | `shortfall_cov_mag` | 2.5 log₁₀ of that: depth lost vs expected |
  | `depth_ps_cov` | expected 5σ point-source depth |
  | `long_frac` | mean fraction of covering inputs longer than the median exposure time |
  | `median_z` | median flux / expected noise (< 0: the annulus sky reads high) |
  | `frac_hi3`, `frac_lo3` | apertures > 3σ above / below (Gaussian: 0.13 % each) |

  `depth_money.png` = measured vs expected point-source depth per NEXP (single
  panel); `depth_vs_nexp.png` gets the same reference as green diamonds.
- Point-source depth = aperture depth corrected by the encircled energy of the
  roman-phot ePSFs in r_ap (measured within the 25-px ePSF box, so a bit high).
- Per-unit samples in `OUT/parts/`; reruns skip finished units.

1084 F158 (`filter_F158_n91`, 5 exposures × 18 SCAs vs 61 tiles, r_ap 0.25"):
single exposures σ 0.0153 µJy (observation 002) and 0.0221 µJy (observation
003), 5σ 26.7 / 26.3 in the aperture. The mosaic's noise falls as N^-0.41, not
N^-0.5. Compared with all-shallow exposures / √N it is 1.07× too high at
N ≈ 5–10 and 1.36× at N ≈ 70–90. At N = 91 the 5σ depth is 28.41 in the
aperture and 27.95 for a point source. The ERR arrays under-predict the mosaic
noise by 1.4–1.8× (single exposures: 1.24×).

Why: the 91 exposures sit at only ~24 pointings, and each SCA carries a
fixed pattern (≈ 0.47 σ₁, the same in all exposures at one pointing) that
averages down only as √(pointings): 0.47/√24 ≈ 0.10 σ₁, the measured floor.
The aperture-flux distributions are symmetric, so it is not faint sources.
The fix is [`--selfcal`](#fixed-detector-pattern---selfcal).

With `--selfcal` (`mosaics_selfcal/filter_F158_n91`, 25 exposures × 18 SCAs):
the single-exposure spread (0.20 mag) is exposure time (601 s 0.38 mag deeper)
and SCA; the weights predict each SCA's noise to 4 %, and the depth repeats to
0.02 mag once both are removed. Against the covering exposures, the outlines
reproduce NEXP for 92 % of apertures and measured/expected is 0.94–1.01 at
N = 5–10, 1.11 at N = 50 and 1.20 at N = 76–91 (slope −0.43 vs −0.52
expected): 28.35 AB point-source at N = 91, 0.19 mag short. (σ₁/√N showed
only 1.12×: its low-N points at 0.8–0.9 were areas built from 601 s
exposures.) The excess no longer depends on the number of distinct pointings
at fixed N (1.16 for 10–12, 13–15 and 16–29 pointings at N ≥ 60), so the
pattern is gone; it now looks like faint sources below the mask threshold:
the > 3σ tail is one-sided and grows with depth (high 0.5 % → 2.3 %, low
≈ 0.2–0.7 %), `median_z` drifts to −0.15 (sources in the annulus), and the
most-masked quarter of the tiles is 1.20× vs 1.09× for the least. Not yet
confirmed with a half-mosaic difference (sky cancels) or a stricter mask.
