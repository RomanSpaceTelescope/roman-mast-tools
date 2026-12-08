# Cleaning images for display: `--clean` and `roman-clean`

`--clean` fixes the two things that make Roman images look wrong: bad pixels
the DQ array misses, and holes in the middle of saturated stars. It works on
each L2 SCA as it is streamed, so the same flag does the same thing in every
image tool.

| Tool | What `--clean` does there |
|---|---|
| `roman-mosaic` | Cleans every input SCA, split runs included |
| `roman-fits --stack` | Same-SCA, reprojected and drizzled stacks |
| `roman-color` | MAST or `--l2-dir` input; also fills what it masked, since one exposure has no dither to do that |
| `roman-zoom`, `roman-hips`, `roman-color --mosaic-dir` | Nothing to set: they show the mosaic they are given |

**Filled pixels are a model, not a measurement.** It is off by default, and
it is for images to look at. Do not run photometry on a cleaned image:
roman-phot has its own treatment of saturated stars.

The method comes from `desaturate.py` and `badpixels.py` in Dario Fadda's
[flo](https://github.com/darioflute/flo). flo is GPL and this repo is MIT, so
`roman_clean.py` is a separate implementation with no flo code or data in it.

## Run it

```bash
# A mosaic
roman-mosaic --program 1084 --filter F158 --clean

# Bad pixels only: no PSF, so nothing to download
roman-mosaic --program 1084 --filter F158 --clean --clean-steps badpix

# Check one SCA first: FITS, before/after stamps, CSVs
roman-clean apply --l2-dir l2/ --program 1055 --scas 9 --out-dir clean_1055

# Defect masks from dithered exposures, then use them
roman-clean badmap --program 1084 --execution-plan 2 --pass 2 --filter F158 \
    --scas 1 --out-dir masks
roman-mosaic --program 1084 --filter F158 --clean --clean-mask masks
```

## Bad pixels (`--clean-steps badpix`)

Each class becomes NaN + DO_NOT_USE, which the stack and mosaic code already
drops, so another exposure fills the pixel.

| Class | Rule |
|---|---|
| Negative | Below zero and also 5 x `err` below the sky |
| Too bright | Above 50000 DN/s |
| Guide window | From `meta.guide_star`, 16 x 16 px; WFI12 also has a ghost of it |
| GW corner blocks | Detector x 4052-4087, y 8-35 and x 8-35, y 4052-4087 on every SCA (`GW_CORNER_BOXES`) |
| Defect circles | Round detector defects DQ does not flag (`DEFECT_CIRCLES`) |
| Mask file | `badpixels_NN.fits[.gz]` from `--clean-mask DIR`, 1 = bad |

Why these rules:

- **Negative pixels need the sigma test.** On a faint sky most negative pixels
  are noise. 1055 F158 (sky 0.37 DN/s, err 0.09) has 0.12 % negative pixels and
  only 21 % of them are below 5 sigma; cutting them all would lift the sky. On
  1084 F158 (sky 0.22, err 0.02) 94 % are.
- **The DQ box is not the guide window.** The L2 box flagged GW + DO_NOT_USE is
  15 x 15 and 1 px off the real block of near-zero pixels. The header's window
  plus a fixed offset finds the block (every third SCA has its own offset). The
  block is 16 px wide whether the header's stop is 15 or 16 past its start.

- **Two more guide-window blocks sit near the SCA corners.** Every L2 SCA has
  16 x 16 boxes flagged GW_AFFECTED_DATA only (no DO_NOT_USE) at detector
  (4060, 12) and (12, 4060). One of them is junk (±300 to 6000 DN/s;
  (12, 4060) on SCAs 3, 6, …, 18), about 4 px off the flagged box, and
  `--edge-trim 7` stops short of it. Before this step each one went into
  mosaics as a bright patch (1084 F129). Both are masked with padding; the
  dithers fill them. `CleanConfig(gw_corners=False)` turns it off. See
  also [lessons-learned.md](../lessons-learned.md) on guide-window pixels.

## Saturated stars (`--clean-steps desaturate`)

A saturated core in L2 is a NaN centre inside a ring of finite, wrong values.
For each group of SATURATED pixels, largest first:

1. Pixels that are also DEAD, HOT or LOW_QE don't count: defects carry SATURATED
   too, and a star must not be painted on one.
2. Flux, position and sky are fitted to the good pixels in a ring just outside
   the core, and a sky ring beyond that.
3. A good fit fills every unusable pixel inside the ring with the PSF, blending
   into the real data over 2 px. Real pixels elsewhere are not touched.
4. Otherwise, if the ring is well above the SCA's sky it is still a star, and
   its core gets a flat fill at the ring's top level (`plateau`). It shows as a
   white core, not a hole. This is also what cores too large for the PSF get.
5. A faint ring means it was not a star: nothing changes (`skip`).

Filled pixels lose their bad bits and become JUMP_DET. In a stack that makes
them tie-breakers, so a real measurement from any other exposure wins.

The star in the guide window is rebuilt the same way, inside the box only, when
the ring around the box is at least 1.5 x the sky. Otherwise the box stays
masked.

### Which PSF (`--clean-psf`)

| Value | PSF | Notes |
|---|---|---|
| `crds` (default) | CRDS EPSF reference, rotated 180°, blurred 0.45 px | ~180 MB per filter and SCA on first use, into `$CRDS_PATH`; the prepared model is kept in `$ROMAN_CLEAN_CACHE` (default `~/.cache/roman-clean`) |
| a folder | A roman-epsf-lib library | Without wings the model stops at 12 px, so most stars get plateau fills |
| a folder | flo `epsf_F*.h5` files | Needs `h5py`. Not recommended, see below |

## How good is it?

Bright unsaturated stars were given a fake saturated core (r = 2.5 px), and the
fill compared with the real pixels. Default PSF:

| SCA, filter | Stars | Core flux, fill / real | Peak, fill / real | Mean pixel error (fraction of core flux) |
|---|---|---|---|---|
| 3, F146 | 146 | 1.03 | 0.95 | 0.49 |
| 5, F146 | 150 | 0.98 | 0.82 | 0.37 |
| 6, F146 | 148 | 1.01 | 0.92 | 0.40 |
| 9, F158 | 20 | 1.00 | 0.96 | 0.33 |
| 9, F087 | 13 | 1.06 | 0.91 | 0.35 |

So a filled core has about the right total flux and height, but its individual
pixels are off by a lot. That is fine for a picture and another reason not to
measure it.

- The bare CRDS model is too sharp (peak 1.35 x real); the 0.45 px blur fixes
  that. The rotation was picked on SCAs 3, 5, 6 and 9 (and agrees with an earlier
  finding on SCA 10); other SCAs were not checked.
- flo's F158 file on SCA 9 predicted 1.36 x the core flux and 3.5 x the peak,
  because its central pixel holds 57 % of the light against 17.5 % in real stars
  there. Our reader matches flo's own block sum to 0.1 %, so that is the file and
  not the conversion. Only that one filter and SCA were compared.

## Are the defects real?

Checked against minimum images of dithered 1084 F158 exposures (12 for SCAs 5
and 8, 4 for SCAs 12, 13, 14 and 18). flo's positions are very good.

| SCA | Result |
|---|---|
| 5 | All three confirmed. The third is r = 66: flo also lists 25, which leaves most of it in |
| 8 | Both confirmed. The second is solid to r ≈ 32 with a sideways tail to ~80 that no circle fits; flo lists 16 and 145. Run `badmap` for the tail |
| 13 | Confirmed: a sparse speckled ring round a solid core |
| 14 | Confirmed: an annulus with a small core |
| 18 | Confirmed |
| 3 | Seen on undithered 1055 only (4 exposures of M13), which is a weaker test: all three stand out from their surroundings, but the third is in a busy region |
| 12 | The guide-window ghost is real: same rows as the window in all 4 exposures, always columns 2646-2667 |

SCA 12 also has two blocks at y = 12-28 (x = 2647-2667, 4060-4075) in all four
exposures. They are not explained. `badmap` masks them; the table does not.

## Defect masks: `roman-clean badmap`

Takes the running minimum of the selected exposures per SCA, after removing row
and column stripes and blanking the guide window. Sources move between dithers
and drop out; what stays is on the detector. Groups of more than 100 px beyond
±0.05 DN/s, or more than 1000 px beyond -0.035/+0.04 DN/s, are masked.

- **Use dithered exposures.** On repeats of one pointing the minimum keeps the
  sky, and stars look like defects.
- The limits never go below 5 x the minimum image's own scatter. Fixed limits
  marked 84 % of an SCA on 4 exposures of 1055 F146.
- It writes no mask for more than `--max-frac` (5 %) of an SCA, and needs
  `--min-files` (3) exposures. `--max-files N` uses N evenly spaced exposures.
- 1084 F158, 12 dithered exposures: 0.11 % of SCA 5 and 0.02 % of SCA 8 masked.

## Options

| Flag | What it means |
|---|---|
| `--clean` | Turn it on |
| `--clean-steps STEPS` | `badpix`, `desaturate` or both (default both) |
| `--clean-psf SOURCE` | See [Which PSF](#which-psf---clean-psf) |
| `--clean-mask DIR` | Also mask `badpixels_NN.fits[.gz]` from this folder |

## Outputs

| File | What it holds |
|---|---|
| `clean_scas.csv` | One row per SCA file: pixels per bad class, stars per method, pixels filled |
| `clean_stars.csv` | One row per star: position, saturated pixels, method, flux, S/N, ring residual |
| `mosaic_inputs.csv` | `clean_bad`, `clean_psf`, `clean_plateau`, `clean_filled` columns |
| Mosaic FITS header | `MOSCLEAN` = what was done, or `off` |

In a split mosaic the star tables stay per part, in `clean_partNNN/`.
`roman-clean apply` also writes `{tag}_clean.fits` and `{tag}_clean.png`.

## Things to know

- GRISM, PRISM and DARK files get bad-pixel masking only: there is no point-source
  PSF to fit.
- `roman-color --clean` needs L2 input. It stops with an error on `--from-cache`,
  stacks and mosaic folders, which are already made: clean those when you make them.
- Defects not in the table or in a mask stay. A speckled patch on SCA 9 of 1055
  does, and a single exposure has nothing to fill it with.
- With `--sky match` the per-SCA sky moves by about 0.01 % once bad pixels are
  gone, so nearly every mosaic pixel differs a little from an uncleaned mosaic.
