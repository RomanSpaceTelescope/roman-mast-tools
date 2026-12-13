# CrowdPhot.jl for crowded fields (`roman-phot --crowdphot`)

[CrowdPhot.jl](https://github.com/crowdphot/CrowdPhot.jl) is a Julia
package for PSF photometry in crowded fields. It fits every star of an image
at the same time against a PSF model, then looks for new stars in what is
left and fits again, a few times over. roman-phot's own pipeline finds
sources by segmentation and measures them one at a time, which loses stars
in globular-cluster cores and in the galactic plane (Fix H in
[roman-phot.md](roman-phot.md#crowded-fields-fix-h) helps with *finding*
them, not with measuring them).

With `--crowdphot auto`, roman-phot checks each SCA for crowding first.
Crowded SCAs are measured by CrowdPhot **instead of** the roman-phot
pipeline; the others go through the normal pipeline. `--crowdphot on` sends
every SCA to CrowdPhot. The default is `off`: nothing changes and Julia is
not needed.

## Credits

CrowdPhot.jl is written by **Chris Garling** ([github.com/cgarling](https://github.com/cgarling))
and contributors, and released under the MIT license (parts derived from
Bessels.jl, MIT, Michael Helton, Oscar Smith, Chris Geoga and
contributors). roman-mast-tools does not include or redistribute it: it
only runs it. If CrowdPhot photometry goes into a paper, credit CrowdPhot.jl
and its developers; questions and bug reports about CrowdPhot itself go to
its [issues](https://github.com/crowdphot/CrowdPhot.jl/issues).

## Installing CrowdPhot (optional)

CrowdPhot is an **optional dependency**. Without it every tool works,
including `roman-phot` with the default `--crowdphot off`, `roman-crowd-check`
on finished outputs and `roman-crowdphot-flag`; only `--crowdphot auto|on`
needs it. It is installed outside this repository, into your Python
environment's own Julia project, by [juliapkg](https://github.com/JuliaPy/pyjuliapkg):

```bash
pip install "roman-mast-tools[crowd]"    # or, from a clone: pip install -e ".[crowd]"
roman-crowdphot-install                  # Julia (only if none is found) + CrowdPhot
# [crowdphot] .../julia, CrowdPhot 0.1.0 (.../venv/julia_env)
```

`roman-crowdphot-install` reads the pinned CrowdPhot commit from
`src/roman_crowdphot_jl/juliapkg.json` (CrowdPhot is not yet in Julia's
package registry, so it comes from GitHub). It uses a Julia 1.11 or newer
that it finds on your `PATH`, or downloads one into the environment (about
200 MB). Then it downloads and compiles CrowdPhot and its dependencies:
2–4 minutes and about 1.1 GB (measured 2026-12-13 on an Apple M-series Mac:
2 min 14 s, 355 MB in the Julia depot + 784 MB of Julia and packages in
`<venv>/julia_env`). `roman-crowdphot-install --check` only says which
Julia and project roman-phot would use.

The Julia scripts that drive CrowdPhot (`run_crowdphot.jl`,
`epsf_seed.jl`, `build_epsf.jl`) are roman-mast-tools' own and ship with the
Python package (`src/roman_crowdphot_jl/`).

**Your own Julia project instead.** If you manage Julia yourself (juliaup, a
cluster module), install CrowdPhot in any Julia project and point
roman-phot at it:

```bash
julia --project=~/crowdphot-env -e 'using Pkg; Pkg.add(url="https://github.com/crowdphot/CrowdPhot.jl", rev="8aabb6af1e000b98c63d4da9c058b2364c51a86c")'
export ROMAN_CROWDPHOT_PROJECT=~/crowdphot-env
export ROMAN_JULIA=~/.juliaup/bin/julia    # optional; else juliaup's, then julia on PATH
roman-crowdphot-install --check
```

roman-phot takes the first launcher that answers `julia --version`:
`$ROMAN_JULIA`, then juliapkg's (after `roman-crowdphot-install`), then
`~/.juliaup/bin/julia`, then `julia` on `PATH`. A leftover juliaup backup
(`~/.juliaup/.juliaup-backup-*/old/julia`) can sit first on `PATH` and fail
with "failed to load a configuration file"; it is skipped.

**What happens without it.** `roman-phot --crowdphot auto|on` stops before
streaming anything, with the two install commands above in the message.
`import roman_crowdphot` never needs Julia: the crowding check, the quality
flags and `roman-crowdphot-flag` are plain Python.

**Reference files** (ePSF and pixel area map) come from CRDS. roman-phot
asks the CRDS server directly, so the `crds` Python package is not needed.
They are cached in `$CRDS_PATH` (default `~/crds_cache`). One ePSF is about
180 MB and there is one per detector and filter, so point `CRDS_PATH`
somewhere with room on a cluster.

| Environment variable | What it means |
| --- | --- |
| `ROMAN_CROWDPHOT_PROJECT` | Use this Julia project (one with CrowdPhot) instead of juliapkg's |
| `ROMAN_JULIA` | Path to the `julia` launcher, tried first |
| `JULIA_DEPOT_PATH` | Where Julia keeps packages and compiled code (default `~/.julia`); set it the same way for the install and the runs |
| `CRDS_PATH` | Reference-file cache (default `~/crds_cache`) |
| `CRDS_SERVER_URL` | CRDS server (default `https://roman-crds.stsci.edu`) |
| `CRDS_CONTEXT` | Pin a CRDS context (default: the server's operational one) |

**Updating CrowdPhot:** change `rev` in
`src/roman_crowdphot_jl/juliapkg.json` to the new commit (or remove it to
follow `main`), then run `roman-crowdphot-install` again.

## Using it

```bash
# check every SCA, CrowdPhot on the crowded ones (M13 core: WFI02)
roman-phot --visit-id 0105501001001004005 --exposures 5 --crowdphot auto
# every SCA through CrowdPhot
roman-phot --l2-dir l2/ --crowdphot on
```

### Example: the core of M13

Run on 2026-12-13 on an Apple M-series Mac (32 GB), no MAST token, CrowdPhot
installed with `roman-crowdphot-install` as above:

```bash
roman-phot --visit-id 0105501001001004005 --exposures 5 --scas 2 --crowdphot on --workers 1
```

3 min 9 s in all: 25 s to stream the SCA, 1 s for the crowding check
(88 % of the 256 px boxes at ≥ 1500 peaks per arcmin², median 2660,
max 5540), 83 s for CrowdPhot (fit 47 s; the Julia process peaked at
4.7 GB), then the SCA's own ePSF, the overlays and the MAST L4 comparison.

| Result (`*_summary.csv`, `*_point_sources.csv`) | Value |
| --- | --- |
| `phot_method` | `crowdphot` |
| CrowdPhot rows | 358 887 |
| `cp_flag` empty (good) | 215 557 (60 %), median F146 mag 22.0 |
| `bad_fit` / `low_snr` / `near_bright` / `too_sharp` | 73 377 / 38 400 / 26 988 / 4 565 |
| ePSF from the SCA's own stars (`epsf_source` crowdphot) | FWHM 1.62 px, EE50 1.14 px, EE80 2.23 px, 300 stars |
| MAST L4 sources matched | 107 407 of 116 246; L4 − CrowdPhot (SNR > 50) −0.015 mag |

<p align="center"><img src="../img/crowdphot_m13_wfi02.jpg" width="640" alt="CrowdPhot sources on the M13 core, SCA WFI02, F146: one dot per source without a quality flag"><br>
<em>The overlay PNG: WFI02 of 1055 visit 0105501001001004005, exposure 5 (F146), one dot per source with an empty <code>cp_flag</code>.</em></p>

### The crowding check

Takes about 2 s per SCA. It removes a 64 px background, smooths with a
1 px Gaussian and counts local peaks above 5 sigma in 256 px boxes
(DO_NOT_USE, NO_LIN_CORR, DEAD, HOT and WARM pixels left out). An SCA is
crowded when at least `--crowd-min-frac` of the boxes have
`--crowd-density` peaks per arcmin² or more.

Peak densities measured (2026-10-10; share of boxes at ≥ 1500 per arcmin²):

| Field | Median per arcmin² | Boxes ≥ 1500 |
| --- | --- | --- |
| M13 core (1055, WFI02, F146) | 2630 | 88 % |
| M13 outskirts (1055, WFI01/03/05/06) | 240–460 | 0–7 % |
| 1043 ice monitor (WFI10, \|b\| = 12°) | 290 | 0–1 % |
| 1062 (WFI01/07/11/14, \|b\| = 49°) | 190–290 | 0–2 % |
| 1084 (WFI01/02) | 250–310 | 0–2 % |

High-latitude fields still have ~200 peaks per arcmin²: at Roman's depth
most of them are galaxies. Single dense boxes (a bright star's halo, a big
galaxy) are why the check uses a share of boxes, not the maximum.

### Options

| Option | Default | What it means |
| --- | --- | --- |
| `--crowdphot off\|auto\|on` | off | auto: crowded SCAs only; on: every SCA |
| `--crowd-density N` | 1500 | A 256 px box is crowded at N peaks per arcmin² or more |
| `--crowd-min-frac F` | 0.2 | The SCA is crowded when crowded boxes cover this share of it |
| `--crowd-max-glat DEG` | 0 (off) | Also crowded when the SCA centre is within DEG of the galactic plane |
| `--crowdphot-fit` | simultaneous | CrowdPhot fitter: `simultaneous` (all stars in one step) or `sequential` (one star at a time against its neighbours' model) |
| `--crowdphot-fit-rad PX` | 5 | Fitting box half-width |
| `--crowdphot-sigma N` | 5 | Detection threshold |
| `--crowdphot-max-iter N` | 3 | Detect + fit passes at most |
| `--crowdphot-image data\|dumo` | data | Image CrowdPhot fits: the L2 data (optimal ramp fit) or data + dumo (uniform-weight fit, JUMP_DET pixels as `--dumo-jumps`). The crowding check always uses data; summary `phot_method` says `crowdphot (data+dumo)`. Catalog columns are the same either way (no `*_dumo` columns from CrowdPhot) |
| `--no-crowdphot-epsf` | (on) | Skip the SCA's own ePSF estimate ([below](#the-epsf-of-a-crowdphot-sca)) |
| `--crowdphot-epsf-cycles N` | 2 | Neighbour-subtracted rebuild cycles of that ePSF |
| `--crowdphot-epsf-stars N` | 300 | Stars per rebuild cycle |
| `--crowdphot-mem GB` | 16 | Memory of one crowded SCA (Julia fit 4–5 GB + worker up to 13 GB, measured on 1008 F062). Under SLURM, at most (allocated − workers × `--mem-per-worker`) / (this − `--mem-per-worker`) crowded SCAs run at once on the node (4 on 18 CPUs / 120 GB); the other workers keep going on ordinary SCAs. Peaks per SCA: summary `crowdphot_julia_rss_mb`, `crowdphot_slot_wait_s` |
| `--crowdphot-slots N` | from `--crowdphot-mem` | Crowded SCAs at once, explicit (0 = no limit) |
| `--crowdphot-keep DIR` | | Keep each SCA's job folder (inputs, `catalog.csv`, `run.toml`, `residual.f32`) for debugging |
| `--crowdphot-min-snr N` | 10 | Quality flags: `low_snr` below this PSF SNR (see [Quality flags](#quality-flags-cp_flag)) |
| `--crowdphot-max-chisq-rel R` | 3 | Quality flags: `bad_fit` when `cp_chisq` is more than R times the SCA's typical `cp_chisq` at that magnitude |
| `--crowdphot-max-bright-q Q` | 1 | Quality flags: `near_bright` when a brighter neighbour's wing outshines the source (`cp_bright_q` > Q) |
| `--crowdphot-min-spread S` | −0.005 | Quality flags: `too_sharp` when `cp_spread_model` < S |
| `--crowdphot-overlay good\|all` | good | Overlay PNGs of CrowdPhot SCAs: one small dot per source without a `cp_flag` (good), or flagged ones too, in grey (all) |

### What comes out

On a CrowdPhot SCA, `{exp}_point_sources.csv` holds every fitted source;
there are no extended, bright-star or artifact rows for it. Columns:

| Column | What it means |
| --- | --- |
| `x`, `y`, `ra`, `dec` | Fitted position (0-based pixels, like the rest of roman-phot) |
| `flux_psf`, `flux_psf_err` | PSF flux in MJy/sr × pixel (same units as roman-phot's fluxes); also in `flux_corrected` |
| `mag_ab`, `mag_err` | AB magnitude from the L2 file's own calibration (`photmjsr` × pixel area), not CRDS photom |
| `flux_method` | `crowdphot` |
| `cp_x_err`, `cp_y_err` | Position errors (px) |
| `cp_crowding` | Neighbour light in the aperture, mag (0 = isolated) |
| `cp_spread_model` | Star/galaxy measure: ~0 point source, > 0 extended, < 0 sharper than the PSF (cosmic ray) |
| `cp_qfit_z`, `cp_chisq` | Fit quality (`qfit_z` ~ N(0, 1) for a good fit) |
| `cp_sharpness`, `cp_compactness_*`, `cp_ellipticity*` | Shape relative to the PSF (1 or 0 = like the PSF) |
| `cp_pass_number` | Which detection pass found it |
| `cp_chisq_rel` | `cp_chisq` ÷ the SCA's typical `cp_chisq` at the source's magnitude |
| `cp_bright_q` | Brightest neighbour's wing at the source ÷ the source: max of (F_neighbour / F) × r⁻³, r in px |
| `cp_flag` | Quality flag: empty = passes all tests, else the first one it fails (next section) |

### Quality flags (`cp_flag`)

CrowdPhot fits every peak it finds, so many rows are not stars worth
using: peaks on a bright star's spikes and halo, blends, noise and poor
fits. Every CrowdPhot row gets a `cp_flag`. It is **empty for rows that pass
all tests**; otherwise it names the first test the row fails, in this
order. Rows are flagged, never removed: `cp_flag == ''` is the selection to
use.

| `cp_flag` | Test (default) | What it catches |
| --- | --- | --- |
| `no_flux` | flux ≤ 0, or no finite error | No magnitude |
| `low_snr` | PSF SNR < 10 (`--crowdphot-min-snr`) | Noise peaks: on 1055, 37 % of them are found in only one of four back-to-back exposures (2.4 % of good rows) |
| `bad_fit` | `cp_chisq_rel` > 3 (`--crowdphot-max-chisq-rel`) | Blends and poor fits; the bright end is bimodal (below) |
| `near_bright` | `cp_bright_q` > 1 (`--crowdphot-max-bright-q`) | Fainter than a brighter neighbour's PSF wing at its position: spike and halo peaks, close blends |
| `too_sharp` | `cp_spread_model` < −0.005 (`--crowdphot-min-spread`) | Sharper than the PSF: cosmic rays, hot pixels |

Why relative chi² and not `cp_chisq` itself: CrowdPhot's chi² grows with
flux, because the CRDS ePSF does not match the in-flight PSF (1055 F213:
median `cp_chisq` 3.8 at mag 22, 29 at 18, 880 at 14). A fixed cut is a
magnitude cut: `cp_chisq < 5` keeps none of the F213 stars brighter than
~19. `cp_chisq_rel` divides by the SCA's own median at the same magnitude
(equal-count magnitude bins, so the sparse bright end still has a trend).

Tested on 8 F213 exposures of a 1024 px box of 1055 WFI02, ~900 px from
the M13 centre (two pointings × 4 back-to-back exposures, ~26 000 rows
each), matched on the sky. Spread of each detection around the star's
median (Δmag), 18-23 mag:

| Rows | Share | \|Δmag\| > 0.1 | Only in 1 of 4 back-to-back exposures |
| --- | --- | --- | --- |
| `cp_flag` empty | 74 % | 12 % | 2.4 % |
| `low_snr` | 8 % | 51 % | 37 % |
| `bad_fit` | 12 % | 28 % | 14 % |
| `near_bright` | 5 % | 39 % | 18 % |
| `too_sharp` | 1 % | 26 % | 4 % |

At 15-18 mag about a third of the detections have `cp_chisq_rel` > 3, and
they repeat 3-6x worse (90-240 mmag) than the rest (32-39 mmag), so the
flag is right to take them out there too. Columns that helped less in this
test: `cp_qfit_z` (as good as `cp_chisq` per row, but it grows with flux in
the same way and adds nothing to it), `cp_crowding`, `cp_sharpness`,
`cp_pass_number`. A JUMP_DET flag would be wrong: 65-70 % of the 15-17 mag
stars have JUMP_DET on their core pixel.

Sparse field (1043 WFI01 F062, 3 back-to-back exposures, `--crowdphot on`):
63 % of the CrowdPhot rows have SNR < 10 (CrowdPhot keeps peaks of
significance ≥ 5, which is not the fit SNR), so 24 % are good: ~5 100 per
exposure (roman-phot's own pipeline has ~1 700 point sources there). The
`too_sharp` rows are detector features: 88 % have no match on the sky in
another exposure and 61 % sit on the same detector pixel in another one.
Good rows brighter than 22 mag are found in every exposure (1-5 % in only
one); at 22-25 mag 29-47 % are still in only one.

A stricter selection, `--crowdphot-max-chisq-rel 1.5 --crowdphot-max-bright-q 0.1`
(or the same on `roman-crowdphot-flag`), takes the 1043 good rows from
15 500 to 10 000 and the single-exposure share from 34 % to 20 %. On 1055 it
keeps 47 % instead of 74 % of the rows, with |Δmag| > 0.1 in 8 % instead of
12 %. Not the default because it costs too many real stars.

What the flags can't do: in a crowded field no single-exposure flag
separates good from bad detections well (good rows still have 12 %
of detections off by more than 0.1 mag). For a clean CMD, select on the
repeatability across exposures in roman-catalog's catalog (`{f}_nobs`,
`{f}_chi2nu` relative to the median at the magnitude).

**Older outputs:** `roman-crowdphot-flag PATH ...` adds (or recomputes)
`cp_chisq_rel`, `cp_bright_q` and `cp_flag` in `*_point_sources.csv` files
made with `--crowdphot` (files, exposure folders or a whole program
folder). Only CrowdPhot rows get values. Every other cell is copied as
text, unchanged, and files without CrowdPhot rows are left alone. Same
threshold options as above (`--min-snr`, `--max-chisq-rel`,
`--max-bright-q`, `--min-spread`); `--dry-run` prints the counts. The
summary's `crowdphot_n_*` columns are not rewritten.

### Overlay PNGs

On a CrowdPhot SCA, `overlays/{exp}_sca{NN}_overlay.png` shows one small
filled dot (2.5 output pixels across) per source instead of a circle; an
M13 SCA has ~400 000 sources and circles cover the image. By default only
rows without a `cp_flag` are drawn; `--crowdphot-overlay all` adds the
flagged ones in grey. Then the spurious peaks along bright stars' spikes
and halos stand out. Other SCAs keep their circles.

In `{exp}_summary.csv` (only when `--crowdphot` is on): `phot_method`
(`crowdphot`, `roman-phot`, or `roman-phot (crowdphot failed)`),
`crowd_density_median/p90/max`, `crowd_box_frac`, `glat`,
`crowdphot_t_fit` (s), and rows per quality flag `crowdphot_n_good`,
`crowdphot_n_no_flux/low_snr/bad_fit/near_bright/too_sharp` (NaN on SCAs
that went through the roman-phot pipeline). If CrowdPhot fails on an SCA, the normal pipeline
runs instead and the error is in `errors.json`.

### The ePSF of a CrowdPhot SCA

roman-phot's standard ePSF needs isolated stars and is contaminated by
neighbours on the SCAs that go to CrowdPhot. So these SCAs get an ePSF
estimated from their own stars instead (`roman_crowd_epsf.py`), reported
where the standard one would be: `{exp}_sca{NN}_epsf.fits`, the ePSF mosaic
PNG and the `epsf_*` summary columns, with `epsf_source = crowdphot`
(`crowdphot-seed` if only the first step worked; `epsf_reason` or
`errors.json` say why). It does **not** feed the CrowdPhot fit, which still
uses the CRDS ePSF.

1. **Seed**, in the same Julia run: CrowdPhot's own builder
   (`CrowdPhot.PSF.fit_psf`, Anderson & King residual stacking) on the bright
   stars that dominate their cutout (every catalogued neighbour within 9.5 px
   at least 30× fainter), found with CrowdPhot's matched filter. No starting
   PSF. It has no neighbour subtraction, so its wings carry neighbour light.
2. **Rebuild**, in Python, [roman-crowd-check](crowded-photometry.md)'s
   method made local: the seed models every CrowdPhot source, the sky under
   the crowd is re-estimated on the star-subtracted image, and around the
   `--crowdphot-epsf-stars` brightest clean stars (≥ 13 px apart) the
   neighbours within 26 px are refitted and subtracted. The ePSF is rebuilt
   from those stamps (photutils EPSFBuilder), `--crowdphot-epsf-cycles` times.

Cost: about 2 min extra per crowded SCA. 1008 F062 SCA 18 (384k sources):
seed EE80 2.25 px / EE90 4.5 px, rebuilt EE80 2.0 px / EE90 3.9 px, FWHM
1.3 px.

## How it works

Python writes the SCA's data (DN/s), error and bad-pixel mask as raw
arrays plus a `job.toml` into a temporary folder and runs
`src/roman_crowdphot_jl/run_crowdphot.jl` on it (in the Julia project of [Installing](#installing-crowdphot-optional)). The Julia script loads the CRDS
ePSF (`psf` = with inter-pixel capacitance, G2V, in focus), multiplies the
pixel area map into the image and the errors, uses 1/err² as weights (0 on
DO_NOT_USE, NO_LIN_CORR, DEAD, HOT and WARM pixels; CrowdPhot's own Roman
default masks only the first two, which left 38 % of the sources on 1043
WFI01 F062 sitting on HOT pixels) and runs CrowdPhot's multipass fitter with the settings of
CrowdPhot's Roman example. It writes `catalog.csv` (CrowdPhot's `to_table`)
and `run.toml`. One Julia process per SCA; loading the precompiled package
takes a few seconds.

## Things to know

- **Time and memory** (M13 core, WFI02, 358 000 sources, 2026-10-10): 50 s
  for the fit, 58 s for the Julia process, peak 3.8 GB in Julia on top of
  the roman-phot worker. The first SCA of a detector + filter also
  downloads the 180 MB ePSF (~20 s).
- **Fluxes vs. roman-phot** (stars with SNR > 50 found by both, CrowdPhot
  PSF flux / roman-phot aperture-corrected `flux_aper`): 1043 WFI01 F062
  1.012 (robust sd 0.08); M13 WFI02 F146 0.96 beyond 1500 px from the
  centre, 0.89 at 700–1500 px, 0.80 inside 700 px (there the aperture also
  holds neighbours' light).
- **The CRDS ePSF does not match the in-flight F146 core.** On isolated
  M13 stars the model puts 5–8 % of the flux too much in the central pixel
  and 12–13 % too little in the ring around it, for faint and bright stars
  alike (the `psf_noipc` variant is the same; the defocus-1 slice is far
  too broad). The ePSF files are pre-flight (useafter 2020). A PSF model
  from the data would fix it (see the PR's follow-ups).
- **Many more sources than roman-phot**, also on sparse SCAs: 22 700 on 1043
  WFI01 F062 vs. 1 680 roman-phot point sources (98 % of those found again
  within 1 px); 8 200 of them have SNR > 10, 23 % are sharper than the PSF
  (`cp_spread_model` < −0.005) and 19 % sit on JUMP_DET pixels. Use the
  rows with an empty `cp_flag` ([Quality flags](#quality-flags-cp_flag)).
- **Magnitudes vs. the rest of roman-phot.** CrowdPhot SCAs use the L2
  file's own zeropoint (25.28 on 1043 WFI01 F062); roman-phot falls back to
  27.5 without `crds` installed (see
  [roman-phot.md](roman-phot.md#things-to-know)), so the same star comes
  out 2.24 mag brighter in a CrowdPhot row there.
- **`bkg_level_mjysr`** for CrowdPhot SCAs is the background-map median
  (with `--bkg-mosaic`, the default), else NaN: CrowdPhot subtracts its own
  background map and fits each star with zero background.
- **Point sources only.** Galaxies in a crowded SCA are fitted as stars;
  `cp_spread_model` is the hint.
- **Not with** `--legacy-phot`, `--bkg-only` or grism/prism exposures (the
  normal path runs).
