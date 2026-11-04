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

## Installing Julia and CrowdPhot

You need Julia 1.11 or newer (tested with 1.13.1) and about 1.5 GB of disk
for Julia plus the packages. These steps follow the CrowdPhot README.

1. **Install Julia with juliaup**, Julia's version manager (like `uv` for
   Python versions):

   ```bash
   # Linux / macOS
   curl -fsSL https://install.julialang.org | sh
   # Windows (PowerShell)
   winget install --name Julia --id 9NJNWW8PVKMN -e -s msstore
   ```

   Open a new shell, then check: `julia --version`. juliaup installs the
   latest stable release; `juliaup add 1.12` adds another one and
   `juliaup default 1.12` makes it the default. To leave your shell
   profile alone, install with
   `curl -fsSL https://install.julialang.org | sh -s -- --yes --add-to-path no`
   and roman-phot finds `~/.juliaup/bin/julia` by itself. roman-phot takes
   the first candidate that answers `julia --version`: `$ROMAN_JULIA`, then
   `~/.juliaup/bin/julia`, then `julia` on `PATH`. A leftover juliaup backup
   (`~/.juliaup/.juliaup-backup-*/old/julia`) can sit first on `PATH` and
   fail with "failed to load a configuration file"; it is skipped.

2. **Install CrowdPhot into this repo's Julia project.** `julia/crowdphot/`
   is a Julia "project" (Julia's version of a virtual environment). Its
   `Project.toml` names CrowdPhot (not yet in Julia's package registry, so
   it comes from GitHub, pinned to the tested commit). From the repo root:

   ```bash
   julia --project=julia/crowdphot -e 'using Pkg; Pkg.instantiate()'
   ```

   This downloads CrowdPhot and its dependencies and compiles them (about
   2 minutes the first time). It writes `julia/crowdphot/Manifest.toml`
   with the exact versions installed (not committed).

   The same thing interactively: start `julia --project=julia/crowdphot`,
   press `]` to get the `pkg>` prompt, type `instantiate`, then backspace and
   `using CrowdPhot` to check it loads.

3. **Check it from roman-phot's side:**

   ```bash
   python -c "import roman_crowdphot as r; r.check_install()"
   # [crowdphot] /home/you/.juliaup/bin/julia, CrowdPhot 0.1.0
   ```

4. **Reference files** (ePSF and pixel area map) come from CRDS. roman-phot
   asks the CRDS server directly, so the `crds` Python package is not
   needed. They are cached in `$CRDS_PATH` (default `~/crds_cache`). One
   ePSF is about 180 MB and there is one per detector and filter, so point
   `CRDS_PATH` somewhere with room on a cluster.

| Environment variable | What it means |
| --- | --- |
| `ROMAN_JULIA` | Path to the `julia` launcher, tried first (set in `~/env.sh` to `~/.juliaup/bin/julia`); else `~/.juliaup/bin/julia`, then `PATH` |
| `ROMAN_CROWDPHOT_PROJECT` | Use another Julia project than `julia/crowdphot` (e.g. one with a newer CrowdPhot) |
| `JULIA_DEPOT_PATH` | Where Julia keeps packages and compiled code (default `~/.julia`); set it the same way for the install and the runs |
| `CRDS_PATH` | Reference-file cache (default `~/crds_cache`) |
| `CRDS_SERVER_URL` | CRDS server (default `https://roman-crds.stsci.edu`) |
| `CRDS_CONTEXT` | Pin a CRDS context (default: the server's operational one) |

**Updating CrowdPhot:** change `rev` in `julia/crowdphot/Project.toml` to
the new commit (or remove `rev` to follow `main`), then run
`julia --project=julia/crowdphot -e 'using Pkg; Pkg.update()'`.

## Using it

```bash
# check every SCA, CrowdPhot on the crowded ones (M13 core: WFI02)
roman-phot --visit-id 0105501001001004005 --exposures 5 --crowdphot auto
# every SCA through CrowdPhot
roman-phot --l2-dir l2/ --crowdphot on
```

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
| `--crowdphot-keep DIR` | | Keep each SCA's job folder (inputs, `catalog.csv`, `run.toml`, `residual.f32`) for debugging |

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

In `{exp}_summary.csv` (only when `--crowdphot` is on): `phot_method`
(`crowdphot`, `roman-phot`, or `roman-phot (crowdphot failed)`),
`crowd_density_median/p90/max`, `crowd_box_frac`, `glat`,
`crowdphot_t_fit` (s). If CrowdPhot fails on an SCA, the normal pipeline
runs instead and the error is in `errors.json`.

## How it works

Python writes the SCA's data (DN/s), error and bad-pixel mask as raw
arrays plus a `job.toml` into a temporary folder and runs
`julia/crowdphot/run_crowdphot.jl` on it. The Julia script loads the CRDS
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
  (`cp_spread_model` < −0.005) and 19 % sit on JUMP_DET pixels. Cut on SNR
  and `cp_spread_model` before using them.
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
