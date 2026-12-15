# Changelog

## Unreleased (issue #250: renamed to roman-wfi-tools)

- **The project is now roman-wfi-tools** (was roman-mast-tools): package and
  conda environment name, clone URL, docs, notebooks, FITS `ORIGIN` of
  roman-color mosaics, HiPS `creator_did` / `hips_builder`. Commands and
  Python modules keep their names. How to switch an existing install:
  [INSTALL.md](INSTALL.md#if-you-installed-it-as-roman-mast-tools).
- **Your own files are still found.** The default folders are now
  `~/.roman-wfi-tools` and `~/.cache/roman-wfi-tools`; if only the old
  `~/.roman-mast-tools` or `~/.cache/roman-mast-tools` exists, it stays in use.

## Unreleased (issue #247: audit of the public branch)

- **CrowdPhot.jl is an optional dependency, installed outside the
  repository.** `pip install "roman-wfi-tools[crowd]"`, then
  `roman-crowdphot-install` (Julia too, if needed; ~2 min, ~1.1 GB). The
  Julia driver scripts ship as package data (`src/roman_crowdphot_jl/`), so
  non-editable installs work. Without it, `roman-phot --crowdphot auto|on`
  stops at start with the install command; nothing else needs Julia.
  `ROMAN_CROWDPHOT_PROJECT` / `ROMAN_JULIA` still select a Julia project of
  your own. The `julia/` folder is gone.
- **Credits** for CrowdPhot.jl (Chris Garling and contributors, MIT) in the
  README, NOTICE.md and crowdphot.md.
- **`calib/` removed.** No tool reads a data file from the repository by
  default any more:
  - the WFI zp-correction table is off unless `--zp-correction ECSV` is
    given (MAST's reprocessed L2s, romancal 1.2.0 + CRDS roman_0102 or
    later, never need it, so results on public data do not change);
  - roman-mosaic has no default L-flat (`--flat-correction PATH`);
  - roman-zoo-trainer's labels and model live in `~/.roman-wfi-tools/zoo`
    (`$ROMAN_ZOO_STORE`), roman-phot's default class model is read there;
  - roman-rbt's optional effective-area table is
    `~/.roman-wfi-tools/wfi_effective_area_0090.npz` (`$ROMAN_RBT_EFFAREA`).
- **Examples on real public data only.** The simulated tutorial examples
  and synthetic figures are gone from the README and docs; new figures from
  real runs: roman-view-sca on 1084, the 18-SCA ePSF mosaic, a CrowdPhot run
  on the M13 core, five roman-telem plots (RCS LED sequence, FPS
  temperatures, ice monitor, FAC guiding, MPA temperature).
- **Broken image links fixed** (`*.png` was git-ignored, so two README
  figures were never committed); one dead external link replaced.
- Peak memory (`peak_rss_mb`, CrowdPhot's Julia RSS) is now in MB on macOS
  too (it was bytes / 1024).
- INSTALL.md: the astroquery pin matches `pyproject.toml`, optional extras
  listed, output-folder wording corrected.

## 1.0.0 (2026-12-13): first public release

The first release meant for anyone with public Roman data: no MAST token,
no site setup, examples on real public programs.

### Works for anyone
- **No MAST token needed** for public data: MAST searches, streaming and
  Engineering DB telemetry work anonymously. One token lookup for every
  tool when you do have one (`--api-token`, `MAST_API_TOKEN`,
  `~/.mast_token`).
- **No setup script needed.** Every tool sets `CRDS_SERVER_URL` and
  `CRDS_PATH` to the Roman CRDS server and `~/crds_cache` when unset
  (before, the `crds` package asked the HST server and zeropoints fell
  back to 27.5 without a clear message).
- **roman-phot needs STPSF.** `stpsf` is now a dependency; its data
  files are downloaded by hand (INSTALL.md). roman-phot checks them at
  start and stops with how to fix it, instead of failing every SCA and
  still exiting 0. `--no-stpsf` runs without it on purpose.
- The code is in `src/`; DS9, the test server, site paths, notes and
  one-off scripts are gone. Pitch/roll/yaw come from the built-in
  `roman_attitude` (no `roman-opup-tools`).

### Photometry
- **Point sources on the pixel-area map, by default** (issue #243). Every
  point-source and bright-star flux is multiplied by the local pixel area
  over the nominal one (`pam` column, 0.977–1.019), as MAST's L4 catalogs
  do. Against L4 on 1043, the spread between parts of one SCA went from
  5–11 to 1–3 mmag. `--no-pam` turns it off; before, `--no-pam` did
  nothing because the map was never applied. **Point-source magnitudes
  change by up to ±0.025 mag across an SCA compared with 0.9.x**; don't
  mix catalogs made before and after.
- **`roman-l4 stats`** (issue #243): MAST L4 vs roman-phot per filter
  (completeness, offsets vs magnitude, colour and position, repeatability,
  flags, depth).
- **L4 catalogs go to `<exposure>/l4/`**, not `l2/` (issue #242). Older
  folders are still read.
- **Guiding NEA never fails an exposure.** No guiding telemetry, or an
  Engineering DB outage, leaves the NEA columns empty with a warning that
  says which it was. Before, an empty answer failed the whole exposure
  after every SCA was measured.

### Tests
- `tests/test_real_phot.py`: roman-phot on one real full-size SCA (1084),
  checked for the pixel-area map, the CRDS zeropoint, agreement with MAST
  L4 and the guiding NEA (`network`; ~3 min). `tests/test_clean_env.py`:
  the tools in an empty environment.

### Docs
- Walk-throughs on public data: Carina (1059) for looking at an exposure,
  telemetry and a five-filter colour mosaic; the 1084 deep field for
  photometry, the program catalog and the zoo pages.
- Developer guide and file map in DEVELOPMENT.md.

## 0.9.x

Internal commissioning versions.
