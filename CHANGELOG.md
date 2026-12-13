# Changelog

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
