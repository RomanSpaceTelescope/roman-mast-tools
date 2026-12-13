# Program-level tools: `roman-catalog`, `roman-l4`, `roman-catalog-force`, `roman-catalog-plots`, `roman-trend`, `roman-sky`, `roman-background`, `roman-stars`, `roman-ext-vet`, `roman-zoo-force`, `roman-zoo-align`, `roman-zoo-label`, `roman-zoo-trainer`, `roman-phot-batch`

`roman-phot` works one exposure at a time. These tools run it over many
exposures, or read what it wrote for many exposures and combine them:

| Tool | What it does |
| --- | --- |
| [`roman-catalog`](#roman-catalog-one-catalog-per-program) | One source catalog per program: cross-matched on the sky, Roman source IDs, Gaia DR3 names, fluxes per exposure and per filter |
| [`roman-l4`](#roman-l4-masts-own-source-catalogs-instead-of-roman-phots) | MAST's own per-SCA (L4) source catalogs, downloaded and laid out like roman-phot outputs, so `roman-catalog` / `roman-trend` run on them; and a MAST vs roman-phot comparison |
| [`roman-catalog-force`](#roman-catalog-force-fill-the-catalogs-gaps-with-forced-photometry) | After `roman-catalog`: re-streams each covering SCA once and measures every catalog source (aperture + ePSF) in every exposure that covers it, detected there or not |
| [`roman-catalog-plots`](#roman-catalog-plots-diagnostic-plots-for-a-program-catalog) | Standard plots and a per-filter summary of that catalog: Hess and color-color diagrams, counts, depth, repeatability, a Gaia zeropoint check |
| [`roman-seds`](#roman-seds-measured-star-seds) | Measured SEDs of a catalog's stars (Gaia XP, 2MASS, PS1, AllWISE through the Gaia match) for the ice model's band averages, and an independent zeropoint check |
| [`roman-trend`](#roman-trend-photometry-trends-over-epochs) | For fields that are revisited (the 1043 ice monitor): how well back-to-back exposures repeat, and how each filter's flux changes from epoch to epoch; `--ice` (or `roman-ice`) fits an ice-growth model to it |
| [`roman-sky`](#roman-sky-where-every-program-points-on-the-sky) | All programs in an output folder on one all-sky map |
| [`roman-background`](#roman-background-wfi-sky-background-vs-pitch-and-roll) | Measured sky background of every exposure vs pitch and roll, with measured / zodipy and measured / rbt; re-runs read only the new exposures |
| [`roman-stars`](#roman-stars-every-good-star-in-the-whole-output-tree) | Every good star in all programs of an output root: one cross-matched star catalog, Gaia / 2MASS / PS1 / AllWISE matches, CMDs, colour terms, per-program and per-SCA zeropoint checks, variable candidates |
| [`roman-ext-vet`](#roman-ext-vet-flag-extended-source-artifacts-across-exposures) | Flags extended sources that are detector features, persistence, transients or deblending artifacts, using the other exposures |
| [`roman-zoo-force`](#roman-zoo-force-forced-cutouts-wherever-a-source-is-covered) | Cutouts and forced fluxes at chosen positions in every exposure that covers them |
| [`roman-zoo-align`](#roman-zoo-align-the-same-objects-in-the-same-tiles-every-exposure) | The same objects in the same grid slot in every exposure, plus difference zoos |
| [`roman-zoo-label`](#roman-zoo-label-mark-galaxies-in-the-zoo-and-feed-it-back) | Mark zoo stamps as galaxy / star / artifact in a web page, and feed the marks back to `roman-phot` |
| [`roman-zoo-trainer`](#roman-zoo-trainer-one-labelling-app-for-every-program) | One labelling app over every program's zoo pages; one repo-wide label file; refits the artifact model as you label; roman-phot's default `--class-model` |
| [`roman-phot-batch`](#roman-phot-batch-many-exposures-on-slurm) | `roman-phot` over many exposures as a SLURM job array |

Most of them take the **program folder** that `roman-phot` wrote,
`<output_root>/<PPPPP>` (e.g. `/data/phot/01062`); `roman-sky`,
`roman-background` and `roman-stars` take the output root itself. Only `roman-zoo-force`, `roman-catalog-force` and
`roman-phot-batch` (MAST) and the Gaia step of `roman-catalog` need the
network.

Walk-throughs on real data:
[workflows/program-catalog.md](../workflows/program-catalog.md) and
[workflows/zoo-artifacts.md](../workflows/zoo-artifacts.md).

```
<output_root>/
    analysis/sky/                    roman-sky (all programs)
    analysis/stars/                  roman-stars (all programs)
    analysis/backgrounds/            roman-background (all programs)
    _runs/                           roman-phot-batch run folders (slurm/submit.sh)
    <PPPPP>/
        exposures/<exp_label>/...    roman-phot (one folder per exposure)
        exposures/<exp_label>/zoo/   zoo PNGs, the labelling page and its labels CSV
        catalog/                     roman-catalog
        catalog/forced/              roman-catalog-force (parts/ = one file per SCA file)
        analysis/catalog_plots/      roman-catalog-plots
        analysis/trend/              roman-trend
        analysis/ext_vet/            roman-ext-vet
        analysis/forced/             roman-zoo-force (fieldNN/ per pointing)
        analysis/zoos/fieldNN/       roman-zoo-align
        analysis/zoos_forced/fieldNN/  roman-zoo-align --forced
```

---

## `roman-catalog`: one catalog per program

In a dithered or tiled program a source appears in only some exposures, and
in several filters. `roman-catalog` cross-matches every detection on the sky
and writes one row per source: a Roman source ID, a star/galaxy class, a Gaia
DR3 name when there is one, and its flux and error in every exposure and
filter.

```bash
roman-catalog /data/phot/01062 --list                 # which exposures would be merged (no output)
roman-catalog /data/phot/01062 --max-sources 0        # everything, all sources -> /data/phot/01062/catalog/
roman-catalog /data/phot/01062 --execution-plan 1 --pass 1-2 --filter F106,F158   # a subset
roman-catalog /data/phot/01043 --execution-plan 3 --after 2026-09-28   # only exposures from that date on
roman-catalog /data/phot/01043 --select EP3 --select "EP4 P1" --exclude "EP4 O1"   # union of plans/passes, minus a visit
roman-catalog /data/phot/01062 --format parquet --no-gaia             # parquet, no Gaia query
roman-catalog /data/phot/01043 --update                # a new pass is processed: add only its exposures
```

**By default only the 10,000 brightest sources are kept** (`--max-sources`,
added 2026-10-01 to cap memory). The detections table is cut to match. On
1062 EP1 pass 1 (12 exposures, F106/F129/F158/F184; re-run 2026-10-07) the
default kept 10,000 of 116,912 sources and 55,381 of 531,290 detections.
`--max-sources 0` kept everything in 8 s. Use `--max-sources 0` whenever
number counts, depth or faint stars matter (`roman-catalog-plots`,
`roman-trend`).

**Only merge exposures with a good WCS.** A WCS error larger than the match
radius splits each source into several. Check `gaia_recovered_frac` in the
exposures table (about 0.8–0.9 for a good WCS); the tool warns when it is
below 0.5. On 2026-10-01, 1062 F158 (4 exposures) recovered 79–82 % of Gaia
stars with offsets under 8 mas. 1031 EP3 pass 3 recovered 1–2 %, with no
coherent offset.

To look at the result, run [`roman-catalog-plots`](#roman-catalog-plots-diagnostic-plots-for-a-program-catalog).

**Adding a new pass: `--update`.** A revisited field (1043) gets a new pass
every few days. `--update` adds it to the catalog that is already there
instead of rebuilding it:

```bash
roman-catalog /data/phot/01043 --select EP3 --select EP4 --exclude "EP4 O1" --max-sources 0   # once
roman-catalog /data/phot/01043 --update --list   # which exposures are new / changed / dropped
roman-catalog /data/phot/01043 --update          # same selection, now with the new pass
roman-trend /data/phot/01043 --update-catalog --stitch stars   # both steps in one command
```

- Only the new exposures' `roman-phot` tables are read. The old detections
  come from `{prefix}_detections.*`, and each new exposure is matched
  against the sources already there (deepest new exposure first).
- **Old sources keep their `roman_source_id`**, even when the new
  detections move their mean position a little. New sources get new names
  (with a free `a`/`b`/... suffix if the name is taken).
- The selection and the settings are stored in
  `{prefix}_catalog_state.json`. Selection options not given with
  `--update` are the stored ones. A selection you do give **replaces** the
  stored one, so give all of it (exposures that fall out are removed, with a
  warning). `--match-radius`, `--max-sources`, `--id-prefix` and `--format`
  can't change in an update: rebuild without `--update` for that.
- An exposure whose `roman-phot` files changed since the catalog was
  written (size or modification time of the summary or a catalog CSV:
  `roman-phot` was re-run, `roman-phot-rezp`) is read again. A catalog
  with nothing new is left alone ("up to date").
- **With `--max-sources`**, an update never drops a source that is already
  in the catalog. A new source is kept if it is brighter than the faintest
  source the cap dropped before (stored as `peak_flux_limit`), so the
  catalog can grow a little past N.
- Catalogs written before `--update` existed have no state file. The first
  update then takes their exposures as unchanged and needs the selection
  given again (exposures it now picks that aren't in the catalog are added).
- Classes, per-filter means, Gaia names and the exposures table are
  recomputed for every source, as in a rebuild (Gaia from the cache).
- An update is not exactly a rebuild: a rebuild matches every exposure
  deepest first, so a few sources near the match radius come out
  differently, and names come from the new mean positions. 1043 test (36
  exposures; 30 in the catalog, the 6 of EP4 P3 added): 14,400 of 14,444
  sources have the same detections in both, all fluxes equal; the
  `roman-trend --stitch stars` table is identical.

### Options

| Option | Default | What it means |
| --- | --- | --- |
| `PATH ...` | | Program folder(s), their `exposures/` folder, or single exposure folders |
| `--list` | | Print the exposures that would be merged, then stop (with `--update`: each marked `kept`, `new` or `changed`, plus the ones that would be dropped) |
| `--update` | | Add to the catalog in `OUT_DIR` instead of rebuilding it: only new or changed exposures are read; old sources keep their IDs (see above). No catalog yet = a normal build |
| `--filter` | all | Filters to keep, e.g. `F158,F106` |
| `--execution-plan`, `--pass`, `--segment`, `--observation`, `--visit` | all | Visit-ID fields (`N`, `N-M`, `N,M`). They pick exposure folders on disk by their visit ID; nothing is asked of MAST |
| `--after ISO_DATE` | | Only exposures that started at or after this time (e.g. `2026-09-27`) |
| `--select VISITS` | all | Keep exposures that match this visit spec. Repeat it (or separate specs with `;`) for a **union**: `--select EP3 --select "EP4 P1"` = all of execution plan 3 plus pass 1 of plan 4. A spec is space-separated tokens that must all match: `EP<N>` (execution plan), `P<N>` (pass), `S<N>` (segment), `O<N>` (observation), `V<N>` (visit), each `N`, `N-M` or `N,M`; filter names (`F158` or `F062,F158`); a 19-digit visit_id; an exp_label. The single-field options above still apply on top |
| `--exclude VISITS` | | Leave out exposures that match this visit spec (same syntax, repeatable), e.g. `--exclude "EP4 O1"`: the single F062 exposure that opens each 1043 EP4 pass |
| `--match-radius` | 0.25" | Detections closer than this are one source (a WFI pixel is 0.11") |
| `--max-sources N` | 10000 | Keep only the N brightest sources (by their brightest per-filter flux). `0` = keep all |
| `--no-gaia` | | Skip the Gaia DR3 query and names |
| `--gaia-radius` | 0.3" | Gaia match radius |
| `--gaia-radius-bright` | 1.0" | Gaia match radius for sources with a saturated (bright-star) detection |
| `--gaia-g-limit` | 21 | Faintest Gaia G queried |
| `--gaia-cache-dir` | `OUT_DIR/gaia_cache` | Where the Gaia queries are cached |
| `--out-dir` | `PATH/catalog` | Output folder (`.` when PATH isn't a program folder) |
| `--name` | 5-digit program | File prefix |
| `--format` | csv | `csv`, `fits` or `parquet` |
| `--id-prefix` | `ROMAN` | Prefix of `roman_source_id` |
| `--no-detections` | | Don't write the per-detection table |

### How it works

1. **Collect.** The point-source, bright-star and extended catalogs of every
   finished exposure; artifacts are left out. A folder without
   `{exp_label}_summary.csv` is an unfinished run and is skipped.
2. **Calibrate.** Every flux is converted to µJy with the zeropoint
   `roman-phot` used for that SCA (`zp_ab` in the summary), so exposures and
   filters compare directly. If `roman-phot` fell back to 27.5 (no CRDS), the
   tool warns that those fluxes are not calibrated.
3. **Match.** Exposure by exposure, deepest first, against the running mean
   positions. Detections closer than `--match-radius` are one source, with at
   most one detection per source per exposure.
4. **Classify.** `class` is the majority vote of the detections: `star`
   (point or bright star), `galaxy` (extended), or `ambiguous` (a tie).
5. **Name with Gaia DR3.** Gaia is queried in ~0.3° cells over the footprint
   (cached), moved to the program's median epoch with proper motions, and
   matched within `--gaia-radius`, or `--gaia-radius-bright` for saturated
   stars. A failed Gaia query is a warning, not an error: the catalog is
   written without names.
6. **Combine per filter.** Inverse-variance mean flux, its error, AB mag,
   number of detections, and reduced χ² (a variability / outlier flag). Bright
   stars count only with an ePSF flux; their aperture flux is lost under the
   saturation mask.
7. **Four stellar fluxes.** When `roman-phot` also measured `data + dumo`
   (the uniform-weight ramp fit, its `*_dumo` columns; see
   [roman-phot.md](roman-phot.md#the-uniform-weight-ramp-fit-data--dumo)),
   each of the four measurements gets its own per-filter mean, from point
   sources and bright stars only:

   | Variant | What it means |
   | --- | --- |
   | `aper` | Aperture on `data` (`flux_aper`); bright stars left out |
   | `psf` | ePSF on `data` (rows where the fit worked) |
   | `aper_dumo` | Aperture on `data + dumo`; bright stars left out |
   | `psf_dumo` | ePSF on `data + dumo` |

   Without `*_dumo` columns in the inputs, none of these are written.

### Outputs (`catalog/`, prefix = 5-digit program or `--name`)

| File | One row per | Contents |
| --- | --- | --- |
| `{prefix}_catalog.{csv,fits,parquet}` | source | `roman_source_id` (e.g. `ROMAN J035453.43-495300.1`), `ra`, `dec`, `pos_rms_arcsec`, `class`, `star_frac`, `n_det`, `n_filters`, `n_point` / `n_bright_star` / `n_extended`, `gaia_source_id`, `gaia_name`, `gaia_sep_arcsec`, `gaia_g_mag`, `gaia_rp_mag`. Per filter (lower case, e.g. `f158_`): `_flux`, `_flux_err`, `_mag`, `_mag_err`, `_nobs`, `_chi2nu`. Per exposure: `{filter}_{visit_id}_{exp}_flux` and `_flux_err`. With `data + dumo` inputs, per filter and variant: `{f}_{aper,psf,aper_dumo,psf_dumo}_flux`, `_flux_err`, `_mag`, `_mag_err`, `_nobs`, `_chi2nu` |
| `{prefix}_detections.*` | detection | `roman_source_id`, `exp_label`, `filter`, `sca`, `kind`, `catalog_id`, `x`/`y`, `ra`/`dec`, `sep_arcsec` from the mean, `flux` (µJy), `mag_ab`, `flux_method`, `in_mean`. With `data + dumo` inputs: `flux_{aper,psf,aper_dumo,psf_dumo}` and `_err` (µJy, NaN for galaxies) |
| `{prefix}_catalog_state.json` | | What `--update` needs: the selection and settings, `peak_flux_limit`, and per exposure the size and time of the `roman-phot` files that were read |
| `{prefix}_exposures.csv` | exposure | `pa_v3_deg`, `v1_ra_deg`, `v1_dec_deg` (roll and pointing from roman-phot's metadata; `roman-trend` splits segments on them), detection counts by kind, median offset vs merged positions and vs Gaia (mas), `n_gaia_covered`, `gaia_recovered_frac` (share of Gaia stars 14 < G < 20 in its coverage that it detected) |

### Things to know

- Fluxes are µJy. NaN means either not detected **or** not covered by that
  exposure.
- `--list` shows each exposure's execution plan, pass, observation and
  PA_V3, in time order, and warns when the selection spans more than one
  roll. Merging across a roll change is fine for the catalog (matching is
  on the sky); `roman-trend` handles the trend side.
- `--format fits` allows at most 999 columns (about 450 exposures); use CSV
  or parquet beyond that.
- `roman-phot` rows flagged `fragment` (pieces of a galaxy that also has its
  own row) are still read, so they become separate sources.
- With `--max-sources`, Gaia stars whose Roman source was cut count as
  missed in `gaia_recovered_frac`. In a field with more than 10,000 sources
  brighter than about G = 20 that lowers it; use `--max-sources 0` there.

---

## `roman-l4`: MAST's own source catalogs instead of roman-phot's

The Roman pipeline (romancal's source-catalog step) writes one catalog per
L2 SCA file on MAST: `r{visit_id}_{exp}_wfi{NN}_{filter}_cat.parquet`
(0.5–8 MB). Each holds PSF, aperture (0.1/0.2/0.4/0.8/1.6"), Kron and
isophotal fluxes in nJy, a point/extended flag, fit flags and DAOFind
shape numbers. `roman-l4` downloads them (cached) and rewrites them in the
layout `roman-phot` uses, so `roman-catalog`, `roman-trend` and the other
program tools run on MAST's photometry without changes. It also compares the
two catalogs, exposure by exposure (`compare`), and statistically from
roman-phot's own folders (`stats`, below). It is the quickest way to cross-check a
trend: it needs no image downloads and no `roman-phot` run, and covers all
18 SCAs in ~1 s per exposure.

```bash
# The exposures roman-phot measured (cache in /data/phot/01043/l2/, folders in l4/)
roman-l4 fetch /data/phot/01043
# Or anything on MAST (same search flags as roman-mast; --exposures, --scas)
roman-l4 fetch --program 1008 --observation 5 --scas 7,8,11,12 --output-root /data/phot

# Then, as for roman-phot outputs
roman-catalog /data/phot/01043/l4 --select EP3 --select EP4 --exclude "EP4 O1" --max-sources 0
roman-trend /data/phot/01043/l4 --stitch stars --cell 1024           # -> l4/analysis/trend/

# Aperture fluxes instead of PSF fluxes, next to the default (no MAST)
roman-l4 convert /data/phot/01043 --star-flux aper04 --out-dir /data/phot/01043/l4_aper04

# MAST vs roman-phot, per exposure and SCA -> l4/analysis/l4_vs_phot/
roman-l4 compare /data/phot/01043/l4 /data/phot/01043

# How the two catalogs differ, from roman-phot folders with the L4 merge -> analysis/l4_stats/
roman-l4 stats /data/phot/01043

# The L4 catalogs inside roman-phot folders made before roman-phot did it itself:
# <exp>/l4/*_cat.parquet, l4_* columns on every catalog, {exp}_l4.csv, summary l4_*
roman-l4 merge /data/phot/01043
```

`merge` is what roman-phot now does by default for every MAST or
`--l2-dir` exposure ([roman-phot.md](roman-phot.md#masts-own-catalogs-next-to-roman-phots-l4)):
the L4 sources stay next to roman-phot's own instead of in a separate
program folder. The parquets go in `<exp>/l4/` (`<exp>/l2/` before issue
#242). It takes catalogs from `<exp>/l2/`, `<program>/l2/` (or `--cache-dir`)
before downloading (`--no-download`: only those). The added cells go at
the end of each line, the rest of the line kept byte for byte; run again,
it replaces its own columns. `{exp}_sources.csv` gets them too when its
rows are point + extended in order (as roman-phot writes it).

```
<root>/<PPPPP>/
    l2/r..._cat.parquet               the MAST files (also where roman-asdf --kinds cat_sca puts them)
    l4/exposures/<exp_label>/         one folder per exposure, roman-phot layout
    l4/catalog/, l4/analysis/trend/   roman-catalog, roman-trend on it
    l4/analysis/l4_vs_phot/           roman-l4 compare
```

### What goes where

| File (per exposure) | From the L4 catalog |
| --- | --- |
| `{exp}_point_sources.csv` | `is_extended` False. `flux_corrected` = `--star-flux` (default `psf_flux`; `aperNN` = that aperture divided by the file's encircled-energy fraction, i.e. total flux), `flux_method` (`psf` / `aper`), `psf_chi2r` = `psf_gof` (so roman-trend's fit-quality cut works), `x`/`y` (PSF position for `psf`), `l4_*` = the original columns (fluxes, flags, `psf_gof`, `sharpness`, `fwhm`, `nn_distance`, ...) |
| `{exp}_extended_sources.csv` | `is_extended` True, Kron flux |
| `{exp}_artifacts.csv` | point rows with sharpness > `--max-sharpness` (1.2). `roman-catalog` does not read it |
| `{exp}_summary.csv` | per SCA: counts, `zp_ab` = 31.4 (the AB magnitude of 1 nJy) + the WFI flux-scale correction (`zp_correction_dmag`, `zp_correction_table`; as roman-phot, issue #213; `--no-zp-correction` = 31.4), the romancal version, CRDS context, photom/flat references, `ee_fractions` |
| `{exp}_metadata.csv` | start/end time, PA_V3, V1 pointing (for roman-catalog's segments and roman-trend's times) |

Rows with a non-zero `warning_flags`, or (PSF flux) a non-zero `psf_flags`,
are kept with NaN fluxes: roman-catalog still matches them to their source,
and roman-trend leaves them out. `--keep-flagged` keeps their fluxes.

### `compare` outputs

| File | Contents |
| --- | --- |
| `l4_vs_phot_scas.csv` | per exposure × SCA: counts (`n_l4`, `n_l4_point`, `n_phot`, `n_phot_point`), `l4_point_matched_frac` (L4 point sources with any roman-phot source within `--match-radius` 0.1"), `phot_point_in_l4_frac` (the reverse; `_hi_` = SNR > `--snr-min` 50 only), class swaps both ways, `dmag_median` / `dmag_rsigma` (L4 − roman-phot, stars with SNR > 50 in both), median separation (mas) |
| `l4_vs_phot_mag.csv` | per filter × 0.5 mag bin: median Δmag, its robust scatter, and the scatter expected from both quoted errors |
| `l4_vs_phot_matches.csv` | every matched star pair |
| `l4_vs_phot.png` | Δmag vs magnitude and the completeness fractions per SCA, one column per filter |

### `stats`: how the two catalogs differ, statistically

`compare` (above) needs a separate `l4/` program folder. `stats` works on
the roman-phot folders themselves, which already carry the L4 catalog next
to every row (roman-phot does this by default; `roman-l4 merge` for older
outputs). It needs no MAST and no images, and takes seconds.

```bash
roman-l4 stats /data/phot/01043                       # -> /data/phot/01043/analysis/l4_stats/
roman-l4 stats /data/phot/01043/exposures/0104306001001002001_000[23]_f062 --out-dir /tmp/f062
roman-l4 stats /data/phot/01043 --color F062-F158 --snr-min 100 --cell 512
```

What it measures, per filter:

| Question | How |
| --- | --- |
| Does each catalog find the other's sources? | Matched fraction vs magnitude, both ways: roman-phot stars (point sources + saturated bright stars) found in L4, and L4 point sources found by roman-phot. L4 point sources sharper than `--max-sharpness` (1.2: hot pixels, cosmic rays) and L4 extended sources are counted apart |
| Do they agree on what a source is? | Crosstab of roman-phot table (point, bright star, extended, artifact, none) × L4 class (point, sharp point, extended, none), all rows and SNR > `--snr-min` |
| Do star magnitudes agree? | L4 − roman-phot `mag_ab` for the L4 PSF, 0.4" aperture (÷ the file's encircled-energy fraction) and Kron magnitudes, plus L4 aperture − roman-phot aperture: median and robust σ vs magnitude (with the σ expected from both quoted errors), vs color, per SCA, per cell on the SCA |
| Do positions agree? | L4 − roman-phot on the sky (mas) and on the detector (px), vs magnitude and per SCA |
| Are the quoted errors right? | L4 / roman-phot error ratio; and from back-to-back exposures of one visit (same SCA, same stars for every measure), each catalog's real single-exposure scatter vs its quoted error (pull σ), and the bright-star floor (stars with roman-phot error < 10 mmag) |
| What do the flags do? | Each L4 bit (`image_flags` = L2 DQ OR-ed over the segment, by name; `psf_flags` = photutils PSF-fit bits; `warning_flags`) and each roman-phot flag (saturated bright star, `bs_flag`, `psf_fit_flag`): share of the matched stars and their offsets |
| Same flux convention? | romancal turns MJy/sr into nJy with the WCS pixel-area map, roman-phot with the SCA's nominal pixel area (its `--no-pam` has no effect). The ratio at each star comes from a cubic sky → pixel fit to the exposure's own point sources (as `roman-lflat`); the `_pam` offsets put roman-phot on L4's convention, and the summary gives the spread of the per-cell offsets within an SCA before and after (`--no-pam` skips it) |
| How deep is each? | AB magnitude where the median SNR of point sources falls to 10 and 5 (extrapolated at −0.4 dex/mag past a catalog's faintest bin, as roman-catalog-plots does) |

The summary numbers (per SCA, cell, color, flag-free) use **clean stars**
with roman-phot SNR > `--snr-min` (50): a roman-phot point source with no
`bs_flag` / `psf_fit_flag`, matched to an L4 point source without
DO_NOT_USE at its centroid, without DO_NOT_USE or SATURATED anywhere in its
segment, and without a PSF-fit flag romancal itself rejects (every bit but
`n_pixels_fit_partial`). Other DQ bits in the segment (HOT, WARM,
JUMP_DET, …) are common and barely move the photometry (see
`l4_stats_flags.csv`), so they stay in. roman-phot's WFI zp correction
(`zp_correction_dmag`) is taken off its magnitudes so both sides use the
same CRDS calibration (`--keep-zp-correction` leaves it on). Star colors
(`--color`, default bluest − reddest filter in the input) come from
roman-phot magnitudes matched on the sky (0.15"), so they need every filter's
exposures of the same field in the input.

| Option | Default | What it means |
| --- | --- | --- |
| `--out-dir` | `<program>/analysis/l4_stats` | where the outputs go |
| `--snr-min` | 50 | roman-phot SNR of the stars in the per-SCA, cell, color and summary offsets |
| `--mag-bin` | 0.5 | magnitude bin |
| `--cell` | 1024 | cell size on the SCA (px) |
| `--color` | `auto` | `auto`, `F062-F213`, or `none` |
| `--keep-zp-correction` | off | leave the WFI zp correction on roman-phot's magnitudes |
| `--max-sharpness` | 1.2 | L4 point sources sharper than this are hot pixels / cosmic rays |
| `--no-pam` | off | skip the pixel-area check (`_pam` columns) |
| `--no-plots` | off | CSVs and the markdown report only |

| File | Contents |
| --- | --- |
| `l4_stats_summary.csv` | one row per filter: counts per SCA file, matched fractions, offsets (`d{psf,aper,kron,aper_aper}_median/_rsigma`), astrometry, error ratios, depth (`depth10_*`, `depth5_*`, `*_extrap`), pixel-area range and `_pam` offsets, spread of the cell offsets before / after (`cell_rms_*`), color slopes, repeatability floors and pulls |
| `l4_stats_report.md` | the same as markdown tables |
| `l4_stats_mag.csv` | filter × measure × magnitude bin: offset, robust σ, expected σ, both errors and their ratio, sky offsets |
| `l4_stats_completeness.csv` | filter × direction × magnitude bin: matched fraction |
| `l4_stats_classes.csv` | filter × sample × roman-phot table × L4 class: counts |
| `l4_stats_sca.csv`, `l4_stats_cells.csv` | per SCA and per SCA × cell: offsets, astrometry, matched fractions |
| `l4_stats_color.csv` | filter × measure × color bin: offset |
| `l4_stats_flags.csv` | filter × flag: share of matched stars, median magnitude, offsets |
| `l4_stats_repeat.csv` | filter × measure (`phot`, `phot_aper`, `l4_psf`, `l4_aper`) × magnitude bin: single-exposure σ, quoted error, pull σ |
| `l4_stats_matches.csv` | every matched star (one row per detection) with both measurements, for your own cuts |
| `l4_stats_{filter}.png` | eight panels: offset vs magnitude, completeness, offset vs color, per SCA, aperture offset map on the SCA before / after the pixel-area map, astrometry vs magnitude, repeatability vs quoted error, flags |
| `l4_stats_overview.png` | offsets, matched fractions, repeatability floors and depth across filters |

A worked example on 1043 with the numbers is in
[workflows/l4-vs-roman-phot.md](../workflows/l4-vs-roman-phot.md).

### Real example: 1043 EP3 + EP4 (2026-10-27)

The `roman-phot` set of the segments work (EP3 P1/P4/P6, EP4 P1–P3; F062,
F158, F213; exposures 2–3; SCAs 1 and 10; 36 exposures). Fetching all 18
SCAs (648 files, 508 MB) took 6 min, conversion 21 s. The trend below uses
SCAs 1 and 10 on both sides, with the same roman-catalog / roman-trend
commands (`--stitch stars --cell 1024`).

Field trend, % flux change since EP3 P1:

| filter | epoch | roman-phot | L4 PSF flux | L4 0.4" aperture |
| --- | --- | --- | --- | --- |
| F062 | EP3 P4 | +0.93 ± 0.08 | +1.00 ± 0.15 | +1.08 ± 0.13 |
| F062 | EP3 P6 | −2.93 ± 0.47 | +1.11 ± 0.13 | −2.57 ± 0.48 |
| F062 | EP4 P1 | −3.91 ± 0.11 | +1.10 ± 0.24 | −3.30 ± 0.16 |
| F158 | EP3 P6 | +2.50 ± 0.06 | +4.90 ± 0.33 | +2.62 ± 0.06 |
| F158 | EP4 P1 | +3.46 ± 0.06 | +5.87 ± 0.31 | +3.55 ± 0.05 |
| F213 | EP3 P6 | −2.84 ± 0.04 | −0.88 ± 0.06 | −2.80 ± 0.06 |
| F213 | EP4 P1 | −3.34 ± 0.08 | −1.46 ± 0.06 | −3.37 ± 0.07 |

Back-to-back repeatability (bright-star floor, mmag; expected from the
errors 7–8):

| filter | roman-phot | L4 PSF flux | L4 0.4" aperture |
| --- | --- | --- | --- |
| F062 | 20.9 | 53.0 | 24.8 |
| F158 | 11.0 | 30.3 | 12.3 |
| F213 | 9.0 | 25.2 | 8.9 |

- **MAST's aperture photometry reproduces roman-phot's trend:** within
  0.1 % in F158 and F213 and 0.4–0.6 % in F062, with its own detection,
  centroids and background. That is an independent confirmation of the
  1043 trend.
- **MAST's PSF fluxes don't trend well.** From EP3 P6 on they read 2–5 %
  brighter than both aperture measurements, and back-to-back exposures
  (0.7 px sub-pixel dither) repeat 2.5–3× worse. The L4 files record
  `epsf: INCOMPLETE` and `apcorr: INCOMPLETE` as their CRDS references.
  The PSF also changed at that point: roman-phot's F062 ePSF FWHM went
  from 1.50 to 1.19 px between EP3 P4 and P6. A fixed or wrong PSF model
  then gives fluxes that depend on the PSF and the pixel phase.
- Matched stars sit 2–6 mas apart. L4 aperture magnitudes are brighter
  than roman-phot's by 0.142 / 0.223 / 0.264 mag (F062 / F158 / F213,
  SNR > 50, the same in every epoch to 3 mmag, scatter 7–16 mmag). That is
  roman-phot's aperture correction, which was 1 here (no stpsf in that
  environment): L4's own encircled energy at 0.4" gives 0.144 / 0.225 /
  0.271. L4 PSF magnitudes are brighter by only 0.04–0.09 / 0.11–0.14 /
  0.24–0.27, and the offset moves with the epoch: the PSF fluxes are about
  0.1 mag below total in F062 and F158.
- Of roman-phot's SNR > 50 point sources, 83–91 % are in L4; most of the
  rest have an L4 source 0.2–0.5" away (deblending differs). Of L4's point
  sources, 88–93 % have a roman-phot source.
- **Hot pixels.** Without the sharpness cut, a third of L4's "point"
  sources are single pixels: sharpness 1.25–1.3, FWHM 0.23", poor PSF fit
  (`psf_gof` ~470 vs ~35), and no roman-phot source there. Real stars have
  0.5–1.0, except F062 from EP3 P6 on (1.0–1.07, the sharper PSF): hence
  the 1.2 default.

### Things to know

- Needs pyarrow (in the dependencies); pandas only for roman-trend, as usual.
- The L4 catalogs are measured on the L2 files as MAST processed them. If
  MAST reprocesses an exposure, `fetch --overwrite` gets the new catalog.
  The summary's `catalog_date` and calibration references show which one
  you have.
- In crowded fields L4 has far fewer sources: on 1008 (LMC) ~22k per SCA,
  about half flagged extended (blends), where roman-phot finds 105–130k.
  But its photometry of those repeats much better than roman-phot's, whose
  per-exposure ePSF fails there (9–19 isolated stars per SCA). 1008 F158,
  the 6 exposures × SCAs 7, 8, 11, 12 of the dither work, same roman-trend
  command (`--no-psf-cut --no-dither-visit-term --dither-cell 1024`):

  | bright-star floor (mmag) | roman-phot | L4 PSF flux | L4 0.4" aperture | expected (L4 aperture) |
  | --- | --- | --- | --- | --- |
  | back-to-back | 163 | 22 | 8.9 | 6.2 |
  | across pointings, after SCA zeropoints | 115 | 24 | 9.0 | 5.4 |

  Repeatability can't show light from neighbours that is in the aperture
  every time, and roman-trend's crowding split counts only catalogued
  neighbours, which L4 has few of.
- `--star-flux kron`/`segment` are there for completeness; their apertures
  change with the source and the deblending, so they trend worse.

---

## `roman-catalog-force`: fill the catalog's gaps with forced photometry

`roman-catalog` only has a flux where `roman-phot` detected the source. A
star seen in F106 and F158 often has no F184 flux, and sources near the
threshold drop in and out between repeats. `roman-catalog-force` runs once
the whole program is processed and merged. It re-streams every SCA that
covers a catalog source (one more download of each), and measures **every
catalog source at its catalog position in every exposure that covers it**,
detected there or not. The gaps in the per-exposure columns are filled, and
per-filter forced means are added.

```bash
roman-catalog /data/phot/01062 --max-sources 0         # first: the blind catalog
roman-catalog-force /data/phot/01062 --plan            # which SCA files would be streamed
roman-catalog-force /data/phot/01062 --workers 2       # stream, measure, merge -> catalog/forced/
roman-catalog-force /data/phot/01062 --scas 9,10       # a test on two SCAs
roman-catalog-force /data/phot/01062 --merge --star-flux aper   # re-merge only, aperture fluxes for stars

# SLURM: one array task per SCA file (or fewer tasks, round robin), then the merge
roman-catalog-force /data/phot/01062 --plan            # last line: --array=0-N
sbatch --array=0-N slurm/run_tool.sbatch roman-catalog-force /data/phot/01062 --slurm-array
sbatch --dependency=afterany:JOBID slurm/run_tool.sbatch roman-catalog-force /data/phot/01062 --merge
```

Each SCA file is one unit with its own output file in `forced/parts/`, so
tasks share nothing and a rerun skips finished units (`--redo` measures
them again). It needs the roman-phot exposure folders (point catalogs,
summaries, `{exp}_sca{NN}_epsf.fits`) and the `roman-catalog` outputs
(catalog, detections and exposures tables).

### How it works

1. **Plan.** For each exposure, a cubic sky→pixel map per SCA from its own
   point sources (as `roman-ext-vet`) says which SCA covers each catalog
   source. Only those SCA files are streamed.
2. **Same image as roman-phot.** The SCA is converted to MJy/sr and goes
   through `roman-phot`'s own bad-pixel mask, background, saturation and
   hot-pixel masks.
3. **Position.** The catalog position (mean over detections) through the
   file's WCS, moved by the median offset to this SCA's blind point
   detections of the same sources (a few hundredths of a pixel on 1062).
4. **Aperture.** `roman-phot`'s point-source aperture (2.5 × FWHM), sky
   annulus (10–15 × FWHM, sources masked) and aperture correction
   (interpolated from the point catalog's `ap_corr`).
5. **ePSF.** A flux-only fit of the exposure's ePSF at the fixed position,
   neighbours' pixels left out, times `roman-phot`'s `psf_flux_scale`.
   A fixed position reads a little low (the true position differs by
   ~0.03 px), so the forced ePSF fluxes are then tied to the blind ePSF
   fluxes of the same stars in the same file (median ratio, SNR ≥ 50).
6. **Choose.** Stars and ambiguous sources: the ePSF flux, the aperture
   where the fit fails (`--star-flux aper` reverses this). Galaxies: the
   aperture flux × the source's own Kron/aperture ratio (`kron_ratio`,
   median over the exposures where `roman-phot` gave it a Kron flux), so
   it is on the scale of the blind Kron fluxes. Rows on the edge or with
   more than `--max-bad` of the aperture masked are not used.
7. **Merge.** Per-exposure columns: the blind flux where there is one, the
   forced flux where not. Per filter: a forced inverse-variance mean over
   every covering exposure, detected or not.
8. **data + dumo.** Steps 4 and 5 are repeated on `data + dumo`, the
   uniform-weight ramp fit, with the same position, background, aperture
   correction and ePSF tie. Cosmic rays on `JUMP_DET` pixels are handled as in
   `roman-phot` (`--dumo-jumps`). Each of the four measurements
   (`aper`, `psf`, `aper_dumo`, `psf_dumo`) gets its own per-filter mean
   over every covering exposure, for every source. These aperture fluxes
   are not Kron-scaled. `--no-dumo` skips this step and does not download
   the `dumo` array.

### Options

| Option | Default | What it means |
| --- | --- | --- |
| `PROGRAM_DIR` | | `roman-phot` program folder |
| `--catalog-dir` | `PROGRAM_DIR/catalog` | Where `roman-catalog` wrote its tables |
| `--name` | the only `*_catalog.csv` there | Catalog prefix |
| `--out-dir` | `CATALOG_DIR/forced` | Output folder |
| `--filter`, `--scas` | all | Only these filters / SCAs (`9,10`, `1-6`) |
| `--max-bad` | 0.1 | Aperture fluxes with more of the aperture masked are not used |
| `--star-flux` | `psf` | `psf` or `aper`: which forced flux stars get |
| `--epsf-lib DIR` | | For exposures `roman-phot` ran with `--epsf-lib`: fit with the library (else the middle-zone ePSF file) |
| `--no-dumo` | | Don't measure `data + dumo` (no `*_dumo` columns) |
| `--dumo-jumps`, `--dumo-cr-nsigma`, `--dumo-cr-frac` | `clip`, 5, 0.2 | Cosmic rays in `data + dumo`, as `roman-phot` |
| `--plan` | | Print the SCA files and how many sources (and gaps) each has, then stop |
| `--merge` | | Only merge the finished units |
| `--redo` | | Measure finished units again |
| `--workers` | 2 | SCA files in parallel (threads; ~1.5 GB each) |
| `--task K --ntasks N`, `--slurm-array` | | Only units K, K+N, … (no merge) |
| `--server` | | MAST server, as `roman-phot` |
| `--l2-dir DIR` | | Read the `*_cal.asdf` files from this folder instead of MAST (untested) |
| `--format` | csv | Format of the filled catalog: `csv`, `fits`, `parquet` |

### Outputs (`catalog/forced/`)

| File | One row per | Contents |
| --- | --- | --- |
| `{prefix}_catalog_forced.*` | source | The `roman-catalog` table with the per-exposure gaps filled, plus `n_filled`, `kron_ratio`, `n_filters_forced` and per filter `{f}_forced_flux`, `_flux_err`, `_mag`, `_mag_err`, `_nobs`, `_chi2nu`, `{f}_nfilled`. `{f}_flux` etc. stay the blind means. With `data + dumo`: `{f}_forced_{aper,psf,aper_dumo,psf_dumo}_flux`, `_flux_err`, `_mag`, `_mag_err`, `_nobs` |
| `{prefix}_forced.csv` | source × covering exposure | `detected` (any blind detection there), `det_kind`, `x`/`y`, `edge`, `bad_frac`, `flux_aper`, `flux_psf` (+ errors, µJy, ePSF already tied), `psf_chi2r`, `psf_masked`, `kron_ratio`, the chosen `flux`, `flux_err`, `snr`, `mag_ab`, `flux_method` (`psf`, `aper`, `aper_kron`), `in_mean`. With `data + dumo`: `flux_aper_dumo`, `flux_psf_dumo` (+ errors; ePSF NaN where either fit failed) |
| `{prefix}_forced_scas.csv` | SCA file | WCS shift, forced/blind ratios and scatter for the same stars (`aper_ratio_med`, `psf_ratio_med`), the ePSF tie `psf_cal`, timing. With `data + dumo`: `aper_dumo_ratio_med`, `psf_dumo_ratio_med` (data + dumo / data, same stars) and the `dumo_n_jump`, `dumo_n_replaced` pixel counts |

### Real example (1062 EP1 pass 1, SCAs 9 and 10, 12 exposures, 2026-10-10)

- 24 SCA files, 72,930 source × exposure pairs, 17,548 of them not
  detected. ~25 s and 1.5 GB per SCA file (15 s stream, 9 s background),
  5 min with 2 threads.
- Same stars, same file, SNR ≥ 50: forced/blind aperture flux 1.0000
  (scatter 0.02 %); fixed-position ePSF 0.995–0.999 before the tie. With
  the position left free the ePSF fit gives the blind flux exactly, so the
  difference is the position alone. It grows to 1–2 % at SNR 5–20.
- Blank sky (2,836 random positions > 2″ from any source): aperture SNR
  has a robust σ of 0.93, ePSF 1.25 (ePSF errors ~25 % too small, as in
  `roman-phot`); ~1 % are above SNR 5.
- Stars with a flux in all four filters: 41 % → 99 %; F184 alone 47 % →
  99 %. Galaxies in all four: 54 % → 99 %.
- Gap fills have a median SNR of 9–15: real sources below `roman-phot`'s
  detection threshold. 1,388 were detections `roman-phot` put in its
  artifact table in that exposure.

### Things to know

- One more download of every covering SCA (~130 MB each), the price of
  measuring after the whole program is in.
- The positions are the catalog's mean positions; proper motions are not
  applied.
- For bright stars a fixed position adds ~0.5 % scatter, so their forced
  means repeat worse (median χ²/ν 9–13 vs 6 blind at 16–20 mag in F106/F158). The
  per-exposure columns keep the blind flux wherever there is one.
- Galaxy forced fluxes rest on one Kron/aperture ratio per source (median
  1.36 on 1062, 16–84 % range 1.09–2.20). That ratio is a colour-free
  assumption.
- A gap can also be a source that `roman-phot` deblended differently or
  called an artifact in that exposure; the forced flux is then the light
  at that position, which can overlap the neighbour's catalog entry.
- `detected` means any blind detection of the source in that exposure,
  whatever its kind; only `detected = False` rows fill gaps.

---

## `roman-catalog-plots`: diagnostic plots for a program catalog

Summarizes a `roman-catalog` catalog in a few standard plots and one table.
It reads only the catalog files (no MAST, no Gaia query) and takes seconds.

```bash
roman-catalog-plots /data/phot/01062                 # all plots -> 01062/analysis/catalog_plots/
roman-catalog-plots /data/phot/01062 --filter F087,F106,F158          # only these filters
roman-catalog-plots /data/phot/01062 --cmd F087-F158 --ccd F087-F106:F106-F158   # chosen colors
roman-catalog-plots /data/phot/01062/catalog/01062_catalog.csv --out-dir plots --only cmd,ccd
```

| Option | Default | What it means |
| --- | --- | --- |
| `PATH` | | The program folder, its `catalog/` folder, or a `*_catalog.csv/.parquet/.fits` file |
| `--filter` | all in the catalog | Filters to use |
| `--cmd B-R,...` | adjacent filters | Color-magnitude pairs; the magnitude of the second filter is on the y axis |
| `--ccd A-B:C-D,...` | consecutive triplets | Color-color panels, x color : y color |
| `--max-mag-err` | 0.2 (SNR 5) | Mag error cut for every filter in a color |
| `--only` | all | Plots to make, from `cmd,ccd,counts,depth,repeat,gaia,sky` |
| `--out-dir` | `PROGRAM/analysis/catalog_plots` | Output folder (the catalog's folder when given a file outside a program) |
| `--name`, `--title` | catalog prefix | File prefix, plot title prefix |

### Outputs

| File | What it shows |
| --- | --- |
| `{prefix}_cmd.png` | Hess diagrams (log density of color vs magnitude), one column per filter pair, stars on top, galaxies below |
| `{prefix}_ccd.png` | Color-color diagrams, stars over galaxies |
| `{prefix}_counts.png` | Number counts per filter (N / deg² / mag) for all sources, stars, galaxies; the peak bin marks where detection becomes incomplete |
| `{prefix}_depth.png` | Mag error vs magnitude with the star and galaxy medians and the SNR 5 / 10 magnitudes (`*` = extrapolated past the faintest bin with the background-limited slope, error ∝ 10^(0.4 m)) |
| `{prefix}_repeat.png` | Each star detection minus the star's mean, with the observed scatter and the scatter its errors predict (needs `{prefix}_detections.csv` and ≥ 2 exposures of the same stars in a filter) |
| `{prefix}_gaia.png` | Roman minus Gaia RP vs Gaia G−RP for matched stars, with a running median; the value at G−RP = 0.8 is a zeropoint check |
| `{prefix}_sky.png` | Source density and number of filters across the footprint |
| `{prefix}_summary.csv` | Per filter: sources, stars, galaxies, area, count peak, 5σ / 10σ magnitudes (also with errors rescaled to the observed repeat scatter), repeat floor (mmag, one detection about the mean), faint-star error scale, Gaia RP offset and scatter |
| `{prefix}_repeat_exposures.csv` | Per exposure: median offset and scatter of its bright stars from their means (an exposure-to-exposure zeropoint check) |

### Stellar colour

A filter's median change mixes stars of every colour. If a loss depends on
wavelength inside the band (ice absorbs more at some wavelengths than
others), red and blue stars change by different amounts and the median
depends on the field's mix. Each star's colour comes from its mean
magnitude in two filters over all its detections (every epoch, exposure and
SCA), or from Gaia G − RP. The trend stars are split into groups of equal
size. The colour term is the slope of a straight-line fit of each star's
change against its colour, with clipping at 3σ, so `+` means red stars got
brighter than blue ones. A grey change, and the epoch's zeropoint error,
move only the line's offset, so the colour term is free of both. The second
fit adds a magnitude term: when the change also depends on magnitude and
colour and magnitude are correlated in the field, the colour-only slope
picks that up. If the two fits disagree, check the magnitude dependence
before calling it colour.

### Real example

1062 EP1 pass 1, exposure 1 of every visit in F106, F129, F158 and F184
(12 exposures, 116,912 sources). The catalog was built with zeropoints set
by hand to 25.28 because the test environment had no CRDS (PR #39,
2026-10-01). Re-run on current code 2026-10-07: all plots in 4 s.

- 5σ depth for stars: F106 26.74, F129 26.62, F158 26.64, F184 26.28 AB,
  all extrapolated. The counts peak at 24.1 (F184 23.6), so the 5σ number
  describes the noise, not completeness.
- Repeat floor 10.9 (F106) and 10.6 (F158) mmag per detection; faint stars
  scatter 1.40× more than their errors say. F129 and F184 have one exposure
  per pointing, so no repeat numbers.
- Roman − RP at G−RP = 0.8: +0.04, −0.07, −0.16, −0.08 mag, scatter
  0.15–0.17 mag. With the 27.5 fallback zeropoint it was +2.1 to +2.3 mag:
  the plot catches a wrong zeropoint at once.

### Things to know

- Magnitudes are only as good as the `zp_ab` that `roman-phot` used.
- Depth uses the error of the catalog *mean*, so filters with more
  exposures look deeper.
- Area is counted from 20" cells that hold sources, so it is approximate at
  the footprint edges.
- A catalog cut by `roman-catalog --max-sources` (default 10,000) has no
  faint sources: counts and depth then describe the cut, not the data.

---

## `roman-trend`: photometry trends over epochs

For programs that revisit one field (the 1043 ice monitor: every pass has one
visit per filter, four exposures back to back, same pointing and roll). It
reads the `roman-catalog` detections table (no MAST) and answers two
questions: how well do back-to-back exposures repeat, and how does each
filter's flux change from epoch to epoch, for the whole field, per SCA and per
detector region.

```bash
roman-catalog /data/phot/01043 --execution-plan 3 --max-sources 0   # input: {prefix}_detections.csv
roman-trend /data/phot/01043                                   # -> 01043/analysis/trend/
roman-trend /data/phot/01043 --max-zp-offset 20 --cell 512     # outlier exposures out; per-cell trends and maps
roman-trend /data/phot/01043 --region 10:1024:2048:1024:2048   # one box on SCA 10
roman-trend /data/phot/01043 --ref-epoch "EP3 P2"              # change vs another epoch
roman-trend /data/phot/01043 --filter F158,F213 --kinds point,bright_star   # add saturated stars
roman-trend /data/phot/01043 --drop-exposures F062:1           # without exposure 1 of every F062 visit
roman-trend /data/phot/01043 --color F087-F158 --color-groups 4   # colour groups from another pair
roman-trend /data/phot/01043 --color gaia                      # colour groups by Gaia G - RP
roman-trend /data/phot/01043 --drop-exposures "EP4 O1"         # without EP4's single-exposure F062 visit
roman-trend /data/phot/01043 --segments "EP4 P2=EP4 P1"        # name the roll change and its link yourself
roman-trend /data/phot/01043 --flux aper_dumo --ice --cell 1024   # ice growth rate per SCA and cell
roman-trend /data/phot/01043 --update-catalog --stitch stars  # new pass: roman-catalog --update, then the trend
```

| Option | Default | What it means |
| --- | --- | --- |
| `PATH` | | The program folder, its `catalog/` folder, or a `*_detections.csv/.parquet/.fits` file |
| `--update-catalog` | | Run [`roman-catalog --update`](#roman-catalog-one-catalog-per-program) on that catalog first (only new or changed exposures are read), then trend it. Not with `--forced` |
| `--catalog-args "ARGS"` | | More `roman-catalog` options for `--update-catalog`, as one string, e.g. `"--select EP3 --select EP4 --select EP5 --exclude 'EP4 O1' --exclude 'EP5 O1'"`. A selection here replaces the stored one |
| `--filter`, `--scas` | all | Filters and SCAs to use |
| `--flux` | the table's `flux` | Trend `aper`, `psf`, `aper_dumo` or `psf_dumo` photometry instead (columns `flux_{variant}`; the dumo ones need inputs measured with dumo, also with `--forced`). Output file names get `_{variant}` |
| `--kinds` | `point` | Detection kinds: `point`, `bright_star` (saturated cores, ePSF flux), `extended` |
| `--epoch-by` | `pass` | One epoch = a pass of the execution plan, one `visit`, or one UTC `day` |
| `--ref-epoch` | `first` | Reference epoch: `first`, `mean` (each star's mean over all epochs) or a label such as `"EP3 P2"`. With several segments it must be in the first one, and `mean` is not allowed |
| `--segments` | `auto` | Runs of epochs at one pointing and roll, trended separately and stitched (see below). `auto`: a new segment when an epoch's PA_V3 moves by more than `--pa-tol` or its V1 pointing by more than `--pointing-tol` from the segment's first epoch; `none`: one segment, as before; or the epochs that start a segment, e.g. `"EP4 P2"` or `"EP4 P2=EP4 P1"` (after `=`: the link epoch; default the epoch just before) |
| `--stitch` | `region` | How a later segment is tied to the one before (see below). `region`: per filter and region (field, SCA, cell, colour group), shift the segment by the region's stitched change at the link epoch. `stars`: carry each star seen at the link on its own (its change since the new segment's first epoch + its own stitched change at the link); the field and per-SCA trends then use only the stars on both sides of the roll change (per SCA: those that stayed on it), and cells and `--region` boxes stay stitched by region |
| `--pa-tol` | 0.1° | `--segments auto`: PA_V3 change that starts a segment |
| `--pointing-tol` | 10" | `--segments auto`: V1 pointing change that starts a segment (1043 repeats to ~2" between plans) |
| `--max-mag-err` | 0.02 | Stars in the trend need an epoch-mean mag error below this |
| `--floor-err` | 0.01 | The repeatability floor uses stars with a visit-mean mag error below this |
| `--drop-exposures SPEC,...` | | Leave these exposures out (see the table below) |
| `--drop-list FILE` | | More drop specs from a text file, one per line, `#` comments |
| `--max-zp-offset MMAG` | off | Then, per visit, drop the exposure furthest from the others while it is more than MMAG off (repeat) |
| `--cell N` | off | Also trend per N×N-pixel cell on the 4096-pixel detector grid (128 = one readout channel), and map the last epoch |
| `--region SCA:X0:X1:Y0:Y1` | | Trend only this box (`roman-phot` x/y pixels) |
| `--color` | `auto` | Stellar colour for the colour plots: `auto` (bluest − reddest filter in the table), two filters such as `F062-F158`, `gaia` (G − RP of the Gaia-matched stars) or `none` |
| `--color-groups` | 3 | Colour groups with equal numbers of trend stars |
| `--color-edges C1,C2,...` | | Group edges instead (in the colour's AB scale) |
| `--max-color-err` | 0.05 | Stars need a colour error below this for the colour plots |
| `--min-stars` | 10 | Fewest stars per filter, epoch and region for a trend point |
| `--sources FILE` | all | Only these stars: a CSV with a `roman_source_id` column, or one id per line (`#` comments). E.g. "clean" stars: ≥ 7 bands, a Gaia match, class star (from `{prefix}_star_colors.csv`) |
| `--ee-correct` | off | Put every exposure × SCA on its filter/SCA's median PSF: fluxes × median EE / the exposure's own ePSF EE inside `--ee-radius` (from `{exp}_sca{NN}_epsf.fits` in the exposure folders). Needed when the PSF changes between epochs: `roman-phot`'s aperture radius is fixed and its aperture correction is a static STPSF model, so a sharper PSF reads brighter (1043 EP3 P4 → P5: up to ±0.4 % per SCA). Detections from an SCA without an ePSF file are dropped |
| `--cog-correct [CSV]` | off | Same idea as `--ee-correct`, measured on the stars instead of the ePSF: fluxes × the filter/SCA median / the exposure's own ratio F(3.75 px)/F(`--cog-radius`, default 10 px) from `roman-cog` (default CSV `PROGRAM/analysis/cog/cog_ratios.csv`). The ePSF is normalised over its own footprint, so `--ee-correct` misses light moving into or out of the far wings. 1043 v3-corrected: P5 per-SCA grey scatter 0.20 → 0.08 % (EE: 0.12 %), median per-SCA rms 0.152 → 0.111 %. 15 px: no better (noisier). Not with `--ee-correct` (EE wins) |
| `--ee-radius PX` | 3.75 | `roman-phot`'s aperture radius in pixels (2.5 × `--fwhm` 1.5) |
| `--dither` | `auto` | Repeatability across large dithers (see below): `auto` = when some star was measured in two visits of one filter in one epoch (1008; never on 1043), `on`, `off` |
| `--dither-cell PX` | off | Fit the across-dither zeropoints per PX×PX cell (divides 4096) instead of per SCA: a star flat, mapped per filter |
| `--no-dither-visit-term` | | No grey offset per visit in the zeropoint model |
| `--dither-boot N` | 20 | Bootstrap resamples (over stars) for the zeropoint errors |
| `--crowd-radius ARCSEC` | 0.5 | Crowding: catalogued neighbours within this radius; both repeatabilities per bin of their flux / the star's flux. 0 = off |
| `--out-dir` | `PROGRAM/analysis/trend` | Output folder |
| `--name`, `--title` | catalog prefix | File prefix, plot title prefix |

Drop specs (`--drop-exposures`, `--drop-list`):

| Spec | What it means |
| --- | --- |
| `1` | Exposure 1 of every visit, every filter |
| `F062:1` | Exposure 1 of every F062 visit (on 1043 the first visit after the slew, broad and faint) |
| `F062:1:EP3 P2` | Exposure 1 of the F062 visit of that epoch only |
| `0104303002001001001` | Every exposure of that visit |
| `0104303002001001001_0001_f062` | That one exposure |
| `"EP4 O1"` | A visit spec as in `roman-catalog --select/--exclude` (`EP`, `P`, `S`, `O`, `V` numbers and filters, all must match): here observation 1 of every EP4 pass, the single F062 exposure that opens it |

Dropped exposures leave the repeatability statistics, the epoch zeropoint
errors and the trend. The exposure zeropoint table and plot still list them
(`dropped` = `user` or `zp_offset`, hollow markers), so you can see why;
the repeatability with every exposure is printed to the log.

### Outputs

| File | What it shows |
| --- | --- |
| `{prefix}_repeat.png` | Each star detection minus the star's mean in that visit (scaled to one detection), observed and expected ±1σ vs magnitude, per filter |
| `{prefix}_repeat_filters.csv` | Per filter: floor (scatter of one detection, bright unsaturated stars) and its expected value, faint-star pull scatter (1 = errors right), scatter of the exposure zeropoints about their visit |
| `{prefix}_repeat_mag.csv` | The same scatter per filter and 0.5 mag bin |
| `{prefix}_repeat_visits.csv` | The same statistics per filter and visit (does repeatability change over time?) |
| `{prefix}_repeat_exposures.csv`, `.png` | Each exposure's zeropoint vs its visit (median of its stars with error < 20 mmag), by exposure number, with `roman-phot`'s PSF width (`epsf_ee50`, `epsf_ee80`), PSF flux scale and background for that exposure |
| `{prefix}_trend.csv`, `.png` | Median flux change of stars vs the reference epoch, per filter and epoch: whole field (`sca` 0), per SCA, per cell (`cell_x`, `cell_y` with `--cell`). Stitched (several segments): also `segment`, `seg_ref_epoch` (the segment's own reference), `link_epoch`, `link_mmag` and `link_err_mmag` (the offset added and its error; `--stitch stars`: the median of the stars' own offsets), `seg_start_mjd`, and with `--stitch stars` `stitch` (`stars` or `region`); the plot marks each segment start with a dotted line. A later segment's own reference epoch has no row: stitched, it would only repeat the link epoch's value and be counted twice by a fit. The plot draws it hollow |
| `{prefix}_segments.csv` | Per epoch: start time, exposures, median PA_V3, its range within the epoch, V1 pointing, segment number, explicit link |
| `{prefix}_segment_links.csv` | Per filter and later segment (only when stitched): link epoch, the segment's reference epoch, the whole-field offset added (`link_mmag`, `link_err_mmag`), and the same-star check across the link: stars seen on both sides (`n_common`, `n_same_sca`) and their median change (`cross_dmag_mmag`, `cross_err_mmag`, per-star `cross_scatter_mmag`); with `--stitch stars` also `n_seg_stars` (trend stars in the segment) and `n_carried` (those measured at the link, so carried on) |
| `{prefix}_trend_cells_{filter}.png` | Focal-plane map of each cell's change at the last epoch minus the whole field's (needs `--cell`) |
| `{prefix}_population.png` | The trend stars by colour group: colour histogram, colour-magnitude, colour-colour (stellar locus), Roman colour vs Gaia G − RP with a line fit, magnitudes of each group, stars per SCA |
| `{prefix}_color_groups.csv` | Per colour group: colour range and median, trend stars and their median magnitude per filter, Gaia G − RP median, star fraction |
| `{prefix}_star_colors.csv` | Per trend star: colour, error, group, mean magnitude per filter, Gaia G and G − RP |
| `{prefix}_trend_color.csv`, `.png` | The trend per colour group (`color_group`, `color_label`): whole field (`sca` 0) and per SCA; the plot shows the whole field with all stars dashed |
| `{prefix}_trend_vs_color.png` | Each star's change vs its colour, per filter: medians in 8 equal-size colour bins per epoch, the straight-line fit dashed, the last epoch's stars as dots |
| `{prefix}_trend_color_mag.csv`, `.png` | Change per colour group and 0.5-mag bin of the reference-epoch magnitude; the plot shows each filter's last epoch. Groups apart at the same magnitude = colour; groups that slope together = magnitude |
| `{prefix}_color_slope.csv`, `.png` | The colour term: slope of change vs colour (% and mmag per mag of colour) per filter and epoch, whole field and per SCA, from a colour-only fit and a fit with a magnitude term (`mag_slope_mmag`) |
| `{prefix}_repeat_vs_filter.png` | Repeatability vs filter: the back-to-back floor (one detection) and, with large dithers, the across-dither floor of one visit mean (raw and after the zeropoint model), each with what the errors predict; right panel the excess over the errors (quadrature) and the SCA zeropoint rms |
| `{prefix}_dither_filters.csv` | With large dithers, per filter and epoch: visits, stars, `raw_*` and `model_*` floor (scatter of one visit mean, stars with error < `--floor-err`), `*_floor_expected_mmag`, `*_floor_excess_mmag`, `*_pull_sigma_faint`, `zp_rms_mmag` (SCA zeropoints), `cell_zp_rms_mmag`, `visit_rms_mmag` (visit terms), and the back-to-back floor for comparison |
| `{prefix}_dither_mag.csv` | The same scatters per filter and 0.5 mag bin |
| `{prefix}_dither_zp.csv`, `.png` | Per filter, epoch and unit (SCA, or `--dither-cell` cell): zeropoint in mmag (+ = the unit reads faint; mean zero over the units of its `group`), bootstrap error, stars, and stars also seen on another unit (`n_linked`; fewer than `--min-stars` = no value) |
| `{prefix}_dither_zp_cells_{filter}.png` | `--dither-cell`: focal-plane map of the cell zeropoints |
| `{prefix}_dither_visits.csv` | Per filter, epoch and visit: grey offset (mmag), error, stars, V1 pointing and PA_V3 |
| `{prefix}_dither_repeat.png` | Visit mean minus the star's mean over visits vs magnitude (after the model), per filter, with the raw, model and expected ±1σ curves |
| `{prefix}_crowding.csv`, `.png` | Per filter and bin of contamination (summed flux of catalogued neighbours within `--crowd-radius` / the star's flux, from the catalog's mean fluxes): stars, back-to-back and across-dither floor with its expected value, pull scatter (all and faint) |
| `{prefix}_ee_corr.csv` | `--ee-correct`: per exposure and SCA, the ePSF's EE at `--ee-radius` (`ee`), the filter/SCA median (`ee_ref`) and the flux factor applied |
| `{prefix}_cog_corr.csv` | `--cog-correct`: per exposure and SCA, roman-cog's ratio, the filter/SCA median (`ratio_ref`), `n_stars` and the flux factor applied |
| `{prefix}_ice_*` | `--ice`: the ice model fit (see below) |

Changes are in % of flux, positive = brighter, so ice shows up as a growing
negative %. Trend errors combine the stars' scatter with the epoch's
zeropoint error from its exposure-to-exposure scatter; that part does not
average down with more stars.

All roman-trend plots (and the `--ice` / `roman-ice` fit plots and maps) are
drawn on a white background: the whole field in black, one colour per SCA
that stays readable on white, epochs from dark violet to orange, colour groups
blue → violet → red. `roman-catalog-plots` keeps its dark background.

### Stellar colour

A filter's median change mixes stars of every colour. If a loss depends on
wavelength inside the band (ice absorbs more at some wavelengths than
others), red and blue stars change by different amounts and the median
depends on the field's mix. Each star's colour comes from its mean
magnitude in two filters over all its detections (every epoch, exposure and
SCA), or from Gaia G − RP. The trend stars are split into groups of equal
size. The colour term is the slope of a straight-line fit of each star's
change against its colour, with clipping at 3σ, so `+` means red stars got
brighter than blue ones. A grey change, and the epoch's zeropoint error,
move only the line's offset, so the colour term is free of both. The second
fit adds a magnitude term: when the change also depends on magnitude and
colour and magnitude are correlated in the field, the colour-only slope
picks that up. If the two fits disagree, check the magnitude dependence
before calling it colour.

### Large dithers (1008)

Some programs measure the same stars from several pointings within one
pass. 1008 (LMC) takes, per filter, five visits 0.3–0.7° apart, four
sub-pixel-dithered exposures each, so a star lands on different SCAs and
pixels from one visit to the next. Back-to-back repeatability (the
`repeat_*` outputs) stays within one visit. With `--dither auto` (the
default) roman-trend also compares visits:

1. Per star, filter, visit and SCA: the mean flux of its back-to-back
   detections (one *visit mean*).
2. Raw: each visit mean minus the star's mean over its visits, scaled to the
   scatter of one visit mean. Everything that changes with position on the
   detector is in it: SCA zeropoints, flat field, PSF, and crowding, which
   looks different at another pixel or PSF.
3. Model: per filter and epoch, a least-squares fit of
   mag = star + zeropoint(SCA, or `--dither-cell` cell) + grey offset(visit),
   clipped at 4σ, each visit mean weighted by 1 / (error² + 5 mmag²).
   Zeropoints are relative (mean zero over the units); only stars seen on two
   units tie them together. Units that no chain of stars connects form
   separate groups (`group` column), each with its own zero. Offsets the data
   can't separate are left empty with a warning. That happens when the only
   links pass through visits that have their own grey term (e.g. three
   pointings, each pair of SCAs seen together in one visit only); try
   `--no-dither-visit-term` then. What is left after the model is the
   repeatability once the SCA (or cell) zeropoints are known.

A back-to-back floor is the scatter of one detection. An across-dither
floor is the scatter of one visit mean (four detections), so a visit-level
systematic σ_d shows as √(σ_d² + σ_exp²/n). The `*_excess_mmag` columns
remove what the errors explain.

PA_V3 differs between the 1008 pointings by up to 0.9° only because of
meridian convergence (ΔRA · sin Dec). `roman-catalog --list` and the segment
finder now subtract it, so these pointings count as one roll.

### Crowding

`--crowd-radius` (0.5″: the ePSF fit box and the aperture) gives every star
the summed flux of the catalogued sources around it, relative to its own
flux in that filter, and splits both repeatabilities into bins of it
(`{prefix}_crowding.*`). Only catalogued neighbours count. Fainter ones,
below the detection limit, make a confusion background that this does not
see. Build the catalog with `--max-sources 0`, or the neighbours are missing too.

### Several pointings or rolls: segments

A star's change is measured on the SCA it fell on in the reference epoch,
so the trend measures the detector only while pointing and roll stay put.
1043 had to change roll at EP4 pass 2 (PA_V3 276.6 → 250.9; the old roll
was no longer available, and it may change again every ~30 days). After a
roll change the field turns on the focal plane: most stars land on another
SCA, and those that stay on one land elsewhere on it, so a per-star change
across the roll would mix in the flat field.

`--segments auto` (the default) reads PA_V3 and the V1 pointing of every
exposure (from the catalog's exposures table, or `roman-phot`'s
`{exp_label}_metadata.csv` for older catalogs) and starts a new segment
where they move. Then:

1. Each segment is trended against its own first epoch, per star on the SCA
   it falls on there, exactly as a single segment would be.
2. The segment is **stitched** to the one before at a link epoch assumed to
   have the same throughput: by default the filter's last epoch before the
   segment. On 1043 that is EP4 pass 1, taken right before pass 2 (about an
   hour apart per filter), so both see the same ice.
3. Per filter and region (whole field, each SCA, each cell, each colour
   group), every change in the new segment is shifted by that region's
   stitched change at the link epoch; the link's error adds in quadrature.
   A region with no point at the link epoch (too few stars there) has no
   stitched points. Chains of segments stitch one after the other, also
   through a segment of a single epoch (the roll changed again right after
   it).
   The new segment's first epoch itself gets no row in `trend.csv`:
   stitched, it equals the link by construction, and a fit would count it
   twice. The plot draws it as a hollow marker so the line runs through
   the roll change. So the first pass at a new roll adds no data yet;
   the trend continues from the next pass at that roll.
4. The colour diagnostics that work on single stars shift each star by its
   colour group's link on its SCA (else its SCA's).

`--stitch stars` does step 3 star by star instead. In the new segment a
star's change is its change since the segment's first epoch (same pixels)
plus its own stitched change at the link epoch (the old pixels, back to
the first reference). A star is never compared with itself at two detector
positions, so the flat field cancels just as in `region` mode, but the
whole-field trend now follows one set of stars through the roll change
instead of two overlapping ones. Stars not measured at the link (they left
the field, or are too faint there) drop out of the later segment; after
several roll changes a star needs every link. Per SCA, only stars on that
SCA at every link count (a star that changed SCA carries another SCA's
history). Cells and `--region` boxes stay stitched by region, because a
star moved ~1250 px is never in the same cell (`stitch` column: `stars` or
`region`). Errors: the stars' scatter (it holds every epoch of each
star's chain) ⊕ the zeropoint errors of the epoch, the segment's first
epoch and each link and its reference. The colour diagnostics use the
star chain directly.

The stars seen on both sides of a link, wherever they fell, give a check
that the stitch does not use: with the same throughput on both sides,
their median change (`cross_dmag_mmag` in `{prefix}_segment_links.csv`)
measures how well the flat field and per-SCA zeropoints agree between the
two places a star fell, and `cross_scatter_mmag` the per-star mismatch.

`ref_epoch` in the stitched trend table stays the first segment's
reference, so a fit over time (e.g. the ice model proposed in PR #157)
reads a stitched table like any other.
One segment gives byte-identical tables to the unstitched code.
### Ice model (`--ice`, or `roman-ice TREND.csv`)

Water ice condensing on a cold detector adds a thin, nearly transparent layer
on top of its anti-reflection (A/R) coating. It changes how much light the
detector reflects, and by a different amount in each filter. `--ice` fits a
thin-film model to the trend, jointly over every filter and epoch, and turns
the per-filter changes into one number per region: the ice growth rate in
nm per day. `roman-ice` does the same on a `{prefix}_trend.csv` that
already exists (seconds, no catalog needed). The whole chain on real data:
[workflows/ice.md](../workflows/ice.md).

```bash
roman-trend /data/phot/01043 --flux aper_dumo --ice --cell 1024        # rate per SCA and per 1024-px cell
roman-trend /data/phot/01043 --flux aper_dumo --ice --ice-grey         # + one grey offset per epoch
roman-ice 01043/analysis/trend/01043_aper_dumo_trend.csv --cell 1024 --ice-d0 fit-region --ice-grey   # 1043 EP3 best
roman-ice TREND.csv --filter F087,F106,F129,F146,F158,F184,F213        # leave F062 out
```

The model, top to bottom: vacuum | ice (index 1.29, thickness d) | A/R
coating (one layer with index n_c and thickness t_c, or two with
`--ice-layers 2`) | HgCdTe (index 3.5). Light hits at normal incidence; the
detector keeps 1 − R (the films don't absorb). Each filter's change is the
band average of (1 − R) over the WFI system throughput (stpsf WFI01 curves,
built in; photon-weighted for a flat-F_ν star), relative to the reference
epoch. The ice grows linearly: d = d0 + rate × (t − t_ref).

The fit runs in two stages. First, the coating (shared by every SCA), the
optional d0 and grey offsets, and one rate per SCA, from the per-SCA trend
points of every filter and epoch. Second, with those fixed, one rate for
the whole field and one per `--cell` cell.

| Option | Default | What it means |
| --- | --- | --- |
| `--ice` | off | Fit the ice model after the trend |
| `--ice-n` | 1.29 | Refractive index of the ice |
| `--ice-d0 NM\|fit\|fit-region` | `fit-region` | Ice already on the detector at the reference epoch: a thickness, `fit` = one value for all SCAs, `fit-region` = one per SCA, and per cell and for the field in stage 2 (start: a 0–2000 nm grid, 20 nm steps) |
| `--ice-grey` | off | Also fit one grey offset per epoch (same in every filter and SCA): a throughput or calibration step that doesn't depend on wavelength |
| `--ice-coating N,T[,N2,T2]` | fitted | Fix the coating (index, thickness in nm per layer, top first) instead of fitting it |
| `--ice-layers 1\|2` | 1 | Layers of the fitted coating |
| `--ice-substrate-n` | 3.5 | Index of the detector under the coating |
| `--ice-max-r0` | 10 | Largest mean reflectance (%) of the bare coating over the eight WFI bands (a steep penalty, nearly a hard limit; 0 = none). Detector QE leaves no room for a coating that reflects much; without the limit the fit can trade a thick, strongly reflecting layer against the rates |
| `--ice-sys-pct PCT\|auto` | 0 | Error (%) added to every trend point; `auto` = the floor that brings the joint fit to χ²r = 1 (refits up to 4 times) |
| `--ice-growth linear\|sqrt` | `linear` | `sqrt`: the rate slows as √(τ / (τ + t − t_ref)), one fitted τ |

What is under the ice (`--ice-substrate`). The phase of the substrate's
reflectance r0(λ) sets how much each band changes for added ice, and it
trades against the rate; stars alone pin it only through the curvature of
the trend.

| Option | Default | What it means |
| --- | --- | --- |
| `--ice-substrate coating\|free\|spline` | `coating` | `coating`: the thin-film A/R stack above. `free`: one fitted reflectance and phase per filter. `spline`: a smooth complex r0(λ) at `--ice-knots`, band-averaged. `free` and `spline` are shared by every SCA and set d0 = 0 (ice already there is part of r0, so only the growth since the reference is measured) |
| `--ice-knots` | 8 | Spline knots, evenly in log λ over 0.45–2.4 µm |
| `--ice-max-r0-lambda` | 15 | Spline: largest bare reflectance (%) at any wavelength (soft limit) |
| `--ice-qe ECSV`, `--ice-qe-err` | –, 5 | Spline: also cap R0(λ) at 1 − QE × (1 − err) of the median detector in a measured QE table (an upper bound only: internal losses are unknown) |
| `--ice-smooth` | 0 | Spline: weight of a second-difference penalty on the knots |
| `--ice-joint sca\|cells` | `sca` | Stage-1 points: per-SCA averages, or every cell (one rate per cell; needs a `--cell` trend). With `--scas N`: that SCA alone, with its own r0 |
| `--ice-start FIT_JSON` | | Spline: also start stage 1 from an earlier fit's knots (repeatable); lowest χ² kept |

The stars' spectra (`--ice-sed`). The band averages are photon-weighted by
the source spectrum, and 1043's stars are red (F062 − F213 1.1–3.0 AB):

| Option | Default | What it means |
| --- | --- | --- |
| `--ice-sed flat\|bb\|stars\|measured` | `flat` | `flat`: flat F_ν. `bb`: a blackbody of the stars' colour. `stars`: the stars' median SED from roman-trend's `{prefix}_star_colors.csv` (log F_ν linear in log λ between pivots, F146 left out). `measured`: the mean of the trend stars' own SEDs from [`roman-seds`](#roman-seds-measured-star-seds) (`--ice-seds`), each normalized inside the band so every star counts once; a trend star without one gets its own Roman-magnitude SED. On a `{prefix}_trend_color.csv` every colour group gets its own SED and they share the rates. Also used by `--ice-prior` |
| `--ice-seds NPZ` | | `--ice-sed measured`: roman-seds' `{prefix}_seds.npz`. The trend's stars (and colour groups) come from `{prefix}_star_colors.csv`; without it every star in the file |
| `--ice-star-colors`, `--ice-color-groups` | next to the trend | roman-trend's star colour / colour group tables |
| `--ice-sed-color`, `--ice-sed-filters` | from the groups | `bb` without colour groups: the colour and its filters |

#### Stars vs the RCS LEDs (`roman-ice-rcs`)

`roman-ice-rcs TREND.csv DIGESTS` sets the per-SCA star change next to the
car-190 RCS LED flux ratios (a folder of `time_series_SCA<n>.ecsv` digests
from the RCS trending's `make_sca_digests.py`).
Each LED series is re-referenced to the trend's reference epoch and read at
the trend epochs (linear in time; epochs more than `--max-gap-h` 12 h from
an RCS epoch are left out). LED1–6 (624, 853, 1039, 1270, 1481, 1670 nm) go
with F062, F087, F106, F129, F158, F184. Writes `{prefix}_rcs.csv` (every
SCA × filter × epoch), `{prefix}_rcs_slopes.csv` (per filter: slope of star
vs LED change, correlation, rms difference) and `{prefix}_rcs.png`.
`--column tgcorr` uses `LED<k>_tgcorr` (temperature gain corrected).

An LED is monochromatic and a filter a band average over the stars' SED,
so with a few hundred nm of ice they need not agree in F062; the LEDs also
carry per-SCA grey steps the stars don't (ACM bridges, the 2026-10-06 MCE
side swap), which bias the slope: compare colours before grey. Tested on
synthetic digests only (the digests are not on this machine).

#### The public RCS ice model as a prior (`--ice-prior H5`)

The car-190 RCS ice response model (`ice_response_model_v1.h5`, fitted to
RCS LED spectra) gives, per 64 × 64-px superpixel, the substrate r0(λ) with
its phase and the ice thickness d(t). `--ice-prior` fits the stars with it
instead of the thin-film stack: per SCA (or cell with `--cell`) a growth
scale k on the public d(t) (rate = k × the public rate) and a small complex
spline correction δr0 at `--ice-knots`, with a Gaussian prior δ = 0 ± σ.
It uses the public model's own physics at normal incidence (its ice index
n(λ), its rate blocks).

| Option | Default | What it means |
| --- | --- | --- |
| `--ice-prior H5` | off | The release file; the code comes from `--ice-prior-code` (default `$ICE_RESPONSE_DIR`, else the car-190 activity folder) |
| `--ice-prior-sigma IN[,OUT]` | 0.01,0.1 | Prior σ on Re/Im of δr0 inside / outside the LED range 0.6–1.7 µm (0 = public r0 fixed, k only) |
| `--ice-prior-gray` | off | Also one achromatic offset per epoch and region |
| `--ice-prior-holdout SPEC,...` | | Leave these points out of the fit and predict them: epoch labels (`"EP4 P1"`) or filters (`F213`). Not with a held-out epoch and `--ice-prior-gray` |
| `--ice-prior-band-scale F[=S],...` | | Multiply these bands' predicted change by one scale shared by every region: `F213` = fitted, `F213=0.6` = fixed. A fitted band's points set its scale only, not k (k comes from the other bands), alternating until the scales settle. 1043 EP3+EP4: F184 ≈ 0.84, F213 ≈ 0.60 (the public model overpredicts outside the LED range). `band_scale` in the fit json; `model_unscaled` column |
| `--ice-prior-sample N` | 16 | Superpixels sampled per SCA side (of 64; 8 is enough for cells) |

| File | What it shows |
| --- | --- |
| `{prefix}_iceprior_fit.png` | Per filter: field median data, public model as is and refit vs time; field and per-region residuals |
| `{prefix}_iceprior_spectrum.png`, `.csv` | Change vs wavelength at the last epoch: monochromatic refit (line) and public as is (dashed), measured (squares), band model (rings); field (median over regions) + one panel per SCA |
| `{prefix}_iceprior_spectrum_resid.png` | The same, data − band model of the refit only |
| `{prefix}_iceprior_rates.csv` | Per region: k, rate (nm/day over the trend span), public rate, χ², gray offsets |
| `{prefix}_iceprior_model.csv` | Every trend point: data, refit, public as is, residual, `held_out` |
| `{prefix}_iceprior_r0.csv` | δr0 at the knots, public and fitted R0 at the knots and per band |
| `{prefix}_iceprior_fit.json` | Settings, floor, k and rate medians, rms residual per filter (refit, public as is, held-out points) |

`roman_ice_prior.replot(FIT_DIR, TREND_CSV, star_colors=...)` redraws the
spectrum plots of a finished fit folder (~10 s, no refit).

A good refit is not a test: with 17 parameters per SCA for 48 points, a
loose prior outside the LED range and an automatic floor, the refit
residuals come out at ~0.1 % by construction. Hold points out
(`--ice-prior-holdout`) to see how well the model predicts.

| File | What it shows |
| --- | --- |
| `{prefix}_ice_fit.png` | Per filter: measured change per SCA and for the field vs time, with the model lines; then the change vs wavelength at the last epoch (monochromatic model, band model, measured), and the bare coating's reflectance R0 and the phase of r0 vs wavelength |
| `{prefix}_ice_fit.json` | Coating, d0, grey offsets, chi², field rate, ice at the last epoch, change per filter for one day of growth |
| `{prefix}_ice_rates.csv` | Rate and error per SCA (`level` sca, joint fit), for the whole field (`field`) and per cell (`cell`), with chi²r, points, filters and stars |
| `{prefix}_ice_model.csv` | Every trend point used, with its model and residual (σ) |
| `{prefix}_ice_coating.csv` | Per wavelength: bare reflectance R0, phase of r0, R at the reference and last epoch, monochromatic change |
| `{prefix}_ice_rate_scas.png` | Rate per SCA on the focal plane |
| `{prefix}_ice_rate_cells.png`, `_err.png` | Rate per cell and its error on the focal plane (`--cell`) |
| `{prefix}_ice_d0_cells.png` | Ice at the reference epoch per cell (`--ice-d0 fit-region`) |

## `roman-seds`: measured star SEDs

`roman-seds PROGRAM_DIR` (or a `*_catalog.csv`) builds a spectrum for every
catalog star (`class` star, or the ones in `--stars CSV`, e.g. roman-trend's
`{prefix}_star_colors.csv`) for `roman-ice --ice-sed measured`. Everything
comes through the star's Gaia DR3 `source_id` (from roman-catalog), one
Gaia-archive TAP query per survey with the ids uploaded, cached in
`OUT/cache/`:

| Source | What it gives | Used for |
| --- | --- | --- |
| Gaia DR3 XP | BP/RP mean spectrum, used 0.40–0.95 µm (the red edge turns up), G ≲ 17.65; gaiaxpy with truncation (faint spectra ring without) | the optical part |
| Pan-STARRS1 grizy | AB photometry | optical part when there is no XP |
| 2MASS J, H, Ks (+ AllWISE W1) | Vega → AB (+0.91, +1.39, +1.85; W1 +2.699), error < 0.1 mag | near-IR part, when ≥ 2 of J/H/Ks are good |
| Roman catalog `{f}_mag` | AB, F146 left out | whatever part has nothing else; shifted onto the other part's scale |
| Gaia GSP-Phot | Teff, log g, [M/H], A_G, distance | diagnostics only |

Each SED is log F_ν linear in log λ through the points (XP at 2 nm), on
0.38–2.50 µm. XP spectra come from the Gaia DataLink service: anonymously
at most 50 stars per request and ~2–5 s per star, so `--xp-workers` (4)
requests run at a time and every batch is cached. With
[gaiaxpy](https://gaia-dpci.github.io/GaiaXPy-website/) installed
(`pip install -e .[seds]`) every star with XP coefficients gets a spectrum;
without it only the archive-sampled ones, a small bright subset (none of
the trend stars in the 1043 SCA 1 + 10 test set).

| Option | Default | What it means |
| --- | --- | --- |
| `--stars CSV` | class star | Only stars whose `roman_source_id` is in this CSV |
| `--xp auto\|continuous\|sampled\|none` | `auto` | XP spectra: `continuous` needs gaiaxpy; `auto` uses it when installed |
| `--xp-batch`, `--xp-workers` | 50, 4 | Stars per DataLink request, requests at a time |
| `--refresh` | off | Ask the archive again instead of the cache |
| `--out-dir` | `PROGRAM/analysis/seds` | |

| File | What it holds |
| --- | --- |
| `{prefix}_seds.npz` | `lam_um`, `roman_source_id`, `gaia_source_id`, `logfnu` (log10 F_ν in µJy, star × λ), `optical` / `nir` (which source each part came from) |
| `{prefix}_sed_sources.csv` | Per star: the survey photometry, GSP-Phot parameters, `optical`, `nir`, `roman_shift`, synthetic Roman magnitudes from the SED (`syn_{f}`) and catalog − synthetic (`dmag_{f}`) |
| `{prefix}_seds.png` | Sources per magnitude, median SED per colour third, the zeropoint check |

The zeropoint check: where the SED in a band does not come from Roman
(`indep_{f}`: XP/PS1 for F062/F087, 2MASS for F106 and redder, F146
included), catalog − synthetic is an independent check of the Roman
zeropoint. On the old 1043 SCA 1 + 10 test catalog (made with the zp 27.5
fallback) it reads +2.2 mag in every band, as it should.

Things to know about the ice model:

- To first order the change is rate × |r0| × (a function of the coating's
  phase), so the rate and the coating are strongly correlated. Rate ratios
  between SCAs and cells are much tighter than the absolute rate.
- On a one-layer A/R coating, a thin ice film moves the coating's
  reflection minimum to the red: it gains light red of the minimum and
  loses it blue of it. A loss in the reddest filters needs ice that thins
  (negative rate) or ice already there (`--ice-d0`). A negative rate with
  d0 = 0 means a negative thickness: the data want less optical thickness
  on top of the coating than at the reference.
- A layer of a few hundred nm puts interference fringes into the
  spectrum. As it grows the fringes move, so neighbouring filters can
  change in opposite directions, and a filter's change need not be linear
  in time. The fringe phase makes the d0 fit have aliases; check
  `chi2` against a scan of fixed `--ice-d0` values if the answer matters.
- The fit is only as good as the trend. A change in PSF width moves
  aperture fluxes (F062 on 1043), and an epoch's zeropoint error is shared
  by every SCA. Leave out filters you don't trust with `--filter`.
- `--ice-grey`, d0 and a second coating layer each add freedom that the
  coating can trade against; with few filters they are nearly degenerate.
  Use all eight.

### Real example

1043 EP3 passes 1–4 (2026-09-28 to 10-03), SCAs 1 and 10, F062, F158, F184,
F213: 52 exposures (PR #86; re-run on current code 2026-10-07 with
`--max-zp-offset 20 --cell 512`, 4 s, same numbers). The catalog was built
with the default 10,000-source cap.

- Back-to-back repeat floor: F158 13.0, F184 12.7, F213 11.5 mmag per
  detection; exposure zeropoints scatter < 1 mmag about their visit.
- F062: exposure 1 of the first visit after the slew sits 54–86 mmag below
  its visit in 3 of 4 passes, with a broader PSF (EE80 2.0–2.25 px vs
  ~1.8). `--max-zp-offset 20` drops those three; the F062 floor falls from
  36.4 to 18.5 mmag.
- Trend vs P1 at P3 (+1.5 d): F158 −0.05 ± 0.06 %, F184 −0.33 ± 0.03 %,
  F213 −0.37 ± 0.06 %. F062 reads +0.88 % but depends on magnitude,
  which points at PSF width rather than throughput.
- With pass 4 of F158/F184/F213 added (2026-10-11, 64 exposures,
  `--drop-exposures F062:1`, 6 s): P4 (+5.2 d) F158 +0.22 ± 0.05 %, F184
  −1.04 ± 0.03 %, F213 −0.99 ± 0.03 %. By colour (F062 − F213 thirds) the
  F184/F213 losses agree within 0.1 % (colour term −0.04 ± 0.02 and
  −0.03 ± 0.02 % per mag): grey. F062 is not: at the same magnitude the red
  third gained ~1 % more than the blue and middle thirds, which fits a PSF
  that narrowed after P1 (red stars have the broader F062 PSF).

### Things to know

- The stitch rests on one assumption: the link epoch and the new segment's
  first epoch have the same throughput. Pick links that are back to back
  (`--segments "EPOCH=LINK"` to choose); anything that changed in between
  goes into every later point of that segment.
- Each stitch adds the link's error to every later point, so errors grow
  with the number of roll changes.
- `--epoch-by day` can put two rolls in one epoch (1043 EP4 passes 1 and 2
  are the same day); the tool warns. Use `pass` or `visit` then.
- An exposure far off the rest of its visit moves its epoch's mean. Drop it
  (`--drop-exposures`, `--max-zp-offset`): it then leaves the repeatability
  tables and the trend, and stays marked in the exposure zeropoint table.
  Drop the same exposure number in every epoch (e.g. `F062:1`), including
  the reference, or the trend compares different parts of the visit.
- With the 27.5 fallback zeropoint, Roman colours are off by a constant per
  filter pair. Equal-size groups and the colour term don't care; the axis
  values and `--color-edges` are in that shifted scale. The Gaia panel of
  the population plot shows the offset.
- Use a wide colour baseline. F158 − F213 spans only ~0.2 mag for stars, so
  its colour term is noisy (± 0.2 % per mag on 1043) and set by the faint
  stars with the largest colour errors.
- The colour needs both filters: red stars are faint in F062, so `auto`
  (F062 − F213 on 1043) leaves out red stars faint in F062 (about a third
  of the trend stars on 1043). `--color F158-F213` keeps nearly all, but the
  near-infrared colour range of stars is small.
- Fluxes are `roman-phot`'s PSF fluxes scaled to a fixed aperture, so a
  change in PSF width shows up as a flux change. Check `epsf_ee80` in the
  exposures table before reading a trend as throughput.
- The trend is only as stable as the zeropoints: don't mix CRDS and the 27.5
  fallback between epochs. The tool warns when `zp_ab` changes between
  exposures of one filter and SCA.
- Small cells hold few stars: 128-px cells on 1043 have 1–2 stars per epoch
  at the default error cut; 512 px is the practical minimum there.
- Build the catalog with `--max-sources 0` for a full field; the default cap
  keeps only the 10,000 brightest sources of the whole program.

### Notebooks

- `notebooks/photometry_trending.ipynb` runs the same functions
  interactively, with sliders for filter, SCA and box (needs `ipywidgets`).
  Set `PROGRAM_DIR` in its Settings cell.
- `notebooks/sca_trending.ipynb` is a separate, simpler look: per SCA and
  filter, the mean offset of each exposure from each source's median over
  all detections, and a per-SCA slope in mmag/day. Set `CATALOG_DIR` and
  `PROGRAM` in its first code cell.

---

## `roman-sky`: where every program points on the sky

Walks every program folder in a `roman-phot` output root and puts them all on
one all-sky map, in equatorial, galactic and ecliptic coordinates. The
galactic plane (with |b| = 10° lines), the ecliptic and the edges of the
Roman continuous viewing zones (|ecliptic latitude| = 54°) are always drawn.
It reads only the CSVs `roman-phot` already wrote (no MAST) and takes
seconds.

```bash
roman-sky /data/phot                          # -> /data/phot/analysis/sky/
roman-sky /data/phot --programs 1043,1062     # only some programs
roman-sky /data/phot --bin-deg 5              # coarser fields
roman-sky /data/phot --positions v1           # skip the source tables (faster, less exact)
```

| Option | Default | What it means |
| --- | --- | --- |
| `ROOT` | `$ROMAN_PHOT_OUTPUT_ROOT`, else `output_root` from `config.ini` | The `roman-phot` output root, holding one folder per program |
| `--programs` | all | Programs to include, e.g. `1043,1062` |
| `--bin-deg` | 2.0 | An exposure joins a field when it is within this many degrees of the field's first exposure |
| `--positions` | `sources` | `sources`: centre and range from each exposure's source table (V1 without one). `v1`: the V1 pointing only |
| `--frames` | all three | PNG maps to draw, from `equatorial,galactic,ecliptic` |
| `--no-html` | | Skip the interactive map |
| `--no-labels` | | No program numbers on the PNGs |
| `--out-dir` | `ROOT/analysis/sky` | Output folder |
| `--name` | `sky` | File prefix |
| `--title` | ROOT folder name | Plot title |

Each program's exposures are grouped into fields, greedily in time order.
Each field is one marker. A program is a color plus a marker shape (8
colors × 9 shapes), and marker area grows with the number of exposures.
Positions come from each exposure's source table (`*_point_sources.csv`,
else `*_sources.csv` / `*_extended_sources.csv`): field centre = median
source position, RA/Dec range = min/max of the sources. Exposures without one
fall back to the V1 pointing in `*_metadata.csv`, which is 0.46–0.66° from
the WFI centre on real data and gives no range.

### Outputs

| File | What it shows |
| --- | --- |
| `sky_equatorial.png`, `sky_galactic.png`, `sky_ecliptic.png` | Mollweide maps, east to the left, programs labelled at their biggest field (programs sharing a spot share one label) |
| `sky_map.html` | Interactive map: switch frame and projection (Mollweide, Aitoff, globe), zoom, hover a field for its range, filters, passes and dates, click legend entries to hide programs, load a CSV with `ra`, `dec` (and optional `name`) columns as an overlay |
| `sky_exposures.csv` | One row per exposure: centre, RA/Dec range, radius, galactic and ecliptic coordinates, V1 pointing, filter, time, `pos_from` (which table, or `v1`) |
| `sky_fields.csv` | One row per field: centre, range, in-CVZ flag, exposures, visits, filters, passes, first/last time |
| `sky_programs.csv` | One row per program: fields, exposures, filters, dates, fraction in the CVZ, closest approach to the galactic plane |

On 2026-10-07: 6 programs (1022, 1031, 1043, 1054, 1055, 1062), 27
exposures, 3 s; 9 exposures had no source table and were placed by V1.
In PR #73, 4060 MAST exposures from 20 programs mapped in 1.8 s.

### Things to know

- The HTML loads plotly.js from its CDN, so opening it needs internet
  access.
- Symbols are given in program-number order, so adding a program can change
  other programs' symbols. Above 72 programs they repeat (with a warning).
- A survey strip comes out as a chain of fields (1022 shows as 16 markers).
- Every exposure folder is included, whatever its filter.
- Ecliptic coordinates are astropy's barycentric true ecliptic, the same
  frame as `roman-phot`'s `ecl_lat_deg`.

---

## `roman-background`: WFI sky background vs pitch and roll

Reads the background maps `roman-phot` wrote for every exposure of the given
programs (`*_mosaic_data.npz`, plus pitch/roll from `*_metadata.csv` and the
MJy/sr sky and predictions from `*_summary.csv`) and plots the background vs
pitch and roll. No MAST. Per SCA the value is the biweight location of the
fitted background map; per exposure, the median over SCAs. When the outputs
have the zodipy / rbt columns, two more rows show measured / predicted sky.
Repeats at one pointing count once (the last exposure).

**Updating.** Each run reads only exposures that are new, or whose
metadata CSV, mosaic NPZ or summary CSV changed (size or modification time,
e.g. after a `roman-phot` re-run), since the last run. The rest come from a
cache next to the CSV. Exposures whose folder is gone are dropped. The PNGs
and CSV are then redrawn from the whole set. When nothing changed and the
outputs exist, nothing is written. So after new data come in, just run the
same command again.

```bash
export ROMAN_PHOT_OUTPUT_ROOT=/data/phot          # or pass --base-path
roman-background                                   # default programs, reads only what is new
roman-background --programs all                    # every program folder under --base-path
roman-background --dry-run                         # what is new / changed / removed; reads nothing
roman-background --refresh                         # re-read every exposure
roman-background --replot --linear-y               # redraw without new data
```

| Option | Default | What it means |
| --- | --- | --- |
| `--programs` | 01020 01022 01043 01062 01087 01086 01084 | Program folders under `--base-path`; `all` = every folder whose name is a number |
| `--base-path` | `$ROMAN_PHOT_OUTPUT_ROOT`, else the current folder | The `roman-phot` output root |
| `--output` | `<base path>/analysis/backgrounds/wfi_bkg_vs_pitch.png` | Scatter figure; the heatmaps go next to it (`*_heatmaps.png`) |
| `--data` | `--output` with `.csv` | The per-SCA rows the figures are drawn from |
| `--cache` | `<data name>_cache.parquet` next to the CSV | Every exposure read so far (all of them, not just the plotted ones), with each one's file sizes and times |
| `--refresh` | | Ignore the cache and read everything again |
| `--replot` | | Redraw even when nothing is new (after a code change, say) |
| `--dry-run` | | Only list what a run would read; writes nothing |
| `--workers` | 8 | Threads for the file checks and reads (S3 mounts: each file is a round trip) |
| `--linear-y` | | Linear background axis (default log) |

### Outputs

| File | What it shows |
| --- | --- |
| `wfi_bkg_vs_pitch.png` | Background (DN/s/pix) vs pitch and roll; measured / zodipy and measured / rbt rows when available. Colour = filter, marker = program |
| `wfi_bkg_vs_pitch_heatmaps.png` | Per filter, median per 1° pitch × roll cell, same quantities |
| `wfi_bkg_vs_pitch.csv` | One row per plotted exposure and SCA (biweight, scale, MJy/sr sky, predictions, ratios, pointing) |
| `wfi_bkg_vs_pitch_cache.parquet` | The cache (needs `pyarrow`) |

### Things to know

- The terminal shows per program how many exposures were new, changed,
  removed or taken from the cache, and the new labels.
- Exposures that can't be read (no NPZ, say) are tried again only when one
  of their files changes; they show as `unreadable`.
- Programs left out of `--programs` stay in the cache, so adding them back
  later doesn't re-read them.
- The cache records the base path; another `--base-path` means everything
  is read once again.
- "Nothing new" also needs the same programs, output paths and
  `--linear-y` as last time; otherwise the figures are redrawn from the cache.
- Plot code changes don't count as new data: use `--replot`.

---

## `roman-stars`: every good star in the whole output tree

`roman-catalog` works on one program. `roman-stars` sweeps every program in a
`roman-phot` output root. It keeps the stellar detections with clean
photometry and cross-matches them on the sky across all exposures and
programs. It then adds Gaia DR3, 2MASS, Pan-STARRS1 and AllWISE through Gaia,
and draws the plots that show what kind of stars Roman has observed. Use it
for colour-magnitude diagrams of everything so far, colour terms against
Gaia, 2MASS and PS1, zeropoint checks between programs and detectors, and a
first list of variable stars.

```bash
roman-stars /data/phot                          # -> /data/phot/analysis/stars/
roman-stars /data/phot --programs 1043,1062 --filters F062,F158,F213
roman-stars /data/phot --workers 16 --min-snr 20 --out-dir /data/phot/analysis/stars_snr20
roman-stars /data/phot --no-gaia                # no network at all
roman-stars /data/phot --only cmd,gaia,tmass    # only some plots

# big roots: read on SLURM (one array task per --chunk exposures), then match
N=$(roman-stars /data/phot --count)             # tasks needed (uncached exposures / --chunk 50)
J=$(sbatch --parsable --array=0-$((N-1)) slurm/run_tool.sbatch roman-stars /data/phot --slurm-array)
sbatch --dependency=afterany:$J --mem=100G --cpus-per-task=16 \
    slurm/run_tool.sbatch roman-stars /data/phot --workers 16     # matching, Gaia, plots
```

The array tasks write `analysis/stars/cache/parts/part_*.npz`; the final run
reads them as if they were its own cache. A failed task is repaired by running
`--count` again and re-submitting (only uncached exposures are counted).

### Which detections count as good stars

Each detection is cut once, under the first test it fails. The counts go to
`stars_cuts.json` and to the `cut_*` columns of `stars_exposures.csv`.

| Cut | Default | What it means |
| --- | --- | --- |
| catalog | point sources + bright stars | `*_point_sources.csv` and `*_bright_stars.csv`, class `point`. Extended sources and artifacts are never read |
| `not_epsf` | | `flux_method` must be `psf` (ePSF magnitude; aperture rows are fits that failed) |
| `psf_failed`, `psf_extrapolated` | | ePSF fit failed, or more than 90 % of the PSF was masked (saturated stars beyond that read ~0.15 mag faint) |
| `psf_flag` | only `unmeasured` allowed | `size_locus`, `pair`, ...: off the stellar locus or blended |
| `ext_flag` | | any extended-source flag |
| `bs_neighbour` | dropped (`--keep-bs-neighbours`) | sits in a bright star's halo |
| `edge` | `--edge 10` px | from the SCA edge |
| `snr` | `--min-snr 10` | ePSF SNR (`snr_psf`) |
| `chi2r` | off (`--max-chi2r`) | ePSF fit chi²/dof; bright stars run high, so no cut by default |
| `saturated` | kept (`--no-saturated`) | saturated core (> 20 % of the PSF masked, fitted on the wings). Kept, counted in `{f}_nsat` and drawn in a separate colour in the comparison plots |
| `zp_fallback` | kept (`--no-zp-fallback`) | SCAs where roman-phot used its `zp_ab = 27.5` placeholder. Their magnitudes are not calibrated. A warning is printed and the plot titles say so |
| `crowded` | kept (`--no-crowded`) | SCAs with `crowd_frac > 0.1` (M13) |

`--max-err` (0.05) is not a detection cut. It is the error on a star's mean
magnitude that the plots and offset tables need.

### How it works

1. **Find.** Every `<program>/exposures/<label>/` folder under ROOT with a
   summary and a star catalog. `--programs`, `--filters`, `--after`,
   `--before` narrow it. Listing and file stats use `--io-threads` threads,
   because on S3 or network mounts they wait on latency.
2. **Read.** `--workers` processes read the exposures, only the columns
   needed, and apply the cuts. Each program's kept detections go to
   `OUT/cache/det_<program>.npz`, keyed on the cuts and on each file's size
   and mtime. A re-run only re-reads exposures that changed or are new.
   Changing a cut re-reads everything.
3. **Match.** The sky is cut into `--cell-deg` (0.5°) cells. Each cell also
   gets the detections within 1" of its edge, and the cells are matched in
   `--workers` processes. The matcher is roman-catalog's: exposures are
   added one at a time against the running mean positions, with at most one
   detection per star per exposure and `--match-radius` 0.25". A star
   belongs to the cell its mean position falls in. A synthetic test with
   stars on cell edges, on the RA wrap and at the pole recovers every star
   once, with the same result for 1 and 4 workers.
4. **Mean magnitudes.** For each star and filter, the inverse-variance mean
   is taken in flux. `{f}_rms` and `{f}_chi2r` are measured on relative
   photometry. Each exposure × SCA first gets an offset: the median
   difference from the star means, over its unsaturated stars with errors <
   0.02 seen at least 3 times. That offset is removed, so settling or ice
   changes do not make every star look variable. The offsets go to
   `stars_exposures.csv` (`rel_zp_offset`). The means are not changed.
5. **Gaia.** Gaia DR3 cones are queried per 0.3° cell (roman-catalog's
   `gaia_for_positions`, cached in `OUT/cache/gaia_cones/`) in
   `--gaia-workers` threads. Positions are moved to each cell's median
   observation epoch and matched within `--gaia-radius` 0.3". The cones
   come from MAST, as in roman-catalog. If MAST fails in this environment
   they come from the ESA Gaia archive (`--gaia-source auto|mast|esa`).
   Older astroquery releases send MAST's Gaia query to the wrong catalog.
6. **Through Gaia.** The matched source_ids are uploaded to the Gaia archive
   (TAP, as roman-seds does, cached in `OUT/cache/gaia_archive/`). This adds
   BP/RP, parallax, proper motion, RUWE, GSP-Phot Teff/logg/[M/H]/A_G/
   distance, and 2MASS, PS1 and AllWISE from Gaia's best-neighbour tables
   (`--surveys`). 2MASS bands count only with `ph_qual` A or B and an error
   below 0.1. They are converted to AB (J +0.91, H +1.39, Ks +1.85).

### Outputs (`ROOT/analysis/stars/`)

| File | What it shows |
| --- | --- |
| `stars_catalog.csv` | One row per star: `roman_source_id` (`ROMANSTAR Jhhmmss.ss+ddmmss.s`), position, galactic l/b, `n_det`, `n_exp`, `programs` (main `program` = the one with most detections), first/last MJD, `zp_fallback`, `crowded`. Per filter `{f}_mag`, `{f}_mag_err`, `{f}_nobs`, `{f}_rms`, `{f}_chi2r`, `{f}_nsat`. Then `gaia_*`, `tmass_*` (+ `tmass_{j,h,ks}_ab`), `ps1_*`, `wise_*`. Column names follow roman-catalog, so `roman-catalog-plots stars_catalog.csv --only cmd,ccd,counts,depth,gaia` works on it too (its `sky` plot grids one field at 0.5′ and runs out of memory on fields far apart) |
| `stars_exposures.csv` | Per exposure: detections read and kept, `cut_*` counts, zp fallback, crowded SCAs, median Roman − Gaia G (stars with BP−RP 0.8–1.2) and Roman − 2MASS (J−Ks 0.4–0.7), relative zeropoint offset and its spread over SCAs |
| `stars_programs.csv` | Per program × filter: exposures, detections, stars, magnitude percentiles, magnitude where errors reach 0.1, Gaia and 2MASS matches, the same two offsets, median galactic latitude |
| `stars_scas.csv` | The offsets per program × filter × SCA: detector-to-detector zeropoint check |
| `stars_color_terms.csv` | Running medians of the comparison plots (filter, reference, unsaturated/saturated, colour, median, N, scatter) |
| `stars_variables.csv` | Stars with ≥ 5 unsaturated detections in a filter, χ²/dof > 10 and rms > 0.05 mag after the exposure offsets |
| `stars_detections.csv` | Only with `--detections`: one row per kept detection with its star ID (large) |
| `stars_cuts.json` | Cuts used, detections read/kept, removals per cut |
| `stars_cmd.png` | Hess diagrams of adjacent filter pairs, all stars |
| `stars_cmd_programs.png` | One Hess diagram per program, its best-covered pair, with its galactic latitude |
| `stars_gaia_cmd.png` | Gaia G vs BP−RP, absolute M_G (ϖ/σ > 5, RUWE < 1.4), Kiel diagram (GSP-Phot), GSP-Phot distances per program |
| `stars_vs_gaia.png` | Roman − G vs BP−RP per filter, unsaturated (density) and saturated cores (dots), running medians |
| `stars_vs_2mass.png` | Roman − 2MASS (AB) vs J−Ks: F106/F129 − J, F146/F158/F184 − H, F213 − Ks |
| `stars_vs_ps1.png` | Roman − PS1 vs g−i: F062 − r, F087 − z, F106 − y |
| `stars_teff.png` | Roman colours vs GSP-Phot Teff (no dereddening) |
| `stars_counts.png` | Magnitude histograms per filter, all and per program |
| `stars_repeat.png` | rms of a star's detections vs magnitude, with the median quoted error of one detection |
| `stars_sky.png` | Galactic Mollweide, one colour per program |

### Real example (2026-10-21)

The test tree was 1043 EP3 (SCAs 1 and 10, 4 passes × F062/F158/F184/F213 ×
4 exposures = 52 exposures) plus 1062 EP1 F158 (4 exposures). These are
older roman-phot outputs that still use the zp_ab = 27.5 placeholder.

- 259,386 detections read, 237,624 kept (bright-star neighbours 7,569, psf
  flags 6,151, edge 4,311, ePSF > 90 % masked 2,554), 11,228 stars.
- Gaia 1,636 matches; 2MASS 614, PS1 1,480, AllWISE 488.
- Time: 36 s from scratch with 4 processes, 5 s from the cache. Reading
  56 exposures took 1–2 s and matching 1 s; the rest is the Gaia
  network calls.
- Roman − Gaia G at BP−RP ≈ 1 is +1.6 to +2.3 mag. That is the 27.5
  placeholder (PR #39 found +2.1–2.3 on 1062).
- `stars_scas.csv` shows SCA 10 0.09–0.12 mag fainter than SCA 1 in all four
  filters (same placeholder zp on both). In F062 that splits the
  Roman − Gaia and Roman − PS1 diagrams into two parallel sequences.
- Relative offsets: the first F062 exposure of a pass is +60, −27, +58 and
  +149 mmag in passes 1–4 (exposures 2–4: −7 to −25 mmag). This is the
  known settling exposure (roman-trend `--drop-exposures F062:1`).
- Repeatability floor for bright stars: 10–12 mmag in F158/F184/F213, but
  ~35 mmag in F062 even after the exposure offsets (20–30 mmag in settled
  exposures, 60–75 in exposure 1). So most F062 "variables" (527 of
  577) are this, not real variables.

### Things to know

- **Memory**: about 45 bytes per kept detection stay in the main process
  (positions, magnitudes, flags, the star index). 10⁸ detections (M13's
  hundreds of crowded exposures) is ~4.5 GB; use `--programs`,
  `--filters` or `--min-snr` to cut it down on a small machine. At most two
  cells per worker are queued, so matching adds little on top of that.
- `--workers` processes each import numpy/pandas (~100 MB each). Catalogs are
  read in 500k-row chunks (the 1028 point-source CSVs are 5+ GB; reading them
  whole killed a 15 GB login node), so one reader needs ~1 GB at most.
- Only `exposures/<label>/` folders whose filter is F062–F213 are read.
  GRISM/PRISM/dark folders and `mosaic_phot/` are skipped.
- Cross-program matching assumes the WCS of both programs is good. A
  program with a bad WCS splits stars into doubles; its `gaia_n` and
  `gaia_dmag` in `stars_exposures.csv` show it.
- The Gaia archive prints astroquery `INFO: Query finished` lines; they are
  harmless.
- Not dereddened: the Teff and absolute-magnitude plots include extinction
  (GSP-Phot `gaia_ag` / `gaia_ebpminrp` are in the catalog).

---

## `roman-ext-vet`: flag extended-source artifacts across exposures

`roman-phot` finds extended sources one exposure at a time, so detector
features, persistence and cosmic-ray debris can pass as galaxies.
`roman-ext-vet` checks every extended detection against the program's
other exposures, using only the CSVs on disk (no MAST streaming).

```bash
roman-ext-vet /data/phot/01062 --list           # which exposures it would use
roman-ext-vet /data/phot/01062                  # -> 01062/analysis/ext_vet/
roman-ext-vet /data/phot/01062 --filter F106,F158   # only these filters
```

It needs at least two exposures. Per exposure it reads
`extended_sources.csv`, `point_sources.csv`, `bright_stars.csv`,
`artifacts.csv` and `metadata.csv` (for the time order).

| Verdict | What it means |
| --- | --- |
| `detector` | The same SCA pixel (≤ 0.3 px) has an extended source in ≥ 3 exposures at ≥ 2 sky positions, equally bright (≤ 0.5 mag) wherever one filter saw it twice: it follows the detector |
| `persistence` | A star brighter than mag 19 sat on this pixel (≤ 2 px, +1 px per mag brighter than 17, up to 6 px) in one of the previous 3 exposures (≤ 2 h), at a different sky position |
| `screened` | Nothing real nearby elsewhere, but `roman-phot` put it in the artifact table (bright-star spike/halo piece, or sharper than the PSF; within 1") in another exposure: it escaped the screen here |
| `transient` | A same-filter exposure covers the position and has nothing within 1", and the source is brighter than the magnitude where same-filter repeats recover ≥ 99 % of sources |
| `unseen_faint` | As `transient`, but fainter than that limit (a near-threshold miss) |
| `blend_split` | Nothing within 1" elsewhere, but inside the bounding box of a larger extended detection there: the deblender split this blend in one exposure only (it does so even between identical repeats) |
| `confirmed` | Detected again at the same sky position on different pixels |
| `same_pixel` | Detected again, but only on the same pixels: undithered repeats can't separate sky from detector |
| `single` | No other exposure covers the position |

Coverage comes from a cubic sky→pixel map fitted per exposure and SCA to its
point sources, so chip gaps, edges and failed SCAs count as not covered.
(Until 2026-10-17, positions more than 0.1° from the middle of an SCA's
point sources counted as not covered even when they were on the SCA; on
WFI14 of 1062 that middle sat 0.04° from the SCA centre. Fixing it turned
504 of 461,852 detections of 1062 plan 1 from `single` to `same_pixel`.
`roman-zoo-force` and `roman-catalog-force` use the same maps.) The
log also says how many hotspots and persistence hits to expect by chance (the
same search with each pointing group's pixels shifted by 20–80 px).

### Options

| Option | Default | What it means |
| --- | --- | --- |
| `--filter` | all | Filters to use |
| `--match-radius` | 0.3" | Sky match radius (grows to half the semimajor axis for big sources) |
| `--min-shift` | 3 px | A revisit counts as different pixels beyond this shift |
| `--edge-margin` | 16 px | Positions this close to an SCA edge count as not covered |
| `--miss-radius` | 1" | A miss needs nothing detected within this radius |
| `--recovery` | 0.99 | Transients only brighter than the magnitude where same-filter repeats recover this fraction |
| `--det-radius` | 0.3 px | Pixel radius of a detector hotspot |
| `--min-exp`, `--min-sky` | 3, 2 | Exposures and separate sky positions a hotspot must span |
| `--max-dmag` | 0.5 | Same-filter magnitudes at different sky positions must agree this well |
| `--persist-radius` | 2 px | Persistence match radius (grows for bright stars) |
| `--persist-star-mag` | 19 | Only stars brighter than this leave persistence |
| `--persist-window`, `--persist-max-prev` | 120 min, 3 | How far back, and how many earlier exposures, to look |
| `--out-dir`, `--name` | `PATH/analysis/ext_vet`, program | Output folder and prefix |
| `--no-plot` | | Skip the detector PNG |

### Outputs (`analysis/ext_vet/`)

- `{prog}_ext_vet.csv`: one row per extended detection, with its verdict and
  the revisit counts behind it.
- `{prog}_ext_vet_hotspots.csv`: detector-fixed pixel clusters.
- `{prog}_ext_vet_exposures.csv`: verdict counts, transient magnitude limit,
  map quality.
- `{prog}_ext_vet_detector.png`: the flagged detections on the 18 SCAs.

`roman-zoo-force` and `roman-zoo-align` look in `analysis/ext_vet/` by
default; with a non-default `--out-dir`, pass `--vet PATH` to them.

On 1062 F158, 4 exposures over 2 pointings (2026-10-01): 18,301 extended
detections vetted in 2 s, 80 % `confirmed` on the other pointing. The 6
`transient`s, checked with `roman-zoo-force`, were all faint halo pieces next
to bright neighbours, present in the other exposure too
([workflows/zoo-artifacts.md](../workflows/zoo-artifacts.md)).

### Things to know

- **Only a dither separates sky from detector.** Repeats at one pointing (in
  any filter) land on the same pixels to ~0.2 px, so what they share ends up
  `same_pixel`. The tool warns when no exposure sees a position on different
  pixels, and when there are no same-filter repeats (no transient check).

---

## `roman-zoo-force`: forced cutouts wherever a source is covered

`roman-phot` cuts zoo stamps only where it detected a source, so a galaxy
seen in F062 but not in F158 has no F158 tile. `roman-zoo-force` works from
the `roman-ext-vet` CSV, or from `roman-phot`'s own labels with
`--classification` (see [below](#zoo-of-one-classification---classification)):

1. It picks targets: by default the brightest 100 whose detections are all
   `confirmed`, `same_pixel`, `blend_split`, `single` or `unseen_faint`.
   Detections flagged `edge`, `multi`, `fragment` or `on_spike` by
   `roman-phot` are ignored. Detections within 0.5" of a brighter target
   join it (no chaining).
2. It finds every exposure and SCA that covers each target.
3. It re-streams **only those SCA files** from MAST.
4. At each target position, detected or not, it cuts a stamp and measures a
   forced 0.5" aperture flux with a 1.5–2.5" background annulus. This is a
   core flux for "is anything there", not a total.
5. It reports the fraction of the aperture that the pipeline DQ flags as
   `JUMP_DET` (cosmic ray), `PERSISTENCE`, `HOT`, `WARM`, saturated or
   unusable.
6. Exposures are split into fields by pointing (as `roman-zoo-align` does),
   and each field gets its own stamp files, zoo pages and difference zoos.

```bash
roman-zoo-force /data/phot/01062 --plan                     # targets and the SCA files it would stream
roman-zoo-force /data/phot/01062 --n-objects 100            # -> 01062/analysis/forced/
roman-zoo-force /data/phot/01062 --verdicts transient       # look at what ext-vet flagged
roman-zoo-force /data/phot/01062 --verdicts transient --lightcurves   # + forced flux vs time per target
roman-zoo-force /data/phot/01062 --target-filter F062 --filter F062,F158   # F062 targets, F062+F158 cutouts
roman-zoo-force /data/phot/01062 --classification pair --execution-plan 1 --n-objects 0   # every "pair" of plan 1
```

| Option | Default | What it means |
| --- | --- | --- |
| `--vet` | `auto` | The `roman-ext-vet` CSV (`auto` = `PROGRAM_DIR/analysis/ext_vet/`) |
| `--verdicts` | `confirmed,same_pixel,blend_split,single,unseen_faint` | Keep targets whose detections all have one of these verdicts |
| `--classification` | | Pick targets by `roman-phot`'s label instead of the ext-vet verdict (below); no ext-vet CSV needed |
| `--execution-plan`, `--pass` | all | Only exposures of this execution plan / pass, for targets and cutouts |
| `--n-objects` | 100 | Brightest N targets (0 = all) |
| `--exclude-flags` | `edge,multi,fragment,on_spike` | Ignore detections with these `roman-phot` `ext_flag` values |
| `--target-filter` | all | Pick targets from detections in these filters only |
| `--filter` | all | Only cut from exposures in these filters |
| `--plan` | | Print targets and the SCA files that would be streamed, then stop |
| `--stamp-hw` | 32 px | Stamp half-width |
| `--aper` | 0.5" | Forced aperture radius |
| `--annulus IN OUT` | 1.5 2.5" | Background annulus |
| `--detect-radius` | 0.5" | A catalog entry this close counts as "detected" |
| `--workers` | 8 | Parallel SCA downloads (threads sharing one MAST login, ~0.2 GB each) |
| `--server` | | MAST server, as `roman-phot` |
| `--out-dir` | `PROGRAM_DIR/analysis/forced` | Output folder |
| `--rows-per-page` | 25 | Targets per zoo page |
| `--grid-hw` | 12 px | `--classification` zoo: tile half-width (the centre of the stamp) |
| `--no-plot`, `--no-diff` | | Skip the zoo pages / the difference zoos |
| `--lightcurves` | off | Also plot forced flux vs time, one panel per target, most variable first |
| `--field-split-deg` | 0.35° | Exposures whose pointings differ by more than this are separate fields |
| `--diff-tile` | 64 px | Difference-zoo tile size |
| `--register` | `sca` | Difference zoos: remove the leftover offset per SCA pair, per tile, or not at all (`none`); as `roman-zoo-align` |

### Outputs (`analysis/forced/`)

```
{prog}_forced.csv                                   one row per target × covering exposure
{prog}_forced_targets.csv                           one row per target (+ var_* columns, below)
fieldNN/{prog}_fieldNN_forced_zoo_pNN.png           rows = targets, columns = exposures by filter
fieldNN/{prog}_fieldNN_lightcurves_pNN.png          forced flux vs time (--lightcurves)
fieldNN/{exp_label}_forced_stamps.fits              per exposure, in the roman-phot zoo-stamps layout
fieldNN/diff/{filter}_{later}_minus_{earliest}.png  same-filter difference zoos
```

**Is it variable?** `{prog}_forced_targets.csv` ranks change between
exposures. For each target it takes every pair of *clean* exposures in the
same filter (status `ok`, no `JUMP_DET` pixel in the aperture) and keeps the
largest flux rise in units of the combined error:

| Column | What it means |
| --- | --- |
| `var_sigma` | Largest same-filter change, (F_hi − F_lo) / √(σ_lo² + σ_hi²); NaN when no filter has two clean exposures |
| `var_dflux` | That change, MJy/sr · pix |
| `var_filter`, `var_exp_lo`, `var_exp_hi` | The filter and the fainter / brighter exposure |
| `n_clean` | Clean exposures of this target |

A real transient shows about zero flux in one exposure and a clear detection
in another (`var_sigma` ≳ 5). A galaxy, or a halo the deblender split
differently, has the same flux in both (`var_sigma` ≈ 0–2). Errors are the
aperture photometry errors alone, so registration and PSF changes add some
scatter on bright sources: check the stamps before believing a candidate.
The light curves (`--lightcurves`) show the same thing over time: filled =
in that exposure's catalog, hollow = forced only, `J` = cosmic ray in the
aperture (left out of `var_sigma`), grey x = not `ok`. With a few
exposures over hours, as in 01062, they add little to the strip and
difference zoos; they are for programs with many epochs over weeks.

- `{prog}_forced.csv` holds `status` (`ok`, `edge`, `masked` = more than
  half the aperture bad, `off` = outside the SCA, or `stream_failed`), the
  forced flux, SNR and mag, `detected` (a catalog entry within
  `--detect-radius`), and the DQ fractions.
- `{prog}_forced_targets.csv` adds per target: exposures covering it,
  detected in, and forced SNR ≥ 5 where not detected.
- `{prog}_forced.csv` also has `phot_class`: what `roman-phot` called the
  nearest catalog entry within `--detect-radius` in that exposure, as
  `class` or `class:flag` (`point:pair`, `extended:star_blend`,
  `artifact:too_sharp`, `bright_star`, ...; empty = nothing there).
- In the zoo pages each row has one stretch, so a non-detection looks as
  empty as it is. Corner marks: `f` forced (not in the catalogs), `J`
  cosmic-ray jump pixels in the aperture, `P` persistence flag, and with
  `--classification` `c` = given that label in this exposure.

### Zoo of one classification (`--classification`)

`roman-phot` labels every row it keeps or moves: its class, and a flag that
says why. `--classification` picks the targets by those labels, from all
four `roman-phot` catalogs (point sources, bright stars, extended sources,
artifacts) of the program, or of one execution plan or pass. A target is a
sky position that got the label in at least one exposure (detections within
0.5" merge, brightest first, as above). You can give several labels,
comma-separated.

| Label | Where it is set | What it means |
| --- | --- | --- |
| `extended`, `point`, `bright_star`, `artifact` | class | every row of that class |
| `pair` | psf_flag on a point source | was extended; two PSFs fit much better than one smooth ellipse (a close double) |
| `size_locus` | psf_flag on a point source | was extended; no bigger than the stars in a large window |
| `unmeasured` | psf_flag on a point source | the ePSF fit didn't run or failed |
| `star_fan`, `streak`, `masked_border`, `no_core`, `spike_ray` | psf_flag on an artifact | screened out of the extended list (bright-star fan, trail, cut by the mask, no core, on a spike ray) |
| `too_sharp` | psf_flag on an artifact | sharper than the PSF (cosmic ray, hot pixel) |
| `edge`, `multi`, `star_blend`, `masked`, `on_spike`, `fragment` | ext_flag on an extended source | kept extended but flagged |

Besides the usual outputs it writes `{prog}_{labels}_zoo_pNN.png` (400 per
page): one tile per target, brightest first, cut from the exposure where it
got the label. Tiles are the central 25 px of the stamp (`--grid-hw 12`),
in `roman-phot`'s zoo style and labelled with target id, filter and AB mag.
The output folder is `analysis/forced_{labels}[_planEE][_passAAA]/`, so it
doesn't overwrite the default run. `{prog}_forced_targets.csv` gets
`n_det_class`, `n_exp_class` (detections and exposures with the label),
`classes`, and `src_exp`/`src_sca` (where the zoo tile comes from) instead
of the ext-vet columns.

On 1062 plan 1 (12 exposures, 6 per pointing, 4 filters; 2026-10-17):
81 `pair` detections → 31 targets, 108 SCA files, about 11 minutes with
8 threads. Most of the bright ones are close doubles, the same in every
exposure. No target was called `pair` in all 6 exposures that cover it;
elsewhere the same source was `extended`, `bright_star`, `point` or
`artifact`. Two faint ones look like detector features, but the six
exposures share one pointing, so sky and detector can't be told apart: two
identical dots on the same WFI09 pixels in every filter (one pixel flagged
`HOT` and `PERSISTENCE` in the F106/F129 files only), and a regular grid of
faint spots on WFI14.
Artifact rows have no `mag_ab`: theirs comes from the segment flux and the
SCA's `zp_ab`.

### Things to know

- **Cost** follows the number of distinct SCA files, not targets: the
  brightest targets are spread over the focal plane. Each file takes about
  5 s to get a MAST signed URL plus the download, and the work is
  network-bound. A file that fails is retried with backoff, then marked
  `stream_failed`. On 2026-09-30, 110 files took 334 s with 8 threads; on
  2026-10-01, 20 targets needed 8 files and took 49 s.
- **`roman-zoo-align --forced` does not find these stamps** since they moved
  into `fieldNN/` (2026-10-01): it looks only in `analysis/forced/`. To use
  it, link them up one level first:
  `ln -s fieldNN/*_forced_stamps.fits /data/phot/01062/analysis/forced/`
  (from inside `analysis/forced/`). The forced difference zoos above don't
  need it.

---

## `roman-zoo-align`: the same objects in the same tiles, every exposure

`roman-zoo-align` reads the zoo-stamp files of every exposure of a program
(or the forced stamps), picks a reference exposure, and cross-matches its
brightest sources in every other exposure by RA/Dec. Each source gets a fixed
grid slot, so tile (r, c) is the same object in every PNG: blink them, or
make a GIF, to hunt for variability. Same-filter repeats also get
**difference** zoos (later minus earliest). Each later stamp is reprojected
onto the earlier stamp's pixels through its WCS, which removes a roll change
between passes. The small offset left over is then measured by
cross-correlation and removed.

```bash
# --nexus-dir is the roman-phot output root (the folder that holds 01062/);
# it defaults to $ROMAN_PHOT_OUTPUT_ROOT
roman-zoo-align --program 1062 --nexus-dir /data/phot --list         # exposures and fields
roman-zoo-align --program 1062 --nexus-dir /data/phot                # aligned + difference zoos
roman-zoo-align --program 1062 --nexus-dir /data/phot --forced       # from roman-zoo-force (see its caveat)
roman-zoo-align --program 1062 --nexus-dir /data/phot --drop-artifacts --n-objects 200
```

**`--nexus-dir` defaults to `$ROMAN_PHOT_OUTPUT_ROOT`.** Pass it when
that is not set.

**The input stamps are off by default.** `roman-phot` writes
`{exp_label}_zoo_stamps.fits` (~300 MB per exposure) only with
`--zoo-stamps-fits`, and only when the zoo and image mosaics are on (no
`--no-zoo`, no `--no-image-mosaic`). Without them, use `roman-zoo-force`,
which cuts its own stamps from MAST.

- Exposures are grouped into **fields** by pointing (`--field-split-deg`,
  0.35°, from the V1 pointing in each `metadata.csv`). Each field has its
  own reference (`--reference`, 1-based by start time, default 1) and grid.
- If `roman-ext-vet` has run, flagged tiles get a corner letter: **D**
  detector, **P** persistence, **S** screened, **T** transient.
  `--drop-artifacts` leaves all four out of the reference anchors.
  `--vet none` turns the marks off.
- Inputs: `exposures/*/*_zoo_stamps.fits`, or with `--forced`
  `analysis/forced/*_forced_stamps.fits`, plus each exposure's
  `metadata.csv` for the pointing.

Outputs (`analysis/zoos/` or `analysis/zoos_forced/`):

```
fieldNN/png/{exp_label}_aligned_zoo.png
fieldNN/diff/{filter}_{later}_minus_{earliest}.png       same-filter repeats
fieldNN/fits/{exp_label}_aligned_zoo.fits                with --save-fits (FITS cube + GRID image)
```

| Option | Default | What it means |
| --- | --- | --- |
| `--program` | required | APT program, e.g. 1062 |
| `--nexus-dir` | `$ROMAN_PHOT_OUTPUT_ROOT` | The `roman-phot` output root |
| `--n-objects` | 400 | Brightest reference sources to track |
| `--tile` | 64 | Output tile size, px |
| `--match-arcsec` | 0.3 | Cross-match radius |
| `--ncols`, `--aspect` | 16:9 | Grid shape |
| `--reference` | 1 | Reference exposure within each field, by start time |
| `--field-split-deg` | 0.35 | Pointing gap that starts a new field |
| `--field`, `--only` | all | Which fields / exposures (1-based) to render |
| `--list` | | Print exposures with their fields, then stop |
| `--forced` | | Use `roman-zoo-force` stamps |
| `--vet` | `auto` | `roman-ext-vet` CSV for the D/P/S/T marks; `none` = off |
| `--drop-artifacts` | | Keep flagged sources out of the anchors |
| `--save-fits` | | Also write aligned FITS |
| `--register sca\|tile\|none` | sca | Difference zoos: remove the residual offset per SCA pair, per tile, or not at all (`--no-register`) |

On 1062 (2026-10-01) the difference zoo between the two passes reprojected
a +4.57° roll with a residual offset of (−0.02, +0.03) px.

Each tile is scaled to its 99.7th percentile above the border sky. This is
the older zoo stretch; `roman-phot`'s own zoo PNGs now scale to the
source's core, so a cosmic ray in the stamp can dim a tile here but not
there.

---

## `roman-zoo-label`: mark galaxies in the zoo and feed it back

`roman-phot` decides star, galaxy or artifact from a handful of numbers
(width against the PSF, concentration against the stellar locus, and the
Fix F/G screens). When it gets one wrong, you see it in the zoo. This tool
lets you say so with a click, and makes `roman-phot` use what you said.

```
roman-phot              writes zoo/{exp}_zoo.html (every run with the zoo on)
  └─ you click stamps   -> {exp}_zoo_labels.csv   (Download, or saved by `serve`)
       ├─ roman-phot --zoo-labels LABELS          these objects, in every later exposure
       └─ roman-zoo-label train LABELS -o M.json  a model of what you called a galaxy
            └─ roman-phot --class-model M.json    flags extended rows it doubts
```

```bash
# Look at an exposure and label it; labels are saved next to each page as you click
roman-zoo-label serve /data/phot --port 8144      # open the printed http://127.0.0.1:8144/... link
# (or open zoo/{exp}_zoo.html straight from disk and use "Download labels")

roman-zoo-label collect /data/phot/01062 -o 01062_labels.csv     # all label files below, newest label wins
roman-zoo-label train /data/phot/01062 -o 01062_f158.json --threshold 0.3   # fit + report
roman-phot --visit-id ... --zoo-labels 01062_labels.csv --class-model 01062_f158.json
```

### The page

One HTML file per exposure, with the stamps inside (about 3.4 kB per
stamp: 17 MB for the 5100 stamps of two 1062 SCAs), so it can be copied
anywhere and opened without a server.
Three tabs: **Extended** (the zoo: what to clean up), **Screened out**
(what the screens removed or hid, and what `--class-model` / `--zoo-labels`
removed: what to rescue) and **Borderline points** (Fix F's `size_locus` /
`pair` demotions, then the points closest to the extended cut: missed
galaxies). Each tab starts in the sensible click mode (artifact on
Extended, galaxy on the other two); keys 1–4 switch to artifact, star,
galaxy or unsure, 0 erases. Hover a stamp for its position, flags and
the classifier's numbers.

| Tab | How many |
| --- | --- |
| Extended | Every extended source of the exposure (not limited by `--zoo-max`, which is for the PNGs) |
| Screened out | Every extended row hidden by an `ext_flag`, plus the 400 highest-SNR rows the screens moved to the artifact table |
| Borderline points | 400 |

Tiles are added 500 at a time as you scroll, so a page with tens of
thousands of stamps still opens quickly; the line under the grid says how
many are shown.

**Right-click a stamp** for "what is this?": the SIMBAD objects at its
position (nearest first, with type, separation and G/J/H magnitudes, each
linked to its SIMBAD page), searched within a quarter of the stamp width
(at least 2″), then once 5× wider (up to 1′) if nothing is there; plus
links that open SIMBAD, NED and Aladin Lite at that position in a new
tab. Esc or a click elsewhere closes it. It needs internet access
(SIMBAD's TAP service answers pages opened from disk too).

Labels live in the browser (localStorage, per exposure) until saved.
**Download labels** writes `{exp_label}_zoo_labels.csv`; **Load labels…**
merges one back in. Under `roman-zoo-label serve` every click is written
to `zoo/{exp_label}_zoo_labels.csv` next to the page (the status line says
where). `serve` listens on 127.0.0.1 only; to label from a laptop, tunnel
the port (`ssh -L 8144:localhost:8144 …`).

Each label row holds the object's exposure, SCA, pixel and sky position,
magnitude, `snr_est`, class and flags, the label and its time, and the
classifier's numbers, so training needs nothing else.

### `--zoo-labels`: the labelled objects themselves

Every detection within 0.3" of a labelled position takes the label's class
before the photometry runs, so it is measured as what it is: galaxy →
extended (Kron flux), star → point (aperture + ePSF), artifact → artifact
table (`psf_flag` `user_label`). `unsure` changes nothing. This works in
any exposure of the same field, not only the one that was labelled, and
does not depend on the model. It needs a WCS good to ~0.3" between
exposures (not true of some early commissioning exposures).

### `train` and `--class-model`: a model of your labels

`train` fits a logistic regression (galaxy against not galaxy) to the
classifier's numbers: `ext_score`, `ext_sig_size`, `ext_sig_conc`,
`concentration`, `ellipticity`, `compactness`, `top2_frac`,
`win_big_excess`. It learns only from labels on **extended** rows, the
rows `--class-model` acts on, and needs at least 10 galaxies and 10
non-galaxies among them. Labels on points and artifacts still count in the
"as run" line and the cut sweep.

```
145 labels: {'galaxy': 95, 'star': 16, 'artifact': 34} from 1 exposure(s), filters F158
  roman-phot as run (extended = galaxy), all labels: galaxies kept 93%, non-galaxies removed 68%, balanced accuracy 80%
  model on the 104 labelled extended sources (88 galaxies, 16 not), the rows --class-model acts on:
    5-fold cross-validated: galaxies kept 91%, non-galaxies removed 88%, balanced accuracy 89%
    on its own training labels: galaxies kept 91%, non-galaxies removed 100%, balanced accuracy 95%
    acts only on rows with snr_est >= 20.3 (the faintest labelled one)
    --threshold   galaxies kept   non-galaxies removed  (cross-validated)
          0.1            100%                    50%
          0.2             98%                    69%
          0.3             95%                    88%
          0.5             91%                    88%
          0.7             82%                   100%
  weights (standardized features; + = more galaxy-like):
    compactness     +1.82
    ...
```

Pick `--threshold` from the table: the share of real galaxies you can
afford to lose against the share of junk removed. `roman-phot
--class-model` then gives every row `p_galaxy` and flags extended rows below
the threshold with `ext_flag` `model_doubt`: they stay in the catalog, and
the Screened tab of the next zoo page shows them, so the next round of
labels can correct the model. `--class-model-action remove` moves them to
the artifact table instead (`psf_flag` `class_model`). The model never
touches rows fainter (lower `snr_est`) than the faintest labelled one, and
warns when used on a filter it was not trained on.

The report also sweeps `--psf-ext-nsigma` and `--conc-ext-nsigma`, the two
existing knobs of the star/galaxy split, over the labelled stars and
galaxies they decide (rows a later screen changed are left out), and prints
the best pair next to the current 2 and 3.

| `train` option | Default | What it means |
| --- | --- | --- |
| `-o JSON` | required | The model; next to it `_report.txt/.json/.png` and `_labels.csv` (every training label with its in-sample and cross-validated `p_galaxy`) |
| `--threshold P` | 0.5 | P(galaxy) below which `--class-model` flags or removes a row |
| `--lam L` | 1 | L2 regularization |

### Real example (1062 F158, exposure 1 of visit 0106201001001005001, WFI01 + WFI10, 2026-10-16)

The page held 1000 extended stamps (the cap at the time; now every
extended source, 4555 here), 148 screened and 400 borderline points. 145 stamps were labelled by eye (by Claude, to test the code; not
science labels): 95 galaxy, 16 star, 34 artifact.

- `--zoo-labels`: all 145 labelled objects came out in the labelled class
  (95 extended, 16 point, 34 artifact). 7 of the galaxies had been point
  sources with `psf_flag` `unmeasured`.
- The **Borderline points** tab is where the misses are: on these two SCAs
  186 point sources carry `psf_flag` `unmeasured` (the width fit failed and
  the concentration test was not trusted), and many of the elongated ones
  are plainly galaxies at mag 24–26.
- A first label set with no non-galaxies on the Extended tab (stars and
  artifacts labelled only on the other tabs) taught the model "bright =
  galaxy": it removed 2375 of 4670 extended rows, mostly real faint
  galaxies. That is why `train` now learns from extended rows only and
  stops at the faintest labelled SNR.
- With 16 non-galaxy labels on the Extended tab (diffuse, noisy patches)
  and `--threshold 0.3`, the model flagged 605 of the 3531 extended rows it
  may act on, mostly mag 24–26. By eye the brightest of them are diffuse,
  low-surface-brightness galaxies: the "patches" labelled as artifacts were
  probably galaxies too. The model learned the labels faithfully. Only
  labels from someone who knows what these are will make it useful.

### Things to know

- **Look before trusting the model.** It reproduces the labels, including
  their mistakes and their selection (which tab, which magnitudes). Check
  the Screened tab of the next page before `--class-model-action remove`.
- **One model per filter** (and probably per program type): concentration
  and the PSF-relative numbers shift with the PSF.
- The labelling page holds every extended source, so it grows with the
  field: 2.4 s and 17 MB on disk for two 1062 SCAs (5100 stamps); a whole
  1062 exposure (~43,000 stamps) would be ~145 MB, which Chromium opens in
  under a second (~200 MB of browser memory, tiles added as you scroll).
  `--no-zoo-html` turns it off. It follows the zoo: no page with
  `--no-zoo` or `--no-image-mosaic`.
- A label is tied to a sky position: if a source moves into another class
  for a good reason later (deeper data), the label still wins. Erase it
  on the page and save again.

## `roman-zoo-trainer`: one labelling app for every program

`roman-zoo-label` works one exposure at a time, and its labels and models
stay with that program. `roman-zoo-trainer` (issue #235) puts every
program in one app. It finds all the `zoo/{exp}_zoo.html` pages roman-phot
wrote under an output root and hands you batches of candidate extended
sources, from the program you pick or from a random one. Every click goes
to one label file. The model is refitted as you go, and roman-phot uses it
by default.

```
roman-phot (any program)  -> <root>/<program>/exposures/<exp>/zoo/<exp>_zoo.html
        │
roman-zoo-trainer serve <root>          one app, all programs
        │  batch of 60 stamps: random program (or the one you pick),
        │  random rows until there is a model, then 70 % "least sure" + 30 % random
        ▼
you click artifact / star / galaxy / unsure  ──►  ~/.roman-mast-tools/zoo/zoo_labels.csv   (one file, append-only)
        │                                                  │
        │  every 25 labels                                 │
        ▼                                                  ▼
refit (roman_zoo_label's logistic model)  ──►  ~/.roman-mast-tools/zoo/class_model.json + report + history.csv
        │
        ▼
roman-phot (default --class-model when the file exists): extended rows it doubts get ext_flag model_doubt
```

```bash
roman-zoo-trainer serve /data/phot                    # all programs under the root; open http://127.0.0.1:8235/
roman-zoo-trainer serve /data/phot --program 1062     # start on one program (the app can switch)
roman-zoo-trainer train                               # refit from the store without the app + learning curve
cp -r ~/.roman-mast-tools/zoo /path/to/shared/      # share it: copy the store folder
```

### The app

| Control | What it does |
| --- | --- |
| Program | `random program` (each program equally likely, whatever its number of exposures) or one program |
| Next batch (N) | 60 new stamps (`--batch`), none labelled before |
| Unlabelled → galaxy, next batch (Enter) | Marks every stamp you didn't click as galaxy, then loads the next batch. Click the artifacts and stars first. |
| 1–4, 0 | What a click marks: artifact, star, galaxy, unsure; 0 erases. Clicking a stamp again with the same label erases it. |
| Refit now | Refit without waiting for the next 25 labels |
| Learning curve | Held-out accuracy against number of labels, and every refit so far |
| model report | The last refit's report (same as `roman-zoo-label train`) |

Each stamp shows the SCA and AB mag, the model's P(galaxy) (bottom right),
and why it was picked: `?` = the model is least sure about it, `r` =
random. Hover for exposure, program, flags and the classifier's numbers.
Each click is saved at once (no Download button).

**What counts as a candidate:** rows of roman-phot's **extended** table,
from the page's Extended and Screened tabs. These are the rows the model
learns from and acts on. `--tables extended,artifact,point` adds the other
tables' rows. Their labels still work with `--zoo-labels`, but the model
ignores them (see `roman-zoo-label train`).

**How batches get picked:** until the store has 10 galaxies and 10
non-galaxies among labelled extended rows, batches are random. After that,
70 % of each batch are the unlabelled rows whose P(galaxy) is closest to
the model's threshold, taken only where the model acts (`snr_est` ≥ its
faintest label). The other 30 % (`--explore`) stay random, so the model
keeps seeing the whole population and not only its own boundary. Each
batch comes from `--pages-per-batch` (2) random exposures. Only 2 pages
stay in memory: a full-exposure page can hold tens of thousands of stamps.

### The store (`~/.roman-mast-tools/zoo/`, or `--store DIR`)

| File | What |
| --- | --- |
| `zoo_labels.csv` | Every click, appended, with the object's exposure, program, SCA, position, mag, flags and the classifier's numbers. The newest label per object wins; an empty label is an erase. Same columns as a page's `*_zoo_labels.csv` (+ `program`, `page`), so `roman-zoo-label train/collect` and `roman-phot --zoo-labels ~/.roman-mast-tools/zoo` read it too. |
| `class_model.json` | The model. roman-phot's default `--class-model` when the store is the default one (or `$ROMAN_ZOO_STORE`) |
| `class_model_report.*`, `class_model_labels.csv` | The last refit's report, plot, per-label predictions |
| `history.csv` | One row per refit: number of labels, cross-validated galaxies kept / non-galaxies removed |
| `learning_curve.png/.json` | From `train` or the app's button |

The store lives outside the repository (default `~/.roman-mast-tools/zoo/`,
or `$ROMAN_ZOO_STORE`). To share the labels, copy or share the store
folder, and point `$ROMAN_ZOO_STORE` or `--store` at the copy. Older per-exposure label files can join
the training with `--labels PATH` (repeatable).

### roman-phot uses it

When `~/.roman-mast-tools/zoo/class_model.json` (or `$ROMAN_ZOO_STORE`'s)
exists and is good enough, roman-phot applies it to every run as if
`--class-model` with that file were given. The run
log says so. `--no-class-model` turns it off for one run; `--class-model
PATH` uses another model. The action stays `flag`: doubted rows stay in the
extended catalog with `ext_flag` `model_doubt` and appear on the zoo page's
Screened tab. The next labelling round can rescue them.
`--class-model-action remove` moves them to the artifact table.
**No model ships with the tools**, so roman-phot output doesn't change
until you train one.

| Option | Default | What it means |
| --- | --- | --- |
| `roots` | the `roman-phot` output root | Output roots, program folders or single `*_zoo.html` pages |
| `--program P` | random | Program to start on |
| `--store DIR` | `~/.roman-mast-tools/zoo` (or `$ROMAN_ZOO_STORE`) | Labels + model folder |
| `--labels PATH` | | Extra label CSVs/folders to learn from (repeatable) |
| `--batch N` | 60 | Stamps per batch |
| `--retrain-every N` | 25 | Refit after N new labels (0 = only with the button) |
| `--explore F` | 0.3 | Random share of a batch once there is a model |
| `--pages-per-batch N` | 2 | Exposures a batch is drawn from |
| `--tables LIST` | extended | Which catalog tables give candidates |
| `--threshold P` | the current model's, else 0.5 | P(galaxy) below which roman-phot doubts a row |
| `--port`, `--host` | 8235, 127.0.0.1 | Tunnel the port (`ssh -L 8235:localhost:8235 …`) to label from a laptop |

### Real check (1062 F158, exposure 1 of visit 0106201001001005001, WFI01 + WFI10, 2026-11-21)

The page held 4670 extended-table rows (4555 on Extended, 115 on Screened).
Claude labelled 300 of them in the app from contact sheets, 6 batches of
60, to test the code. These are not science labels: 263 galaxy, 4 star, 12
artifact, 21 unsure. Artifacts in the extended table are rare (~5 % by
eye: noise blobs, cuts at masked edges, hot-pixel clusters, diffuse
streaks).

- **Refits.** The first model came after 3 batches (10 non-galaxies). From
  batch 4 on, 42 of the 60 stamps were "least sure" picks. With 16
  non-galaxies the model is weak. Cross-validated, it keeps 75–80 % of
  galaxies and removes 56 % of non-galaxies; held out, the learning curve
  climbs from 54 % to 68 % balanced accuracy.
- **roman-phot with that model as the default** (same exposure, run
  again): the catalog has the same rows (4670 extended), plus `p_galaxy`
  and `class_source`. 988 rows (21 %) got `model_doubt`: 97 % of the
  extended sources at mag 18–19, 20 % at mag 22–23. By eye, nearly all of
  them are galaxies (bright spirals among them). The few bright stars
  among the labels taught the model that "big and bright" means "not a
  galaxy". This is why roman-phot now uses the repo model by default only
  when it was fitted on ≥ 50 galaxies and ≥ 50 non-galaxies and keeps ≥ 90 %
  of galaxies (cross-validated). The app shows whether the current model
  passes.
- **Does "least sure first" help?** A simulated labeller on the same
  page took roman-phot's own screens (`ext_flag` multi / on_spike / edge /
  masked / star_blend, 5 %) as the truth, with 6 random seeds and up to
  1200 labels. App batches collected 18 % more of the rare class (71 vs 60
  non-galaxies in 1200 labels). Held-out accuracy was no better: 0.775 vs
  0.775 balanced accuracy. Both level off at ~0.77 after ~250 labels. On
  this truth, the 8 shape numbers limit the model, not the number of
  labels: edges, masks and spikes aren't among the features.


## `roman-phot-batch`: many exposures on SLURM

`roman-phot-batch` runs `roman-phot` over a list of exposures as a SLURM job
array. `slurm/submit.sh` runs one plan → array → report cycle and is what
you normally call. See [`slurm/README.md`](../../slurm/README.md) for setup
(`env.sh`), sizing, continuous mode, reprocessing and monitoring.

| Step | What it does |
| --- | --- |
| `plan` | Find exposures (MAST search flags, `--l2-dir`, `--uri-list` or `--s3-prefix`), drop the ones already done or claimed by an unfinished run, write `manifest.jsonl`. Everything after `--` is passed to `roman-phot` |
| `run` | One array task: exposures `[index × chunk, (index+1) × chunk)` of the manifest |
| `report` | Gather every `{exp_label}_timing.json` into stage statistics and a run index; marks the run finished (`report.done`) |
| `warm-cache` | Compute the STPSF aperture-correction grids once, so array tasks never do |

```bash
export ROMAN_PHOT_ENV=/shared/roman/env.sh            # see slurm/env.sh.example
slurm/submit.sh --visit-id '01062*'                   # plan + array + report, one cycle
slurm/submit.sh --days 2 -- --no-stpsf                # recent data; roman-phot options after --
slurm/submit.sh --l2-dir $ROMAN_PHOT_OUTPUT_ROOT/01024/l2   # local L2 files, no MAST
CHUNK=4 THROTTLE=10 slurm/submit.sh --program 1043 --execution-plan 3   # fewer exposures per task, fewer tasks at once

# The steps by hand:
roman-phot-batch plan --manifest runs/1062/manifest.jsonl --chunk 2 --visit-id '01062*'
roman-phot-batch run --manifest runs/1062/manifest.jsonl --index 0
roman-phot-batch report --output-root $ROMAN_PHOT_OUTPUT_ROOT/01062 --out-dir runs/1062
```

### `plan` options (besides the `roman-mast` search flags)

| Option | Default | What it means |
| --- | --- | --- |
| `--manifest` | required | Manifest to write (`.jsonl`) |
| `--output-root` | `$ROMAN_PHOT_OUTPUT_ROOT`, else `config.ini` | Where `roman-phot` writes |
| `--chunk` | 1 (`submit.sh`: 8) | Exposures per array task; aim for 10–60 min tasks |
| `--days N`, `--start-date DATE` | | Only exposures from the last N days / on or after DATE |
| `--exposures SPEC` | | Exposure numbers to keep (MAST mode), e.g. `1-4` |
| `--l2-dir PATH` | | Local L2 `*_cal.asdf` files instead of MAST (see [data-access.md](data-access.md)) |
| `--uri-list FILE`, `--s3-prefix S3URI` | | A list of S3/local paths, or every `*_cal.asdf` under an anonymous S3 prefix |
| `--reprocess [BEFORE]` | | Redo exposures already done, in place. Bare: all selected; with a UTC time: only those finished before it (re-use the time to resume) |
| `--partial-after HOURS` | 24 | MAST mode: wait until every needed SCA has a file on MAST, but run with what there is once the exposure ended this long ago; `never` waits for ever |
| `--enumerate-products` | off | MAST mode: ask MAST which files it can serve, one SCA per new exposure (cached in `<runs-root>/verified_exposures.json`; ~1.4 s per exposure and it drops rows at random, so off by default) |
| `--verify-all-scas` | off | with `--enumerate-products`: check all 18 SCA files (~1 h for 350 exposures) |
| `--runs-root`, `--stale-hours` | manifest's parent, 24 | Where to look for unfinished runs' claims, and when a claim expires |
| `--limit N` | | Plan at most N exposures (oldest first) |
| `--gaia`, `--snr-threshold` | | Meant to forward these to `roman-phot`; see the problems below |

An exposure is **done** when its `{exp_label}_timing.json` exists (written
last, so a killed task leaves the exposure to be planned again). With
`roman-phot --no-timing`, `{exp_label}_summary.csv` is used instead.

### Outputs

- Per exposure: the usual `roman-phot` folder
  ([roman-phot.md](roman-phot.md#where-the-outputs-go)) plus
  `{exp_label}_timing.json` (per-SCA stages with wall time, CPU time and
  peak memory).
- Per run (the manifest's folder): `manifest.jsonl`, `status/task_NNNNN.json`
  per array task, and from `report`: `timing_report.txt`,
  `timing_stages.csv`, `timing_exposures.csv`, `run_summary.csv` (each
  exposure's summary and metadata rows), `report.done`.

### Known problems (checked 2026-10-07)

- **`plan` always adds `--gaia`** to the `roman-phot` options, so every task
  queries Gaia and draws it on the overlays. The `--gaia` flag of `plan`
  changes nothing; there is no way to turn it off.
- **`report --manifest` tables come out empty.** It looks for
  `<output_root>/*/<exp_label>/`, one level above where `roman-phot` writes
  (`<program>/exposures/<exp_label>/`). It still writes `report.done`, so
  the run's claims are released. `report --output-root` has the same
  problem when given the root; give it one program folder instead
  (`--output-root $ROMAN_PHOT_OUTPUT_ROOT/01062`), which finds that
  program's timing files.
- **`plan --snr-threshold X` breaks the plan**: it is passed to `roman-phot`
  as one argument, `"--snr-threshold X"`, which `roman-phot` rejects. Pass
  it after `--` instead: `plan ... -- --snr-threshold 5`.


## roman-cog

`roman-cog PROGRAM_DIR`: per-exposure aperture corrections for `roman-trend --cog-correct`. For each (exposure, SCA) it re-reads the L2 file (MAST), takes up to `--max-stars` 150 of roman-phot's brightest point sources (SNR ≥ `--min-snr` 100, no `psf_masked_frac`, no `bs_flag`, no other detection with > 1 % of the flux within 25 px, ≥ 32 px from the edge), and measures them in radii 3.75 (roman-phot's aperture), 5, 7.5, 10 and 15 px with one sky annulus (20–30 px, 3σ-clipped median). Bad pixels (STACK_BAD_BITS | SATURATED) inside 3.75 px reject the star; outside it they count as sky, up to 2 % of the 15 px aperture. `--dumo` measures data + dumo (the `aper_dumo` fluxes). Writes `analysis/cog/cog_ratios.csv`: per (exposure, SCA) `n_stars`, `ratio_r{R}` = median F(3.75)/F(R) and its error, plus `parts/{exp}_stars.csv.gz` (every star's fluxes).

| option | default | what it means |
|---|---|---|
| `--select PREFIX ...` | all | exposure labels starting with these (e.g. `0104303 0104304`) |
| `--scas` | all | SCAs |
| `--min-snr`, `--max-stars`, `--min-stars` | 100, 150, 10 | star selection |
| `--dumo` | off | data + dumo |
| `--workers` | 6 | SCA threads per exposure |
| `--count` / `--slurm-array` / `--merge` | | SLURM: count (saves `todo.json`) → one exposure per array task → merge |

1043 EP3 + EP4 (357 exposures, 6426 SCA files): median 112 stars per SCA, ~15–50 s per exposure with 6 threads; an array of 40 at a time took ~25 min.

```bash
P=$ROMAN_PHOT_OUTPUT_ROOT/01043
N=$(roman-cog $P --select 0104303 0104304 --dumo --count | tail -1)
sbatch --array=0-$((N-1))%40 slurm/run_tool.sbatch roman-cog $P --select 0104303 0104304 --dumo --slurm-array
roman-cog $P --merge
roman-trend $P/catalog_ice --flux aper_dumo --cog-correct ...
```
