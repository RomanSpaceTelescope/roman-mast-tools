# Crowded-field photometry: is it right? (`roman-crowd-check`)

roman-phot was built for sparse fields. In a crowded field (LMC bar, globular
clusters, the galactic plane) three things go wrong, and none of them shows up
in the catalog columns:

- **The ePSF.** roman-phot builds one ePSF per SCA from stars with no other
  detection inside the 25 px stamp. At ~100k detections per SCA (program
  1008, LMC) only 9–20 stars pass. The ePSF they give has a flat pedestal of
  neighbour light out to the stamp edge (EE80 7.5–9.3 px instead of ~2.5).
- **Neighbours.** Each star is fitted on its own, in a 7×7 box. Pixels of
  other *segments* get zero weight, but a neighbour's wing inside the
  star's own segment is counted as the star's light.
- **The sky.** The background map is measured with the stars in place, and
  the broad ePSF's wings soak up part of the light between them.

`roman-crowd-check` puts numbers and pictures on each of these for one SCA
of a finished roman-phot run, and tests fixes for them. It does not
change roman-phot's outputs.

```bash
# one SCA: residual images, neighbour-subtracted refit, rebuilt ePSF (~2.5 min, 1.6 GB)
MAST_API_TOKEN=$(cat ~/.mast_token) roman-crowd-check \
    $ROOT/01008/exposures/0100801001001005003_0002_f158 --sca 7

# + 2000 artificial stars through roman-phot's SCA pipeline (~+3 min, ~1.7 GB more;
# --ast-box runs it on part of the SCA, memory goes with the area)
roman-crowd-check EXP_DIR --sca 7 --ast 2000 [--ast-box 0 4088 0 2044]

# back-to-back repeatability of each method (two exposures, same pointing)
roman-crowd-check OUT/e2_vs_e3 --repeat \
    EXP2/crowd_check/*_sca07_crowd_stars.csv EXP3/crowd_check/*_sca07_crowd_stars.csv
```

The L2 file is streamed from MAST, or read from `--l2-dir` (a folder of
`*_cal.asdf` files or one file). Outputs go to `<exposure folder>/crowd_check/`
(or `--out-dir`), all named `<exp>_sca<NN>_crowd_*`.

## The checks

### 1. Model and residual image (`_cutouts.png`, `_chi.png`, `_missed.csv`)

Every point source and bright star in the catalog is drawn with its own
ePSF fit (`flux_psf` at `x_psf`, `y_psf`; aperture flux / `psf_flux_scale`
where the fit failed) on the background-subtracted image. The residual
(data − model) should be noise. Four 128 px cut-outs are shown: from the
densest, a 75th-percentile, the median and the sparsest 256 px box. Each one
shows data | model | residual | residual / err.

| What you see | What it means |
| --- | --- |
| a dark square (25×25 px) around each bright star in the residual | the ePSF has a pedestal: it subtracts light that isn't the star's |
| a bright core or a dark ring at each star | ePSF too narrow / too broad |
| bright blobs with no orange circle | stars that are not in the point catalog (black squares: > 5σ peaks of the PSF-matched residual, more than 2 px from any modelled star) |
| a smooth positive level | light between the stars that the background map left in |

`_chi.png`: residual / err on the 3×3 cores of stars with SNR 100–2000
(should be N(0,1)), the crowding map (sources per 256² px), and the residual
sky in 64 px boxes. The 5σ threshold of the missed peaks uses the
matched-filter map's own robust scatter when it is above the err-based value:
in a crowded field the residual noise is mostly unresolved stars, which the
L2 err doesn't include. `_missed.csv` lists the peaks and whether they sit on
an artifact or an extended-source row (in the LMC, "artifact" rows are often
real stars).

### 2. Stacked residual profile (`_profile.png`)

For up to 3000 stars with SNR 100–2000: the residual in 1 px annuli as a
fraction of the star's flux, median over stars, after taking out each star's
own residual level in a 13–16 px ring. Flat at 0 = the ePSF has the right
shape. Shown for the catalog fits, the neighbour-subtracted refit, and the
rebuilt ePSF.

### 3. Neighbour-subtracted refit (`_refit.png`, `_stars.csv`)

The DAOPHOT ALLSTAR idea. Every unsaturated star is refitted (flux and a
shift of ≤ 1.5 px, 7×7 box as roman-phot) on the image minus all *other*
stars' models. Stars whose boxes don't overlap are fitted together, and the
residual is updated after each group (Gauss-Seidel, 3 passes). Saturated stars
keep the catalog's big-box fit. `nbr_frac` = the other stars' model flux in
the 7×7 box over the star's own: the light a single-star fit can mistake
for the star.

### 4. ePSF from neighbour-subtracted stars (`_epsf_rebuilt.fits`, `_epsf.csv`, `_cutouts_rebuilt.png`)

The sky is re-estimated from the star-subtracted image (64 px median boxes).
Then up to 200 bright stars (SNR ≥ 50, ≥ 13 px apart, clean core) are cut
from the image minus every other star, and photutils' EPSFBuilder (as
roman-phot) builds a new ePSF from them. All stars are refitted with it, and
the cycle runs twice. The PSF → aperture flux scale is re-measured on the
neighbour-subtracted image (each star's aperture holds only its own light).
Magnitudes `mag_rb` use that scale and the catalog zeropoint.

### 5. Artificial stars (`--ast N`: `_ast.png`, `_ast.csv`)

N stars of known magnitude are added to the L2 arrays (in DN/s), at random
positions ≥ 25 px apart, with photon noise from the err² vs signal slope.
Their PSF is `--ast-psf`: the rebuilt ePSF by default (so a wrong ePSF in
roman-phot shows up as a bias), `catalog`, or any ePSF FITS. Magnitudes run
from the catalog's 2nd percentile to its 99th + 0.5 (`--ast-mags`).
roman-phot's whole SCA pipeline then runs on the result, with its default
settings minus depth and dumo (`--ast-phot-args` adds flags). Each injected
star is matched to the nearest output row within 1 px. The plot shows
recovery (any table / as a point source), Δmag and the pull (Δmag / quoted
error), for all stars and for the least and most crowded thirds (by the
catalog's model flux around the position).

### 6. Back-to-back repeatability (`--repeat A B`)

Two `_crowd_stars.csv` tables of exposures at the same pointing (sky match
0.1″, SNR ≥ 50 in both): robust std of Δmag / √2 for the catalog magnitudes,
the neighbour-subtracted refit with the catalog ePSF, and with the rebuilt
ePSF. It is shown against the quoted errors, vs magnitude and vs `nbr_frac`.
This is the test that says which magnitudes to believe: a better method
repeats better.

## 1008 LMC, F158, SCA 7 (exposures 2 and 3 of visit 0100801001001005003)

Test data: the issue #199 roman-phot runs (branch issue-199, one process
per SCA, `.venv-scratch`). ~100k point sources per SCA. Exposure 2's ePSF
came from 19 stars, exposure 3's from 20.

| | exposure 2 | exposure 3 |
| --- | --- | --- |
| catalog ePSF: stars, EE50, EE80 | 19, 1.73, 7.50 px | 20, 2.22, 9.31 px |
| rebuilt ePSF: stars, EE50, EE80 | 200, 1.19, 2.72 px | 200, 1.17, 2.62 px |
| PSF → aperture scale: catalog / rebuilt | 0.77 / 0.90 | 0.73 / 0.89 |
| core residual/err, SNR 100–2000 (rstd): catalog / rebuilt | 9.7 / 4.4 | 18.6 / 2.6 |
| share of core pixels with \|residual/err\| > 5: catalog / rebuilt | 59 % / 31 % | 77 % / 13 % |
| residual peaks > 5σ with no point source, per 1000 stars: catalog / rebuilt | 244 / 428 | 163 / 361 |

- **Pictures.** In the catalog residual (`_cutouts.png`), every star
  brighter than ~20 mag sits in a dark 25×25 px square: the ePSF's pedestal.
  Star cores are left positive. With the rebuilt ePSF the squares are gone
  and most cores subtract to the noise. What's left: stars that are not in
  the point catalog, and saturated stars (not refitted).
- **Profile** (`_profile.png`). The catalog ePSF leaves +2.5 % of the flux in
  the central pixel and takes −1 % per annulus out to 12 px. That
  over-subtracts 5 % of the star's flux by 12 px. The rebuilt ePSF stays
  within ±0.4 % per annulus.
- **Neighbours** (`_refit.png`). Half the stars have neighbours putting
  ≥ 20 % of their own flux into the 7×7 fit box, and 10 % have more than
  their own flux. With the catalog ePSF, refitting with the neighbours
  subtracted changes bright stars (SNR > 50) by +3 mmag in the least crowded
  third and +98 mmag in the most crowded third. The catalog magnitudes of
  crowded stars include their neighbours' light.
- **Back-to-back repeatability** (`--repeat`, exposures 2 vs 3, 23.7k stars
  with SNR ≥ 50 in both, 14 mmag expected from the quoted errors):

  | magnitudes | robust std of Δmag / √2 | least / most crowded third |
  | --- | --- | --- |
  | catalog (roman-phot) | 72 mmag | 75 / 73 |
  | neighbour-subtracted, catalog ePSF | 79 mmag | 70 / 113 |
  | neighbour-subtracted, rebuilt ePSF | **20 mmag** | **13 / 30** |

  The ePSF is the main problem. Subtracting the neighbours with the bad ePSF
  makes crowded stars worse, because its pedestal takes their light away. With
  the rebuilt ePSF, uncrowded stars repeat as well as their errors say. Crowded
  ones are 2× worse. The brightest stars still floor at ~11 mmag
  (`_repeat.png`).

- **Artificial stars** (`--ast 2000 --ast-box 0 4088 0 2044`, rebuilt ePSF,
  mag 18.2–24.7; the full SCA ran out of memory next to other jobs). In half
  the SCA, roman-phot found only 9 isolated ePSF stars (it needs 10). So
  this run tests its aperture fallback, the path SCA 8 took in issue #199.
  The full SCA had 19, just over the cut.
  - Recovery within 1 px: 61 % overall, 68 % in the least crowded third
    (catalog light at the position) and 46 % in the most crowded. Even at
    mag 19, 20 % of the stars in the most crowded third are not recovered
    within 1 px.
  - Bright stars come out 0.15 mag faint. Most of that is `ap_corr` = 1: stpsf
    is not installed in `.venv-scratch`, so the 3.75 px aperture is not
    corrected to total. The rebuilt ePSF puts 0.90 of the flux in it
    (0.11 mag). The other ~0.04 mag is the local annulus sky, raised by
    neighbours.
  - In the most crowded third, stars read **0.14 mag brighter** than in
    the least crowded third (median Δ +14 vs +156 mmag). That matches the
    neighbour-subtracted refit (+98 to +134 mmag), from an independent
    test: the aperture holds neighbour light.
  - Scatter: 16–84 % of Δmag spans ±125 mmag at mag 20.75, where the quoted
    errors are 10–20 mmag (pull rstd 14.6). Below mag 22 the recovered stars
    are brighter than injected (blends).

## Proposed methods for crowded fields

In order of what the numbers above say they would gain:

1. **Build the ePSF from neighbour-subtracted stars** (check 4). Fit
   everything with a first ePSF, subtract all stars but the ePSF stars,
   rebuild, repeat. On 1008 this alone takes the back-to-back scatter from
   72 to 20 mmag. In roman-phot this would replace the isolation cut when it
   leaves fewer than ~50 stars (or when the SCA is crowded).
2. **Fit each star with its neighbours subtracted** (check 3, ALLSTAR-style),
   with the good ePSF. It only helps once the ePSF is right: with the
   pedestal ePSF it makes the most crowded stars worse.
3. **Measure the sky on the star-subtracted image.** With a narrower ePSF
   the light between the stars (+0.02–0.04 MJy/sr here, ~0.3–0.6× the sky
   rms) has to go somewhere. It belongs in the background, not in the stars.
4. **Detect again on the residual.** After subtraction, peaks > 5σ with
   no catalog star are 0.2–0.4 per catalogued star. Many sit on rows that
   roman-phot put in its artifact table. A second detection pass on the
   residual (DAOPHOT FIND on the subtracted image) would add them and stop
   their light from biasing their neighbours.
5. **A position-dependent ePSF.** Even with the rebuilt ePSF the brightest
   stars repeat to ~11 mmag against 2–3 expected, and the core residual is
   still > 1. One ePSF per SCA can't follow the PSF across 4k pixels. The
   9-zone ePSF library (`--epsf-lib`, built from sparse fields) is the
   ready-made option. Stars from a crowded field could feed it once
   neighbour-subtracted.
6. **Artificial-star tests as routine calibration** (check 5). These are the
   standard way to measure completeness and flux bias against crowding. They
   are cheap enough to run on a few SCAs per program.
7. **Cross-checks that don't use our own pipeline:** CrowdPhot.jl
   (`roman-phot --crowdphot on`, [crowdphot.md](crowdphot.md)) on the same
   SCA, compared star by star. Also external catalogs where they go deep
   enough: Gaia for G < 19, HST photometry of the LMC bar fields.

## Things to know

- One SCA at a time. A 100k-source SCA takes ~2.5 min and peaks at 1.6 GB.
  `--ast` adds a roman-phot SCA run (~3 min, ~1.7 GB for the full SCA, about
  half with a half-SCA `--ast-box`). On a part of the SCA, roman-phot builds
  its ePSF from fewer stars and may fall back to aperture fluxes; the run's
  ePSF star count is in `_report.json` (`ast.run_epsf_n_stars`).
- The artificial-star crowding thirds use the catalog light at the
  injected position (`nbr_flux`), not the ratio to the injected star, which
  would mostly sort by magnitude.
- Saturated stars are not refitted. They keep the catalog's big-box fit, and
  their spikes and halos stay in the residual.
- The rebuilt ePSF is one ePSF per SCA, like roman-phot's.
- `mag_ns` keeps the catalog's `psf_flux_scale`. `mag_rb` uses the rebuilt
  ePSF's own scale. The ePSF stamp is 25 px, so neither scale includes light
  beyond 12 px.
- Without stpsf in the environment roman-phot's `ap_corr` is 1. The scales
  then tie the ePSF flux to the 3.75 px aperture flux, not to a total.
