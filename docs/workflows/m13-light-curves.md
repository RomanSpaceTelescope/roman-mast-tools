# M13 (program 1055) light curves: orientation

Written for: people who want to *use* the M13 F146 light curves (or reuse the method), not to re-derive it.
This page is a map. The detail lives in the handoff logs it links to.

## 1. What exists

Program 1055 observed M13 twice. Only the first epoch has finished light curves.

| | EP1 (2026-10-02) | EP2 (2026-11-04/05) |
| --- | --- | --- |
| Time series | 720 F146 exposures, observations 4–13, 66 s each, 17.5 h | 728 F146 exposures, observations 8–15, ~1.35 min cadence, 17 h |
| Pointing | 72 dither pointings (12-point pattern, ~4×4 px), each seen once per observation (10 times in all) | one pointing, **no dithers** |
| M13 core on | SCA 02 | SCA 14 |
| Status | **Done** on SCA 02 (aperture + difference imaging). Other 17 SCAs: pipeline run, search not trusted, stopped | Catalog done. Time series **not started** (plan only) |

Observation 3 of EP1 (8 exposures, dithers up to ~2600 px) is left out everywhere: `--exclude-visit-id '0105501001001003*'`.

### The results you can pick up today

Shareable light curves, SCA 02 only, in `…/01055/analysis/m13_work/sca02/share/` (≈3 GB, written by `export_lc.py`):

| Folder | Method | Stars |
| --- | --- | --- |
| `m13_sca02_f146_dia/` | difference imaging (recommended) | 278 889 |
| `m13_sca02_f146_aperture/` | aperture r = 2.5 px, variable neighbours removed | 267 398 |

Each holds `<name>.fits` and `stars/*.csv` (about 95 candidates and catalogued variables, one light curve each) and a `README.txt`.
The FITS file has four extensions:

| Extension | Content |
| --- | --- |
| `STARS` | one row per star: RA/Dec, AB mag, robust rms, coverage, flags, our candidate class, SIMBAD name |
| `EXPOSURES` | one row per exposure in time order: name, observation/visit/exposure, MJD start and mid (UTC, not barycentric) |
| `FLUX`, `FLUX_ERR` | float32 images `[star, exposure]` in µJy; NaN = no measurement |

```python
from astropy.io import fits
h = fits.open('m13_sca02_f146_dia.fits')
stars, exps = h['STARS'].data, h['EXPOSURES'].data
lc_of_star_i = h['FLUX'].data[i]          # row i of STARS  <->  row i of FLUX
# 1 DN/s = 0.05706 uJy;  AB = 23.9 - 2.5 log10(uJy)
```

**Kept:** unsaturated stars, > 30 DN/s, seen in > 80 % of exposures.
**Not included:** saturated stars (all the RR Lyrae and W Vir variables).
**Unreliable:** stars brighter than 5000 DN/s (AB < 17.8) jump by ×1.9 at some pointings (flag `bright_unreliable`). Do not use them.

The candidate list is `sca02/var/candidates_final.csv` (35 rows): 8 eclipses / eclipsing binaries, 3 SX Phe, 9 pulsators (some marked `?`), 4 more `periodic?`, 1 RR Lyrae halo, 6 unclear and 3 trends. The ones added from the DIA search are marked "not yet checked by eye" in the `note` column.

![Known variables recovered](figures/m13/known_variables_lc.png)
![Periodic candidates](figures/m13/periodic_candidates.png)

## 2. How the light curves were made

The idea in one paragraph. M13's core is so crowded that a star's aperture is mostly its neighbours' light.
Fitting every star in every exposure turns every PSF error into a fake variable.
Two routes are therefore kept side by side: **aperture sums** at fixed positions, and **difference imaging**, in which everything constant subtracts away.

```mermaid
flowchart TD
    A["720 L2 files per SCA<br/>(data + dumo, area map, DQ)"] --> B["Master star list<br/>CrowdPhot on x4 drizzle (SCA02)<br/>or stack + ePSF detection (other SCAs)"]
    A --> C["Per-exposure positions<br/>reference gwcs -> sky -> exposure gwcs<br/>+ affine on isolated stars (rms ~0.04 px)"]
    B --> C
    C --> D["Aperture sums r=1.5, 2.5 px<br/>no annulus"]
    C --> E["DIA: leave-one-out median of the<br/>other 9 exposures at the same pointing<br/>PSF fit on the difference"]
    D --> F["Zero-point + sky offset per exposure<br/>(lc.py)"]
    E --> G["Per-tile star scale<br/>(dia_lc.py)"]
    F --> H["Decontaminate variable neighbours<br/>(decontam.py)"]
    H --> I["Search: dips, variability score, Lomb-Scargle<br/>(search.py, var.py, ls.py)"]
    G --> I
    I --> J["Vet by eye, injections, export<br/>(cand_pages.py, gifs.py, export_lc.py)"]
```

### Why these choices (each cost a session to learn)

| Rule | Why |
| --- | --- |
| Use `data + dumo`, not `data` | The L2 slope of a bright core is noisy because of false jump detections. `dumo` repairs the ramp splits. Bright-star scatter fell from 1.4 % to 0.3 % (equal to the pipeline error). |
| Bad pixels = `BAD_DQ_BITS` **or** `GW_AFFECTED_DATA` **or** not finite | Guide-window pixels are exactly 0 and carry only the `GW_AFFECTED_DATA` bit. Summing them gave negative fluxes. |
| Aperture photometry, not CrowdPhot, for the light curves | CrowdPhot's background box follows bright cores; faint isolated stars got *worse* with dumo (5.3 % → 7.6 %). It is also ~8× slower. CrowdPhot is kept for the master list. |
| No sky annulus | The crowded annulus adds more noise than it removes. Instead fit one additive sky offset per exposure with the zero-point. |
| Stars above ~5000 DN/s are unusable | Their saturating cores jump to ×1.9 in ~30 % of exposures, tied to the pointing. Origin not investigated. |
| Do not divide by a per-pointing median for DIA | The reference is already per pointing. Dividing twice removes ~8 % of the noise artificially. |
| Decontaminate only the ~86 known variables | A variable neighbour's change leaks into faint stars' apertures. Solving for every star at once (`deblend.py`) tripled the noise and was rejected. |
| Dither aliases at 0.41 h and 0.75–0.95 h | The 72-point pattern repeats. Aperture curves show hundreds of fake periods there. DIA has none. |

## 3. How good are they?

Robust rms per exposure for clean, isolated, unsaturated stars (SCA 02, median over 64 tiles).
The aperture numbers are dither-corrected, which makes them about 8 % optimistic; see `precision_evidence.png`.

| Flux (DN/s) | AB (F146) | Aperture rms | Pipeline-ERR prediction |
| --- | --- | --- | --- |
| 300–700 | 19.9–20.8 | 0.54 % (0.74 % uncorrected) | 0.62 % |
| 700–1500 | 19.1–19.9 | 0.36 % (0.53 %) | 0.45 % |
| 1500–3000 | 18.3–19.1 | 0.25 % (0.41 %) | 0.34 % |
| 3000–5000 | 17.8–18.3 | 0.19 % (0.37 %) | 0.26 % |

![rms vs magnitude](figures/m13/rms_vs_mag_lc_r2.5_decontam.png)

In the dense core DIA is ~2.3× better than raw apertures (300–700 DN/s: 1.12 % vs 2.57 %) but still ~30 % above its predicted noise (cause unknown). In the outskirts the two agree.

![DIA rms vs flux](figures/m13/dia_rms_vs_flux.png)

**Completeness** (aperture search, brightest / middle / faintest third of the stars; box-shaped dips):

| Depth × duration | Recovered |
| --- | --- |
| 1 % × 2 h | 0.88 / 0.07 / 0.00 |
| 2 % × 2 h | 0.99 / 0.81 / 0.22 |
| 5 % × 30 min | 0.99 / 0.92 / 0.69 |
| 5 % × 2 h | 1.00 / 1.00 / 0.95 |

For DIA, pixel-level injections (dips subtracted from the L2 pixels before the reference is built) recover the same fractions as light-curve injections, so the leave-one-out reference does not absorb the signal. Light-curve injections are therefore a valid completeness measure.

**Caveat on the reference:** an event that covers 5 or more of the 10 observations (≳ 8 h) gets into the median reference and is partly subtracted.

## 4. Where the code is (read this before reusing it)

The scripts are in [`m13/`](../../m13/README.md) (copied from the S3 work folder, scripts and small reports only). Data and outputs stay on S3:

`W = /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work`

| Location | Contents |
| --- | --- |
| `notebooks/m13_lc_tools.py`, `m13_lightcurves.ipynb` | viewer, search, injections, `load()`, `configure()` |
| `notebooks/m13_timeseries_sca02.ipynb`, `drizzle_epsf_m13_sca02.ipynb`, `crowdphot_m13_sca02.ipynb` | drizzle PSF and master-list derivation |
| `m13/sca02/` | `tile.py` → `merge.py`, `phot.py`, `lc.py`, `decontam.py`, `dia.py`, `dia_lc.py`, `search.py`, `export_lc.py`, `slurm/`, `var/` |
| `m13/allsca/` | same, generalised by `M13_SCA`, streaming from MAST |

Some copied scripts still have hard-coded `W` paths; see `m13/README.md`.

Scripts are parameterised by environment variables (`M13_SCA`, `M13_OUT`, `M13_MASTER`, `M13_PSF`, `M13_L2DIR`, `M13_DITHER`, `M13_ISO`, `M13_GRAD`, `M13_DIA`, `M13_LCDIR`).
Run with `source ~/env.sh` and the `roman-mast-tools` conda environment; export the MAST token first for anything that streams (see `CLAUDE.md`).
The SCA 02 L2 files are local (`$ROMAN_PHOT_OUTPUT_ROOT/01055/l2_mast/F146_wfi02/`, 152 GB): read them with `--l2-dir`, do not stream them again.

### Run order for a new SCA (what the SCA 02 chain did)

| Step | Script | SLURM shape | Output |
| --- | --- | --- | --- |
| 1 master list | `tile.py` (64 tiles) → `merge.py` | array 0–63, ~2 min each; merge is one job | `master_sca02.csv` (884 606 sources) |
| 2 photometry | `phot.py` | array over exposures, 4 CPU / 24 GB, ~7 s per exposure | `phot/parts/<exp>.npz,json` |
| 3 DIA | `dia.py` | array 0–71 (one per pointing), 4 CPU / 24 GB, ~5.5 min | `dia/parts/` |
| 4 light curves | `lc.py`, `decontam.py`, `dia_lc.py` | single jobs, minutes | `lc_r2.5*/lightcurves.npz`, `dia/lc/` |
| 5 search | `search.py search` (array 0–31) → `report`; `var.py`; `ls.py` (array 0–15) | minutes each | `summary.txt`, `candidates_clean.csv`, `var_stats.csv`, `ls_*.csv` |
| 6 vetting | `cand_pages.py`, `gifs.py` | ~10 min | `figs_decontam/`, `gifs/` |
| 7 export | `export_lc.py` | ~3 GB | `share/` |

For other SCAs the chain is `stack.sbatch` → `master.py` → `pointing.sbatch` (1224 tasks, ~5 min, streams ~2.6 TB) → `lc.sbatch` → `submit_step5.sh`.

**Master star list (SCA 02):** `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/master_sca02.csv` (884 606 sources, 143 MB, not in the repo).

## 5. Known limits and open items

- **Only SCA 02 is trustworthy.** On the other SCAs the master lists contain PSF-residual "sources" (85–97 % of the "isolated" stars have a neighbour within 3 px) and the 17 candidates were all artefacts. The work was stopped on 2026-10-19. The proposed replacement is detection in difference images first, then measurement (`notebooks/m13_dia_detect_plan.md`, not implemented).
- The native PSF for other SCAs reuses SCA 02's empirical outer PSF and has no per-SCA core correction.
- Open on SCA 02: periods of the eclipsing binaries; ~10 k stars above 30 DN/s that still go negative; r = 1.5 px curves; tile-wise zero-points; the DIA-added candidates still "not yet checked by eye".
- Saturated variables (RR Lyrae, W Vir) have only halo-derived curves.
- Times are UTC, not barycentric.
- EP2 (SCA 14, undithered): plan in `notes/m13_ep2_pipeline_2026-11-07.md` (Part B). The reference there would be a running median, not a per-pointing one. EP2 was out of focus (ePSF 18–20 % broader than EP1), which matters for any PSF-based step.

## 6. Reading list

| Document | Use it for |
| --- | --- |
| `notebooks/m13_timeseries_next_steps.md` | the full SCA 02 log, step by step, with all the numbers |
| `W/sca02/var/REPORT.md` | candidate report, passes 1 and 2 |
| `notebooks/m13_allsca_plan.md` | the other 17 SCAs: plan, jobs, why they stopped |
| `notebooks/m13_dia_detect_plan.md` | proposed detection-first pipeline |
| `notes/m13_lightcurve_background_2026-10-30.md` | how the sky is handled |
| `notes/m13_ep2_pipeline_2026-11-07.md` | EP2 catalog, ePSF refit, DIA plan |
| `docs/reference/crowdphot.md`, `docs/reference/roman-phot.md` | the master-list and catalog tools |
