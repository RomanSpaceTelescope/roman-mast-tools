# Other datasets overlapping the 1084 PFAC deep field (multi-filter area): 2026-12-09

**Question.** Which other archives and surveys cover the part of PID 1084 (PFAC deep field) that Roman imaged in **two or more filters**?

**Short answer.**
- The field is at (264.18, +73.11), with galactic latitude b = +31° and ecliptic latitude +83°. That is **6.9° from the North Ecliptic Pole (NEP)**, so it falls outside every dedicated NEP deep survey. Euclid Deep Field North, HEROES/H20, AKARI NEP and the JWST NEP Time-Domain Field are all 6.9–7.4° away.
- Optical and near-IR imaging covers all of it: Pan-STARRS1 3π, Legacy Surveys DR10 (DR9-north), 2MASS and AllWISE. **SDSS covers only part of it** (the western side).
- One notable target: the **Planck SZ galaxy cluster PSZ1 G103.50+31.36** at (264.15, +72.53), with **11 Swift pointings**. It sits on the *southern edge* of the footprint, where Roman has only 1–2 filters.
- **Other Roman programs overlap it**: 1036 (all filters + grism/prism), 1035/1037 (F158), 1088 (F106 + grism/prism), 1028, 1033. Of the other surveys, SPHEREx and TESS cover it, GALEX AIS only just reaches it, and HST, JWST, Spitzer and Euclid DR1 do not (update 2026-12-10).
- There are **no Chandra, XMM, Suzaku, ROSAT-pointed, NICER or XRISM pointings** within 0.9°.

![money plot](figures/overlap1084/overlap_money_plot.png)

*Grey squares*: number of Roman filters in each 0.04° cell. *Green dots*: the 9 random test points inside the ≥2-filter area. *Rings and crosses*: the SDSS result at each point. *Star*: the PSZ1 cluster.

## 1. Method

```mermaid
flowchart TD
  A[455 roman-phot exposure folders<br/>01084/exposures/*/*_sources.csv] -->|awk: every 20th source,<br/>tag filter from the folder name| B[radec_filter_sample.csv<br/>1.9 M positions]
  B -->|multifilter_region.py:<br/>0.04° cells, set of filters per cell| C[filter_coverage_cells.csv<br/>+ filter_coverage_map.png]
  C -->|cells with n ≥ 2| D[9 random test points<br/>seed 1]
  D --> E1[vizier_multipoint.py<br/>CfA VizieR mirror, 3′ cone]
  D --> E2[direct_checks.py<br/>MAST PS1, Legacy cutout, SDSS SkyServer]
  C --> E3[irsa_heasarc.py<br/>0.9° cone at the centre]
  E1 & E2 & E3 --> F[money_plot.py → this note]
```

All scripts are in `scripts/overlap1084/`. All outputs are in `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/analysis/overlap/`. Everything ran on the login node because every step is a light archive query. Commands:

```bash
cd /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/exposures
awk -F, 'FNR==1{split(FILENAME,a,"_");f=a[3];sub(/\/.*/,"",f);for(i=1;i<=NF;i++){if($i=="ra")r=i;if($i=="dec")d=i};next} FNR%20==0{print f","$r","$d}' \
    */*_sources.csv > ../analysis/overlap/radec_filter_sample.csv     # ~3 min over S3
cd ~/roman-mast-tools; source ~/env.sh
python scripts/overlap1084/multifilter_region.py    # coverage cells + map
python scripts/overlap1084/vizier_multipoint.py     # 16 catalogs × 9 points
python scripts/overlap1084/direct_checks.py         # PS1 / Legacy / SDSS
python scripts/overlap1084/irsa_heasarc.py          # HEASARC masters, IRSA
python scripts/overlap1084/money_plot.py
```

**Why sample sources instead of using WCS footprints?** Source positions give the footprint that was actually observed, with chip gaps and per-filter coverage included. Reading the WCS of 455 × 18 L2 files over S3 would have been much slower. With 0.04° (2.4′) cells, the chip gaps (about 0.01°) are filled in, which is what we want here.

## 2. Roman 1084 filter coverage

| filters in a cell | area |
|---|---|
| ≥ 1 | 2.28 deg² |
| ≥ 2 | **1.68 deg²** |
| ≥ 3 | 1.61 deg² |
| all 5 (F087, F106, F129, F158, F184) | 0.79 deg² (494 cells) |

The ≥ 2-filter area spans RA 261.1–267.3 and Dec 72.26–73.86 (about 1.8° × 1.6° on the sky), centred at (264.175, +73.106). The next-largest filter combination is F106/F129/F158/F184, with 439 cells. So "multi-filter" means nearly the whole field, minus a ring of F158-only coverage around the edge (`figures/overlap1084/filter_coverage_map.png`).

## 3. Results

| Dataset | Covers the ≥ 2-filter area? | Evidence |
|---|---|---|
| Pan-STARRS1 3π (grizy) | **Yes**, 9/9 | 76–196 PS1 objects within 0.03° of each point (MAST Catalogs) |
| Legacy Surveys DR10 / DR9-north (BASS/MzLS) | **Yes**, 9/9 | r-band cutouts 100 % non-zero at every point |
| SDSS DR18 imaging | **Partial**, west only | 80–85 objects at RA 262.3 and 261.7; 0 at the 5 points with RA ≥ 264.1; 2 points timed out |
| 2MASS | Yes, 9/9 | VizieR |
| AllWISE | Yes | 47,423 sources within 0.9° (IRSA) |
| AKARI IRC all-sky / IRAS PSC | Yes (shallow all-sky) | 21 / 7 sources within 0.9° |
| NVSS 1.4 GHz | Yes | sources at 4/9 points (a sparse catalog, so the survey is there) |
| ROSAT 2RXS | Yes (all-sky) | 1 source at 1 of the 9 points |
| **Swift** | **Yes: 11 XRT/UVOT pointings on PSZ1 G103.50+31.36** (obsid 000856010xx), plus 3 slew pointings | HEASARC `swiftmastr` |
| Chandra, XMM, Suzaku, ROSAT pointed, ASCA, NICER, XRISM, EXOSAT | **No** | 0 rows within 0.9° |
| SPHEREx (all-sky spectral survey) | **Yes** | 966 image products within 1° of the centre (all 6 detectors D1–D6, MJD 60812–61307), IRSA `spherex.obscore`, job 84057 |
| Euclid DR1 Wide / Deep MER, Q1 MER | **No** | 0 sources in 0.02° cones at all 9 test points (Wide, job 84993); 0 within 1° (Deep, Q1; job 84057) |
| **Other Roman programs** (MAST CAOM, job 85144) | **Yes** | 18,581 Roman rows centred in the ≥2-filter area. Besides 1084 itself: **1036** (all 8 imaging filters + grism + prism, 1939 rows, 76 h), **1035** and **1037** (F158, 134 h and 56 h), **1088** (F106 + grism + prism, 71 h), **1028** (F129/F146 + prism, 37 h), **1033** (F146 + grism/prism, 5 h), and the darks 1039/1063 (no sky) |
| TESS (FFIs + HLSP light curves) | Yes | 1195 TESS rows and 39,029 HLSP rows (TESS products) centred in the area; the field is near the TESS northern CVZ |
| GALEX | Marginal | 5 visits in the box, 2 centred in the ≥2-filter area (NUV, 171–187 s, AIS depth) |
| Spitzer | **No** (edge only) | 24,096 rows, all at Dec 72.42–72.55 = IRS calibrator HR 6606 + sky, south of the ≥2-filter area |
| JWST, Kepler, K2, IUE, FUSE | **No** | 0 rows in the box RA 261.0–267.4, Dec 72.2–73.9 |
| **HST** | **No** (in effect) | 15 observations in the box; the only ones in the ≥2-filter area are 3 FOS/BL G160L background spectra (prop 2965, "BKG-HR6636", 1800 s). The Hubble Source Catalog v3 has 0 sources within 0.05° of all 9 points. (`hst_tiles.py`: 8 × 5 tiles of 0.8° × 0.34°, login node, < 1 min) |
| PS1 (MAST CAOM collection) | not needed | timed out at 50 min (task 85144_4); PS1 coverage is already confirmed from MAST Catalogs above |
| Euclid DFN, HEROES/H20, AKARI NEP, ROSAT NEP survey, JWST NEP TDF | **No** | centres 6.9–7.4° away (separations computed); survey radii (≲ 3.5°) not checked |

## 4. Traps found along the way

- **CDS VizieR was down** (HTTP 404). `Vizier.VIZIER_SERVER = 'vizier.cfa.harvard.edu'` works, but some catalog IDs return nothing there. PS1 and unWISE gave 0/9 even though they cover the whole sky. **Trust only non-zero mirror results.** Use the survey's own service for the zeros. This matches the CDS outage noted in the roman-zoom note.
- **A MAST all-mission cone search (`Observations.query_region`) did not return** at 1° (killed after 5 min) or at 0.6° (killed after 15 min). The TESS FFI rows near the CVZ are probably the cause. Query one collection at a time (`query_criteria(obs_collection=..., s_ra=[..], s_dec=[..])`, `scripts/overlap1084/mast_box.py`) and run it on SLURM. The login session ended before it finished.
- The literature subagent's survey footprints were **inferred, not queried**. Only rows marked with evidence in §3 are verified.

- **A large CAOM box query for HST (or PS1) hangs** even when you name one collection: 6.4° × 1.7° ran into the 50 min `timeout` (tasks 85144_0 and _4), and `Observations.TIMEOUT` did not stop it. The same area split into 40 small tiles finished in under a minute. **Tile large-area MAST queries.**

## 5. SLURM jobs

| job ID | what | submitted with | log |
|---|---|---|---|
| 84057 | `euclid_spherex.py` (Euclid DR1/Q1 MER catalogs, SPHEREx obscore, NED around PSZ1 G103.50+31.36), then `mast_box.py` (MAST per collection) | `source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; sbatch -p cpun-2xlg scripts/overlap1084/overlap_rest.sbatch` (`--ntasks=1 --cpus-per-task=2 --mem=8G --time=02:00:00`) | `_runs/overlap1084_84057.out` |

| 84993 | `euclid_ned2.py`: Euclid Wide in small cones (the 1° cone timed out on the IRSA side), NED by name, Planck PSZ catalogs | `sbatch -p cpun-2xlg --time=00:40:00 scripts/overlap1084/overlap_rest2.sbatch` (2 CPU, 8 GB) | `_runs/overlap1084b_84993.out` |
| 84994 | `mast_box.py` alone: **failed in 1 s**, because `--wrap` runs `sh`, which has no `source` | `sbatch -p cpun-2xlg --ntasks=1 --cpus-per-task=2 --mem=8G --time=06:00:00 --wrap "..."` | `_runs/mastbox1084_84994.out` |
| 85028 | `mast_box.py`, rerun with `--wrap "bash -c '...'"`: printed nothing for 30 min (the HST query hung, ignoring `Observations.TIMEOUT`), so I cancelled it | same as 84994 | `_runs/mastbox1084_85028.out` |
| 85144 | `mast_box.py <COLLECTION>`, an array of 13 tasks, one per collection, each under `timeout 50m` | `sbatch -p cpun-2xlg scripts/overlap1084/mast_box.sbatch` (`--array=0-12 --cpus-per-task=1 --mem=6G --time=01:00:00`) | `_runs/mastbox1084_85144_<i>.out`, `mast_box_<COLLECTION>.csv` |

Job 84057 hit its 2 h limit: SPHEREx finished, Euclid Wide timed out on the IRSA side, NED failed (`'DEC'`, wrong column name for a region query), and `mast_box.py` never started. Lesson: put each slow archive query in its own job, and wrap `--wrap` commands in `bash -c`.

Sections 1–4 had no SLURM job: they ran on the login node.

## 6. Not yet checked (next)

- (Done 2026-12-11: [roman_epochs_1084_2026-12-11.md](roman_epochs_1084_2026-12-11.md).) Look at what Roman programs 1035/1036/1037/1088 overlap: depth and timing relative to 1084 (useful for the transient search and for deeper stacks).
- ZTF (IRSA meta query timed out), GALEX (MAST Catalogs query was malformed), LoTSS DR2/3, VLASS, UNIONS.
- Redshift and mass of PSZ1 G103.50+31.36. NED (job 84993) resolves it at (264.1904, +72.5537), 0.024° from our earlier position, but has **no redshift** and only 5 references. There is no PSZ2 counterpart under the name we tried. VizieR (CDS and the CfA mirror) returned 404 for the PSZ1/PSZ2 catalogs, so read the Planck PSZ1 table directly (ESA PLA) instead. Also check whether any Roman filter beyond F158 reaches the cluster.
