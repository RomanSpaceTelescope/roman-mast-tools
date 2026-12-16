# M13 F146 light curves exported to FITS: EP1 v2-A, EP1 v2-B, EP2 v3-B (2026-12-11)

User request: "exportable light curves for all these versions". Choices (user, 2026-12-11): versions EP1 v2-A, EP1 v2-B,
EP2 v3-B; clean star set; one FITS file per version.

## What gets exported

```mermaid
flowchart LR
    subgraph inputs["inputs (m13_work, unchanged)"]
      L["<version>/lc/lightcurves.npz<br/>F, E (n_master x n_exp), mjd, exps, zp"]
      P["<version>/lc/positions.npz<br/>X, Y per exposure"]
      M["master_sca*.csv<br/>RA/Dec, x/y, 8-band mags, flags"]
      S["transit_search_clean.csv<br/>+ candidates_clean.csv"]
    end
    L --> SEL["recompute search selection:<br/>not (near-)saturated, 200-5000 DN/s,<br/>> 80 % coverage; check = search file"]
    M --> SEL
    S --> SEL
    SEL --> F["m13_&lt;version&gt;_f146_lightcurves.fits"]
    P --> F
    F --> XM["xmatch: EP1 <-> EP2 &lt; 0.05″"]
    XM --> C["check_export.py: read back,<br/>rms vs flux + shared stars"]
```

The "clean set" is exactly the set the transit search ran on, so every `cand_rank` / search column refers to the same
stars as the existing candidate lists and `figs/cand_<id>.png`. `star_id` = master row = the id used in all notes.

| version | epoch / detector | method | pixels | stars | exposures |
|---|---|---|---|---|---|
| `ep1_v2A` | EP1, WFI02 | A: leave-one-out reference DIA | data + dumo (dumo also on saturated pixels) | 88 116 | 720 |
| `ep1_v2B` | EP1, WFI02 | B: scene model (joint-fit scene, neighbours subtracted) | same as A; **not** rerun with the v3 fixes | 88 127 | 720 |
| `ep2_v3B` | EP2, WFI14 | B, v3 | data + dumo, dumo = 0 on DQ 2 | 112 368 | 728 |

EP1 v2-A and v2-B come from the same EP1 master list, so a `star_id` is the same star in both. EP1 and EP2 have
different masters (different detectors): use `m13_xmatch_ep1_ep2.fits`.

## File layout (one file per version)

`/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/export_lc/m13_<version>_f146_lightcurves.fits`

| HDU | name | content |
|---|---|---|
| 0 | PRIMARY | provenance: epoch, detector, method, pixel convention, caveat, selection, git hash |
| 1 | STARS | `star_id`, `ra`, `dec`, `x_ref`, `y_ref`, `flux_ref` (DN/s), `flux_median`, `rms_robust`, `n_obs`, `mag_<band>` (all bands in the master), `iso`, `spike_flag`, `dia_target`, `search_snr/depth/t0_h/dur_min`, `cand_rank` (0 = not a vetted candidate, 1 = top) |
| 2 | TIMES | `mjd`, `t_hours`, `exposure`, `observation`, `visit`, `zp`, `sky_offset` |
| 3, 4 | FLUX, FLUX_ERR | float32 (n_star, n_exp), DN/s; NaN = bad core pixel / off detector |
| 5, 6 | X, Y | star position on the detector in each exposure (pix) |

Flux definition: F = flux_ref + dF/z − median over exposures, with a per-exposure, per-512 px tile scale/offset removed
(`dia_lc.py`). Relative light curve = `FLUX[i] / STARS['flux_median'][i]`. No dither correction is applied (DIA
references are already per pointing).

Reading one light curve (Python):
```python
from astropy.io import fits
h = fits.open('m13_ep2_v3B_f146_lightcurves.fits', memmap=True)
s, t = h['STARS'].data, h['TIMES'].data
i = (s['star_id'] == 111665).nonzero()[0][0]
rel = h['FLUX'].section[i, :] / s['flux_median'][i]     # plot against t['t_hours']
```

## Commands sent

```bash
cd /home/mrizzo/roman-mast-tools && source ~/env.sh     # env.sh sets PARTITION=cpun-2xlg, so pass --partition
sbatch --partition=mem-lg --array=0-2 scripts/m13_export/export_lc.sbatch                    # job 90190
sbatch --partition=mem-lg --dependency=afterok:90190 scripts/m13_export/export_lc.sbatch xmatch   # job 90191
sbatch --partition=mem-lg --dependency=afterok:90191 scripts/m13_export/check_export.sbatch       # job 90194
```
SLURM: `export_lc.sbatch` = mem-lg, 4 CPU, 120 GB, 3 h, one version per array task (0 ep1_v2A, 1 ep1_v2B, 2 ep2_v3B);
`check_export.sbatch` = mem-lg, 2 CPU, 40 GB, 1 h. Logs in `export_lc/slurm/`. No MAST token needed (no MAST access).

## Results

All jobs COMPLETED in ~1 min each (90190_0-2, 90191, 90194).
- Selection recomputed from the light curves = search file in all three versions (88 116 / 88 127 / 112 368).
- Files: `m13_ep1_v2A_…fits` 1.02 GB, `m13_ep1_v2B_…fits` 1.02 GB, `m13_ep2_v3B_…fits` 1.32 GB, `m13_xmatch_ep1_ep2.fits` 1.7 MB.
- Vetted candidates flagged (`cand_rank > 0`): 19 (EP1 A), 20 (EP1 B), 54 (EP2 B v3).
- Cross-match: 76 343 EP1 clean stars have an EP2 clean star within 0.05″ (EP1 union of A and B = 88 127).

![money plot](figures/m13_export/export_check.png)

Read back from the FITS files only. Top: median rms vs flux. EP2 v3-B is the quietest below ~1300 DN/s; EP1 v2-A is
best above (0.41 % at 4400 DN/s vs 0.68–0.69 % for both B runs: the B bright-star floor seen before). Bottom: the
stars seen in both epochs reproduce the join of 2026-11-24 (EB #78336 = EP2 #111665; flat dip #219210 = #295835).
#391329's EP2 counterpart (#347215) is not in the EP2 export: it has gaps and fails the 80 % coverage cut.

Known small issue: astropy cannot write the unit "DN / s" as a FITS TUNIT, so the STARS flux columns carry no unit
keyword (the image HDUs have BUNIT = 'DN/s', and the primary header states DN/s).

## Version descriptions (shareable)
Short write-up of the three versions, for readers of the files: `export_lc/README.md` (copy:
[figures/m13_export/README_versions.md](figures/m13_export/README_versions.md)).

## All EP1 finds vs EP2, now including v1 (2026-12-11, jobs 90217 then 90225)
`sbatch --partition=mem-lg scripts/m13_export/plot_ep1_finds.sbatch` (mem-lg, 2 CPU, 40 GB, 1 h; runs
`python -I scripts/m13_export/plot_ep1_finds.py notes/figures/m13_export/ep1_finds`).

```mermaid
flowchart LR
    V1["v1 candidates (26)<br/>sca02/dia/lc"] -->|"detector x/y < 1 px<br/>(v1 master has no RA/Dec)"| V2["v2 star_id"]
    A["v2-A cand_rank > 0 (19)"] --> V2
    B["v2-B cand_rank > 0 (20)"] --> V2
    V2 -->|"RA/Dec < 0.05''"| E2["EP2 v3-B star"]
    V2 --> P["one row per find:<br/>v1 + A + B | EP2"]
    E2 --> P
```
v1 light curves come from `sca02/dia/lc/lightcurves.npz` (not re-exported; v1's own October export is
`sca02/share/m13_sca02_f146_dia`). Purple = v1 (its own id in the legend), blue = v2-A, orange = v2-B, green = EP2.

**37 EP1 finds** (union of v1, A, B), 33 with an EP2 clean-set match, 5 also EP2 candidates. All 26 v1 candidates
match a v2 star < 1 px; 13 are found by v1 only. Table: `ep1_finds.csv` (`rank_v1`, `rank_A`, `rank_B`; 0 = not a
candidate, -1 = not in that clean set).

Findings:
- **9 of the v1 candidates sit in one 35 × 45 px patch** (x 1046–1079, y 1809–1854), all with t0 10.5–11.6 h, plus
  v2 finds #28936, #91319, #54702 at the same t0. They share one shape: a slow 12 h decline, then a fast rise, and in EP2
  the same stars show the same fast rise at ~6 h. A slow fall + fast rise is the shape of an RR Lyrae light curve, so the
  likely explanation is a bright (saturated) variable whose halo leaks into its neighbours' photometry, not a dozen
  variables. Not yet checked: which bright star is at the centre of the patch.
- **#314909 (v1 #626779) is a clear eclipsing binary in every version and in EP2** (EP2 #348655: three eclipses), but the
  EP2 search did not flag it (`cand_rank` 0, SNR 19): a missed EP2 candidate. v1 and v2-A also under-ranked it.
- Everything else as before: the top two EP1 events and #15461 are flat in EP2.

![page 1](figures/m13_export/ep1_finds/ep1_finds_p01.png)
![page 2](figures/m13_export/ep1_finds/ep1_finds_p02.png)
![page 3](figures/m13_export/ep1_finds/ep1_finds_p03.png)
![page 4](figures/m13_export/ep1_finds/ep1_finds_p04.png)
![page 5](figures/m13_export/ep1_finds/ep1_finds_p05.png)

## External MSOS v2 SCA02 list vs our light curves (2026-12-11, job 90228)
Input: `notes/figures/m13_export/msos_v2_sca02_candidates_radec.csv` (24 objects: 7 candidates, 7 eclipses/EBs failed
on "depth", 10 near-misses). Script `scripts/m13_export/plot_msos.py`, `sbatch --partition=mem-lg scripts/m13_export/plot_msos.sbatch`
(mem-lg, 2 CPU, 100 GB). Matching: v1 by `x_ref, y_ref` < 1 px (agrees with their `gsfc_star_id` 12/13; the other,
13802934, is a 0.13 px pair: we took #593531, they list #593258), v2 and EP2 by RA/Dec < 0.1″ (23/24).
Light curves from each run's `lightcurves.npz` (all master rows), MSOS event windows shaded grey.
Output: `figures/m13_export/msos/msos_p0{1,2,3}.png`, `msos_match.csv` (our id, separation, rank, SNR, depth per version).

| MSOS | label | our light curves | EP2 |
|---|---|---|---|
| 12001728 | candidate | = our #219210, 3–5 % flat dip, all versions | same dip (#295835) |
| 12001729 | near-miss (neighbour) | #316988, 1.9 px from it: weaker copy of the same dip | copy (#197692) |
| 13801479 | candidate | = our #15461, 4 % | flat |
| 12006475 | candidate | real 7–11 % dip at 12 h (not our candidate, SNR 17–30) | **dip at 6 h**: cross-epoch, new to us |
| 9900464, 13205388 | candidate | weak dips at their t0 | one dip each (4 h, 8 h): possible |
| 13802934 | candidate | dips at 2 h and 10 h (< 200 DN/s, not searched) | two dips (6.5, 15 h): likely EB |
| 12006145 | candidate (0.5 %, periodic) | nothing | nothing |
| 12900298, 13203058, 12906359 | eclipse / EB | = our #123874, #30089, #78336 | flat, flat, EB |
| 12105451 | eclipse | real 11 % eclipse; not searched (near_saturated flag) | flat |
| 10103459 | eclipse | real 16 % eclipse (117 DN/s, not searched) | **eclipse at 12 h**: cross-epoch EB |
| 12800329 | eclipse | real 18 % eclipse (52 DN/s) | flat |
| 12109278 | EB | two eclipses (155 DN/s) | **eclipse at 10 h**: EB confirmed |
| 11900323 | near-miss (oot) | slow trend: in the halo patch at x ≈ 1050, y ≈ 1830 | same trend: halo, not real |
| 14001789 | near-miss (oot) | = our #11924: periodic ~4.8 h, 2–4 % dips | **same in EP2**: real periodic variable/EB; their oot test rejects a real signal |
| 12906192, 11100892, 10903616, 13004120, 12005054, 13006545 | near-miss | nothing above noise | nothing |
| 12109226 | near-miss (pileup) | only in v1 (0.76 px match), noisy; no v2/EP2 star | — |

Summary: every MSOS eclipse is real in our data. 4 objects are new cross-epoch confirmations missed by our search
(12006475, 10103459, 12109278, 14001789 already ours at low rank); most were skipped because they are fainter than our
200 DN/s search floor. Their ~3.5 h "pileup" periodic signals show nothing in ours.
![p1](figures/m13_export/msos/msos_p01.png)
![p2](figures/m13_export/msos/msos_p02.png)
![p3](figures/m13_export/msos/msos_p03.png)

## Update 2026-12-14: fainter stars (`--fmin 50`)

User: "the EP1 v2, v3 and EP2 [exports] look like they have a cut of stars less than 200 DN/s. Can we lower that limit?"

Why the floor was there: 200 DN/s is the **transit-search** floor (`search_v2.py`). The DIA light curves
(`lightcurves.npz`) already exist for *every* master star, so nothing is re-measured; only the export selection changes.

```mermaid
flowchart LR
    N["lightcurves.npz<br/>(all ~1e6 master stars)"] --> S{"flux_ref > FMIN<br/>(was 200, now --fmin 50)<br/>+ same other cuts"}
    S --> E["m13_&lt;version&gt;_f146_lightcurves_fmin50.fits<br/>new column in_search"]
    T["transit_search_clean.csv<br/>(only > 200 DN/s)"] -->|"search_*, cand_rank<br/>NaN / 0 below 200"| E
    E --> X["m13_xmatch_ep1_ep2_fmin50.fits"]
```

Code: `scripts/m13_export/export_lc.py` takes `--fmin N` (default 200 = old behaviour, old file names); with another value
the files get a `_fmin<N>` suffix, so the 200 DN/s files are untouched. New STARS column `in_search` (True = was in the
transit search; for stars below 200 DN/s, `search_*` = NaN, `cand_rank` = 0). The sbatch forwards extra options.

```bash
cd /home/mrizzo/roman-mast-tools && source ~/env.sh
sbatch --parsable --partition=mem-lg --array=0-2 scripts/m13_export/export_lc.sbatch --fmin 50            # job 93430
sbatch --parsable --partition=mem-lg --dependency=afterok:93430 scripts/m13_export/export_lc.sbatch xmatch --fmin 50   # job 93431
python -I scripts/m13_export/plot_rms_fmin.py      # login node, reads STARS HDUs only
```
SLURM as before (mem-lg, 4 CPU, 120 GB, 3 h); each task took ~1 min.

| version | stars > 200 (old) | new 50–200 | total | file |
|---|---|---|---|---|
| ep1_v2A | 88 116 | 78 202 | 166 318 | 1.93 GB |
| ep1_v2B | 88 127 | 78 209 | 166 336 | 1.93 GB |
| ep2_v3B | 112 368 | 102 408 | 214 776 | 2.52 GB |

EP1 ↔ EP2 matches < 0.05″: 137 280 (was 76 343).

Median robust rms (relative): 50–100 DN/s 2.6 % (all three); 100–200 DN/s 1.6–1.7 %; 200–400 DN/s 1.0–1.1 %.
The rms runs smoothly through 200 DN/s (no step), so the faint stars come from the same photometry.

![rms vs flux](figures/m13_export/rms_vs_flux_fmin50.png)

Not done: the transit search / candidate vetting was not rerun below 200 DN/s (the external list's 13802934-type
stars, see above, would need it).

## Update 2026-12-14 (b): no threshold at all (`--all`)

User: "don't do any threshold. export all the light curves". `export_lc.py --all` keeps every master star: no flux,
saturation or coverage cut. New STARS columns `saturated`, `near_saturated` (with `n_obs`, `flux_ref`, `in_search`) let a
reader make any cut later. Stars with no measurement have all-NaN rows (`flux_median` = NaN).

```bash
sbatch --parsable --partition=mem-lg --array=0-2 scripts/m13_export/export_lc.sbatch --all                    # job 93438
sbatch --parsable --partition=mem-lg --dependency=afterok:93438 scripts/m13_export/export_lc.sbatch xmatch --all   # job 93439
```

| file | stars | size |
|---|---|---|
| m13_ep1_v2A_f146_lightcurves_all.fits | 997 005 | 11.6 GB |
| m13_ep1_v2B_f146_lightcurves_all.fits | 997 005 | 11.6 GB |
| m13_ep2_v3B_f146_lightcurves_all.fits | 862 026 | 10.1 GB |
| m13_xmatch_ep1_ep2_all.fits | 377 503 matched < 0.05″ | 8 MB |

Read rows with `memmap=True` and `h['FLUX'].section[i, :]`; don't load the whole 2.9 GB array per HDU unless needed.
