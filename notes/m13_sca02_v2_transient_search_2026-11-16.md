# M13 SCA 02 v2: v1 transient/eclipse search on the DIA light curves (2026-11-16)

Goal: run the v1 search (`m13/sca02/search.py`, `m13_lc_tools.search`) on the v2 light curves
(option A `dia_A_var`, option B `dia_B_var`, 720 F146 exposures) and compare with v1 DIA.

## Commands (repo root; token not needed for search)
```
S=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02_v2/dia
for M in A B; do export M13_LCDIR=$S/dia_${M}_var/lc
  a=$(sbatch --parsable $S/slurm/search_v2.sbatch search)                       # A 50168, B 50170 (array 0-31, cpun-2xlg 2 CPU 48 G)
  sbatch --parsable --array=0 --dependency=afterok:$a $S/slurm/search_v2.sbatch report   # A 50213, B 50214
done
```
Env used by search (same as v1 DIA, `sca02/dia/lc/summary.txt`): `M13_DITHER=0 M13_ISO=0 M13_NTASK=32`,
`M13_MASTER=$S/master_sca02_v2.csv`. Cuts: clean (= dia_target), 200-5000 DN/s, >80 % coverage, star/aperture light > 0.3.
Note: the report job must be `--array=0`; the script's array directive would otherwise run 32 identical reports.

## Results
| | v1 DIA | v2-A | v2-B |
|---|---|---|---|
| searched stars | 98 571 | 88 116 | 88 127 |
| candidates (FAP 1e-3, vetted) | 26 | 19 | 20 |
| v1 candidates matched within 1 px | - | 12 / 26 | 10 / 26 |

Top v1 candidates, matched by position (`candidates_clean.csv`):
| v1 | snr v1 | depth v1 | v2-A snr / depth | v2-B snr / depth |
|---|---|---|---|---|
| 481245 | 234.5 | 0.207 | 219.2 / 0.207 | 214.2 / 0.202 |
| 521876 | 157.8 | 0.103 | 124.5 / 0.113 | 123.1 / 0.116 |
| 582044 | 58.0 | 0.063 | 56.9 / 0.063 | 60.8 / **0.366** |
| 586541 | 51.1 | 0.027 | 50.1 / 0.031 | 43.9 / 0.030 |
| 355793 | 19.8 | 0.030 | 18.7 / 0.030 | 34.4 / 0.028 |
| 337177 | 17.3 | 0.017 | 15.4 / 0.014 | not a candidate |
| 626764 | 15.7 | 0.014 | 11.7 / 0.014 | 13.8 / 0.013 |
| 337191, 337194 | 12.6 | 0.010, 0.004 | not a candidate | not a candidate |

Observations:
- The four deepest eclipses are recovered by both methods with depths within ~10 % (B's 582044 depth 0.37 is
  suspicious: one outlier point or a bad exposure in the box; check the light curve before quoting).
- Positions match to < 0.15 px: the v1 and v2 masters index the same stars.
- Completeness (injections, brightest / middle / faintest third) is lower for both v2 methods than for v1 at
  1-2 % depths: e.g. 2 % × 30 min, brightest third v1 0.84, v2-A 0.66, v2-B 0.64; faintest third v2 0.00-0.38 at 2 %.
  Because of the clean = dia_target selection, v2 searches fewer stars at the faint end.
- rms per tile (700-1500 DN/s, median): v1 0.50 %, v2-A 0.57 %, v2-B 0.71 %.

## Outputs
`$S/dia_A_var/lc/` and `$S/dia_B_var/lc/`: `search/part_*.csv`, `transit_search_clean.csv`, `candidates_clean.csv`,
`completeness.csv`, `rms_vs_flux.png`, `rms_per_tile.csv`, `summary.txt`, `figs/cand_<id>.png` (top 40).
Candidate IDs are v2 master rows (differ from v1 IDs; use positions to match).

## Not done yet
- Money plots (figures for notes/figures/m13_sca02_v2_dia/): cand light curves, rms vs flux, completeness vs depth.
- Visual vetting of the new (v2-only) candidates and of 582044 in B.

## Figures (notes/figures/m13_sca02_v2_transient/)
- `v1_vs_v2_candidates.png`: SNR and depth of the 12 (A) / 10 (B) v1 candidates recovered in v2, one point each.
- `completeness_v1_v2.png`: recovered fraction vs injected depth, averaged over all selected stars (30 and 120 min).
  v1 DIA is the most complete at every depth (e.g. 2 %/120 min: v1 0.88, A 0.67, B 0.67). The v2 deficit is
  partly the faint end, where v2's clean cut removes stars.

## Missed v1 candidates, inspected by eye (`m13/sca02_v2/missed_look.py`, SLURM 50251, `notes/figures/m13_sca02_v2_transient/missed_look.png`)
- 626779 (periodic eclipses, P ~ 4.8 h, v1 depth ~25 %): **real**. v2-B shows it clearly (depth ~16 %); v2-A keeps the period but
  the dips are damped to ~15 % and noisier, so A's search misses it. Cause not yet identified (the amplitude loss is in A's DIA).
- 337177 (slow ~1.7 % dip, 8.6-12.7 h): **real-looking** in all three. Missed by B only (A finds it as #54702).
- 337191 (~1 % dip): weakly visible in both v2 methods; marginal.
- 337194 (~0.5 %, bright, spike-flagged): barely above noise in v1 and v2; not a credible detection.
- 632524: broad hump, no clear eclipse. Not a candidate.
- 506731: dip follows neighbour #506730's flicker and a trend. Artefact.
