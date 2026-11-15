# m13/ — M13 (program 1055) light-curve scripts

Copied on 2026-11-12 from `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work` (the S3 work folder, which stays the place where the data and outputs live). Orientation, results and run order: [docs/workflows/m13-light-curves.md](../docs/workflows/m13-light-curves.md).

| Folder | What |
| --- | --- |
| `sca02/` | whole-SCA02 pipeline: `tile.py`, `merge.py`, `phot.py`, `lc.py`, `decontam.py`, `dia.py`, `dia_lc.py`, `search.py`, `export_lc.py`, `slurm/`, `dia/`, `var/` (var, LS, candidate pages, GIFs, `REPORT.md`, `candidates_final.csv`) |
| `allsca/` | the same pipeline generalised by `M13_SCA`, streaming from MAST |
| top level, `slurm_*` | earlier box prototypes (`aper*.py`, `step*.py`, PSF checks) |

## Master star list (not in the repo, 143 MB)

`/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/master_sca02.csv` — 884 606 sources for SCA 02, built by `sca02/tile.py` + `sca02/merge.py`. Columns: `x_nat`, `y_nat` (native px of reference exposure `0105501001001004001_0001`), `flux_nat`, `saturated`, `near_saturated`, `iso`, `id`, plus fit-quality columns. Other SCAs: `…/m13_work/scaNN/master.csv` (not trusted, see the docs page).

Caveats
- Only scripts, sbatch files and small reports were copied; no data, figures or GIFs. Outputs stay on S3.
- Scripts still carry some hard-coded `W = …/m13_work` paths and older `/home/mrizzo/m13_work` ones (e.g. `step3_outer.py`, `psf_*.py`). Set the `M13_*` environment variables or edit `W` before running from here.
- `notebooks/m13_lc_tools.py` stays in `notebooks/` (the scripts import it).
