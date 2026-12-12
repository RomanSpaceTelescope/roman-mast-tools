# Development notes

How to work on the code. For using the tools, see the [README](README.md)
and [docs/](docs/README.md).

## Setup

From the repository root:

```bash
pip install -e ".[dev,profile]"
pip install crds                  # calibrated zeropoints
```

The Python modules live in `src/`. Editable installs pick up edits at
once. After adding a module or a console script:

1. Add it to `py-modules` and/or `[project.scripts]` in `pyproject.toml`.
2. Run `pip install -e .` again.
3. Add one line to the file map in `CLAUDE.md`, a section with the details
   (design, defaults, test results, traps) to
   `docs/reference/module-notes.md`, and a line to the tools table in
   `README.md`; document it under `docs/reference/`.

To run a branch checked out somewhere else (e.g. a git worktree) with an
existing environment, put that checkout first on the path:

```bash
PYTHONPATH=$PWD/src python -c "import roman_phot; print(roman_phot.__file__)"   # check
PYTHONPATH=$PWD/src roman-phot ...                                              # console scripts too
```

## Where things are

[docs/reference/internals.md](docs/reference/internals.md) lists every
module, how streaming works, the optional dependencies, and the other
scripts and notebooks.

## Iterating without re-streaming

Streaming one SCA takes 5–15 s. For repeated runs on the same data:

- `roman-view-sca --cache-dir ./cache ...` saves the streamed arrays
  (`.npz`) and reads them back next time.
- `roman-phot --remake-mosaics <exp_label>_mosaic_data.npz` redraws the
  background mosaics without redoing photometry.
- `roman-color ... --from-cache` reuses the aligned FITS in `--out-dir`.
- `roman-fits --to fits` once, then work from the FITS files. They hold
  data in DN/s and a SIP WCS.
- The program-level tools (`roman-catalog`, `roman-ext-vet`,
  `roman-zoo-align`) read only CSV/FITS on disk and run in seconds.
- `roman-telem --ice-monitor --ice-cache-dir DIR` caches finished passes.

The pre-launch **simulated** tutorial set is also on
public S3 (checked 2026-10-01):

```bash
roman-view-sca --cache-dir ./cache \
    s3://stpubdata/roman/nexus/soc_simulations/tutorial_data/roman-2026.2/ \
    r0003201001001001004_0001_wfi11_f106_cal.asdf --phot      # one SCA, cached in ./cache
roman-phot --uri-file examples/tutorial_exposure_uris.txt     # S3 URI list, no token
```

`roman-view-sca` treats any `uri` that doesn't start with `s3://` as a local
folder.

## Testing

The tests are in `tests/` and run offline:

```bash
python -m pytest
```

`tests/test_workflow_*.py` run the 9 README workflows end to end on
synthetic L2 data made by `tests/synthetic.py`, so they need no network.
The tests marked `network` use small real public data from MAST and the
Engineering DB (no token; skipped with `--offline`). Run them before every change. Changes to measurements are
also checked on real data:

- **Photometry and classification.** Compare catalogs and `summary.csv`
  against `master` on the same exposure and SCAs. The tutorial notebooks
  in `notebooks/` (`tutorial_1_pipeline_stages.ipynb`,
  `tutorial_2_morphology_classification.ipynb`) show the expected behavior.
- **Program tools.** Use an exposure set with a good WCS (1062 EP1,
  2026-09-29) and look at the PNGs.
- **Memory.** On machines with ≤ 8 GB use `roman-phot --workers 1–2` and few
  SCAs, and run one heavy job at a time. Render processes are the first to
  be killed (see [workflows/photometry.md](docs/workflows/photometry.md)).

## Documentation

- `README.md`: front page only: install, every workflow in short
  (commands, key result, link) and the tools table. Per-tool detail goes in
  `docs/reference/`, not here: when the README grows a tool manual again,
  merges of long-running branches interleave it.
- `docs/workflows/`: step-by-step walk-throughs on real data, with real
  output.
- `docs/reference/`: every tool's options, outputs and behaviour.
- `slurm/README.md`: batch processing.

When a tool's options or outputs change, update its page in
`docs/reference/`, and any workflow that shows its output. Keep the `--help`
epilog examples runnable against current MAST data.
