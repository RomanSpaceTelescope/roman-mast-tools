# Exploring roman-phot products on the Roman Research Nexus

`explore_phot_products.ipynb` lets anyone with RRN ROMCOM access search, preview and download the
roman-phot catalogs and quick-look pictures that the SMDC cluster writes to
`s3://smdc-rom-com-ops/rrn-ops/mrizzo/`. That bucket is read-only from the Nexus and is not
mounted there, so the notebook reads it with `s3fs`, using the session's own AWS credentials.

## Use it

1. Copy this folder (`explore_phot_products.ipynb` and `phot_browser.py`) to your Nexus home area.
2. Open the notebook with the **Roman Research Nexus 2026.2** kernel and run it top to bottom.
   Everything in `requirements.txt` already ships with that kernel.
3. If the data moves, set `ROOT` in the notebook, or set the `ROMAN_PHOT_ROOT` environment
   variable before starting.

The notebook explains every product. For use from your own code:

```python
from phot_browser import PhotArchive, search
arc = PhotArchive()                      # or PhotArchive('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo')
idx = arc.index()                        # one row per exposure; cached ~/.cache/roman_phot_browser
pts = arc.load_table(idx.exp_label[0], 'point_sources')
```

`PhotArchive` also accepts a local folder, so the same code works on the SMDC mount or on a
local copy of the output tree.

## Layout it expects

This is roman-phot's output tree (see `exposure_output_dir` in `roman_phot.py`):

```
{root}/{program}/exposures/{visit_id}_{exposure:04d}_{filter}/{exp_label}_{product}
                                                              overlays/{exp_label}_sca{NN}_overlay.png
                                                              zoo/{exp_label}_extended_zoo_p{NN}.png
{root}/p{program}_pass..._B..-G..-R.../rgb_*.png          (roman-color composites)
```

The notebook ignores the program-level `background/` and `image/` symlink folders and `_runs/`.
