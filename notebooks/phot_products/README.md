# Browsing roman-phot products

`explore_phot_products.ipynb` searches, previews and downloads the catalogs and quick-look
pictures in a roman-phot output root: a local folder, or an `s3://` prefix read with `s3fs` and
your own AWS credentials. It also runs on the Roman Research Nexus (the 2026.2 kernel has
everything in `requirements.txt`).

## Use it

1. Copy this folder (`explore_phot_products.ipynb` and `phot_browser.py`) next to your data, or
   keep it in the repo.
2. Set `ROMAN_PHOT_ROOT` to the output root (the folder that holds the `{program}/` folders).
3. Open the notebook and run it top to bottom.

For use from your own code:

```python
from phot_browser import PhotArchive, search
arc = PhotArchive('/data/phot')          # or PhotArchive() with $ROMAN_PHOT_ROOT set
idx = arc.index()                        # one row per exposure; cached ~/.cache/roman_phot_browser
pts = arc.load_table(idx.exp_label[0], 'point_sources')
```

## Layout it expects

This is roman-phot's output tree (see `exposure_output_dir` in `src/roman_phot.py`):

```
{root}/{program}/exposures/{visit_id}_{exposure:04d}_{filter}/{exp_label}_{product}
                                                              overlays/{exp_label}_sca{NN}_overlay.png
                                                              zoo/{exp_label}_extended_zoo_p{NN}.png
{root}/p{program}_pass..._B..-G..-R.../rgb_*.png          (roman-color composites)
```

The notebook ignores the program-level `background/` and `image/` symlink folders and `_runs/`.
