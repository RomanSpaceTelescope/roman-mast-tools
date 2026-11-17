# Pixel Clarity colour settings in roman-zoom / roman-hips (issue #223), 2026-11-16

Issue #223 (mjrfringes): set colours in Pixel Clarity on the HiPS folders,
export the JSON, then have roman-zoom make the browser product with those
colours from any number of mosaics. User docs:
[docs/workflows/pixel-clarity-colour.md](../docs/workflows/pixel-clarity-colour.md).

## What was built

```mermaid
flowchart TD
    J["mosaic_color.json<br/>(format pixel-clarity-color v2)"] --> S["roman_pixclarity.ColorScheme<br/>channels: lo/hi, curve, mix, inputs<br/>look, requireAll"]
    P["PATHs: mosaic dirs, &lt;label&gt;_hips dirs,<br/>or a folder holding them"] --> M["match_inputs<br/>by label (file minus _hips), else filter"]
    S --> M
    M --> Z["roman-zoom: ColorMosaicSource<br/>ref grid = biggest mosaic<br/>_OnGrid: same grid as is / WCS resample"]
    M --> H["roman-hips: export_color<br/>each order from its FITS tiles"]
    Z --> R["ColorScheme.render<br/>value → x → curve → Σ mix → 8 bit → look → 8 bit"]
    H --> R
    R --> O1["&lt;name&gt;_zoom/index.html (+ mbtiles, tiff)<br/>+ pixel_clarity_color.json"]
    R --> O2["&lt;name&gt;_hips/ png|jpg tiles, Moc, properties<br/>+ pixel_clarity_color.json"]
```

The render steps, per pixel, are the file's own `pipeline` text (see the
roman_pixclarity module doc).

## Environment and commands

No MAST token, no S3 and no real mosaics on this machine (dev container, 10
cores, 7 GB RAM), so everything is on synthetic roman-mosaic folders written
by `tests/test_roman_pixclarity.make_mosaic` (same tiles/ layout and header
keywords as roman-mosaic). Python: the main checkout's `.venv-scratch`
(`.venv` points at a missing interpreter), `PYTHONPATH=<worktree>`, pytest
installed with `uv pip install --target` into the run folder. No SLURM jobs.

```bash
R=~/claude-issue-runs/issue-223; PY=<repo>/.venv-scratch/bin/python; export PYTHONPATH=$PWD
# the issue's attachment (needs auth): curl -H "Authorization: token $(gh auth token)" -L <url>
$PY $R/scripts/make_field.py $R/field 3000 2400            # 4 filters, one grid
$PY $R/scripts/make_field.py $R/field_rot 3000 2400 rot    # F087 on a rotated, offset grid
$PY $R/scripts/make_field.py $R/field_big 8000 6000        # timing
$PY -m roman_zoom --color-json $R/attach/mosaic_color.json $R/field --format html,tiff
$PY -m roman_hips --color-json $R/attach/mosaic_color.json $R/field
$PY -m roman_zoom --rgb $R/field/filter_F087_n12 $R/field/filter_F129_n36 $R/field/filter_F184_n84 --format tiff
$PY $R/scripts/money_plot.py                               # reference check + figure
```

## Results

![money plot](../docs/img/pixel_clarity_color_synthetic.jpg)

| Check | Result |
| --- | --- |
| Example file's `curve` vs its stretch/contrast/bias | max difference 5e-6 (5-digit rounding) |
| roman-zoom output (lossless TIFF, full res) vs a separate per-pixel Python version of the recipe | 19,713 / 19,713 pixels identical; 287 blank pixels all background |
| Colour HiPS tile vs recipe on the channels' FITS tiles | identical (unit test) |
| F087 resampled from a rotated grid vs the one-grid run | median 2 counts, 95 % ≤ 9, 99 % ≤ 15 (out of 255) |
| 3000 × 2400 × 4, html + tiff | 2.7 s |
| 8000 × 6000 × 4, html | 8.0 s, 0.94 GB peak RSS |
| Colour HiPS, 3000 × 2400 × 4 (reusing the channel HiPS) | 3.5 s, 92 tiles |

## Lessons

- A roman-zoom `_zoom/` folder also has a `tiles/` subfolder (JPEGs). A
  "has tiles/" test took it for a mosaic. `roman_pixclarity.is_mosaic_dir`
  needs FITS in tiles/.
- GitHub issue attachments (`user-attachments/files/...`) return 404
  without auth. Use `gh auth token`.
- The `.venv` of the main checkout is broken in this container. Use
  `.venv-scratch`, which has no pytest.
