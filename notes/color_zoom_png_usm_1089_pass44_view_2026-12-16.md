# 1089 pass 44: export of a Pixel Clarity view as PNG + zoom, with unsharp mask (2026-12-16)

**Goal**: take the view the user had open in Pixel Clarity (3 colours F213 red, F158 green, F062 blue, `F*_n03`
mosaics of pass 44, centred near 13:29:52.975 +47:13:37.98) and make two products with `roman-zoom`, using the
colours saved in `p1089_pass44_mosaic_color.json` and the 1084-style unsharp mask (USM) σ = 15 px:
a full-resolution PNG and a browser zoom pyramid. Same recipe as
[color_zoom_png_usm_1089_2026-12-16.md](color_zoom_png_usm_1089_2026-12-16.md) (pass 45, whole field); this one is a box.

## What the view was (from `get_view`)
| item | value |
|---|---|
| view centre | RA 202.4713, Dec +47.2101 (user's coordinates: RA 202.47073, Dec +47.22722, about 1′ north) |
| field of the window | 1795″ × 933″ (17830 × 9270 native px at 0.1006″/px) |
| rotation | −78.5° (Pixel Clarity turned the sky; `roman-zoom` always writes north up) |
| curves | F213 lo/hi 1.14/150, F158 0.14/100, F062 0.10/60, all log; saturation 1.4 (all in the JSON) |

```mermaid
flowchart LR
  V[Pixel Clarity view] -->|Export colour settings| J[p1089_pass44_mosaic_color.json]
  J --> R
  M["3 mosaic folders pass44/filter_F*_n03"] --> R["roman-zoom --near RA Dec --radius 16.5 --usm 15,1"]
  R --> B[cut a square box from the 3 mosaics]
  B --> C[curves + mix + USM on luminance + saturation 1.4]
  C --> P[PNG bin 1, 2, 4]
  C --> Z[zoom pyramid: index.html + tiles]
```

## Why a 16.5′ box
`--near` cuts a **square, north-up** box; it cannot reproduce a rotated window. A 1795″ × 933″ window turned by
−78.5° covers about 1273″ (E-W) × 1946″ (N-S) on the sky, so a half-width of 16.5′ (= 990″, a 1980″ square,
about 19 700 px) holds the whole view with a little margin. To see only what was on screen, rotate the PNG by
78.5° (or crop it); the zoom pyramid is north up too.

## Commands
```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
sbatch scripts/color1089/run_pass44_view.sbatch      # job 96090: mem-lg, 1 node, 8 CPU, 100 GB, 4 h
# = roman-zoom --color-json $D/p1089_pass44_mosaic_color.json $D \
#     --near 202.47073 47.22722 --radius 16.5 --usm 15,1 \
#     --format png,html --png-bin 2,4 --name p1089_pass44_view_usm15 --out-dir $D/zoom_view_usm15
#   (D = s3-nexus/01089/mosaics/pass44; RA/Dec from 13:29:52.975 +47:13:37.98: 13.498049 h x 15 = 202.47073 deg)
```
Meaning of the options for a first-year student: `--usm 15,1` blurs the brightness with a Gaussian of σ = 15 pixels
and adds back (1 ×) the difference "sharp − blurred", which raises local contrast without changing colours.
`--png-bin 2,4` also writes copies shrunk by averaging 2 × 2 and 4 × 4 pixel blocks, for quick looks.

## Outputs
`s3-nexus/01089/mosaics/pass44/zoom_view_usm15/` (RESULTS BELOW)

RESULTS_PLACEHOLDER
