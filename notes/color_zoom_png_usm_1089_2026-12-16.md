# 1089 pass 45 colour zoom + PNG with unsharp mask (2026-12-16)

**Goal**: roman-zoom pyramid and full-resolution PNG of the 3 pass-45 mosaics (F213 red, F158 green, F062 blue,
`F*_n09`) coloured with `p1089_pass_46_mosaic_color.json` (Pixel Clarity), plus the 1084-style unsharp mask (USM) σ = 15 px.

## New: `roman-zoom --usm` and `--format png`
```mermaid
flowchart LR
  T[bin1 tiles of 3 filters] --> C[Pixel Clarity curves + mix]
  C --> U["USM on luminance: Y2 = Y + a (Y - blur(Y, σ)), colour ratios kept"]
  U --> L[look: saturation 1.4]
  L --> P[PNG full res + bin N]
  L --> Z[pyramid: html / mbtiles / tiff]
```
- `--usm SIGMA[,AMOUNT]` (σ in native px, amount default 1) works with `--color-json`; each strip of rows is read with a 6σ margin so tile edges show no seams. USM acts before the 8-bit rounding and the look, as in `scripts/color1084/render_box_usm.py`.
- `--format png` writes `<name>.png` at bin 1 (the whole image is held in RAM, 3 B/px); `--png-bin 4,8` adds `<name>_binN.png` (block-reduced from the finished colours, not from the values).
- Code: `ColorMosaicSource(usm=...)`, `write_png`, `ColorScheme.render(usm=...)`.

## Commands
```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
sbatch scripts/color1089/run.sbatch     # job 95454: mem-big-st, 1 node, 8 CPU, 300 GB, 12 h
# = roman-zoom --color-json $J $D --usm 15,1 --format png,html,tiff --png-bin 4,8 \
#     --name p1089_pass46_color_usm15 --out-dir $D/zoom_usm15      (D = s3-nexus/01089/mosaics/pass45)
```
Test (job 95452, 2′ radius around RA 84.585 Dec −69.122, mem-med 4 CPU): 2184² px PNG in < 2 min, no seams, stars and filaments sharpened.
Future use on any composite: same command with another JSON and mosaic folder.
