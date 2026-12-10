# Dragon's-breath RGB composite, PID 1020 WFI06 (2026-11-27)

![money plot](figures/dragon1020/dragons_breath_rgb.png)

The plume of scattered light under a bright star on WFI06 is strongly chromatic: F106/F129/F158 streaks do not overlap, while the diffraction spikes (neutral colour) do. This is what you would expect from a rough scatterer just above the SCA, with the image showing one cross-section of its speckle pattern.

## Data
`s3-nexus/01020/analysis/dragons_breath/l2/` (`s3-nexus` = config.ini root `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/`):

| colour | file |
|---|---|
| blue | r0102001002001003001_0004_wfi06_f106_cal.asdf |
| green | r0102001002001004001_0004_wfi06_f129_cal.asdf |
| red | r0102001002001005001_0004_wfi06_f158_cal.asdf |

Downloaded on the login node (I/O only, 0.21 GB each):
```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
for v in 3 4 5; do roman-asdf --visit-id 010200100200100${v}001 --exposure 4 --detector 6 \
    --kinds cal --output-root s3-nexus/01020/analysis/dragons_breath/_dl; done
# then moved the .asdf files to .../dragons_breath/l2/
```

## Method
```mermaid
flowchart LR
  A[3 cal.asdf] --> B[fill DQ!=0 pixels<br/>3x3 median, keep saturated]
  B --> C[DAOStarFinder stars<br/>match to F129, median shift]
  C --> D[integer-shift 501x501 cutouts]
  D --> E[clip 1..25 DN/s, sqrt]
  E --> F[R=F158 G=F129 B=F106 PNG]
```
Script: `python -I scripts/dragon1020/composite.py <l2 dir> <fig dir>` (login node: three 501×501 cutouts, takes a few seconds).

**Section convention (lesson):** the sections given (`[4:504,804:1304]` etc.) are numpy **[rows, cols]**, 1-based, i.e. y first. Read as DS9 `[x,y]` they land on empty sky. Star centroids confirm this: 23 matched stars give F106 − F129 = (dx, dy) = (+2.94, +2.58) px and F158 − F129 = (+2.00, −0.06) px. Rounded, these reproduce the given cut-outs exactly (F106 x+3/y+3, F158 x+2).

| band | measured shift (dx,dy) | DS9 section [x,y] |
|---|---|---|
| F106 | +2.94, +2.58 | [804:1304, 4:504] |
| F129 | ref | [801:1301, 1:501] |
| F158 | +2.00, −0.06 | [803:1303, 1:501] |

Bad-pixel fill is display only (~2.8e5 flagged pixels per full SCA).

![panels](figures/dragon1020/dragons_breath_panels.png)

## Next iterations (open)
- Sub-pixel registration (the F106 residual is 0.4 px in y), a compass, a wider field that includes the parent star, an asinh stretch to compare with sqrt.

## Context figure: full focal plane + inset

![context](figures/dragon1020/dragons_breath_context.png)

All 18 SCAs × 3 filters for exposure 0004 (54 `_cal.asdf`, 11 GB) downloaded into the same `l2/`:
```bash
for v in 3 4 5; do roman-asdf --visit-id 010200100200100${v}001 --exposure 4 --kinds cal --workers 8 \
    --output-root s3-nexus/01020/analysis/dragons_breath/_dl; done   # then moved into l2/
```
Built on SLURM (job 63434, ~10 min):
```bash
#SBATCH --partition=mem-lg --cpus-per-task=4 --time=01:00:00 --output=_runs/dragon_context_%j.out
python -I scripts/dragon1020/context.py s3-nexus/01020/analysis/dragons_breath/l2 .../fig 8
```
```mermaid
flowchart LR
  A[54 cal.asdf] --> B[per SCA: DQ fill, integer star shift<br/>F106 +3,+3  F158 +2,0]
  B --> C[8x8 block mean, 1..25 DN/s sqrt]
  C --> D[fixed WFI layout<br/>roman_phot._WFI_SCA_LAYOUT, flipud]
  B --> E[WFI06 full-res cutout]
  D --> F[box + connectors + inset]
  E --> F
```
The canvas and inset are cached as `.npy` in `fig/`. Re-running the script only redraws the figure (a few seconds on the login node); `--recompute` reloads the data. The layout is the same one `roman-color --mosaic` uses: +X to the left, not north-up. The registration shift measured on WFI06 is applied to every SCA, which is good enough at 8× binning.

## One-SCA context (WFI06 only)

![context sca06](figures/dragon1020/dragons_breath_context_sca06.png)

`python -I scripts/dragon1020/context_sca.py s3-nexus/01020/analysis/dragons_breath/l2 .../fig 4` (login node, about 1 min: 3 files). Same DQ fill, star shifts and stretch as above. WFI06 is binned 4×4 (1022 px, 7.5′ across); the box is the 501×501 px (55″) cutout, shown unbinned on the right. The plume sits at the bottom edge of the detector (array rows 1–500), so its source is most likely just off the SCA. Re-running only redraws from `fig/context_sca06_bin4.npy`; `--recompute` reloads the data.

**Print version (2026-11-28):** white page by default (black text, frame and connectors; legend in dark red/green/blue), 300 dpi PNG plus vector PDF: `fig/dragons_breath_context_sca06.{png,pdf}`. `--dark` gives the old black-page version (`..._dark.{png,pdf}`). The image panels are unchanged, and labels on top of the data stay white.
`--no-title` drops the title and crops the page tight (`..._notitle.{png,pdf}`), for a caption-only figure.

### 2026-12-05 revision: black sky + detector-pixel ticks

**Why the background was grey.** The stretch was `sqrt(clip((I − 1)/(25 − 1)))` with a fixed black point of 1 DN/s. But the sky on WFI06 is ≈1.4–1.5 DN/s (sigma-clipped median of the 4×4-binned frame):

| band | sky [DN/s] | old sky level on 0–1 display scale |
|---|---|---|
| F158 (R) | 1.501 | 0.144 |
| F129 (G) | 1.459 | 0.138 |
| F106 (B) | 1.413 | 0.131 |

So the sky sat about 14 % up the sqrt curve (≈36/255) and looked dark grey, slightly reddish because F158 has the most sky. **Fix:** the black point for each band is now its own measured sky: `sqrt(clip((I − sky_b)/(25 − sky_b)))`. The sky is black and neutral, and the plume colours are unchanged. `--old-stretch` brings back the old look.

```mermaid
flowchart LR
  A[cached stretched .npy] --> B[invert: I = 1 + 24 v²]
  B --> C[sky_b = sigma-clipped median, per band]
  C --> D[re-stretch from sky_b to 25 DN/s, sqrt]
  D --> E[imshow with detector-pixel extent<br/>ticks 1..4088 / 801..1301, 1..501]
```

**Ticks.** Both panels are drawn in 1-based detector pixels (F129 frame): the full SCA has ticks at 1, 1024, 2048, 3072, 4088; the inset at x = 801…1301 and y = 1…501 in 100 px steps. The zoom box and connectors are in the same coordinates. Connectors are mid-grey (black ones vanished on the dark image).

Command (login node, redraw from cache, seconds):
```bash
source ~/env.sh
F=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01020/analysis/dragons_breath
for o in "" --no-title --dark; do python -I scripts/dragon1020/context_sca.py $F/l2 $F/fig 4 $o; done
```

Legend line ("RGB: R F158 G F129 B F106") removed (2026-12-05); give the colour mapping in the caption. Axes moved down to use the freed space.

Title removed by default (2026-12-05); the page is cropped tight. `--title` brings it back (`..._title.{png,pdf}`).

**Which exposure (for captions):** PID 1020, pass 2, segment 1, observations 003/004/005, visit 001, exposure 0004, detector WFI06. One 306.8 s exposure per filter, all on 2026-09-15:

| colour | filter | file | start (UTC) |
|---|---|---|---|
| B | F106 | r0102001002001003001_0004_wfi06_f106_cal.asdf | 09:22:08.7 |
| G | F129 | r0102001002001004001_0004_wfi06_f129_cal.asdf | 09:44:06.4 |
| R | F158 | r0102001002001005001_0004_wfi06_f158_cal.asdf | 10:06:13.5 |
