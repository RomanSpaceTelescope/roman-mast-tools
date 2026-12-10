# romancal drizzle at 0.055″ on one 1084 skycell: as-is vs our corrected inputs (2026-12-09)

Question (user): drizzle + 0.055″ grid for world-class 1084 mosaics? Survey of the Nexus found romancal 1.2.0's
`MosaicPipeline` (flux → skymatch → outlier_detection → resample/drizzle → source_catalog) as the only
sky-mosaic engine besides ours; it lacks selfcal / overlap sky / destripe, and its skymatch default
`subtract = False` is why MAST L3 tiles keep per-SCA sky steps (L3 lesson, notes/mosaic_1084_remake_plan_2026-12-07.md).
Test: our corrections feeding romancal's drizzle, on one skycell inside the 20′ F158 crop.

```mermaid
flowchart TD
  P[pick_skycell.py: skycell at crop centre + inputs touching it] --> L[481 F158 L2 SCAs]
  L --> A[rc_default: romancal defaults]
  L --> B[rc_raw_sub: skymatch subtract=True, pixfrac 0.7]
  L --> C[correct_l2.py: g·(d − pattern) − o/PHOTMJSR, GW corners DO_NOT_USE] --> O[rc_ours: skymatch skipped, pixfrac 0.7]
  A & B & O --> CMP[compare with the 0.11″ strong-mask crop]
```

- Skycell **261p72x37y67** (index 219566, centre RA 264.2899 Dec +73.1525, 5000² px at 0.055″ = 4.6′), 481 of
  the crop's 1790 F158 input SCAs touch it (romancal `find_skycell_matches`; job 84021, 12 min, most of it the
  first CRDS download of `roman_wfi_skycells_0002.asdf`, 1.3 GB).
- L2 = DN/s, cal_step flux/skymatch/outlier INCOMPLETE, PHOTMJSR 0.566 (WFI02). Patterns 4088² DN/s, 0.7 % NaN (→ 0).
- Offsets (o, g) = job 81889's `mosaic_inputs.csv` (one-pass overlap + plane with the same strong patterns:
  the same numbers the two-pass pass 1 produces). k = zp_k = 1 (skipped for romancal 1.2.0 / roman_0104).
- Not carried over: our per-input registration (≤ 0.05 px in the crop) — romancal uses the L2 WCS; no destripe
  (the bright-star row streaks will be in every variant).

| variant | inputs | skymatch | drizzle | outlier |
|---|---|---|---|---|
| rc_default | raw L2 | match, subtract=False (MAST-like) | pixfrac 1, square | on |
| rc_raw_sub | raw L2 | match, subtract=True | pixfrac 0.7 | on (pixfrac 0.7) |
| rc_ours | corrected L2 | skipped | pixfrac 0.7 | on (pixfrac 0.7) |

```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
C=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084; W=$C/rc_skycell; S=$C/skytest_crop/F158/overlap_plane_selfcal_strong
sbatch --partition=mem-big-st --ntasks=1 --cpus-per-task=2 --mem=16G --time=01:00:00 \
  --wrap "python scripts/rc1084/pick_skycell.py $C/l2 $S/filter_F158_n213/mosaic_inputs.csv _runs/rc1084/skycell_files.json"   # 84021
JC=$(sbatch --parsable --partition=cpu-lg --array=0-15 --ntasks=1 --cpus-per-task=2 --mem=12G --time=03:00:00 \
  --wrap "python scripts/rc1084/correct_l2.py $W/skycell_files.json $S/filter_F158_n213/mosaic_inputs.csv $S/patterns $W/corrected_l2")  # 84027
RUN="--partition=mem-big-st --exclusive --ntasks=1 --cpus-per-task=48 --mem=0 --time=24:00:00"
sbatch $RUN --wrap "python scripts/rc1084/run_mosaic.py $W/skycell_files.json rc_default $W/rc_default"      # 84028
sbatch $RUN --wrap "python scripts/rc1084/run_mosaic.py $W/skycell_files.json rc_raw_sub $W/rc_raw_sub"      # 84029
sbatch $RUN --dependency=afterok:$JC \
  --wrap "python scripts/rc1084/run_mosaic.py $W/skycell_files.json rc_ours $W/rc_ours $W/corrected_l2"     # 84030
```
`run_mosaic.py` = `skycell_asn(files, 'r01084', 'full')` → keep this skycell's asn →
`MosaicPipeline.call(asn, save_results=True, on_disk=True, resample_on_skycell=True, steps=...)`.

## Results

### Run time (why it was slow)
| step | rc_ours | rc_default | rc_raw_sub |
|---|---|---|---|
| flux | 39 min | 37 min | 41 min |
| skymatch | skipped | **11 h 34 min** | **11 h 40 min** |
| outlier_detection | 85 min (+38 min load) | 90 min | 89 min |
| resample | 37 min | — | — |
romancal skymatch on 481 overlapping inputs is the whole difference (pairwise footprint overlaps, apparently one CPU,
`on_disk` models re-read from S3). The other steps are ~40 min each, likely I/O from `on_disk` temp files on S3.
Correction job 84027 task 13 failed (S3 atomic rename); sweep 84047 failed (ZeroDivision in the `offset_dns` log line), 84048 filled the gap (`missing 0`).

### rc_ours (corrected L2, no skymatch, pixfrac 0.7, 0.055″)
- 5000² px, 100 % filled, 481 inputs / 195 pointings, pixel_scale_ratio 0.503, weight ivm.
- Sky median 0.1190 MJy/sr, robust σ per pixel 1.74e-3 MJy/sr (1.5 % of sky).
- Sky map (10×10 bin, 9-bin median filter): 1–5 % sky pixels −0.5/−0.4 % of median. **No SCA-edge steps are seen**,
  although the weight map shows the input footprints and a diagonal low-weight stripe. Positive blobs = galaxies/star halos.
- By eye at full resolution: sharp, no tiling or seams; diffraction spikes and wings intact.

![overview](figures/rc1084/rc_ours_overview.png)
![zoom](figures/rc1084/rc_ours_zoom.png)

## Comparison of all versions (2026-12-10)

rc_default (84028) and rc_raw_sub (84029) finished 12-09 19:57 / 20:02 UTC. The comparison is `scripts/rc1084/compare.py`
(metric definitions in its docstring). Everything is measured in arcsec-sized boxes, so 0.055″ and 0.11″ compare fairly.
The same 293 isolated, unsaturated stars (found on rc_ours) are measured in every version.

```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
sbatch --partition=mem-big-st --ntasks=1 --cpus-per-task=8 --mem=120G --time=3:00:00 \
  -o _runs/rc1084_compare_%j.out \
  --wrap "python scripts/rc1084/compare.py $W $S/filter_F158_n213/filter_F158_n213_bin1.fits $W/compare"   # 84953, 4 min
```
Two script fixes on the way (jobs 84863, 84902 failed): `gwcs.to_fits_sip` now returns a bare Header, not a tuple
(the old `[0]` failed silently → WCS None); the 0.11″ star positions needed `np.column_stack`.

```mermaid
flowchart LR
  D[rc_default] & R[rc_raw_sub] & O[rc_ours] --> M[compare.py: sky boxes, plane fit, noise, stars]
  X[0.11″ crop] -->|bilinear onto skycell grid + native| M
  M --> J[scores.json] & F1[skycell_sky.png] & F2[skycell_zoom.png]
```

| metric | rc_default | rc_raw_sub | rc_ours | our 0.11″ |
|---|---|---|---|---|
| sky (MJy/sr) | 0.1114 | 0.1114 | 0.1183 | 0.1182 |
| plane across cell (% of sky) | **2.11** | **2.10** | 0.21 | 0.30 |
| residual sky rms, 1.76″ boxes (%) | 0.082 | 0.083 | **0.060** | 0.062 |
| residual sky rms, 7″ boxes (%) | 0.069 | 0.072 | 0.058 | **0.043** |
| pixel noise (MJy/sr) | 0.00099 | 0.00126 | 0.00123 | 0.00073 (0.11″ px) |
| noise of 0.22″ box means (MJy/sr) | 0.00053 | 0.00055 | 0.00052 | **0.00047** |
| lag-1 correlation | 0.66 | 0.47 | 0.46 | 0.40 |
| single-pixel > 8σ spikes / arcmin² | 2.9 | 11.9 | 12.2 | 3.0 |
| star FWHM (″) | 0.291 | 0.278 | 0.278 | 0.334 (0.328 native) |
| star EE50 (″) | 0.369 | 0.352 | **0.330** | 0.352 (0.348 native) |

![sky](figures/rc1084/skycell_sky.png)
![zoom](figures/rc1084/skycell_zoom.png)

What this says:
- **The sky.** Both raw-input romancal versions keep a 2.1 % gradient across the 4.6′ cell. Setting skymatch to
  `subtract=True` does not remove it: romancal only matches a constant per input, and the gradient comes from the
  per-SCA patterns that our correction removes. Our corrections cut it 10× (0.21 %), the same level as our own mosaic.
  The 11.5 h skymatch run therefore buys nothing on this field.
- **Sharpness.** Drizzle at 0.055″ with pixfrac 0.7 gives EE50 0.330″, against 0.352″ for our 0.11″ bilinear mosaic
  (6 % smaller). FWHM 0.278″ vs 0.33″. The FWHM comes from counting pixels above half max, so at 0.055″ it moves in
  steps (rc_raw_sub and rc_ours give the same value). Use EE50 to rank versions.
- **Depth.** Per 0.22″ box, the noise is the same within 10 % in every version. Our 0.11″ mosaic is the lowest (0.47e-3
  vs 0.52e-3 MJy/sr), so the finer grid gives no depth. pixfrac 1 (rc_default) has the most correlated noise (0.66).
- **Spikes.** pixfrac 0.7 leaves 4× more single-pixel > 8σ "spikes" (12 vs 3 per arcmin²). Checked by eye below:
  they are **not** leftover cosmic rays on blank sky. They are bright-star structure plus drizzle speckle.
- **Verdict.** For 1084, use our corrections with romancal drizzle (pixfrac 0.7, skymatch skipped). It gives a
  sharper PSF and the same sky quality. The spikes need a better outlier pass first, and the run costs 3.4 h per 4.6′
  skycell on one node (mostly S3 I/O).

### What the spikes are (2026-12-10)

`scripts/rc1084/spikes.py` finds the spikes with the same rule as compare.py: > 8σ above a 5×5 median, the 3×3 maximum,
and the second-brightest neighbour < 2σ. It then plots stamps, a map on the drizzle weight, and histograms.
```bash
sbatch --partition=mem-big-st --ntasks=1 --cpus-per-task=8 --mem=120G --time=1:00:00 -o _runs/rc1084_spikes_%j.out \
  --wrap "python scripts/rc1084/spikes.py $W $S/filter_F158_n213/filter_F158_n213_bin1.fits $W/spikes"   # 85142, 2 min
```

| | rc_default | rc_raw_sub | rc_ours |
|---|---|---|---|
| spikes | 30 | 148 | 184 |
| median weight at spikes / median weight | 0.40 | 0.49 | 0.51 |
| rc_ours spikes found within 1.5 px | 2 % | 70 % | — |

![map](figures/rc1084/spike_map_hist.png)
![stamps](figures/rc1084/spike_stamps.png)

- **Where:** they cluster in the low-weight holes around saturated stars, where outlier detection and the DQ mask throw
  out about half of the inputs. They are almost absent in the clean sky (map, left).
- **What (stamps, 1.3″, local σ stretch):** pixels on PSF cores, diffraction spikes and wing edges, where a 5×5 median
  is a bad background. Near the bright star at (100, 2430), pixfrac 0.7 adds a salt-and-pepper speckle: few input
  drops land on each output pixel, so neighbouring pixels differ a lot. pixfrac 1 smooths this out, which is why
  rc_default has 6× fewer. The two pixfrac 0.7 versions share 70 % of the spikes, so the spikes come from the drizzle
  settings, not from our corrections. Our 0.11″ mosaic shows the same stars, coarser and smooth.
- **So:** the 12/arcmin² is a metric artefact near bright stars, not a cosmic-ray problem. Use the stamps for
  near-star photometry, not as a reason to drop pixfrac 0.7. A spike count restricted to weight > 0.8 × median would be
  the fair test. The 0.11″ crop grid is rotated 180° relative to the skycell, so its stamps are rotated for display.

Possible next steps: spike metric on weight > 0.8 × median only; try `outlier_detection` with a lower `snr`; time the run
with `on_disk` temp files on /dev/shm instead of S3.
