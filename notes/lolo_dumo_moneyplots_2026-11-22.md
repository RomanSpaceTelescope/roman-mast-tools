# LOLO: data vs dumo, romancal versions, star-mode money plots, pass 27 L1 → L2 (2026-11-22)

Written for: the CRNL / LOLO team, and for whoever picks this up next. Follows
[lolo_width_corewing_2026-11-22.md](lolo_width_corewing_2026-11-22.md) (same day, pixel mode). CRNL is in
**% per 4.4 dex**, star mode, F106, unless stated otherwise.

## Summary (read this first)

1. **Pass 27 star mode is small**: median +0.53 (data), range −0.10 … +2.45; 15 of 18 SCAs are 0 … +0.8.
   SCAs 17 (+2.45), 18 (+2.10) and 8 (+1.37) are the only ones above 1 %.
2. **The SCA-to-SCA pattern reproduces** between passes (r = 0.80 data, 0.79 dumo) and between ramp
   fits. The **absolute level does not**: dumo shifts everything by −0.8 (pass 27) / −1.2 (pass 34).
3. **Pass 34 is "far off" because of LED 300 / 600**: −2.7 / −1.2 vs pass 27's +0.4 / +1.1. At LED 1200
   and 3000 the passes agree to ±1 %. The bright stars change aperture flux between exposures by
   −0.4 … +0.9 %, 10–30× what CRNL can produce, and that flux change fakes CRNL ∝ 1 / pedestal, so it
   hurts most at LED 300. The two lamp-off exposures (no lamp at all) differ by ~0.5 % too.
4. **Romancal version doesn't matter** (pass 34: archive 1.0.3 vs our 1.2.0 skip-0: identical to 0.05).
   Dropping the first two resultants (skip-2) moves LED 600–3000 up by ~0.6.
5. **dumo makes the LED 300 dip deeper**, so the dip is not an artefact of the optimal ramp weights.
6. In the per-SCA ratio plots, **only SCA 17 (and more weakly 18, 8) rise at every level in both ramp
   fits**: that is the cleanest CRNL detection. A joint α over levels averages levels that disagree.

## 1. Corrections to earlier notes

| note | said | actually |
|---|---|---|
| lolo_pass34_2026-11-18 | "archive L2 has no dumo image" | every L2 (pass 27 + 34, archive and our reprocessing) has `dumo`; we just ran `--image data` |
| lolo_pass34_summary_2026-11-20 §7 | "MAST has no 1024 L1" | MAST has 684 (pass 34) + 648 (pass 27) uncal; pass 27 rows have no `product_type` (see §6) |
| this session, earlier | "±2–3 % CRNL" | that is pass 34; pass 27 is −0.1 … +2.45 |

L2 versions (read from `meta.calibration_software_version`): pass 27 archive **1.1.0** (all 180 F106
files, has `jump_indices`), pass 34 archive **1.0.3** (69 of 684 checked), `l2_skip0` / `l2_skip2`
**1.2.0** (files are in exposure sub-folders). All have `dumo`.

## 2. Runs (all `source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"`, `R=s3-nexus/01024`)

`slurm/run_tool.sbatch`: `cpun-2xlg`, 8 CPUs, 28 GB, 4 h. `scripts/lolo34/dump_star_stamps.sbatch`: same
settings; it runs `roman-lolo run` unchanged and also saves every star's 15×15 residual stamp
(`<out>/stamps/*.npz`, ~0.9 GB per pass 27 run).

```bash
# pass 27 data, stamps only (fit = lolo27_hybrid)                                      job 57183
sbatch --array=0-17 scripts/lolo34/dump_star_stamps.sbatch --inventory $R/lolo27_stamps/lolo_files.csv \
  --out-dir $R/lolo27_stamps --sets 0102405027001012001_f106 --counts 300,600,1200 --image data \
  --pedestal-shape-file "$R/lolo27_hybrid/pedestal_ref/lamp_shape_F106_LED3_sca{sca}.fits" --no-plots --slurm-array
# pass 27 dumo (+ stamps)                                                          57203, report 57205
sbatch --array=0-17 scripts/lolo34/dump_star_stamps.sbatch --inventory $R/lolo27_hybrid_dumo/lolo_files.csv \
  --out-dir $R/lolo27_hybrid_dumo --sets 0102405027001012001_f106 --counts 300,600,1200 --image dumo \
  --pedestal-shape-file "$R/lolo27_hybrid/pedestal_ref/lamp_shape_F106_LED3_sca{sca}.fits" --slurm-array
# pass 34 dumo: archive (57204/57267), skip-0 (57268/57269), skip-2 (57270/57271); same as their data runs
sbatch --array=0-53 slurm/run_tool.sbatch roman-lolo run --inventory $R/lolo34_pedref_no60_dumo/lolo_files.csv \
  --out-dir $R/lolo34_pedref_no60_dumo --sets 0102406034001002001_f106_p1,0102406034001002001_f106_p2,0102406034001002001_f106_p3 \
  --counts 300,600,1200,3000 --image dumo \
  --pedestal-shape-file "$R/lolo34/pedestal_ref/lamp_shape_F106_LED3_sca{sca}.fits" --slurm-array
#   skip-0/2: --inventory/--out-dir $R/lolo34_skipN_dumo, --pedestal-shape-file $R/lolo34_skipN/pedestal_ref/...
```

Caveat: the dumo runs reuse pedestal shapes built from the `data` images.

## 3. Results

### Per level, median over units

| run | 300 | 600 | 1200 | 3000 | joint |
|---|---|---|---|---|---|
| pass 27 data | +0.44 | +1.12 | +0.16 | – | +0.53 |
| pass 27 dumo | −0.91 | +0.47 | −0.31 | – | −0.27 |
| pass 34 archive (1.0.3) data | −2.70 | −1.16 | +0.34 | +0.36 | −0.59 |
| pass 34 archive dumo | −4.78 | −2.96 | −0.26 | −0.65 | −1.85 |
| pass 34 skip-0 (1.2.0) data | −2.72 | −1.12 | +0.38 | +0.38 | −0.62 |
| pass 34 skip-0 dumo | −4.78 | −2.98 | −0.28 | −0.64 | −1.86 |
| pass 34 skip-2 data | −3.29 | −0.44 | +0.86 | +1.08 | −0.07 |
| pass 34 skip-2 dumo | −4.67 | −2.47 | +0.66 | −0.69 | −1.44 |

dumo − data per unit: pass 27 −0.78 (rms 0.27), pass 34 −1.15 (rms 0.99).

### Why pass 34 differs: star flux changes between exposures

Median aperture flux change (lamp-on − lamp-off) of the brightest stars, `lolo_star_residuals.csv`:

| | 300 | 600 | 1200 | 3000 |
|---|---|---|---|---|
| pass 27 | +0.13 % | +0.33 % | +0.13 % | – |
| pass 34 p1 / p2 / p3 | 0.00 / −0.44 / −0.30 % | +0.13 / −0.31 / −0.43 % | +0.60 / −0.01 / +0.09 % | +0.93 / +0.32 / +0.37 % |

CRNL at the fitted α predicts only 0.02–0.06 % for a 200 DN/s peak pixel, rising with P, and never
negative. Lamp-off reference choice moves the joint value by ~2.7 (pass 27 +1.98 / −0.74; pass 34 p1
−1.29 / +2.09). So the two passes agree within that systematic.

### Money plots

| figure | what | script |
|---|---|---|
| [money_star_pass27.png](figures/lolo27_ped34/money_star_pass27.png), [_dumo](figures/lolo27_ped34/money_star_pass27_dumo.png) | (a) focal plane, (b) per SCA vs pass 34, (c) all stars Δ/ΣP vs flux, solid = one α, dashed = per-level α | `scripts/lolo34/money_pass27_star.py RUN27 RUN34 OUT [data\|dumo]` |
| [stars_ratio_focal_plane_data.png](figures/lolo27_ped34/stars_ratio_focal_plane_data.png), [_dumo](figures/lolo27_ped34/stars_ratio_focal_plane_dumo.png) | pass 27, Δ/(kΣP) − 1 per SCA, ±0.3 % | `scripts/lolo34/stars_ratio_focal_plane.py` with `LOLO_SETS`, `LOLO_SUB`, `LOLO_YLIM`, `LOLO_TITLE` |
| [pass 34 data](figures/lolo34_summary/writeup/stars_ratio_focal_plane_data_0p3.png), [dumo](figures/lolo34_summary/writeup/stars_ratio_focal_plane_dumo_0p3.png) | same, 3 pointings | same (defaults = pass 34); dumo per-SCA table `figures/lolo34_summary/no60/crnl_per_sca_star_dumo.csv` |
| [diff_psf_by_flux.png](figures/lolo27_ped34/diff_psf_by_flux.png) | median symmetrised difference PSF per flux bin, % of pedestal, vs CRNL model | `scripts/lolo34/plot_diff_psf.py STAMPS RUN OUT` |
| [alpha_per_star_focal_plane_data.png](figures/lolo27_ped34/alpha_per_star_focal_plane_data.png), [_dumo](figures/lolo27_ped34/alpha_per_star_focal_plane_dumo.png) | α − 1 per star (aperture excess ÷ that star's ∂Δ/∂α), as CRNL vs flux; a power law is flat | `scripts/lolo34/alpha_per_star_focal_plane.py` via `alpha_per_star.sbatch` (`mem-med`, 2 CPU, 24 GB; jobs 57468/57469). See §3b. |

Reading notes:
- Δ/(kΣP) − 1 is **not** α − 1; the same α gives a bigger value at low pedestal (larger S/P), hence one
  solid line per level. The per-star α plot is the direct one.
- Pooling pointings with different α made the model lines spike (bright bins dominated by one pointing,
  e.g. SCA 17: +3.9 / +3.0 / +0.3). Fixed: each pointing binned alone, data and model medians averaged
  with the same weights, bins kept only if every pointing has ≥ 10 stars.
- Difference PSF: bright stars gain up to +9 % of the pixel pedestal (aperture sum) at LED 300, 3–6× the
  CRNL model; that matches ε·F/P with ε ≈ 0.13 % (falls ∝ 1/P from LED 300 to 1200), and the centre pixel
  dips (PSF width). So most of the bright-star excess is flux / PSF change, not (only) CRNL.
- LED 300 dips (−0.05 … −0.1 % pass 27, −0.15 … −0.3 % pass 34) at 50–1000 DN/s on nearly every SCA,
  then recovers: no power law does that.

### 3b. Per-star α − 1 vs flux (the direct α plot)

- **data**: on every SCA and every level, CRNL rises steeply with star flux, ≈ −2 … −4 at 10–100 DN/s to
  +2 … +4 above 1000 DN/s. Not a power law; the joint value is just where the slope crosses the middle.
- **dumo**: LED 600 and 1200 are ~flat above ~100 DN/s, near 0 (±1) on most SCAs; **SCA 17 and 8 flat at
  +1 … +2**, 18 ≈ +0.5. LED 300 still rises from ≈ −4 to 0 on nearly every SCA.
- So the flux trend of the data image is mostly the optimally weighted ramp fit, not the detector. The
  cleanest statement (dumo, LED ≥ 600): CRNL ≈ 0 on most SCAs, +1 … +2 % per 4.4 dex on SCAs 17 and 8.
  LED 300 has a separate, flux-independent-looking additive problem; leave it out until understood.
- Next: the same plot for pass 34 (stamps needed: run `dump_star_stamps.sbatch` on lolo34 data/dumo), and
  a joint fit on LED ≥ 600 with dumo.

## 4. Pass 27 L1 → L2 with romancal 1.2.0 (in progress)

- `roman_mast.py`: new `--product-type any` = no product_type filter, not even the one `--kinds`
  implies (pass 27 L1 rows have no product_type, so `--kinds uncal` found 0 rows). Uncommitted.
- Download (job **57388**, `_runs/l1_p27/download.sbatch`, `cpun-2xlg`, 8 CPU, 16 GB, 6 h): **done, 648 files**
  in `s3-nexus/01024/l1/`.
  `roman-asdf --program 1024 --visit-id '0102405027*' --product-type any --kinds uncal --enumerate-products --workers 8`
- L1 → L2 (job **57389**, `--array=0-647%100`, `_runs/l1_p27/l1_p27.sbatch` = pass 34 skip-0 wrapper,
  `mem-med`, 2 CPU, 30 GB, 2 h, `--requeue`) → `s3-nexus/01024/l2_p27_rc120/<exposure>/`. Running at log-off.

## Next steps

1. When 57389 is done: `roman-lolo list $R/l2_p27_rc120`, rebuild the hybrid pedestal
   (`scripts/lolo34/hybrid_pedestal.*`), `roman-lolo run --image both`, compare with `lolo27_hybrid`.
   Expect little change (pass 34 showed 1.0.3 ≈ 1.2.0).
2. Look at the per-star α plots; make them for pass 34.
3. Joint fit on LED ≥ 600 only (both passes), to see if "SCA 17/18/8 positive, rest ≈ 0" holds.
4. Fit a per-exposure flux scale (common to all SCAs) together with α; the lamp-off pair pins it.
