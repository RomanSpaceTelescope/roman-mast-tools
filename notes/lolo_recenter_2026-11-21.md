# LOLO pixel mode: ePSF re-centring of the lamp-off images (2026-11-21)

Written for: the CRNL / LOLO team. Follows
[lolo_pass27_ped34_2026-11-20.md](lolo_pass27_ped34_2026-11-20.md) (hybrid pedestal, pass 27 F106).

## The question

In pass 27, pixel-mode CRNL disagrees with star mode and with pass 34 (r ≈ 0.1). Its per-level values
seem to follow the star centroid shift lamp-off → lamp-on, which is the same on every SCA (pointing):

| LED | shift x (mpx) | pixel CRNL (% / 4.4 dex) | star CRNL |
|---|---|---|---|
| 300 | +0.2 … +2.3 | +0.6 … +4.7 | ~+0.4 |
| 600 | +1.9 … +3.8 | +2.2 … +6.7 | ~+1.1 |
| 1200 | −3.3 … −5.8 | −0.2 … **−11.8** (SCA 12) | ~+0.2 |

Hypothesis: the undersampled PSF (FWHM ≈ 1.2 px) turns a shift d into a dipole, R ≈ −F d·∇ψ, which the
per-pixel fit reads as CRNL. Aperture sums (star mode) cancel it. Fix: move the lamp-off images onto
the lamp-on star positions before the pixel fit.

## What was implemented (`roman_lolo_fit.py`, `--recenter`)

```mermaid
flowchart TD
  O[each lamp-off exposure O_t] --> S[isolated stars: no neighbour in 21 px,<br/>SNR ≥ 20, unsaturated, ~2–3k per SCA]
  S --> E[4× oversampled ePSF<br/>build → fit centroids → rebuild, 3×]
  E --> M[ePSF centroids on lamp-on − P<br/>d = median of bright half, per exposure]
  M --> C[every 5σ peak of O_t, crowded ones too:<br/>fit A, centre with the ePSF;<br/>O_t += A·E(u−d) − A·E(u), 13×13 stamp]
  C --> F[pixel fit: model S and Δ = on − O use the moved images<br/>star mode unchanged unless --recenter both]
  F --> K[check: star moments on/off shift again → fit.json recentered_motion]
```

- New functions: `EPSF`, `build_epsf`, `fit_epsf` (ported from `scripts/lolo34/stacks.py`),
  `epsf_from_image`, `measure_shift`, `shift_field`, `recenter_image`.
- Options: `--recenter none|pixel|both` (**default none**, see below), `--recenter-model shift|affine`.
- Each lamp-off exposure gets its own ePSF and shift. This matters: in pass 27 the two lamp-off exposures
  are themselves 6–9 mpx apart in x and up to 10 mpx in y.
- Only the shift is removed, not the width change: CRNL itself changes the core/wing ratio.
- fit.json `levels[].recenter` (d per exposure, n stars, n sources) and `recentered_motion`;
  `lolo_summary.csv` gets `shift_x_recentered`, `shift_y_recentered`.

**Synthetic test** (`_scratch/recenter/synth.py`, 1024², 1500 stars, σ = 0.55 px, true d = (+0.020, −0.010)):
measured (+0.0189, −0.0103) px; residual rms on bright pixels 4.3 % → 0.56 %. The method works when
the shift is the only effect.

## Commands

Repo root, `source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"`, `R=s3-nexus/01024`.
`slurm/run_tool.sbatch` defaults: partition `cpun-2xlg`, 8 CPUs, 28 GB, 4 h.

```bash
# NB: the pass 34 command below lacked --sets <the three _p1/_p2/_p3 labels>; add it next time
cp $R/lolo27_hybrid/lolo_files.csv $R/lolo27_hybrid_rc/
sbatch --array=0-17 slurm/run_tool.sbatch roman-lolo run --inventory $R/lolo27_hybrid_rc/lolo_files.csv \
  --out-dir $R/lolo27_hybrid_rc --counts 300,600,1200 --image data \
  --pedestal-shape-file "$R/lolo27_hybrid/pedestal_ref/lamp_shape_F106_LED3_sca{sca}.fits" \
  --recenter pixel --slurm-array                                                    # 54696
sbatch --dependency=afterok:54696 slurm/run_tool.sbatch roman-lolo report $R/lolo27_hybrid_rc   # 54697
# pass 34, same as reference lolo34_pedref_no60 + --recenter (54 units)
sbatch --array=0-53 slurm/run_tool.sbatch roman-lolo run --inventory $R/lolo34_pedref_no60_rc/lolo_files.csv \
  --out-dir $R/lolo34_pedref_no60_rc --counts 300,600,1200,3000 --image data \
  --pedestal-shape-file "$R/lolo34/pedestal_ref/lamp_shape_F106_LED3_sca{sca}.fits" \
  --recenter pixel --slurm-array                                                    # 54716 (+ report 54717)
python scripts/lolo34/compare_recenter.py $R/lolo27_hybrid $R/lolo27_hybrid_rc $R/lolo34_pedref_no60 \
  notes/figures/lolo_recenter [$R/lolo34_pedref_no60_rc]                           # login node
```

## Results (pass 27)

### 1. Money plot: re-centring does not change pixel mode

![pixel − star vs shift](figures/lolo_recenter/pixel_minus_star_vs_shift.png)

Left: no re-centring; right: re-centred. The points barely move.

| pixel mode, 18 SCAs | old | re-centred |
|---|---|---|
| joint median CRNL | +1.32 | +1.29 |
| rms (pixel − star) | 1.16 | 1.19 |
| r with pass 34 pixel | 0.11 | 0.10 |
| per level median, LED 300 / 600 / 1200 | +1.59 / +3.11 / −0.37 | +1.64 / +3.16 / −0.48 |
| SCA 4 / 12 at LED 1200 | −10.1 / −11.8 | −10.5 / −11.9 |

![per SCA](figures/lolo_recenter/crnl_per_sca_recenter.png)

### 2. Why: a shift is (mostly) not what biases pixel α

A pure shift makes an **antisymmetric** dipole: half of each star's pixels go up, half go down, at the
same rate. In a fit of α over all pixels this cancels to first order. A mpx shift can't make −12 %. The
correlation of (pixel − star) with the shift (r = 0.70) is a **level** effect: all SCAs share one shift
per level, so with 3 levels "shift" and "level" can't be told apart. Whatever drives pixel mode is the
same per level on every SCA, and symmetric (or a level-dependent pedestal/selection effect).

### 3. The check after correction is not clean

![shift before / after](figures/lolo_recenter/shift_before_after.png)

Star-moment shifts after correction: x goes from ±5 mpx to ±2–4 mpx. y gets **worse** on several SCAs
(up to +5 mpx). Moment centroids (500 brightest stars, 3-px aperture) and ePSF centroids (bright half
of the isolated stars) disagree in y before correction too, e.g. SCA 2 LED 600: moments +1.7, ePSF
mean −4.5 mpx. Moments of an undersampled PSF have a pixel-phase bias, but a common shift should
survive the median. So one of the two estimators is biased at the few-mpx level. **Not resolved.**

### 4. Pass 34 (54 units, 3 pointings, job 54716)

The submission had no `--sets`, so the array also ran the pass 27 filters (180 units in the inventory);
`compare_recenter.py` keeps only the `6034` sets. All 54 pass 34 units are there.

| pass 34 pixel mode | reference | re-centred |
|---|---|---|
| median joint CRNL | +0.67 | +0.90 |
| change per unit (re-centred − ref) | | +0.11, rms 1.03 |
| per level 300 / 600 / 1200 / 3000 | −3.89 / −1.32 / +2.56 / +2.86 | −3.44 / −1.03 / +2.68 / +2.55 |
| r(pixel, star) per unit | 0.58 | 0.56 |
| pointing-to-pointing r (pixel) | 0.81 / 0.76 / 0.79 | 0.75 / 0.67 / 0.62 |
| pass 27 vs pass 34 per SCA (pixel) | 0.09 | 0.02 |

Star mode is unchanged (as designed). Re-centring adds ~1 % rms of scatter per unit and doesn't bring
pixel mode closer to star mode or to the other pass. Same conclusion as pass 27.

## Conclusions

1. The re-centring is in roman-lolo and works on synthetic data, but on pass 27 it **does not change
   pixel-mode CRNL** (≤ 0.1 % per 4.4 dex). The pointing shift is not why pixel mode disagrees.
2. So `--recenter` is **opt-in** (default `none`), so default results don't change.
3. Pixel mode's per-level pattern (+1.6 / +3.1 / −0.4) and the SCA 4/12 outliers at LED 1200 need a
   symmetric explanation: PSF width change (w ≈ +3·10⁻³ at LED 600), pedestal map under sources, or
   pixel selection. They are not a centring problem.
4. Pass 34 confirms it (below): recentering moves pixel CRNL by +0.11 ± 1.0 per unit and makes the three pointings agree slightly *less*.

## Possible next steps

- Settle moments vs ePSF centroids in y (inject a known shift into a real lamp-off exposure).
- Stack pixel-mode residuals per level (R/F vs radius) to see whether the excess is core-symmetric.
- SCA 4/12 LED 1200: residual maps of the pixel fit (which pixels drive −12 %).
