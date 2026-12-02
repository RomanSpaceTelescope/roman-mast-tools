# CRDS linearity residual with the new context roman_0093 (2026-11-28)

**Question.** A colleague said `roman_0093.pmap` is a new CRDS context. Does it change the classical-linearity
money plot of [crds_linearity_residual_wfi_2026-11-27.md](crds_linearity_residual_wfi_2026-11-27.md) (which ran under `roman_0078.pmap`)?

**Answer. No. The result is identical.** 0093 keeps the **same linearity references** (`roman_wfi_linearity_0055`–`0072`)
and the same saturation, refpix and dark-decay references. The per-superpixel residual changes by at most 3×10⁻⁴ %
(float32 rounding). It is still 0.30–0.71 % (median superpixel per SCA), SCA 5 worst, and the ±0.3 % ripple is still there.
So a new linearity reference (if one is expected) is **not** in 0093.

## What changed between 0078 and 0093 (for these 18 exposures)

```mermaid
flowchart LR
  U["L1 uncal, PID 1011 v001 o001 e1, WFI01–18"] --> C{"crds.getrecommendations<br/>context 0078 vs 0093"}
  C -->|same| S["linearity, saturation, refpix,<br/>darkdecaysignal, integralnonlinearity"]
  C -->|new| N["mask (dq_init), dark, gain, readnoise"]
  N -->|only mask is used by --save-diffs steps| R["romancal diffs → superpixel ε(Q)"]
  S --> R
```

| reftype | 0078 → 0093 (e.g. SCA 1) | used here? |
|---|---|---|
| linearity | 0072 → 0072 (all 18 SCAs unchanged) | yes |
| saturation, refpix, darkdecaysignal, integralnonlinearity | unchanged | yes |
| mask | 0060 → 0087 (new on every SCA) | dq_init; no superpixel lost (1024/1024 on every SCA) |
| dark, gain, readnoise | new on every SCA | not used by the diffs steps (dark only enters the full L2) |

## Commands

```bash
cd ~/roman-mast-tools; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
# server default context is already roman_0093 (crds.client.api.get_default_context('roman'))
# wrapper = _runs/lin1011/run.sbatch + `export CRDS_CONTEXT=roman_0093.pmap`, outputs to *_0093 dirs
#   SBATCH: --partition=mem-med --cpus-per-task=2 --mem=40G --time=02:00:00
sbatch --array=1-18 _runs/lin1011_0093/run.sbatch     # job 64961, 18/18 COMPLETED, 8.3–9.5 min each
Q1=15000 Q2=55000 RAWMAX=25 python scripts/lin1027/plot_resid.py s3-nexus/01011/lin_resid_0093 notes/figures/lin1011_0093 1 \
    "PID 1011 RCS flat, visit 001 obs 001 exp 1, CRDS roman_0093" s3-nexus/01027/lin_resid
python scripts/lin1027/compare_contexts.py s3-nexus/01011/lin_resid s3-nexus/01011/lin_resid_0093 \
    notes/figures/lin1011_0093/compare_0078_vs_0093.png
```
Each `_l1.json` records `crds_context: roman_0093.pmap`. Outputs: `s3-nexus/01011/l2_diffs_0093/`, `s3-nexus/01011/lin_resid_0093/`.

## Money plot (roman_0093)

![fpa](figures/lin1011_0093/lin_resid_fpa.png)

Same as the 0078 version: raw drop 14–22 %, corrected max|ε| 0.30–0.71 % per SCA.
Also redone: [example SCA 1](figures/lin1011_0093/lin_resid_example_sca01.png), [per SCA](figures/lin1011_0093/lin_resid_per_sca.png).

## Direct comparison

![cmp](figures/lin1011_0093/compare_0078_vs_0093.png)

(a) every superpixel lies on the 1:1 line; (b) ε(0093) − ε(0078) vs charge is zero. Numbers per SCA:
`notes/figures/lin1011_0093/compare_0078_vs_0093.json` (max |Δε| ≤ 2.7×10⁻⁴ %, rms ≤ 2×10⁻⁶ %).

## Follow-up
- Ask the colleague which reftype 0093 was meant to update. For linearity it changes nothing; the new gain/readnoise/dark
  affect L2 rates and noise, not this shape test.

## Full diff of the context (added 2026-11-28)

`python -m crds.sync --contexts roman_0078.pmap roman_0093.pmap` (mappings only), then
`python -m crds.diff $CRDS_PATH/mappings/roman/roman_0078.pmap $CRDS_PATH/mappings/roman/roman_0093.pmap --roman`.
Eleven WFI reftypes changed. A row "applies to flight data" when the changed entry is the latest USEAFTER date in force for
exposures after 2026-09.

| reftype | change | applies to flight data? |
|---|---|---|
| linearity, inverselinearity, saturation | 18 SCAs replaced, **2023-08-01 entry only** | **no**: the 2026-09-01 entry (e.g. linearity_0072) is unchanged |
| gain, readnoise | 18 replaced (only one USEAFTER exists) | yes |
| dark | 18 added | yes |
| epsf | 144 replaced (2020-01-01, the only entries) | yes |
| flat | 144 replaced + 1152 added (many dated entries, 2026-09-24 → 11-11) | yes |
| mask | 18 replaced + 36 added | yes |
| distortion | 72 flight + 18 earlier replaced | yes |
| photom | 18 replaced | yes |

So the linearity test above can't change. The changes that matter for flight data are flats, photom, distortion, ePSF, gain,
readnoise, darks and masks. Those affect L2 count rates, zero points and WCS, which means roman-phot results.

## Forced: the new in-flight linearity from 0093 on PID 1011 (added 2026-11-28)

**Why forcing is needed.** In `roman_wfi_linearity_0007.rmap` (0093) every SCA has two entries:
`2023-08-01 → roman_wfi_linearity_00{73..90}` (**new**, `pedigree INFLIGHT 2026-09-15 2026-11-15`, fitted to TVAC1/2 + SCIPA
+ in-flight **PID 1011 (CAR 143) and PID 1027 (CAR 094)**) and `2026-09-01 → 00{55..72}` (old, `GROUND`, unchanged).
CRDS takes the latest USEAFTER before the exposure, so **flight data still get the ground files**. The in-flight files are
filed under the earlier date, which looks like a delivery mistake: worth reporting to the CRDS / calibration team.
They are different numbers (WFI01 0074 vs 0072: constant term differs by up to 274 DN, linear term by up to 0.16 in a 64×64 block).

**Code change.** `roman-l1-batch calibrate --override REFTYPE=FILE` (repeatable): sets romancal's `override_<reftype>` on every step
that uses that reftype. A bare CRDS name is fetched into `CRDS_PATH`. It is recorded in `--info-json` under `overrides`.
`scripts/lin1027/superpix_resid.py` now accepts a full path in `meta.ref_file.linearity`.

```bash
# per SCA: lin = the 2023-08-01 entry of roman_wfi_linearity_0007.rmap for WFI$ss
# SBATCH: --partition=mem-med --cpus-per-task=2 --mem=40G --time=02:00:00
roman-l1-batch calibrate $f --out-dir $tmp/out --save-diffs --override linearity=$lin --info-json ...
sbatch --array=1-18 _runs/lin1011_0093lin/run.sbatch        # job 64985, 18/18 COMPLETED
Q1=15000 Q2=55000 RAWMAX=25 python scripts/lin1027/plot_resid.py s3-nexus/01011/lin_resid_0093lin notes/figures/lin1011_0093lin 1 \
    "PID 1011 RCS flat, v001 o001 e1, linearity from 0093 (in-flight, forced)" s3-nexus/01027/lin_resid
```

![fpa new lin](figures/lin1011_0093lin/lin_resid_fpa.png)

![per sca new lin](figures/lin1011_0093lin/lin_resid_per_sca.png)

![old vs new](figures/lin1011_0093lin/compare_old_vs_newlin.png)

| SCA | old → new file | max\|ε\| median (%) old → new | p95 (%) old → new |
|---|---|---|---|
| 1 | 0072 → 0074 | 0.39 → 0.34 | 0.48 → 0.48 |
| 2 | 0065 → 0086 | 0.46 → 0.43 | 0.55 → 0.50 |
| 3 | 0066 → 0083 | 0.38 → 0.35 | 0.54 → 0.43 |
| 4 | 0060 → 0080 | 0.46 → 0.37 | 0.64 → 0.44 |
| **5** | 0055 → 0085 | **0.71 → 0.37** | **0.99 → 0.46** |
| 6 | 0059 → 0088 | 0.57 → 0.43 | 0.67 → 0.49 |
| 7 | 0057 → 0079 | 0.47 → 0.46 | 0.57 → 0.56 |
| 8 | 0058 → 0089 | 0.34 → 0.38 | 0.43 → 0.46 |
| 9 | 0063 → 0082 | 0.37 → 0.36 | 0.45 → 0.44 |
| 10 | 0061 → 0077 | 0.40 → 0.38 | 0.50 → 0.47 |
| 11 | 0062 → 0081 | 0.49 → 0.35 | 0.66 → 0.42 |
| 12 | 0064 → 0075 | 0.61 → 0.39 | 0.72 → 0.45 |
| 13 | 0069 → 0078 | 0.42 → 0.39 | 0.55 → 0.48 |
| 14 | 0071 → 0084 | 0.40 → 0.34 | 0.53 → 0.41 |
| 15 | 0070 → 0090 | 0.45 → 0.39 | 0.54 → 0.46 |
| 16 | 0056 → 0073 | 0.39 → 0.40 | 0.47 → 0.47 |
| 17 | 0067 → 0076 | 0.30 → 0.41 | 0.42 → 0.54 |
| 18 | 0068 → 0087 | 0.57 → 0.52 | 0.68 → 0.67 |

- **The SCA-to-SCA excess is gone.** SCA 5 0.71 → 0.37 %, SCA 12 0.61 → 0.39 %, SCA 11 0.49 → 0.35 %. All SCAs are now 0.34–0.52 %.
  SCA 17 gets worse (0.30 → 0.41) and SCA 8 slightly worse.
- **The ±0.3 % ripple (period ≈ 17k DN) is still there, with the same phase on all SCAs.** So it is not the ground fit. It is
  common to both sets of files, which suggests the polynomial form or the data used for both fits.
- **Not independent.** The new files were fitted to PID 1011 and 1027, so this is partly a self-test. PID 1025 (CAR 173) is the
  independent check (below).

## How the two linearity files differ (added 2026-11-29)

`scripts/lin1027/compare_lin_curves.py` evaluates both polynomials C(R) = Σ c_k R^k on a 64×64 sample of the central
512² block of every SCA (via `_runs/lin1025/curves.sbatch`: mem-med, 2 CPU, 16 GB, 1 h; job 67131).

![curves](figures/lin_curves_0093/lin_curves_old_vs_new.png)

- **The new file has a different gain-vs-charge shape.** Local gain dC/dR new/old − 1 is **+1 to +2.5 % at R < 1000 DN** on 15 of 18 SCAs,
  crosses zero at ≈ 4–5×10³ DN, and is **−0.5 to −0.9 % above 10⁴ DN**. SCAs 5, 8, 17 differ: −0.5 % at low R.
- That is a ≈ 2–3 % change in gain between 500 and 15 000 DN. The 1011 ramp metric is almost blind to it: it drops differences 1–2 (Q < 5×10³)
  and a gain-like scale goes into the flat.
- Numbers per SCA at R = 500 / 2000 / 5000 / 15000 / 40000 DN: `figures/lin_curves_0093/lin_curves_old_vs_new.json`.

## LOLO (PID 1024) CRNL with the new linearity (added 2026-11-29)

Follows the run-for-record chain of [lolo_panel_c_diagnosis_2026-11-23.md](lolo_panel_c_diagnosis_2026-11-23.md). Only the L2 slopes change.

```mermaid
flowchart LR
  L1["828 F106 L1 ramps<br/>pass 27 v012–016 (180)<br/>pass 34 v002–007 (648)"] --> C["roman-l1-batch calibrate<br/>--override linearity=(0093 in-flight)<br/>romancal 1.2.0, job 65015"]
  C --> L2["s3-nexus/01024/l2_lin93/"]
  L2 --> I["6 record inventories copied,<br/>F106 keys → l2_lin93"]
  I --> R["roman-lolo run --image dumo<br/>same sets / counts / pedestal shapes<br/>jobs 65050–65055"]
  R --> P["perexp_compare.py (65058)"] --> F["run_for_record.py (65059)"]
```

```bash
cd ~/roman-mast-tools; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; R=s3-nexus/01024; N=$R/lin93
# L1 -> L2, one task per ramp: mem-med, 2 CPU, 30 GB, 2 h, --requeue; 828/828 COMPLETED
sbatch --array=0-827%100 _runs/l1_lolo_lin93/l1.sbatch                       # job 65015 (list: _runs/l1_lolo_lin93/files.txt)
# inventories: $N/{lolo27_hybrid_dumo,lolo34_pedref_no60_dumo,lolo27_perexp_e{1,2},lolo34_perexp_e{1,2}}/lolo_files.csv
#   = the record inventories with the 828 F106 keys pointed at l2_lin93 (python one-off in the session)
# roman-lolo, slurm/run_tool.sbatch (cpun-2xlg, 8 CPU, 28 GB, 4 h), all --dependency=afterok:65015:
sbatch --array=0-17 slurm/run_tool.sbatch roman-lolo run --inventory $N/lolo27_hybrid_dumo/lolo_files.csv --out-dir $N/lolo27_hybrid_dumo \
  --sets 0102405027001012001_f106 --counts 300,600,1200 --image dumo \
  --pedestal-shape-file "$R/lolo27_hybrid/pedestal_ref/lamp_shape_F106_LED3_sca{sca}.fits" --slurm-array            # 65050
sbatch --array=0-53 slurm/run_tool.sbatch roman-lolo run --inventory $N/lolo34_pedref_no60_dumo/lolo_files.csv --out-dir $N/lolo34_pedref_no60_dumo \
  --sets 0102406034001002001_f106_p1,0102406034001002001_f106_p2,0102406034001002001_f106_p3 --counts 300,600,1200,3000 --image dumo \
  --pedestal-shape-file "$R/lolo34/pedestal_ref/lamp_shape_F106_LED3_sca{sca}.fits" --slurm-array                  # 65051
#   + the same two with lolo{27,34}_perexp_e{1,2} and --no-plots                                                     # 65052–65055
sbatch slurm/run_tool.sbatch roman-lolo report $N/lolo27_hybrid_dumo; sbatch slurm/run_tool.sbatch roman-lolo report $N/lolo34_pedref_no60_dumo  # 65056/7
sbatch scripts/lolo34/perexp_compare.sbatch $N notes/figures/lolo_record_lin93/perexp                                  # 65058
sbatch scripts/lolo34/run_for_record.sbatch notes/figures/lolo_record_lin93/perexp \
  notes/figures/lolo27_ped34/phot_sensitivity/phot_sensitivity.csv $N/lolo27_hybrid_dumo notes/figures/lolo_record_lin93/lolo_crnl_record_lin93.png \
  notes/figures/lolo_record/p27_allfilt_resid.csv notes/figures/lolo27_ped34/panelc/T8_inject_curves.csv               # 65059
```

![record lin93](figures/lolo_record_lin93/lolo_crnl_record_lin93.png)

Panels (d) and (f) use the old inputs (`phot_sensitivity.csv`, 7-filter residual): not recomputed. The pedestal shape files are the old ones
(they are normalised shapes, so a linearity change is second order).

**Median star CRNL over 18 SCAs (% per 4.4 dex, dumo):**

| run | LED 300 | LED 600 | LED 1200 | LED 3000 |
|---|---|---|---|---|
| pass 27, record (archive L2, ground lin) | −0.91 | +0.47 | −0.31 | – |
| **pass 27, new lin** | **−3.30** | **−1.36** | **−1.56** | – |
| pass 34, record (archive L2, romancal 1.0.3) | −4.78 | −2.96 | −0.26 | −0.65 |
| pass 34, romancal 1.2.0 skip-0, ground lin (control) | −4.78 | −2.98 | −0.28 | −0.64 |
| **pass 34, new lin** | **−6.65** | **−5.25** | **−2.52** | **−2.25** |

- **The control rules out romancal:** 1.2.0 with the ground file = archive to 0.02. **The shift is the linearity file.**
- **Every level moves by −1.3 … −2.4.** LED 1200 per-SCA mean (both passes): median −0.34 → **−2.17**. SCAs 8 and 17, the old "cleanest
  detections" (+0.84, +1.16), become −1.55, −1.05. Per SCA: `figures/lolo_record_lin93/lolo_crnl_record_lin93_led1200_per_sca.csv`.
- **Why:** lamp-on puts the stars on a pedestal of 10²–10³ DN more charge. With the new file the gain falls by ≈ 2–3 % between 500 and
  15 000 DN (curves above), so a star on a pedestal reads fainter. Star-mode CRNL cannot tell that apart from count-rate
  non-linearity. **The LOLO CRNL number depends on the classical linearity at the 1 % level, and the two CRDS files disagree by ~2 %/4.4 dex.**
- What does not change: the pass 27 − 34 offset at LED ≤ 600 (+3.5, +3.9) and the panel (c) dip. At LED 1200 the offset grows from 0.2 to 0.8.

## PID 1025 (CAR 173), LED bands 1–3: the independent check (added 2026-11-29)

1025 = RCS lamp through the DARK filter. Each visit is one lamp setting (`rcs.counts`) at several exposure times, at a fixed charge level
(≈ 200, 1.6×10³ or 2×10⁴ DN; rate × t ≈ const within a level). Inventory from MAST (`MastMissions(mission='roman')`, columns `led, counts,
exposure_time, pass`; `select_cols=['*']` returns only file names): band 1 = passes 1/10, band 2 = 4/5/13, band 3 = 7/16.
**It was not used to fit either linearity file.**

Selection: counts 123, 553, 2491 (rates 58–2200 DN/s, Q ≤ 2.4×10⁴ DN), every exposure time, first exposure of each (band, counts, t)
in passes 1, 4, 7, 16 → 45 settings × 18 SCAs = 810 ramps (`_runs/lin1025/tasks.csv`). Each ramp is run twice.

```bash
# one task per ramp: download L1, calibrate --save-diffs --no-prefetch twice (old = CRDS 0093 choice = ground; new = --override
# linearity=<in-flight>), keep superpixel npz only (superpix_resid.py + new cal_superpix.py); mem-med, 2 CPU, 40 GB, 2 h, --requeue
sbatch --array=0 _runs/lin1025/run.sbatch            # tests: 65092 (pipefail on `ls` of a missing L1), 65893 (cal 4088 px), 65954 ok, 3.2 min
sbatch --array=1-809%100 _runs/lin1025/run.sbatch    # job 66003: 701 ok, 108 failed = 3-read 9.5 s ramps (no ≥ 3 differences)
sbatch --array=<the 108> _runs/lin1025/run.sbatch    # job 66998, ramp-shape step made optional: 108/108 ok
sbatch _runs/lin1025/plot.sbatch                     # scripts/lin1027/plot_1025.py; mem-med, 2 CPU, 16 GB
```
Trap: under the 0093 ePSF rules, DARK-filter exposures fail the CRDS prefetch ('DARK' not in F062…F213) and it retries 3 × 30 s.
The pipeline itself runs fine. Use `--no-prefetch` for RCS/DARK data.

![1025](figures/lin1025/lin1025_money.png)

- **(a, b) Ramp residual:** same ±0.25 % ripple with both files (peak at 9×10³, trough at 1.6×10⁴ DN), same at every rate (58–2200 DN/s) and in all
  three LED bands. The ripple is a function of charge only, and the new file doesn't remove it.
- **(c, f) Largest residual per ramp:** new ≤ old on 16 of 18 SCAs, by 0.01–0.03 %. SCA 17 improves most (0.29 → 0.20). The ramp shape can't tell the files apart.
- **(e) L2 slope new/old:** −0.2 % at Q ≈ 1.5×10³ DN, **−0.4 … −0.9 % at Q ≈ 2×10⁴ DN** (SCA 5: −0.3 %, SCA 7: −0.9 %). The same
  gain-vs-charge change as in the curves. Any flux measured at high charge drops by up to ~1 % with the new file.
- **(d) Reciprocity** (same lamp setting, different exposure times and rates): see the figure. Lamp repeatability between exposures limits this
  to a few %, so it can't decide between the files at the 1 % level.
  The scatter is ±8 % between exposure times, so the lamp doesn't deliver a fixed total per setting. Old and new points overlap.

## PID 1027 example with the new linearity (added 2026-11-29)

Same as `figures/lin1027/lin_resid_example_sca01.png`, with the 0093 in-flight file forced (`_runs/lin1027_0093lin/run.sbatch` = the 1027 wrapper +
`CRDS_CONTEXT=roman_0093.pmap` + `--no-prefetch --override linearity=$lin`; mem-med, 2 CPU, 40 GB, 2 h; job 67078, 18/18 COMPLETED;
67077 was cancelled: a quoting bug in the copied `lin=` line).

```bash
Q1=3000 Q2=12000 RAWMAX=5 python scripts/lin1027/plot_resid.py s3-nexus/01027/lin_resid_0093lin notes/figures/lin1027_0093lin 1 \
    "PID 1027 RCS LED 6 flat, linearity from 0093 (in-flight, forced)"
```

New (in-flight, 0074):

![1027 new](figures/lin1027_0093lin/lin_resid_example_sca01.png)

Old (ground, 0072):

![1027 old](figures/lin1027/lin_resid_example_sca01.png)

(The plotted superpixel is picked automatically as a typical one, so it differs: (6,7) new vs (5,4) old.)

| all 18 SCAs, median | old | new |
|---|---|---|
| ε of difference 1 (Q ≈ 1.1×10³ DN) | +0.13 % | **+0.58 %** |
| ε of difference 2 (Q ≈ 1.8×10³ DN) | −0.23 % | +0.08 % |
| max\|ε\| over differences 3–18 | 0.44 % | **0.30 %** |

Per SCA: `figures/lin1027_0093lin/first_diffs_old_vs_new.json`.

- **Above 2×10³ DN the new file is better on every SCA** (0.44 → 0.30 %). The 3×10³ DN dip is shallower (−0.45 → −0.3 %).
- **Below 2×10³ DN it over-corrects:** the first difference rises by +0.45 % on 16 of 18 SCAs. That is the +1–2.5 % low-R gain in the curve
  comparison. The "first-read effect" (+0.2–0.35 % in the LOLO note) is mixed into this difference, so ~0.3 % of it may be the
  first-read effect rather than the linearity. Not settled.
- **This is the charge range that sets LOLO star CRNL** (stars on pedestals of 10²–10³ DN). The −1.8 %/4.4 dex LOLO shift and this +0.45 %
  first difference are the same feature of the new file.
- 1027 was used to fit the new file. 1025 (independent) agrees above 2×10³ DN and has no single-read ramps below that.

## Bottom line (2026-11-29)

1. 0093 contains new in-flight linearity files, but CRDS doesn't select them for flight data (USEAFTER 2023-08-01 < the ground files' 2026-09-01).
   Report this to the CRDS / calibration team.
2. Forced, they reduce ramp residuals above 2×10³ DN on 1011, 1027 and the independent 1025 (SCA 5 0.71 → 0.37 % on 1011). The ±0.25 % ripple
   with period ≈ 17k DN remains in all three.
3. Their gain at low charge is 1–2.5 % higher than the ground files. That moves LOLO star CRNL by −1.8 %/4.4 dex (median, LED 1200: −0.34 → −2.17)
   and lowers L2 rates at 2×10⁴ DN by 0.4–0.9 %. **Any CRNL number for the record depends on which linearity is used.** It needs a low-charge test
   that is independent of both fits, for example 1025 single-read ramps at Q < 2×10³ DN, or the LOLO lamp-off stars' own ramps.

## Before / after figure on PID 1025 (added 2026-11-29)

`scripts/lin1027/before_after_1025.py` via `SCRIPT=before_after_1025.py sbatch --export=ALL _runs/lin1025/before_after.sbatch s3-nexus/01025/lin1025
_runs/lin1025/tasks.csv notes/figures/lin1025/lin1025_before_after.png` (mem-med, 2 CPU, 8 GB, 20 min; job 67134). 702 ramps per file with ≥ 3 differences
(the 3-read 9.5 s ramps have none). Every difference is included, in log-spaced charge bins (≥ 20 ramp-differences per bin).
(`scripts/lin1027/before_after.py` = the same idea across 1011 / 1027 / LOLO: `notes/figures/lin_curves_0093/linearity_before_after.png`.)

![1025 before after](figures/lin1025/lin1025_before_after.png)

| Q (DN) | 1.0×10³ | 1.5×10³ | 2.1×10³ | 2.7×10³ | 3.7×10³ | 8.8×10³ | 1.6×10⁴ | 2.1×10⁴ |
|---|---|---|---|---|---|---|---|---|
| ε before (%) | +0.20 | −0.07 | −0.19 | −0.36 | −0.30 | +0.26 | −0.17 | +0.02 |
| ε after (%) | +0.44 | +0.26 | +0.14 | −0.09 | −0.15 | +0.23 | −0.19 | +0.02 |

- **2–6×10³ DN: after is better.** The −0.36 % dip becomes −0.15 %.
- **Above 6×10³ DN: no change.** The ±0.25 % ripple (peak 8.8k, trough 16k) is identical, in every LED band and at every rate.
- **1–2×10³ DN: after is worse.** It reads +0.26 % at 1.5×10³ DN where before reads −0.07 %. This matches 1027's first difference (+0.13 → +0.58 %),
  now on data that neither fit used. **The new file over-corrects at low charge by ≈ 0.3 %.** (Below 10³ DN both are positive: first-read effect.)
- **For LOLO:** star pedestals sit in that 10²–2×10³ DN range. The −1.8 %/4.4 dex CRNL shift with the new file is at least partly this
  over-correction, so the new file is not a better basis for CRNL. Next: put the 1025 ε(Q) below 2×10³ DN into a size estimate of the LOLO bias.
