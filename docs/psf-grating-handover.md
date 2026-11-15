# roman-psf-grating: handover (updated 2026-10-21, late)

Nothing is committed. Modified: `roman_psf_grating.py`, `slurm/run_tool.sbatch`, `CLAUDE.md`,
`docs/reference/psf-grating.md` (all describe the current state; this file is the working log).

## Done today

- SLURM array mode (`--count` → `--slurm-array` → `--merge`) run on the cluster: 144/144 tasks, no 429s.
- Per-SCA all-filter angles: `--fit-sca-angles` (→ `angles.json`, `grating_angles_sca.csv`,
  `grating_angles_files.csv`, `grating_angles_fpa.png`, `grating_angles_filters.png`), `--angles-file`
  (re-extracts into `parts_sca_angles/`). 1043 EP3 p1 e2: B offset runs −1.0° (left SCAs 7-9) → +1.1°
  (right, 15/17); A +0.3…+1.7°, largest on SCAs 3/6/9/12, ~0 on 16-18.
- Background `--bg-mode ring` (default; full-circle median per radius). `box` (one level per arm)
  left the halo in and hid the bands; `side` is the original.
- `find_saturated` merges satellites (groups ≥ 20x smaller within 3 r_sat + 10 px of a bigger one).
- Check pages built in: `--check-plots N` (default 2, stars spread over the brightest quarter),
  `--check-at X,Y`; middle column = the left residual image along the arm; inner radius =
  max(first data, 30 px/µm × pivot, r_sat + 3); y range from the pipeline radii (dashed line).
- `grating_all_filters.png`: 3rd column = ratio to a power law; `grating_powerlaw.csv`.
  1043 w1/ring run: A p = 1.45 ± 0.04, B p = 1.03 ± 0.04 (in halo units: approximate).
- `--halo-term none|red|outside` (default none): see "Findings".

## Runs / folders

All 1043 runs live in `s3-nexus/01043/analysis/grating_runs/` (moved there 2026-10-21; the
names below are subfolders of it; one-off scripts in `scripts/`). The 10-epoch run is written
locally in `grating_1043_epochs/` (array parts need renames, which the S3 mount can't do) and moved
there when finished.

| Folder | What |
| --- | --- |
| `grating_1043_ep3_p1_e2/result_file_angles/` | width 4, box bg, per-file angles |
| `grating_1043_ep3_p1_e2/` | same, per-SCA angles; `angles.json` + angle report (the reference angles) |
| `compare_ep3_p1_exposures_1_2_4/` | `--compare` test on single exposures 1, 2, 4 (F158 A weaker in exp 4) |
| `grating_1043_epochs/` | EP1 p1, EP2 p2, EP3 p1-6, EP4 p1-2, 4 exposures per filter each (EP4's single F062 obs 1 dropped), width 2, ring, spike centring; `compare/` = `--compare` |
| `grating_1043_ep3_p1_e2_w1_ring/` | width 1, ring bg, per-SCA angles (bands visible again) |
| `grating_1043_ep3_p1_e{1,4}_w1_ring/` | exposures 1 and 4 of pass 1, same settings (persistence check: run, NOT looked at) |
| `grating_1043_ep3_p1_e2_checks_v2/` | 8 files (F062/F106/F158/F213 x SCA 3, 8), new check pages |
| `s3-nexus/01055/analysis/spectra/` | 1055 F087 SCA 9 bright star (n_sat 1450); `angles_star/` has star_angle.py, star_offsets.py, spike_center.py |
| `s3-nexus/analysis/grating_bright/` | 8 brightest Gaia stars (G 2.7-5.0) found in s3-nexus (`find_bright.py`, `bright_hits.csv`: 58 stars G < 7, 794 exposures); per star: width 1, `w2/` width 2; 1054 star also `w2_haloterm/` |

## Findings

- 1043 EP3: 6 passes × 8 filters × 4 exposures. Passes 1-4 same pointing (< 0.01"), P5/P6 shifted
  ~3.0"/2.2", roll same. Filter order per pass: F062 F106 F129 F158 F184 F146 F087 F213, 82 s apart.
- **Centres of very bright stars are wrong by 1-5 px** (grows with core size): 1055 star: spikes
  cross 0.85 ± 0.15 px below the tool's centre, grating arms 1.03 px below → the streaks start at the
  PSF centre, the centre is off. 1083 G 2.7 (40k sat px) and F213 G 4.7: streaks 3-5 px off the strip.
  `refine_center` caps the shift at 2 px.
- Inner structure: A shows extra bumps inside the band (1043/1055/1054: r ≈ 30-60 px and ≈ 75 px in
  F087/F106) — real (repeats A1/A2 and star to star), possibly other grating periods.
- Width ±2 px gives 20-40 % more flux than ±1 on bright stars; A is ~±3 px wide on the 1054 star.
- `--halo-term red` on the 1054 star: α = 0.4-1.4, over-subtracts badly inside r ≈ 60 (B2 to −10 ×
  halo) → the out-of-band light does not follow the halo profile; the smooth continuum is not halo
  leakage. Keep it off unless a better shape model shows up.

## Next (agreed / proposed)

1. DONE: spike-based centring (`--spike-center-min 200`); 8 bright stars redone in
   `grating_bright/*/spike/` (shifts 0.1-6.5 px). Still to do: rerun the 1043 test exposure with it
   (and redo `--fit-sca-angles`: the angles were measured around the old centres).
2. Look at exposures 1 vs 4 (persistence of the previous filter's streak; folders above).
3. Stacking plan agreed with the user: combine only the 4 exposures of a pass (per star, same pixels,
   clipped mean of the straightened strips), keep passes separate for trending; masks for neighbours
   (catalog) and other stars' spikes; null tests exp 1+2 vs 3+4.
4. Not started, stopped by the user: halo-removed version of the 1087 F146 SCA 3 overlay
   (round ring-median model vs round + harmonics m ≤ 6).
5. Normalise by the star's total flux (catalogue / Gaia) instead of the halo before fitting p.

## 2026-10-22: `roman-grating-spec` (new tool, uncommitted)

- `roman_grating_spec.py` + docs/reference/grating-spec.md: clean spectrum of one star from a
  roman-psf-grating run (trace fit, optimal extraction, robust median, template × λ^−2 comparison).
- Cause of the gaps/steps in 1028 `brightest_star_bg_compare.png`: hot/warm pixels in the ~1.4 px
  streak (strip mean × width), same radii in all undithered exposures; strips 0.3–2.5 px off the trace.
- 1028 EP14 P17 SCA01 F129 (11 UMi) vs IRTF K4−III HD 207991: A ∝ λ^−2.55, B ∝ λ^−3.45 overall.
  Output: `s3-nexus/01028/analysis/psf_grating_p17_sca01_side/spec/`.
- Next: same on other filters (does A follow λ^−2 from F062 to F213?) and on stars of other colours.
