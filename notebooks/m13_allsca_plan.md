# M13 (program 1055) F146 time series on all 18 SCAs: plan and log

Extends `m13_timeseries_next_steps.md` (SCA02, done) to the other 17 SCAs. Same 720 small-dither
exposures (observations 4–13, `--exclude-visit-id '0105501001001003*'`). Status of each step is
updated in the table at the end as work goes on.

## What changes compared with SCA02

| SCA02 | other SCAs | why |
|---|---|---|
| 720 L2 files downloaded (152 GB) | **streamed from MAST**, nothing kept but products | 17 × 720 = 12 240 files ≈ 2.6 TB |
| master list = CrowdPhot on a ×4 drizzle of all 720, in 64 tiles | **native stack of one observation (72 exp) + standard detection + ePSF fit** | density is far lower off SCA02; no drizzle exists |
| PSF = CRDS optical ⊛ pixel ⊛ σ 0.375 px + empirical core/halo correction, SCA02 only | **per-SCA ePSF** built from the stack's own isolated stars (roman_epsf), CRDS-based model as a check | the correction was measured on SCA02 |
| aperture pass and DIA pass each read the 720 files | **one streaming pass per (SCA, pointing)** doing positions, apertures and DIA together | halves the MAST traffic; a pointing's 10 exposures are what DIA needs in memory anyway |

Kept unchanged (lessons from SCA02): `data + dumo`; bad = `BAD_DQ_BITS | GW_AFFECTED_DATA | not finite`;
apertures r 1.5/2.5 without annulus, zeropoint + additive sky offset per exposure; no negative-flux
guard; > 5000 DN/s unusable for the search (×1.9 jumps); DIA with leave-one-out median reference of the
other 9 exposures at the same pointing, per-512-px-tile scale, shift terms (`M13_GRAD=1`), no dither
correction; decontamination of variable neighbours; search/var/LS from `m13_lc_tools`.

## Steps

0. **Generalise the SCA02 scripts** (`m13_work/sca02/*.py`, `notebooks/m13_lc_tools.py`): SCA number,
   reference exposure, master CSV, PSF file and output folder as arguments/env (`M13_SCA`), read L2 via
   `missions.read_product` (MAST) instead of the local folder, same code path for `--l2-dir` so SCA02
   can be rerun as a regression test (must reproduce `sca02/phot` and `sca02/dia` numbers).
   Output root: `m13_work/scaNN/` (same layout as `sca02/`).
1. **Native stack per SCA**: `roman-fits --stack` on observation 4 (72 exposures, 60 positions over
   ~4 × 4 px), all SCAs except 02 (`--scas`), streamed, reference = `004001_0001`, which is also the
   astrometric reference of the per-exposure positions. One job; ~72 × 17 files.
   Check NEXP and the guide-window strip on each SCA.
2. **Master list per SCA**: detection on the stack (roman-phot-style segmentation, threshold ~5σ,
   deblending), ePSF from isolated stars per SCA (3×3 zones if the PSF varies), fixed-detection PSF fit
   → `x_nat, y_nat, flux_nat, saturated, near_saturated, iso, id` (same columns as `master_sca02.csv`).
   Saturated stars: NEXP-hole recipe from `tile.py` (ring/core light test). Cut flux_nat > ~2 DN/s
   (SCA02 had ~10⁵ spurious sub-DN/s detections). Check by eye: the SCA nearest the core and one far one.
   If a SCA next to SCA02 is still crowded at the edge, run the tile CrowdPhot recipe on its stack there.
3. **Per-(SCA, pointing) pass** (SLURM array, 17 × 72 = 1224 tasks): stream the pointing's 10 exposures
   (data, dumo, err, dq, gwcs; re-sign URLs per file, 60 s expiry), then per exposure:
   positions (ref gwcs → sky → exposure gwcs + affine on isolated stars, per-SCA ePSF),
   apertures r 1.5/2.5, DIA ΔF with shift terms. Writes `scaNN/phot/parts/<exp>.npz/.json` and
   `scaNN/dia/parts/<exp>.npz/.json` exactly like SCA02, nothing else kept.
   First: 2 SCAs × 1 pointing as a test (time, memory, MAST download rate).
4. **Light curves per SCA**: `lc.py`, `decontam.py`, `dia_lc.py` (unchanged formulas).
5. **Search per SCA**: `search.py` (aperture: dither-corrected; DIA: `M13_DITHER=0 M13_ISO=0`),
   `var.py`, `ls.py`, report, injections on a few SCAs.
6. **Combine**: one candidate table over 18 SCAs (RA/Dec, SIMBAD match), rms vs AB per SCA,
   shareable FITS per SCA as `share/` (`export_lc.py`).

## Costs (estimates, to confirm with the step-3 test)

- Streaming: ~20–30 s per SCA file (MAST signed URL + 211 MB); step 3 ≈ 12 240 files ≈ 70–100 task-hours,
  step 1 ≈ 1224 files. Check where the traffic goes first (`roman-s3-check`).
- Memory per step-3 task: 10 exposures × 4088² × (data, err, dq, dumo) ≈ 3–4 GB + medians: 24 GB as for SCA02's dia.py.
- Products per SCA: parts ≈ as SCA02 (scaled by star count, lower), light curves a few GB.

## Code (2026-10-17)

Scripts in `A = m13_work/allsca/` (SLURM files in `A/slurm/`), outputs in `m13_work/scaNN/`:

| script | what |
|---|---|
| `common.py` | `M13_SCA`; file list (one MAST query, cached `scaNN/files.json`), `read()` = stream one file (`roman_fits._stream_one_sca` + `dumo`, retries) → (data + dumo) × area, err × area, bad mask, gwcs; REF gwcs cached `scaNN/ref_wcs.asdf`; per-SCA native PSF `scaNN/psf_native.npy`; overrides `M13_OUT`, `M13_MASTER`, `M13_PSF`, `M13_L2DIR` (local files) for the SCA02 regression test |
| `slurm/stack.sbatch` | array index = SCA: `roman-fits --stack` on observation 4 → `scaNN/stack/<group>/sca_NN.fits` |
| `master.py` | stack → `scaNN/master.csv` (+ `.json`, `M13_PNG=1` check PNGs) |
| `pointing.py` + `slurm/pointing.sbatch` | one (SCA, pointing) task: 10 streamed exposures → `phot/parts` + `dia/parts` |
| `lc.py`, `dia_lc.py`, `decontam.py`, `search.py`, `var.py`, `ls.py` | copies of the sca02 scripts, W = `scaNN/`, master = `master.csv`, PSF = `psf_native.npy`; decontam's SCA02 saturated-variable ids → `M13_SAT_KNOWN`; search.py points the viewer at the stack |
| `notebooks/m13_lc_tools.py` | `configure(sca, image, oversample, l2)`: cutouts from any image (native stack = oversample 1), L2 cutouts streamed when `l2=None` |

Measured so far:
- Streaming one SCA file: 13.5 s (7 s signed URL, 5 s arrays incl. dumo, 1 s SIP); gwcs usable after the 60 s URL expiry.
- Native PSF recipe on SCA02 reproduces `step4/psf_native.npy` to 0.35 % of the peak (the SCA02 core
  correction is the difference). SCA01: total 0.974, EE(1.5) 0.593, EE(2.5) 0.756 (SCA02: 0.577, 0.751).
- Stack: 22 min per SCA (72 inputs, registered to 0.01–0.02 px; SLURM 14890 SCA01, 14938 SCAs 3–18).
  Stack DQ is only 1 = NEXP 0; saturated cores are NEXP holes (0 in the core of the brightest).
- **Regression test passed** (SLURM 14891: pointing.py on SCA02 pointing 001_0001 from the local files, master_sca02 +
  step4 PSF → `sca02_regress/`): astrometry identical (n 3743, shift +0.0227/+0.0532, rms 0.0444), x/y ≤ 2.4e-4 px,
  aperture sums ≤ 0.02 DN/s (float32 vs float64 data), DIA dF < 0.1 σ for all 882 661 stars, same tile z/c.
  Timing on SCA02 (885k stars): stream + phot 1125 s for 10 exposures (3 threads; phot ~170 s each, dominated by
  the 885k-star apertures), DIA 286 s.
- Density from the stacks (peaks > 1 DN/s above sky, 2×2 binned): SCA11 22k, 05 20k, 03 19k, 01 15k, 06 8k,
  09/10/12 7k, 04 5k, the rest 2–3k (SCA02 has ~10⁶ master sources).

### Master list on SCA01 (SLURM 14937, 14957), what went wrong first
- First version: 71k sources, but diffraction spikes of bright stars came out as chains of sources (both passes),
  pass 2 added ~33k mostly PSF-mismatch residuals around stars, and only 4 saturated stars were found (the
  2–3 px ring test sits inside a native saturated core).
- Fixes (`master.py` now): saturated = NEXP hole with the 3–6 px light centred on it and wing flux > 3000 DN/s,
  plus fitted sources whose 3×3 core has NEXP < 0.5 × local (wing flux again); 1-px duplicates merged; **spike/halo
  veto** with an empirical outer template per SCA (median of data/flux over isolated 3000–50000 DN/s stars, ±80 px,
  spikes included, `outer_template.npy`): a source is dropped if its own peak < the light brighter stars put there
  (× 3 for pass 2), flagged `near_bright` (folded into `near_saturated`, so not "clean") if < 3 × (10 × flagged
  most isolated faint stars). `python master.py reflag` redoes the flags only.
- Result SCA01: 44 466 sources (25 425 dropped by the veto, 17.5k of them pass 2), 7 saturated, 4645 near_bright,
  clean 30–5000 DN/s 12 931, clean + iso 200–5000 DN/s 2255; ~24 min per SCA. Spikes gone by eye
  (`sca01/master_bright.png`); galaxies are split into a few point sources (they won't pass the search cuts).
  The native PSF still leaves "+"-shaped residuals on bright stars (same as SCA02 before its core correction).

## Status

| step | status |
|---|---|
| plan | written 2026-10-17 |
| 0 generalise scripts | done; SCA02 regression passed (14891) |
| 1 stacks | done, 17 SCAs (14890, 14938) |
| 2 master lists | old runs (14959, 14994) superseded: spike veto missed saturated-star spikes and was off on 9 SCAs; 9, 10, 18 timed out. Rerun with far template + fallback as **15173** (2026-10-18) |
| 3 per-pointing pass | 14960 failed: no MAST token (sbatch didn't `cd` to the repo where `mast_api_token.txt` lives; fixed) → rerun as 14993 |
| 4 light curves | — |
| 5 search | — |
| 6 combine | — |

## Handoff (2026-10-17, for the next session / AI)

Read the project `CLAUDE.md` first (ask the user before reading files they didn't name, outside the files
listed here and in `m13_timeseries_next_steps.md`; ask before launching large SLURM arrays). User: Maxime.
`W = /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work`, scripts in `W/allsca/`, logs in `W/allsca/slurm/`.
Run python with `source ~/env.sh` and `/home/mrizzo/.conda/envs/roman-mast-tools/bin/python`.

In flight when this was written:
| job | what | check |
|---|---|---|
| 14959 (array 3–18) | `master.py` per SCA (~25 min each, `M13_PNG=1`) | `W/scaNN/master.json` + `master_{dense,centre,bright,sca}.png` per SCA; look at the dense/bright PNGs by eye for SCAs 11, 5, 3 (densest) and 9 (bright star). The PNGs show the pre-veto residual and flags at `M13_NEAR_F` 3. |
| 14960 (SCA01, pointing 0) | first **streamed** `pointing.py` run | `slurm/pnt-m13-pnt01-14960_0.out`: per-file read time (expect ~13 s), phot n / shift / rms ≤ 0.06 px / tile max ≤ 0.05 px, DIA norm-diff MAD ~1.0–1.1, total time, MaxRSS (`sacct -j 14960 --format=JobID,Elapsed,MaxRSS`). Products in `W/sca01/{phot,dia}/parts/` (10 npz + json each). |

Next steps, in order:
1. If 14960 is fine: report time/memory/download to the user and **ask** before the full step 3:
   `cd W/allsca/slurm; for s in 1 3 4 ... 18; do sbatch --job-name=m13-pnt$s --export=ALL,M13_SCA=$s pointing.sbatch; done`
   (72 tasks per SCA, 1224 total, ~12 240 streamed files ≈ 2.6 TB; finished pointings are skipped, so reruns are cheap).
   Maybe run `roman-s3-check` first (traffic cost) as promised to the user.
   If memory is tight (10 × 4088² float32 × 2 + temporaries), lower `M13_STREAM_THREADS` or raise `--mem`.
2. Per SCA after step 3 (all scripts take `M13_SCA`, outputs under `W/scaNN/`): `lc.py` → `phot/lc_r{1.5,2.5}/`;
   `M13_DIA=dia dia_lc.py` → `dia/lc/`; `search.py search|report` (aperture: defaults; DIA: `M13_LCDIR=W/scaNN/dia/lc
   M13_DITHER=0 M13_ISO=0`), `var.py W/scaNN [LCDIR] [OUTDIR]`, `ls.py W/scaNN N [LCDIR] [OUTDIR]`, then
   `decontam.py` (`M13_VARDIR`; reads `var/var_stats.csv`, `var/ls_all.csv` — the ls parts must be merged into
   `ls_all.csv` first, as sca02's `var2/compare.py` does; that merge script was not copied). The sbatch templates
   for these live in `W/sca02/slurm/` and `W/sca02/dia/slurm/`: copy, add `M13_SCA`, point at `W/allsca/`.
   None of the allsca copies of lc/dia_lc/search/var/ls/decontam has been run yet.
3. Checks per SCA (from the SCA02 lessons in `m13_timeseries_next_steps.md`): zp/sky offset vs time, rms vs flux
   for clean iso stars vs the SCA02 outskirts numbers (DIA 0.70 % at 300–700, 0.35 % at 1500–5000 DN/s), dips vs
   brightenings per mag, candidates by eye (`lct.show`; `search.py` already calls `lct.configure` with the SCA's
   stack, L2 cutouts are streamed).
4. Combine (plan step 6): candidate table over all SCAs with RA/Dec (REF gwcs in `scaNN/ref_wcs.asdf`), SIMBAD
   match, `export_lc.py`-style shareable FITS (not copied yet).

Known caveats / open points:
- Native PSF per SCA = CRDS optical ⊛ pixel ⊛ σ 0.375 px + **SCA02's** empirical outer PSF; no per-SCA core
  correction ("+" residuals on bright stars). It enters the astrometric fits, the DIA fit and EE(r) (depth scale).
  An empirical per-SCA correction from `outer_template.npy`-style stacking would be the fix if DIA residuals are poor.
- `master.py` veto drops ~35 % of the raw detections on SCA01; a few real faint stars on spikes/halos are lost.
  Galaxies are split into several point sources.
- **Step-3 streaming test (14993, SCA01 pointing 0): 4m45s** (stream + phot 102 s, DIA 114 s), read 14–18 s per file.
  DIA fine (z 0.987–0.998, norm-diff MAD 1.009–1.016, 44k stars). Astrometry only ~290 stars, rms 0.091 px,
  tile max up to 0.093 (targets ≤ 0.06 / ≤ 0.05; SCA02 0.044 from 3743): too few/bright-limited iso stars? to check.
  MaxRSS not yet read. Full step 3 ≈ 1224 × 5 min ≈ 100 task-hours.
- **Spike veto misses spikes of saturated stars** (`sca12/master_dense.png`, star at x0+260, y0+165): the spikes run
  > 150 px, beyond the ±80 px template (`R_T`), made from unsaturated 3000–50000 DN/s stars; dozens of "clean"
  pass-1/2 sources lie along them. Fix needed before the search: longer template or a radial spike mask around
  saturated stars scaled by wing flux.
- Astrometry numbers above are per-star scatter, not the fit error: transform error ≈ 0.091/√290 ≈ 0.005 px; tile
  max from ~5 stars/tile is noise level. No change planned; check scatter vs flux (PSF-mismatch "+" residuals
  inflate it vs SCA02's 0.044 with core correction).

## Handoff 2 (2026-10-17, later; supersedes "In flight" above)

User asked: **fix the spike veto now**, then continue. Edits were blocked (permission classifier outage), so the
fix below is NOT applied yet. Already applied: `slurm/pointing.sbatch` `cd /home/mrizzo/roman-mast-tools` (token);
`master.py` PNG block uses `m['x_nat']/m['y_nat']` (was pre-veto `xs/ys` → SCA12 crash).

Jobs: 14959 (9, 10, 18 old veto, may still run), 14994 (3, 5, 11 at `--mem=60G`, old veto; 12 done incl. PNGs),
14993 = SCA01 pointing-0 test (done, numbers above). All master lists are pre-fix and must be redone.

To do, in order:
1. Apply in `W/allsca/master.py`: add `R_F = int(os.environ.get('M13_RFAR', 250))` after `R_T = 80`; after the
   `outer template from ...` print, build a far template `TF` (2R_F+1)²: median of `full`/flux over saturated
   stars (`m['saturated'] & fl > SAT_MIN`, cutouts from `np.pad(full, R_F, nan)`), need ≥ 5 stars; noise σ =
   1.4826 MAD of TF at r > R_T; keep TF > median + 3σ, else 0; centre (±R_T) = existing T; save
   `outer_template_far.npy`. In the contamination loop use (TF, R_F) for saturated k when TF exists, else (T, R_T),
   and keep neighbours with |dx|,|dy| ≤ R. Fewer than 5 saturated → old behaviour. Log `far template from N`.
2. `scancel` the old-veto master jobs still running; `sbatch --array=1,3-18 --mem=60G master.sbatch`
   (master.sbatch default 28G OOMs on 3, 5, 11).
3. Check by eye: `sca12/master_dense.png` (spikes of the star at ~(3566, 3215) must lose their red/cyan circles),
   SCA09 bright, SCAs 11/5/3 dense. Record dropped counts vs the old json numbers (SCA12 old: 34 354, dropped 10 053).
4. Delete the stale SCA01 test products `W/sca01/{phot,dia}/parts/` (master ids change), rerun the test
   `sbatch --job-name=m13-pnt01 --array=0 --export=ALL,M13_SCA=1 pointing.sbatch`, read MaxRSS
   (`sacct -j ID --format=JobID,Elapsed,MaxRSS`; still unknown, sizes the 28G request).
5. Report to the user and **ask** before the full step 3 (1224 tasks, ~100 task-hours, ~2.6 TB); `roman-s3-check` first.

## Session 3 (2026-10-18)

- Handoff-2 step 1 applied in `master.py`: far template `TF` (`M13_RFAR` 250, saturated stars, > median + 3σ,
  centre = T, `outer_template_far.npy`) used for saturated stars' contamination.
- Found in the old run: the veto was **off** on SCAs 4, 6, 7, 8, 13–17 (< 10 isolated 3000–50000 DN/s template
  stars → T = None → `dropped 0`; pass 2 nearly doubles their counts). Fix: template stars fall back to
  > 1000 DN/s, minimum 5. Needs a by-eye check that the fainter template isn't noise-dominated.
- 14959 SCAs 9, 10, 18 timed out (4 h) in the pass-2 fit (pass 1 took ~4 min). Suspect one huge chained
  `SourceGrouper` group; `fit()` now logs source/group counts and the largest group.
- Rerun of all master lists: **15173** (array 1, 3–18, 60G, 6 h). Then continue at Handoff 2 step 3.

- 15173 done except SCA09 (TIMEOUT 6 h in pass 2: 63 265 sources, largest group 617). Other SCAs' largest
  pass-2 groups: 18: 268, 10: 199, 5: 96, 11: 88, 4: 77, 14: 81, 16: 74, rest ≤ 42 (10 and 18 took ~4 h).
- Fix in `master.py`: **pass-2 group cap** `M13_GROUP_MAX` (20): new residual peaks whose SourceGrouper group
  (3 px, pass-1 sources included) has > 20 members are dropped; pass 1 unchanged; logged as `pass 2 group cap`.
- SCA09-only test 15450 cancelled; user chose to rerun all SCAs with the cap for consistency: **15451**
  (array 1, 3–18, 60G, 4 h limit from master.sbatch).

### Command queue after 15451 (run in order; W = /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work)

```bash
# 1. all tasks done? (10 and 18 took ~4 h uncapped; any TIMEOUT -> rerun that SCA with --time=08:00:00)
sacct -j 15451 --format=JobID,State,Elapsed,MaxRSS -X
#    sbatch --array=N --mem=60G --time=08:00:00 W/allsca/slurm/master.sbatch   # only if needed
# 2. cap effect + final counts per SCA (compare SCA12 old: 34 354 kept, 10 053 dropped)
cd W/allsca/slurm; grep -H 'group cap\|largest\|pass 2:\|spike/halo veto' master-15451_*.out
for s in 01 03 04 05 06 07 08 09 10 11 12 13 14 15 16 17 18; do echo sca$s; cat W/sca$s/master.json; echo; done
# 3. by eye: W/sca12/master_dense.png (spikes of the star at ~(3566, 3215) clean?), W/sca09/master_bright.png,
#    W/sca{11,05,03}/master_dense.png
# 4. step-3 test on SCA01 pointing 0 (old parts use pre-cap master ids)
rm -r W/sca01/phot/parts W/sca01/dia/parts
cd W/allsca/slurm && sbatch --job-name=m13-pnt01 --array=0 --export=ALL,M13_SCA=1 pointing.sbatch
sacct -j <ID> --format=JobID,Elapsed,MaxRSS     # sizes the 28G request; expect ~5 min
# 5. traffic cost before the full pass
roman-s3-check W
# 6. ASK FIRST: full step 3 (1224 tasks, ~100 task-hours, ~2.6 TB streamed; finished pointings are skipped)
cd W/allsca/slurm; for s in 1 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18; do
  sbatch --job-name=m13-pnt$s --export=ALL,M13_SCA=$s pointing.sbatch; done
```

### Session 4 (2026-10-19): 15451 results
- All 17 tasks COMPLETED, 6.5–49 min (SCA09 18 min, was > 6 h). Cap drops: SCA09 4916 of 29 885 new peaks,
  18: 1034, 4/14/16: 300–400, rest ≤ 217. SCA12: 32 404 kept, 11 988 dropped (old 34 354 / 10 053).
- By eye: SCA12 bright star spikes clean (far template works). Still wrong:
  - **SCA09 bright** (x0 1856, y0 2300): a double straight streak (satellite trail in some stack input?) through
    the bright star carries hundreds of clean sources; some spikes of that star still have clean chains.
  - **SCA11 dense** (x0 2026, y0 746): a diffuse patch at upper left carries hundreds of clean/near sources (noise
    peaks on smooth light).
  - SCA12 dense: a short clean chain at y ≈ 125 (x 140–190), probably a faint spike.
- Step-3 test on the new SCA01 master (**15571**, pointing 001_0001): 4m56s (stream + phot 107 s, DIA 117 s),
  read 8–20 s per file, 41 969 stars, astrometry 290–293 stars, rms 0.089–0.095, tile max 0.060–0.093;
  DIA z 0.987–0.998, norm-diff MAD 1.009–1.016. Same as 14993. MaxRSS empty in sacct (not recorded here).
- User: SCA09 streak / SCA11 patch sources are dropped later (search step), not fixed in the master lists.
- **Full step 3 submitted: 15572–15588** (one array per SCA, in order 1, 3–18; SCA01 pointing 0 is from 15571).
  `roman-s3-check` not run. Check: `sacct -j 15572,...,15588 -X --format=JobID,State,Elapsed | grep -v COMPLETED`.

- 15572–15588 result: 1218/1224 COMPLETED (~4m45–5m25 each). 15572_0 "FAILED" but was already done (15571).
  5 real failures (SCA05 #32, 08 #0, 10 #1, 11 #4, 15 #1): race reading `scaNN/ref_wcs.asdf` in
  `common.ref_wcs` while the first task was still writing it (stale handle / buffer too small). Resubmitted
  as 16802–16806. Possible fix: write ref_wcs to a temp name + rename.
- Step 4 submitted: **16807** = `allsca/slurm/lc.sbatch` (array = SCA 1, 3–18; lc.py then dia_lc.py with
  `M13_DIA=dia M13_DITHER=0 M13_ISO=0`, 32G, 8 CPU), `afterok` on 16802–16806. Logs `allsca/slurm/lc-16807_N.out`.
  Next: search/var/ls per SCA, plus the missing `ls_all.csv` merge script before decontam.
- 16807 result: 10 SCAs done (1.5–8 min, 1, 3–6, 9–12, 18). 7, 8, 13–17 crashed in lc.py's summary print
  (no tile with ≥ 100 fit stars → empty `tile_zp` table; data fine). Print guarded; rerun as **16845**.
  SCA11 has 719 exposures: MAST has no SCA11 file for observation 10 at pointing 010_0001 (not a failure).
  Numbers (r 2.5 zp rms / DIA residual scale rms): 0.09–0.37 % / 0.36–1.35 %; worst SCA04 (3200 fit stars,
  per-tile aperture c rms 1.1 DN/s/px) and SCA18 (1500 fit stars). Astrometric rms SCA11 ~0.13 px (SCA01 0.09).
- Step 5 scripts: `allsca/slurm/step5.sbatch` (`M13_SCA`, `STEP=search|report|var|ls`, `KIND=ap|dia`) and
  `submit_step5.sh [--after JOB] SCA...` (per kind: search ×8 → report; var → ls ×4, ls needs `var_stats.csv`).
  Test on SCA01: 16852–16858 + ls 16880/16881 (first ls 16855/16876 ran without var → failed). SCA01 has only
  1727 search stars (clean iso 200–5000), ~10 s per search task.
- 16845 (lc rerun 7, 8, 13–17) all COMPLETED. SCA01 step 5 all COMPLETED: report ap 1727 / DIA 2619 searched,
  0 candidates each (report log name ends `_4294967294.out`, non-array job).
- **Step 5 submitted for SCAs 3–18: jobs 16888–17058** (`submit_step5.sh 3 ... 18`). Then: `ls_all.csv` merge
  script (port sca02 `var2/compare.py` merge), `decontam.py`, step 6.

- Step 5 reports: 17 candidates on 9 SCAs, none convincing (by eye: dither-dependent broken aperture LCs, single
  bad exposure sets, shared regional systematics, start-of-series, SCA09 streak). `search.py report` crashed on
  sparse SCAs (empty rms-per-tile table, fixed, rerun 17345–17360). Root cause found in the master lists: 85–97 %
  of "iso" search stars have a master source within 3 px (SCA03: median 1.6 px, 15 % of the flux, preferred
  angles = PSF-mismatch residuals fitted as sources; `iso` only rejects neighbours > 0.3×), ~10 % sit on
  whole-pixel positions (fit stuck at a bound, mostly flag 32).
- **Stopped here (2026-10-19, user): not worth more compute.** Not done: decontam / ls_all merge, step 6.

- `pointing.py` keeps the SCA02 rules: `data + dumo`, bad = `BAD_DQ_BITS | GW_AFFECTED_DATA`, no annulus, GRAD on.
- `notebooks/m13_lc_tools.py` gained `configure()` and streamed L2 cutouts (uncommitted in the repo, like this file).
