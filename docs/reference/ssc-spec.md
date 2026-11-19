# roman-ssc-spec: SSC prism spectra

Reads the per-exposure `*_spec.asdf` files from the SSC prism pipeline (for
example `com-dev/CAR-192.1/r0104201001001001001_0001_spec.asdf`). See
[notes/ssc_spec_reader_2026-11-13.md](../../notes/ssc_spec_reader_2026-11-13.md)
for the file layout and the things we found.

## Usage

    roman-ssc-spec FILE                        # counts per SCA
    roman-ssc-spec FILE --det wfi01 --list     # objects on one SCA
    roman-ssc-spec FILE --obj GAIA_ID --plot out.png [--print-arrays]
    roman-ssc-spec FILE --csv out.csv          # one row per spectrum, scalars only
    roman-ssc-spec FILE --diversity out.png [--det wfi01] [--diversity-npz stack.npz]

| Option | What it means |
|---|---|
| `FILE` | the `*_spec.asdf` file |
| `--det wfi01` | one detector (full key also works) |
| `--list` | table of obj_id, status, cutout box, edges, mag (needs `--det`) |
| `--obj ID` | Gaia DR3 source_id; shows every SCA it appears on |
| `--plot PNG` | flux vs wavelength with ±1σ band (one file per SCA if several hits) |
| `--print-arrays` | print wav_shift, flux, err, dq for the star |
| `--csv PATH` | all spectra, scalar fields only |
| `--diversity PNG` | one plot of every spectrum: mask-aware re-extraction from `spec2d`, each divided by its 1.2-1.7 um median, coloured by magnitude, with median and 16-84 % band. Reads all 1258 spectra: run on SLURM |
| `--diversity-npz NPZ` | with `--diversity`: save the stack (`wav`, `flux`, `mag`, `obj_id`, `det`, `n_clipped`) |

## Fields

| Field | Meaning |
|---|---|
| `flux`, `err`, `dq` | 1-D arrays on the spectral grid |
| `wav` | wavelength, Angstrom |
| `wav_shift` | wavelength shifted by the blue edge (not on every record) |
| `xb0, xb1, yb0, yb1` | cutout box on the detector, pixels |
| `blue_edge`, `red_edge` | spectral edges, detector pixels |
| `obj_id` | Gaia DR3 source_id |

## Python

    from roman_ssc_spec import open_spectra, as_arrays
    with open_spectra(path) as sp:
        for det, rec in sp.find(gaia_id):
            r = as_arrays(rec)
            x = r.get("wav_shift", r["wav"])

## Caveats

- `status == 0` is zero for all spectra in the CAR-192.1 file (the stored
  status is 1). Do not use it as a quality cut until the SSC confirms.
- The SSC file is 1.2 GB; the reader is lazy, so listing is fast, and bulk
  export of all spectra should go through SLURM.

## Mask-aware extraction

`extract_masked(rec)` re-extracts one spectrum from the 2-D cutout using only
unmasked pixels (profile-weighted, 5 sigma clipping), then borrows the SSC
response smoothly to calibrate. Method and caveats:
[notes/ssc_spec_ice_visualisation_2026-11-14.md](../../notes/ssc_spec_ice_visualisation_2026-11-14.md).

## Epoch comparison: `roman-ssc-ice`

Compares many `*_spec.asdf` files (several epochs of the 1042 spectroscopic
ice monitor, or several processings of one epoch) and looks for a
wavelength-dependent change of the detectors. Per star, the spectrum at each
epoch is divided by the same star's spectrum at the reference epoch (same SCA,
same pointing, cutout within `--max-shift` px). The star's SED and the system
throughput cancel. Each ratio is divided by its median over 1.2–1.7 µm, so
grey changes go away and only the shape is left. The median over stars, per
SCA and epoch, is fitted with roman_ice's thin-film model (vacuum | ice |
coating | HgCdTe).

    *_spec.asdf ─► stage 1 (per file): extract_masked + bin (100 Å) ─► OUT/cache/*.npz
                ─► stage 2: match stars ─► ratio to reference ─► median per SCA
                ─► film fit (d_ref, Δd per epoch) ─► CSVs + plots

    # everything on one node (stage 1 with 8 processes)
    roman-ssc-ice /mnt/ssc/com-dev/com-dev --out-dir OUT --times p1042.csv --workers 8
    # epoch times: the program's exposure list from MAST
    roman-mast --program 1042 --detector 1 --data-level none --csv p1042.csv
    # SLURM: one task per file, then the comparison
    N=$(roman-ssc-ice DIR --out-dir OUT --count)
    sbatch --array=0-$((N-1)) slurm/run_tool.sbatch roman-ssc-ice DIR --out-dir OUT --slurm-array
    sbatch --dependency=afterany:JOB slurm/run_tool.sbatch roman-ssc-ice DIR --out-dir OUT --merge --times p1042.csv

| Option | What it means |
|---|---|
| `PATHS` | files or folders (searched recursively for `*_spec.asdf`) |
| `--out-dir` | output folder (required) |
| `--times CSV` | `roman-mast --csv` of the program: epoch dates, days on the plots, growth rate in nm/day |
| `--flux counts` | `counts` = mask-aware re-extraction from `spec2d` in detector counts (default: no SSC calibration inside, so a recalibration between epochs can't fake ice); `cal` = same with the SSC response borrowed; `ssc` = the SSC 1-D flux, despiked |
| `--family pass` | epochs with the same pointing pattern (1042: pass 1 and pass 2 differ). Each family has its own reference (its earliest epoch). `none` = one family |
| `--ref 'EP1 P2'` | another reference epoch |
| `--max-shift 20` | largest cutout shift (px) for a star to count as "same pixel" |
| `--coating 1.87,154` | coating for the film fit (default: the 1043 EP3 one-layer fit) |
| `--d-ref NM` | ice at the reference epoch (default: fitted per SCA, 0–2000 nm) |
| `--fit-um 0.8,1.75` | wavelength range of the fit |
| `--workers`, `--count`, `--slurm-array`, `--merge`, `--overwrite` | stage control |

Epoch label = `EP<plan> P<pass>` from the file name; when the same visit and
exposure is in two folders (two processings), the folder name is put in front
and each folder is its own family.

Outputs in `OUT/`:

| File | What it holds |
|---|---|
| `ssc_ice_epochs.csv` | per epoch: family, reference, MJD, files, matched stars, SCAs |
| `ssc_ice_ratios.csv` | median ratio, error, N per family × epoch × SCA (0 = all SCAs) × wavelength bin |
| `ssc_ice_fit.csv` | per family × SCA × epoch: d_ref, Δd ± err, χ² film vs flat (grey only), growth rate |
| `plots/ssc_ice_money_<fam>.png` | all SCAs: ratio − 1 per epoch with the film fit, residuals, star counts |
| `plots/ssc_ice_heatmap_<fam>.png` | focal-plane grid: λ × epoch, colour = ratio − 1 |
| `plots/ssc_ice_vs_time_<fam>.png` | ratio − 1 at 0.85–1.7 µm vs time |
| `plots/ssc_ice_focal_plane_<fam>.png` | last epoch per SCA: rms of the shape change, fitted Δd |
| `plots/ssc_ice_stars_<fam>.png` | the brightest matched stars, one panel each |

Reading the fit: `chi2_flat` is "nothing changed but grey"; a film χ² far
below it, with Δd growing in time and alike on neighbouring SCAs, is the ice
signature. Δd is relative to `d_ref`; with only the 0.8–1.75 µm prism band and
a fixed coating, d_ref is loosely constrained (fringe aliases), Δd much
better. Tested so far on synthetic files only (injected 40 / 100 nm returned
to < 1 nm): [notes/ssc_ice_1042_2026-11-19.md](../../notes/ssc_ice_1042_2026-11-19.md).
