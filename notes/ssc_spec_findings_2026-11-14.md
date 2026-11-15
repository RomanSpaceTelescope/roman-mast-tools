# SSC prism spectra (CAR-192.1): findings so far

Written for: a grad student new to the SSC spec files, who needs to know what
we have, what looks wrong, and what is still open.

## 1. What the file is

File: `com-dev/CAR-192.1/r0104201001001001001_0001_spec.asdf` (1.2 GB, a symlink
target at `/mnt/ssc/com-dev/`, see the `com-dev` link in the repo root).

    roman
    ├── meta       calspectra_created_date 2026-11-12, optical_model ctx0001
    ├── products   blue / red edge fits (edge_coeff, errors, residual rms)
    └── data       18 groups, one per SCA:
                   r0104201001001001001_0001_wfi01_prism_cal ... wfi18_prism_cal
                   each group = { Gaia DR3 source_id : spectrum record }

Counts per SCA (all 1258 spectra): wfi01 72, wfi02 73, wfi03 74, wfi04 71,
wfi05 69, wfi06 52, wfi07 74, wfi08 75, wfi09 58, wfi10 61, wfi11 79,
wfi12 68, wfi13 79, wfi14 75, wfi15 69, wfi16 73, wfi17 67, wfi18 69.

Each record: `flux`, `err`, `dq` (182 bins), `wav` (Angstrom, 8116–20078),
`wav_shift` (not on every record), `mask` and `spec2d` (182 × 9),
cutout box `xb0 xb1 yb0 yb1`, edges `blue_edge` / `red_edge` (detector pixels),
`mag` / `filt` (e.g. F158 18.57), `status`, `flags`, `ra`, `dec`, `obj_id`.

## 2. Things that differ from the brief

- `wav` is in Angstrom, not microns.
- `blue_edge` / `red_edge` are detector pixels. Plotting them on the wavelength
  axis puts the red edge at x ≈ 129, off the plot. They are not drawn.
- `wav_shift` is missing on some records (e.g. Gaia 1440755678616690176).
- `status == 0` for no spectrum in this file (stored values are 1). Do not use
  it as a quality cut until the SSC confirms what it means.
- `blue_edge` is None on some records.

## 3. The reader (`roman-ssc-spec`)

Module: `roman_ssc_spec.py`. Registered in `pyproject.toml` (`py-modules` and
`[project.scripts]`); `pip install -e .` was run. Docs:
`docs/reference/ssc-spec.md`, module-notes section, file-map line in CLAUDE.md.

    roman-ssc-spec FILE                        # counts per SCA
    roman-ssc-spec FILE --det wfi01 --list     # objects on one SCA
    roman-ssc-spec FILE --obj GAIA_ID --plot out.png [--print-arrays]
    roman-ssc-spec FILE --csv out.csv          # one row per spectrum, scalars only

Flow:

    spec.asdf ──lazy open (asdf, lazy_load=True)──► SSCSpectra
                    ├── summarise()    scalars only (fast)
                    ├── find(obj_id)   every SCA the star lands on
                    └── as_arrays()    loads flux / err / wav for plotting only

Tests run (login node, metadata and a few spectra only, so no SLURM needed):
summary, `--list` on wfi01, `--obj` plot, `--csv` (1258 rows written).
Not tested: `--csv` on a second file, and the full-file export at scale.

Note: the CSV and summary are cheap, but a bulk export of all arrays (1258 × 182
× several arrays) should go through SLURM, per CLAUDE.md.

## 4. Plots made

Location: `_scratch/ssc_spec/` (scratch, not committed).

| File | What it shows |
|---|---|
| `_scratch/ssc_spec/star.png` | one spectrum (Gaia 1440755678616690176, wfi01, F158 18.57) with ±1σ band |
| `_scratch/ssc_spec/plots/wfi01_<gaia>.png` (×8) | one spectrum each, sample spread over F158 9.5–19 |
| `_scratch/ssc_spec/plots/wfi01_grid.png` | 2×4 grid of the same eight |

Made with `_scratch/ssc_spec/plot_samples.py` (run from the repo root, `python -I`
with the repo on `sys.path`).

What the grid shows:
- **Good spectra (F158 ≈ 15–17):** flux rises from ~1.0 µm, peaks ~1.5–1.6 µm,
  then drops sharply near 1.8 µm.
- **Floor:** many spectra sit at a flat count of ~5 before the trace starts and
  out to the 0 Å end of the grid. These look like fill values, not flux.
- **Spikes:** the F158 9.5 star is dominated by spikes up to ~20 000 and is not
  usable. The F158 17.6 star has one −20 spike near 1.0 µm.

Open question: whether the two narrow spikes near 0.9 µm on the first plot are
real features or artefacts. Not checked against a neighbouring SCA yet.

## 5. Comparison with PID 1043 photometry: no overlap

Script: `_scratch/ssc_spec/match_1043.py`. Catalog:
`/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01043/catalog/01043_catalog.csv`
(11 796 rows with a Gaia id).

| | RA (deg) | Dec (deg) |
|---|---|---|
| SSC CAR-192.1 spectra | 266.9 – 268.9 | 64.5 – 65.1 |
| PID 1043 catalog | 293.7 – 295.0 | 46.0 – 46.8 |

Matching by Gaia source_id gave **0 matches**, and no positional pair within 2″.
So no F158 comparison is possible with this catalog. Needed: a PID 1043 catalog
covering RA ≈ 267°, Dec ≈ 65°, or confirmation of the intended field.

## 6. Proposed visualisation (not built)

1. **Heatmap, main view:** one row per spectrum, one column per wavelength bin,
   colour = flux normalised by the row median in 1.2–1.7 µm. Rows sorted by
   F158. Floor, zero-fill and spikes show as stripes or single bad rows.
2. **Median and 16–84 % band per SCA:** one panel per detector, to compare
   throughput and trace position across SCAs.
3. **Offset waterfall:** for 20–50 selected spectra only.
4. **Small-multiples grid:** thumbnails with Gaia id and magnitude.

Suggested build: a `--mode heatmap|median|waterfall|grid` option, plus `--det`,
`--mag-range`, and `--mask-floor` (mask `dq != 0` and the floor bins first).

## 7. Open items

- Confirm the meaning of `status` and `flags` with the SSC.
- Decide the floor/zero-fill and spike masking rule, using `dq`.
- Find the PID 1043 catalog (or other photometry) for RA ≈ 267°, Dec ≈ 65°.
- Check the 0.9 µm spikes on the neighbouring SCA.
- Build the heatmap view (proposal 6.1).

## Related

- `notes/ssc_spec_reader_2026-11-13.md`: reader build log, zero-overlap detail.
- `docs/reference/ssc-spec.md`: user page.
