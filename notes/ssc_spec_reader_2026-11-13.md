# roman-ssc-spec: reading SSC prism spectra (spec.asdf)

Written for: a grad student who knows spectra but has not seen this file.

## What was run

    cd /home/mrizzo/roman-mast-tools
    source ~/env.sh && conda activate roman-mast-tools
    pip install -e .                       # picks up roman_ssc_spec + console script
    F=com-dev/CAR-192.1/r0104201001001001001_0001_spec.asdf
    roman-ssc-spec $F                                          # per-SCA counts
    roman-ssc-spec $F --det wfi01 --list                       # objects on one SCA
    roman-ssc-spec $F --obj 1440755678616690176 --plot _scratch/ssc_spec/star.png
    roman-ssc-spec $F --csv _scratch/ssc_spec/summary.csv      # 1258 rows, scalars only

No SLURM job: the reader opens the file lazily and touches metadata plus one
spectrum, which is login-node work. Bulk export of all spectra would go to SLURM.

## File structure

    roman
    ├── meta            calspectra_created_date, optical_model
    ├── products        blue / red edge fits (edge_coeff, errors)
    └── data
        ├── <exp>_wfi01_prism_cal   {obj_id: record, ...}   72 spectra
        ├── ...                                              (wfi02 ... wfi18)
        └── <exp>_wfi18_prism_cal   {obj_id: record, ...}   69 spectra

    record (one spectrum)
    ├── obj_id          Gaia DR3 source_id
    ├── flux, err, dq   1-D, on the spectral grid (182 points here)
    ├── wav             wavelength, Angstrom (8116 to 20078 for this file)
    ├── wav_shift       wav shifted by the blue edge (present on some records only)
    ├── xb0,xb1,yb0,yb1 cutout box on the SCA (pixels)
    ├── blue_edge, red_edge   spectral edges, DETECTOR PIXELS (not wavelength)
    └── mag, filt, ra, dec, status, flags, ...

Flow:

    spec.asdf ──lazy open──► SSCSpectra
                              ├── summarise()   scalars only
                              ├── find(obj_id)  every SCA the star lands on
                              └── as_arrays()   pulls flux/err/wav for plotting

## Things we found while building it

- Units: `wav` is in Angstrom, not microns. The plot axis says so.
- `blue_edge` / `red_edge` are pixel positions along the trace. Plotting them
  on the wavelength axis put the red edge at x = 129 (off the plot), so the
  plot no longer draws them.
- `wav_shift` is not on every record (the star 1440755678616690176 has none).
  The plot falls back to `wav`.
- `status == 0` is zero for every spectrum in this file; the summary column
  therefore reads 0 everywhere. Status 1 is what is stored. Check with the
  SSC before using `status` as a quality cut.
- `blue_edge` is None for some records (the star 1440755678616690176), so the
  list prints "-" there.
- `asdf.open(..., copy_arrays=...)` is not available in asdf 5.4; the reader
  uses `lazy_load=True` only.

## Plot

`_scratch/ssc_spec/star.png`: flux vs wavelength for one prism spectrum with
the ±1σ band. The flux falls steeply near 1.8 µm (18000 Å) and the spectrum
has two narrow spikes near 0.9 µm. We have not yet checked whether those
spikes are real features or artefacts (not checked on the neighbouring SCA).

## Comparison with PID 1043 catalog (attempted 2026-11-13)

Script: `_scratch/ssc_spec/match_1043.py`. Catalog:
`/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01043/catalog/01043_catalog.csv` (11 796 rows with a Gaia id).

Result: **0 matches**. The two data sets are on different sky fields:

- SSC CAR-192.1 spectra: RA 266.9–268.9, Dec 64.5–65.1
- PID 1043 catalog: RA 293.7–295.0, Dec 46.0–46.8

No shared Gaia source_id and no positional match within 2″. The F158 comparison
(`ssc_f158` vs `f158_mag`) needs the PID 1043 catalog for the same field, or a
catalog that covers RA ≈ 267, Dec ≈ 65. Not yet found.
