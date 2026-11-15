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
