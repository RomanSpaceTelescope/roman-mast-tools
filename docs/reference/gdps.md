# roman-gdps: grism spectral traces

Where does each spectral order of a source fall on the detector, and at which wavelength? `roman-gdps trace` answers it with the SSC GDPS optical model.

```bash
source ~/env.sh
# traces of the brightest Gaia stars on SCA 2 of a grism exposure, orders 0-2, overlaid on the L2
roman-gdps trace --l2 r0108801001001011001_0001_wfi02_grism_cal.asdf \
    --catalog 0108801001001011001_0001_grism_sca02_gaia_dr3.ecsv \
    --mag-col phot_g_mean_mag --max-mag 17 --orders 0,1,2 --n-wl 100 \
    --out traces.ecsv --plot overlay.png
# one source, explicit pointing (PA of WFI_CEN +Y, deg E of N)
roman-gdps trace --ptg-ra 80.49 --ptg-dec -69.49 --ptg-pa 35 --va-scale 1 --ra 80.3 --dec -69.5
```

| option | what it means |
|---|---|
| `--l2 FILE` | one L2 `*_cal.asdf` of the exposure: gives the pointing (V1 keywords + velocity aberration) and the image for `--plot`; its SCA is the default `--sca` |
| `--shift DX,DY` | detector px added to every trace point. Grism L2 skip tweakreg and can be unguided (`guide_mode NONE`/`WSM`), so their pointing keywords can be 1–1.5″ off, differently per exposure. Measure the shift from the order-0 stack (`scripts/gdps/offset_2d.py`); the tool warns on `guide_mode NONE` |
| `--catalog`, `--ra-col/--dec-col/--id-col`, `--mag-col`, `--max-mag`, `--n` | source list (brightest first with `--mag-col`) |
| `--orders` | `0,1,2` (the model has no −1) |
| `--n-wl`, `--wl-min/--wl-max` | wavelength samples (model default: 20 points over 0.9–2.0 µm) |
| `--width` | source width in px |
| `--out` | table: `id, order, sca, wavelength, x_sca, y_sca, ref_x, ref_y, on_chip` |

Install: `git clone https://github.com/RomanSpaceTelescope/GDPS_optical_model ~/GDPS_optical_model && pip install -e ~/GDPS_optical_model --no-deps`.

**Known issue:** on 1088 the order-1 traces sit at a constant +10 px in x from the data (see module-notes). Check with `scripts/gdps/trace_xprofile.py` before extracting spectra.
