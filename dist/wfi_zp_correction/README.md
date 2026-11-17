# Roman WFI flux-scale correction (2026-11-06)

One number per **filter × SCA** (8 filters × 18 SCAs = 144 rows, all measured) that fixes the
flux scale of current Roman WFI L2 data. It was measured on CALSPEC white dwarfs.

Files:

| file | what it is |
|---|---|
| `wfi_zp_correction_2026-11-06.ecsv` | the table (plain text, astropy ECSV, full description in its header) |
| `wfi_zp.py` | small loader, standard library only (numpy only if you pass arrays) |

## The recipe

```
corrected_flux = flux   * k        # fluxes, count rates, MJy/sr images, mosaics built from L2
corrected_mag  = mag_AB + dmag     # AB magnitudes (dmag = -2.5 log10 k)
```

```mermaid
flowchart LR
  A[your measurement<br/>flux or AB mag] --> B{filter + SCA<br/>of that measurement}
  B --> C[row in the table]
  C --> D{data used the table's<br/>flat_file + photom_file?}
  D -- yes --> E[flux × k<br/>or mag + dmag]
  D -- no --> F[don't apply:<br/>table not valid]
```

Rules:

1. **Use the SCA the source was measured on**, not one per exposure: k varies by up to ~20 % between SCAs (e.g. F062: 0.85 on SCA 1, 1.03 on SCA 8).
2. **Apply it once.** Data already processed by roman-mast-tools (`roman-phot`, `roman-mosaic`, `roman-l4`) has it applied by default — check before applying again.
3. **Check the CRDS files.** Valid only for data calibrated with the `flat_file` and `photom_file` in that row (in an L2 file: `meta.ref_file.flat`, `meta.ref_file.photom`). Once CRDS photom is fixed, this table is obsolete.
4. Mosaics mixing SCAs: correct each L2 image before combining, not the mosaic.
5. Errors: `k_err` is the statistical error of k (relative, ≈ `k_err/k`); add it in quadrature if it matters.

Accuracy: WDs agree to ≤ 9 mmag on the same SCA. Held-out non-WD standards (NGC2506-G31, SNAP-2) after correction: Roman/CALSPEC = 0.99–1.03 per filter (worst F062, 1.027). Not corrected: structure within an SCA (standards sit at SCA centres; F184/F213 centre-to-edge), time or ice dependence.

## Using the loader

```python
import wfi_zp
zp = wfi_zp.load()                       # or wfi_zp.load('/path/to/table.ecsv')

zp.k('F158', 7)                          # 0.83815
zp.dmag('F158', 'WFI07')                 # +0.1917  ('WFI07', '7', 7 all work; filter case-insensitive)

img_corr = zp.correct_flux(img, 'F158', 7)                    # one L2 image
cat['mag_corr'] = zp.correct_mag(cat['mag_ab'], cat['filter'], cat['sca'])   # per-row catalog

# with an L2 file (roman_datamodels)
m = rdm.open('..._cal.asdf')
zp.check_crds(m.meta.instrument.optical_element, m.meta.instrument.detector,
              flat=m.meta.ref_file.flat, photom=m.meta.ref_file.photom)   # warns if mismatched
```

Command line: `python wfi_zp.py F158 7`

```
F158 SCA 7: k = 0.83815 +- 0.00509   dmag = +0.1917 mag   (3 WDs, 16 detections)
  valid for roman_wfi_flat_0191.asdf + roman_wfi_photom_0073.asdf
```

Without the loader: `astropy.table.Table.read('wfi_zp_correction_2026-11-06.ecsv')` reads it with units and column descriptions.
