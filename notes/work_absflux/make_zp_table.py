"""Per-SCA x filter flux-scale correction table for Roman WFI L2 (MJy/sr) and anything measured on it (ECSV).

    k = flat_median / (BOL CBE / v8)        (per-filter throughput from the pre-flight BOL estimate)
    corrected flux = flux x k ;  corrected mag = mag + dmag,  dmag = -2.5 log10 k

flat_median = median of the CRDS flat (DQ = 0 science pixels) on that SCA: L2 = raw / flat and photom already holds the
per-SCA level, so the flat's level is applied twice. The standards (exposures >= 2026-10-01) are only used to report
the ratio before/after per SCA. No ice correction (time-dependent; v3 model doesn't improve it).
python -I notes/work_absflux/make_zp_table.py ICE_CSV BOL_SUMMARY FLAT_DIR OUT.ecsv"""
import glob, os, sys
import numpy as np, pandas as pd
from astropy.table import Table
src, bols, fdir, out = sys.argv[1:5]
d = pd.read_csv(src)
bol = pd.read_csv(bols).set_index('filter')
fl = pd.concat([pd.read_csv(p).assign(filter=os.path.basename(p)[-8:-4])
                for p in sorted(glob.glob(os.path.join(fdir, 'flat_vs_gain_F*.csv')))])
rows = []
for f, g in d.groupby('filter'):
    bo = float(bol.loc[f, 'bol_over_v8'])
    for s in range(1, 19):
        x = fl[(fl['filter'] == f) & (fl.sca == s)].iloc[0]
        h = g[g.sca == s]
        k = x.flat_median / bo
        before = float(h.r_before.median()) if len(h) else np.nan
        rows.append(dict(filter=f, sca=s, flat_median=round(x.flat_median, 5), bol_over_v8=round(bo, 5),
                         k=round(k, 5), dmag=round(-2.5 * np.log10(k), 5),
                         n_det=len(h), n_standards=h.standard.nunique(),
                         ratio_before=round(before, 4), ratio_after=round(before * k, 4) if len(h) else np.nan,
                         flat_file=x.flat, photom_file=x.photom))
t = Table.from_pandas(pd.DataFrame(rows))
desc = dict(
    filter='WFI filter',
    sca='WFI detector (SCA) number, 1-18',
    flat_median='median of the CRDS flat on this SCA (the per-SCA level the flat applies on top of photom)',
    bol_over_v8='BOL throughput estimate / v8 effective area (in-band mean) for this filter',
    k='flux factor = flat_median / bol_over_v8. Multiply fluxes and MJy/sr images by it',
    dmag='magnitude correction = -2.5 log10(k). Add it to AB magnitudes',
    n_det='number of standard-star detections on this SCA in this filter (check only)',
    n_standards='number of different standard stars among them',
    ratio_before='median Roman / CALSPEC of those detections, uncorrected',
    ratio_after='the same after k',
    flat_file='CRDS flat this row was derived for',
    photom_file='CRDS photom this row was derived for')
for c, txt in desc.items():
    t[c].description = txt
t['dmag'].unit = 'mag'
HELP = [
    'Roman WFI flux-scale correction per filter and SCA (2026-11-04)',
    '',
    'HOW TO USE',
    '  Pick the row with your filter and SCA (detector), then either:',
    '    corrected_flux = flux * k          (fluxes, count rates, MJy/sr L2 images or mosaics built from them)',
    '    corrected_mag  = mag_AB + dmag     (AB magnitudes, e.g. roman-phot or MAST L4 catalogs)',
    '  Apply it once, to data calibrated with the CRDS flat and photom named in flat_file / photom_file.',
    '',
    'WHAT IT CORRECTS',
    '  1. Per-SCA level: the CRDS flats are not normalised to 1 per SCA (medians 0.88-1.22) while photom already',
    '     carries the per-SCA response, so L2 reads too faint by flat_median on each SCA (up to 0.2 mag).',
    '  2. Throughput per filter: photom is built on the v8 effective area, which matches the end-of-life (EOL)',
    '     throughput estimate; bol_over_v8 rescales each filter to its beginning-of-life (BOL) estimate (3-12 %).',
    '',
    'ACCURACY AND LIMITS',
    '  Checked on 6 CALSPEC standards (programs 1009, 1093; 2026-10-15 to 2026-10-31; 2754 detections).',
    '  After k, Roman / CALSPEC per filter (median over SCAs): F062 0.95, F087 0.99, F106 1.01, F129 1.07,',
    '  F146 1.03, F158 1.05, F184 1.03, F213 1.08, i.e. the absolute flux scale is good to -5 ... +8 % depending on the filter.',
    '  Remaining per-SCA scatter of the standards: 2-3 % rms (F213: 4 %).',
    '  F184 and F213: a centre-to-edge pattern of up to 10 % across the focal plane remains (not corrected).',
    '  The F146 flats are identical to the F158 flats and the F213 flats to the F184 flats in CRDS.',
    '  Standards are at the SCA centres: structure within an SCA is not corrected.',
    '  No ice or time dependence; valid only for the flat/photom files listed. Superseded once CRDS photom is fixed.',
    '',
    'Contact / details: roman-mast-tools notes/gain_from_flats_formalism_2026-11-04.md',
]
t.write(out, format='ascii.ecsv', overwrite=True)
# usage text as plain comment lines at the top of the YAML header ('# # ...' = a YAML comment: readers skip it)
lines = open(out).read().split('\n')
i = lines.index('# ---') + 1
bar = '# # ' + '=' * 110
lines[i:i] = [bar] + [('# # ' + h).rstrip() for h in HELP] + [bar]
open(out, 'w').write('\n'.join(lines))
p = pd.DataFrame(rows)
print(p.groupby('filter')[['bol_over_v8']].first().round(4).to_string())
print('dmag range per filter:'); print(p.groupby('filter').dmag.agg(['min', 'max']).round(3).to_string())
r = p.dropna(subset=['ratio_after'])
print('after k, median / per-SCA rms (%):', r.groupby('filter').ratio_after.agg(['median', 'std']).round(3).to_dict())
print('wrote', out)
