"""Per-SCA overlap-gain (roman-mosaic --sky overlap-gain) vs CRDS pixel area."""
import csv, statistics as st, sys, numpy as np, asdf
import roman_crowdphot
root = sys.argv[1]
start = '2026-10-27T12:00:00'
rows = []
for sca in range(1, 19):
    det = f'WFI{sca:02d}'
    ref = roman_crowdphot.crds_references(det, 'F158', start, reftypes=('area', 'photom'))
    with asdf.open(ref['area'], lazy_load=True) as af:
        a = np.asarray(af['roman']['data'], dtype=float)[4:-4, 4:-4]
        amap = np.nanmean(a); amed = np.nanmedian(a)
    with asdf.open(ref['photom'], lazy_load=True) as af:
        r = af['roman']['phot_table']['F158']
        pa = float(getattr(r['pixelareasr'], 'value', r['pixelareasr']))
    rows.append(dict(sca=sca, area_map_mean=amap, area_map_median=amed, pixelareasr=pa))
for f in ['F106', 'F146', 'F158', 'F213']:
    d = {}
    for x in csv.DictReader(open(f'{root}/filter_{f}_n18/mosaic_inputs.csv')):
        d.setdefault(int(x['in_sca']), []).append(float(x['sky_gain']))
    for r in rows:
        r[f'gain_{f}'] = st.median(d[r['sca']])
g = np.array([np.mean([r[f'gain_{f}'] for f in ['F106','F146','F158','F213']]) for r in rows])
am = np.array([r['area_map_mean'] for r in rows]); pa = np.array([r['pixelareasr'] for r in rows])
print('sca  gain   areamap/med  pixelareasr/med')
for r, gi, x, y in zip(rows, g, am/np.median(am), pa/np.median(pa)):
    print(f"{r['sca']:3d} {gi:.3f}  {x:.4f}  {y:.4f}")
for name, v in [('area map mean', am), ('photom pixelareasr', pa)]:
    v = v/np.median(v)
    print(name, 'corr(gain, v)=%.3f corr(gain,1/v)=%.3f' % (np.corrcoef(g, v)[0,1], np.corrcoef(g, 1/v)[0,1]),
          'range %.4f-%.4f' % (v.min(), v.max()))
with open('notes/mosaic_gain_vs_area/gain_vs_area.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
