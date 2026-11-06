"""Per-SCA median of the CRDS flat (and photom) vs the gain: does the flat normalisation carry a per-SCA level?
python -I notes/work_gain/flat_vs_gain.py OUT_CSV [FILTER]"""
import csv, os, sys
import asdf, numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_crowdphot as rc, roman_flat
out, filt = sys.argv[1], (sys.argv[2] if len(sys.argv) > 2 else 'F158')
t = '2026-10-15T00:00:00'
rows = []
for sca in range(1, 19):
    p = rc.crds_references(f'WFI{sca:02d}', filt, t, reftypes=('flat', 'photom'))
    with asdf.open(p['flat'], lazy_load=True, memmap=False) as af:
        f = np.array(af.tree['roman']['data'], np.float32)[4:-4, 4:-4]
        dq = np.array(af.tree['roman']['dq'])[4:-4, 4:-4]
    good = np.isfinite(f) & (f > 0) & (dq == 0)
    with asdf.open(p['photom'], lazy_load=True, memmap=False) as af:
        ph = af.tree['roman']['phot_table'][filt.upper()]
        pm = float(ph['photmjsr']) if ph.get('photmjsr') is not None else np.nan
    g, gname = roman_flat.gain_map(sca, t); roman_flat._GAIN_CACHE.clear()
    rows.append(dict(sca=sca, flat=os.path.basename(p['flat']), flat_median=float(np.median(f[good])),
                     flat_mean=float(f[good].mean()), good_frac=float(good.mean()), photmjsr=pm,
                     gain_crds=float(np.nanmedian(np.where(g > 0, g, np.nan))), photom=os.path.basename(p['photom'])))
    print(rows[-1], flush=True)
with open(out, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print('wrote', out)
