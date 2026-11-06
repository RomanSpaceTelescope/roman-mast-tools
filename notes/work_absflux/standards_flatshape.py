"""Per standards detection: local CRDS flat level at the star (median of DQ = 0 pixels in a ±HALF box ÷ the SCA median), the CRDS
pixel-area map there (AREA ref, relative), and their correlation with the residual after all steps (× flat median ÷ BOL/v8 ÷ ice ÷ cog).
python -I notes/work_absflux/standards_flatshape.py ICE_CSV BOL_SUMMARY COG_SUMMARY OUT_DIR"""
import os, sys
import asdf, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_crowdphot as rc
HALF = 16
T = '2026-10-15T00:00:00'
ice, bol, cog, out = sys.argv[1:5]
d = pd.read_csv(ice)
b = pd.read_csv(bol).set_index('filter').bol_over_v8
c = pd.read_csv(cog).set_index('filter').ee_ratio_vs_apcorr
d['resid'] = d.r_after / d['filter'].map(b) / d.ice_P / d['filter'].map(c)


def local(img, good, x, y):
    xi, yi = int(round(x)), int(round(y))
    sl = (slice(max(yi - HALF, 0), yi + HALF + 1), slice(max(xi - HALF, 0), xi + HALF + 1))
    v = img[sl][good[sl]]
    return float(np.median(v)) if v.size else np.nan


area = {}
for (f, s), g in d.groupby(['filter', 'sca']):
    p = rc.crds_references(f'WFI{int(s):02d}', f, T, reftypes=('flat', 'area'))
    with asdf.open(p['flat'], lazy_load=True, memmap=False) as af:
        fl = np.array(af.tree['roman']['data'], np.float32)[4:-4, 4:-4]
        dq = np.array(af.tree['roman']['dq'])[4:-4, 4:-4]
    good = np.isfinite(fl) & (fl > 0) & (dq == 0)
    med = float(np.median(fl[good]))
    if s not in area:
        with asdf.open(p['area'], lazy_load=True, memmap=False) as af:
            a = np.array(af.tree['roman']['data'], np.float32)
        area[s] = (a[4:-4, 4:-4] if a.shape[0] == 4096 else a, os.path.basename(p['area']))
    a, an = area[s]
    ag = np.isfinite(a) & (a > 0)
    amed = float(np.median(a[ag]))
    for i, r in g.iterrows():
        d.loc[i, 'flat_local_rel'] = local(fl, good, r.x, r.y) / med
        d.loc[i, 'area_local'] = local(a, ag, r.x, r.y)
        d.loc[i, 'area_local_rel'] = d.loc[i, 'area_local'] / amed
    d.loc[g.index, 'flat_file'] = os.path.basename(p['flat']); d.loc[g.index, 'area_file'] = an
    d.loc[g.index, 'area_sca_median'] = amed
    print(f, s, round(med, 4), 'area median', round(amed, 4), an, flush=True)
os.makedirs(out, exist_ok=True)
d.to_csv(os.path.join(out, 'standards_flatshape.csv'), index=False)
rows = []
for f, g in d.groupby('filter'):
    g = g.dropna(subset=['resid', 'flat_local_rel', 'area_local'])
    y = 2.5 * np.log10(g.resid); y = y - y.median()
    row = dict(filter=f, n=len(g), resid_rms=round(float(np.std(y)), 4))
    for k in ('flat_local_rel', 'area_local', 'area_local_rel'):
        x = 2.5 * np.log10(g[k]); x = x - x.median()
        row[f'corr_{k}'] = round(float(np.corrcoef(x, y)[0, 1]), 3)
        row[f'slope_{k}'] = round(float(np.polyfit(x, y, 1)[0]), 3)
        row[f'rms_{k}'] = round(float(np.std(x)), 4)
        row[f'resid_rms_minus_{k}'] = round(float(np.std(y - x)), 4)    # residual if that term is removed with slope 1
        row[f'resid_rms_plus_{k}'] = round(float(np.std(y + x)), 4)
    rows.append(row)
s = pd.DataFrame(rows); s.to_csv(os.path.join(out, 'standards_flatshape_summary.csv'), index=False)
print(s.to_string())
