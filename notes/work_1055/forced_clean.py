"""Apply clean_catalog.py's per-filter cuts to the forced CrowdPhot target photometry.
Per filter: mag_err < 0.1, nobs >= 6 (F146 >= 2) and mag_err < 1.3x the catalog's running median in
0.25-mag bins; no chi2nu cut (the targets are variables by selection; chi2_rel reported only) (the medians come from the catalog, so forced and blind are judged on the same scale).
chi2nu / mean as roman-catalog: inverse-variance mean flux, sum((f - mean)^2 / err^2) / (n - 1).
python -I forced_clean.py CATALOG_zpcorr.csv FORCED_DIR CLEAN_DIR
"""
import sys
import numpy as np
import pandas as pd

cat, fdir, cdir = sys.argv[1:4]
FILTERS = ('f087', 'f146', 'f158', 'f213')
NOBS = {'f087': 6, 'f146': 2, 'f158': 6, 'f213': 6}
CHI_REL, ERR_REL, ERR_MAX, WIDTH = 1.5, 1.3, 0.1, 0.25
d = pd.read_csv(cat, usecols=['class'] + [f'{f}_{c}' for f in FILTERS for c in ('mag', 'mag_err', 'chi2nu')])
d = d[d['class'] == 'star']
ref = {}
for f in FILTERS:
    b = np.floor(d[f'{f}_mag'] / WIDTH)
    ref[f] = d.groupby(b)[[f'{f}_chi2nu', f'{f}_mag_err']].median()

m = pd.read_csv(f'{fdir}/forced_measurements.csv')
m = m[np.isfinite(m.mag) & np.isfinite(m.mag_err) & (m.mag_err > 0)]
m['fl'] = 10 ** (-0.4 * (m.mag - 25))
m['fe'] = m.fl * m.mag_err / 1.0857362
rows = []
for (tg, f), g in m.groupby(['target', 'filter']):
    w = 1 / g.fe ** 2
    mean = np.sum(w * g.fl) / np.sum(w)
    n = len(g)
    r = dict(target=tg, filter=f, nobs=n, mag=-2.5 * np.log10(mean) + 25 if mean > 0 else np.nan,
             mag_err=1.0857362 / np.sqrt(np.sum(w)) / mean if mean > 0 else np.nan,
             chi2nu=np.sum(w * (g.fl - mean) ** 2) / (n - 1) if n > 1 else np.nan)
    rr = ref[f].reindex([np.floor(r['mag'] / WIDTH)]).iloc[0] if np.isfinite(r['mag']) else None
    r['chi2_rel'] = r['chi2nu'] / rr[f'{f}_chi2nu'] if rr is not None else np.nan
    r['err_rel'] = r['mag_err'] / rr[f'{f}_mag_err'] if rr is not None else np.nan
    fails = []
    if not r['mag_err'] < ERR_MAX: fails.append('err')
    if n < NOBS[f]: fails.append('nobs')
    # no chi2 cut: these targets are known/candidate variables (from the 720-exposure F146 series and SIMBAD);
    # chi2_rel is kept as a column only
    if not r['err_rel'] < ERR_REL: fails.append('err_rel')
    r['fails'] = '+'.join(fails)
    r['pass'] = not fails
    rows.append(r)
p = pd.DataFrame(rows)
p.to_csv(f'{fdir}/forced_cuts_long.csv', index=False)
w = p.pivot(index='target', columns='filter', values=['pass', 'fails', 'chi2_rel', 'mag'])
t = pd.read_csv(f'{fdir}/targets.csv').set_index('target')
out = pd.DataFrame(index=t.index)
out['kind'], out['label'] = t.kind, t.label
for f in FILTERS:
    out[f'{f}_mag'] = w['mag'][f].reindex(out.index)
    out[f'{f}_pass'] = w['pass'][f].reindex(out.index).fillna(False).astype(bool)
    out[f'{f}_fails'] = w['fails'][f].reindex(out.index).fillna('no data')
    out[f'{f}_chi2_rel'] = w['chi2_rel'][f].reindex(out.index)
out['forced_clean'] = out[[f'{f}_pass' for f in FILTERS]].all(axis=1)
# catalog clean flag of the same targets
cc = pd.concat([pd.read_csv(f'{cdir}/01055_sca02_transients_forced.csv').assign(target=lambda x: 'cand_' + x.star_id.astype(str)),
                pd.read_csv(f'{cdir}/01055_sca02_known_variables_forced.csv').assign(target=lambda x: ['known_%02d' % i for i in range(len(x))])])
out['catalog_clean'] = cc.set_index('target').clean.reindex(out.index).fillna(False).astype(bool)
out.to_csv(f'{fdir}/forced_cuts.csv')
pd.set_option('display.width', 250); pd.set_option('display.max_rows', 200)
print(pd.crosstab(out.catalog_clean, out.forced_clean, margins=True))
print('\nper filter pass:', {f: int(out[f'{f}_pass'].sum()) for f in FILTERS})
print('fail reasons:', p.fails.str.split('+').explode().replace('', 'pass').value_counts().to_dict())
print('\nby label:'); print(out.groupby('label')[['forced_clean', 'catalog_clean']].agg(['sum', 'count']))
print(out[[f'{f}_fails' for f in FILTERS] + [f'{f}_chi2_rel' for f in FILTERS] + ['label', 'catalog_clean', 'forced_clean']].round(1).to_string())
