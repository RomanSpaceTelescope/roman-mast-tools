"""Field Roman-minus-Gaia offsets per filter: colour term fitted, then offset vs time.

python -I gaia_offsets.py STARS_CATALOG.csv OUT_DIR
Stars: Gaia G, BP, RP present; RUWE < 1.4; not variable / non-single; |b| > 20; f_mag_err < 0.02;
Roman mag minus Gaia G fitted as a cubic in (BP-RP) (iterated 3x-sigma clip); offset = median residual.
"""
import sys, os, numpy as np, pandas as pd

src, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
FILTERS = ['f062', 'f087', 'f106', 'f129', 'f146', 'f158', 'f184', 'f213']
cols = ['ra', 'gal_b', 'mjd_first', 'mjd_last', 'gaia_g_mag', 'gaia_bp_mag', 'gaia_rp_mag', 'gaia_ruwe',
        'gaia_phot_variable_flag', 'gaia_non_single_star'] + \
       [f'{f}_mag' for f in FILTERS] + [f'{f}_mag_err' for f in FILTERS] + [f'{f}_nobs' for f in FILTERS]
parts = {f: [] for f in FILTERS}
for ch in pd.read_csv(src, usecols=cols, chunksize=1_000_000):
    base = (ch.gaia_g_mag.notna() & ch.gaia_bp_mag.notna() & ch.gaia_rp_mag.notna() & (ch.gaia_ruwe < 1.4)
            & (ch.gal_b.abs() > 20) & (ch.gaia_phot_variable_flag.fillna('NOT_AVAILABLE') != 'VARIABLE'))
    ch = ch[base]
    ch['bprp'] = ch.gaia_bp_mag - ch.gaia_rp_mag
    for f in FILTERS:
        m = ch[ch[f'{f}_mag'].notna() & (ch[f'{f}_mag_err'] < 0.02)]
        if len(m):
            parts[f].append(m[['bprp', 'gaia_g_mag', f'{f}_mag', f'{f}_mag_err', 'mjd_first', 'ra']].rename(
                columns={f'{f}_mag': 'mag', f'{f}_mag_err': 'err'}))
rows, colour = [], []
for f in FILTERS:
    d = pd.concat(parts[f], ignore_index=True)
    d = d[(d.bprp > -0.5) & (d.bprp < 3.5)]
    d['dm'] = d.mag - d.gaia_g_mag
    ok = np.ones(len(d), bool)
    for _ in range(3):
        c = np.polyfit(d.bprp[ok], d.dm[ok], 3)
        res = d.dm - np.polyval(c, d.bprp)
        s = 1.4826 * np.median(np.abs(res[ok]))
        ok = np.abs(res) < 3 * s
    d['res'] = d.dm - np.polyval(c, d.bprp)
    rows.append(dict(filter=f.upper(), n_fit=int(ok.sum()), n_all=len(d), c3=c[0], c2=c[1], c1=c[2], c0=c[3],
                     offset_mmag=1000 * d.res[ok].median(), rstd_mmag=1000 * 1.4826 * np.median(np.abs(d.res[ok] - d.res[ok].median())),
                     err_median_mmag=1000 * d.err.median()))
    # time dependence: weekly bins of first observation (MJD)
    d = d[ok]
    d['week'] = np.floor(d.mjd_first / 7).astype(int)
    g = d.groupby('week').res.agg(['median', 'count'])
    g = g[g['count'] >= 500]
    for w, r in g.iterrows():
        colour.append(dict(filter=f.upper(), mjd_week_start=w * 7, offset_mmag=1000 * r['median'], n=int(r['count'])))
pd.DataFrame(rows).to_csv(os.path.join(out, 'gaia_offsets_filters.csv'), index=False, float_format='%.5g')
pd.DataFrame(colour).to_csv(os.path.join(out, 'gaia_offsets_time.csv'), index=False, float_format='%.5g')
print(pd.DataFrame(rows).round(4).to_string())
