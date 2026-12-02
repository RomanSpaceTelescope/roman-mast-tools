"""Relative SCA response from stars seen on different SCAs across the 3 pass-34 pointings,
then un-normalized pedestal / illumination FITS per SCA.
usage: python scripts/lolo34/sca_response.py RUN_DIR PEDREF_DIR OUT_DIR FIG_DIR"""
import os, sys, json
import numpy as np, pandas as pd
from astropy.io import fits
from scipy.spatial import cKDTree
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.getcwd())
import roman_lolo_fit as L
import asdf

run, pref, od, fd = sys.argv[1:5]; os.makedirs(od, exist_ok=True)
infos = L.read_inventory(f'{run}/lolo_files.csv')
offs = [f for f in infos if f.visit_id == '0102406034001002001']
print(len(offs), 'lamp-off files', flush=True)
RAP, RIN, ROUT = 8.0, 11.0, 15.0
oy, ox = np.mgrid[-ROUT:ROUT + 1, -ROUT:ROUT + 1]; rr = np.hypot(oy, ox)
inap, ann = rr <= RAP, (rr >= RIN) & (rr <= ROUT)
rows, conv = [], {}
for f in offs:
    d, e, q = L.read_arrays(f, None, 'data')
    bad = L.bad_mask(q) | ~np.isfinite(d)
    sky = float(np.nanmedian(d[~bad]))
    ys, xs = L.find_stars(d, e, bad, sky, r=3.0, nsig=20.0, isolation=2 * ROUT + 1)
    m = (ys > ROUT + 1) & (ys < 4087 - ROUT - 1) & (xs > ROUT + 1) & (xs < 4087 - ROUT - 1)
    ys, xs = ys[m], xs[m]
    st = d[ys[:, None, None] + oy.astype(int)[None], xs[:, None, None] + ox.astype(int)[None]].astype(float)
    sb = bad[ys[:, None, None] + oy.astype(int)[None], xs[:, None, None] + ox.astype(int)[None]]
    loc = np.nanmedian(np.where(sb[:, ann], np.nan, st[:, ann]), 1)
    F = np.nansum((st - loc[:, None, None])[:, inap], 1)
    ok = ~sb[:, inap].any(1) & (F > 0) & (st[:, ROUT.__int__(), ROUT.__int__()] / F < 0.6)
    ys, xs, F = ys[ok], xs[ok], F[ok]
    with asdf.open(f.key, lazy_load=True) as af:
        r = af.tree['roman']; w = r['meta']['wcs']
        ra, dec = w(xs.astype(float), ys.astype(float))
        try: conv[f.sca] = float(r['meta']['photometry']['conversion_megajanskys'])
        except Exception: pass
    rows.append(pd.DataFrame(dict(sca=f.sca, exp=f.exposure, x=xs, y=ys, ra=ra, dec=dec, F=F)))
    print(f'SCA {f.sca:02d} exp {f.exposure}: {len(F)} stars, sky {sky:.3f}', flush=True)
S = pd.concat(rows, ignore_index=True); S.to_csv(f'{od}/star_fluxes_dns.csv.gz', index=False)

# cross-SCA matches (unit-sphere xyz, 0.15 arcsec)
def xyz(ra, dec):
    a, b = np.radians(ra), np.radians(dec); return np.c_[np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)]
X = xyz(S.ra.values, S.dec.values); tol = np.radians(0.15 / 3600)
pairs = cKDTree(X).query_pairs(tol, output_type='ndarray')
i, j = pairs[:, 0], pairs[:, 1]
diff = S.sca.values[i] != S.sca.values[j]
i, j = i[diff], j[diff]
P = pd.DataFrame(dict(a=S.sca.values[i], b=S.sca.values[j], d=np.log(S.F.values[i] / S.F.values[j]),
                      F=np.sqrt(S.F.values[i] * S.F.values[j])))
P = P[P.F > np.percentile(P.F, 20)]          # bright enough for 1% fluxes
print(len(P), 'cross-SCA pairs')
cnt = P.groupby(['a', 'b']).size(); print(cnt.to_string())
scas = sorted(set(S.sca)); idx = {s: k for k, s in enumerate(scas)}
good = np.ones(len(P), bool)
for it in range(5):
    A = np.zeros((good.sum() + 1, len(scas))); Q = P[good]
    A[np.arange(len(Q)), Q.a.map(idx)] = 1; A[np.arange(len(Q)), Q.b.map(idx)] = -1; A[-1, :] = 1
    y = np.r_[Q.d.values, 0]
    sol, *_ = np.linalg.lstsq(A, y, rcond=None)
    res = P.d.values - (sol[P.a.map(idx)] - sol[P.b.map(idx)])
    sd = 1.4826 * np.median(np.abs(res[good])); good = np.abs(res) < 4 * sd
cov = np.linalg.pinv(A.T @ A) * np.var(res[good])
err = np.sqrt(np.diag(cov))
# connectivity
import scipy.sparse as sp, scipy.sparse.csgraph as cg
G = sp.coo_matrix((np.ones(len(cnt)), ([idx[a] for a, b in cnt.index], [idx[b] for a, b in cnt.index])), shape=(18, 18))
ncomp, lab = cg.connected_components(G, directed=False)
resp = np.exp(sol); resp /= np.median(resp)
R = pd.DataFrame(dict(sca=scas, resp=resp, resp_err_pct=100 * err, n_pairs=[int(((P.a == s) | (P.b == s))[good].sum()) for s in scas],
                      component=lab, conv_mjysr=[conv.get(s, np.nan) for s in scas]))
R['conv_rel'] = (1 / R.conv_mjysr) / np.median(1 / R.conv_mjysr)    # photom-implied DN/s response
R.to_csv(f'{od}/sca_response.csv', index=False)
print(R.round(5).to_string(index=False)); print('connected components:', ncomp, '| pair residual rms', round(100 * sd, 3), '%')

# un-normalized pedestal + illumination per SCA
LEV = [60, 300, 600, 1200, 3000]
rows = []
for s in scas:
    src = fits.open(f'{pref}/lamp_shape_F106_LED3_sca{s:02d}.fits')
    h0 = src[0].header; shp = src['SHAPE'].data.astype(np.float32); shp /= np.nanmedian(shp)
    lev = src['LEVEL_SHAPES'].data
    r_ = float(R.loc[R.sca == s, 'resp'].iloc[0]); re_ = float(R.loc[R.sca == s, 'resp_err_pct'].iloc[0])
    h = h0.copy()
    h['CONTENT'] = ('LAMP_PEDESTAL', 'un-normalized RCS lamp pedestal')
    h['RESP'] = (round(r_, 6), 'relative DN/s response of this SCA (focal-plane median 1)')
    h['RESP_ERR'] = (round(re_, 4), '% error of RESP (cross-SCA stars, 3 pointings)')
    h['RESPSRC'] = 'stars on 2+ SCAs, 8px aperture, DN/s, lamp-off exp 1-6'
    h['CONVMJY'] = (float(R.loc[R.sca == s, 'conv_mjysr'].iloc[0]), 'archive photom MJy/sr per DN/s')
    h['COMMENT'] = 'PEDESTAL_DNS = PED3000 * SHAPE (DN/s, detector units, as measured)'
    h['COMMENT'] = 'ILLUM = PEDESTAL_DNS / RESP (DN/s of a median-response SCA): the lamp illumination'
    h['COMMENT'] = 'PEDESTAL_LEVELS_DNS: per-level pedestal (DN/s), 64-px cells, order LEVELS'
    ped = (h0['PED3000'] * shp).astype(np.float32)
    cube = np.stack([h0[f'PED{c}'] * lev[k] / np.nanmedian(lev[k]) for k, c in enumerate(LEV)]).astype(np.float32)
    hl = fits.HDUList([fits.PrimaryHDU(header=h),
                       fits.ImageHDU(ped, name='PEDESTAL_DNS'),
                       fits.ImageHDU((ped / r_).astype(np.float32), name='ILLUM'),
                       fits.ImageHDU(cube, name='PEDESTAL_LEVELS_DNS'),
                       src['ERR_CELLS'].copy(), src['N_CELLS'].copy()])
    for e in ('PEDESTAL_DNS', 'ILLUM'): hl[e].header['BUNIT'] = 'DN/s'
    hl['PEDESTAL_LEVELS_DNS'].header['BUNIT'] = 'DN/s'; hl['PEDESTAL_LEVELS_DNS'].header['LEVELS'] = ','.join(map(str, LEV))
    out = f'{od}/lamp_pedestal_F106_LED3_sca{s:02d}.fits'
    hl.writeto(out + '.tmp', overwrite=True); os.replace(out + '.tmp', out)
    rows.append((s, float(np.nanmedian(ped)), float(np.nanmedian(ped / r_))))
print(pd.DataFrame(rows, columns=['sca', 'ped3000_med_dns', 'illum_med_dns']).round(3).to_string(index=False))

fig, ax = plt.subplots(1, 2, figsize=(13, 4.6))
ax[0].errorbar(R.sca, 100 * (R.resp - 1), R.resp_err_pct, fmt='o', label='stars across dithers')
ax[0].plot(R.sca, 100 * (R.conv_rel - 1), 'x', ms=8, label='archive photom (1/conversion)')
ax[0].set(xlabel='SCA', ylabel='relative response − 1 (%)', title='SCA response in DN/s'); ax[0].legend(); ax[0].grid(alpha=.3)
ax[0].set_xticks(range(1, 19))
pr = pd.DataFrame(rows, columns=['sca', 'ped', 'ill'])
ax[1].plot(pr.sca, pr.ped, 'o-', label='pedestal median (DN/s, LED 3000)'); ax[1].plot(pr.sca, pr.ill, 's-', label='illumination = pedestal / response')
ax[1].set(xlabel='SCA', ylabel='DN/s', title='lamp level per SCA'); ax[1].legend(); ax[1].grid(alpha=.3); ax[1].set_xticks(range(1, 19))
fig.tight_layout(); fig.savefig(f'{fd}/sca_response.png', dpi=110)
