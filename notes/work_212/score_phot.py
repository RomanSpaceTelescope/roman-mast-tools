"""Sparse-field check: roman-phot --crowdphot point_sources of back-to-back exposures."""
import sys, glob, numpy as np
from astropy.table import Table, vstack
from scipy.spatial import cKDTree
files = sorted(glob.glob(sys.argv[1] + '/exposures/*/*_point_sources.csv'))
ts = []
for i, f in enumerate(files):
    t = Table.read(f); t = t[t['flux_method'] == 'crowdphot']
    t['cp_flag'] = t['cp_flag'].filled('') if hasattr(t['cp_flag'], 'filled') else t['cp_flag']
    t['iexp'] = i; ts.append(t)
t = vstack(ts, metadata_conflicts='silent')
ne = len(files)
px = np.asarray(t['x'], float); py = np.asarray(t['y'], float); iexp = np.asarray(t['iexp'])
ra = np.asarray(t['ra'], float); dec = np.asarray(t['dec'], float)
x = (ra - np.median(ra)) * np.cos(np.radians(np.median(dec))) * 3600 / 0.11
y = (dec - np.median(dec)) * 3600 / 0.11
star = np.full(len(t), -1); sx, sy, sn = [], [], []
for i in range(ne):     # same pointing: match in pixels, 0.5 px
    ii = np.flatnonzero(iexp == i)
    if sx:
        tr = cKDTree(np.c_[np.array(sx) / np.array(sn), np.array(sy) / np.array(sn)])
        d, j = tr.query(np.c_[x[ii], y[ii]], distance_upper_bound=0.5)
        taken = set()
        for k in np.argsort(d):
            if np.isfinite(d[k]) and j[k] not in taken:
                taken.add(j[k]); star[ii[k]] = j[k]
    for k in ii:
        if star[k] < 0:
            star[k] = len(sx); sx.append(0.); sy.append(0.); sn.append(0)
        s = star[k]; sx[s] += x[k]; sy[s] += y[k]; sn[s] += 1
n_in = np.bincount(star, minlength=len(sx))
mag = np.asarray(t['mag_ab'], float); err = np.asarray(t['mag_err'], float)
med = np.full(len(sx), np.nan)
full = n_in[star] == ne
idx = np.flatnonzero(full); idx = idx[np.argsort(star[idx], kind='stable')]
for g in np.split(idx, np.flatnonzero(np.diff(star[idx])) + 1):
    if len(g): med[star[g[0]]] = np.median(mag[g])
dm = (mag - med[star]) * np.sqrt(ne / (ne - 1))
flag = np.asarray(t['cp_flag']).astype(str)
single = n_in[star] == 1
spread = np.asarray(t['cp_spread_model'], float); snr = np.asarray(t['snr_psf'], float)
def rstd(a):
    a = a[np.isfinite(a)]; return 1.4826 * np.median(np.abs(a - np.median(a))) if a.size > 10 else np.nan
# same-pixel check: detections at the same detector pixel (0.5 px) in another exposure
same_pix = np.zeros(len(t), bool)
for i in range(ne):
    a = np.flatnonzero(iexp == i)
    for j in range(ne):
        if j == i: continue
        b = np.flatnonzero(iexp == j)
        d, _ = cKDTree(np.c_[px[b], py[b]]).query(np.c_[px[a], py[a]], distance_upper_bound=0.3)
        same_pix[a] |= np.isfinite(d) & ~(n_in[star[a]] > 1)
print('rows at the same detector pixel in another exposure but no sky match:', same_pix.mean().round(4))
for f in ['', 'low_snr', 'bad_fit', 'near_bright', 'too_sharp']:
    print('   ', repr(f), same_pix[flag == f].mean().round(3) if (flag == f).any() else '')
print(len(t), 'rows', len(sx), 'positions; single share', single.mean().round(3))
print('median spread by mag:', ' '.join(f'{a}:{np.nanmedian(spread[(mag>=a)&(mag<a+1)]):.4f}' for a in range(17, 28)))
print('median snr by mag:', ' '.join(f'{a}:{np.nanmedian(snr[(mag>=a)&(mag<a+1)]):.1f}' for a in range(17, 28)))
for f in ['', 'no_flux', 'low_snr', 'bad_fit', 'near_bright', 'too_sharp']:
    k = flag == f
    if not k.any(): continue
    kk = k & np.isfinite(dm)
    print(f'{f!r:14s} n={k.sum():6d} ({k.mean():5.1%}) single {single[k].mean():6.1%}  in all {ne}: {full[k].mean():5.1%}  '
          f'|dm|>0.1 {np.mean(np.abs(dm[kk]) > 0.1):6.1%}  rstd dm {1000*rstd(dm[kk]):5.0f} mmag  median mag {np.nanmedian(mag[k]):.1f}')
print('good rows: repeat rstd (mmag) / median mag_err by mag')
for a in range(16, 27):
    k = (flag == '') & np.isfinite(dm) & (mag >= a) & (mag < a + 1)
    if k.sum() > 10:
        print(f'  {a}-{a+1}: n={k.sum():5d} rstd {1000*rstd(dm[k]):6.1f}  err {1000*np.nanmedian(err[k]):6.1f}  single(good) {single[(flag=="")&(mag>=a)&(mag<a+1)].mean():5.1%}')
for lo, hi in [(5, 7), (7, 10), (10, 15), (15, 20), (20, 50), (50, 1e9)]:
    k = (snr >= lo) & (snr < hi) & np.isin(flag, ['', 'low_snr'])
    print(f'snr [{lo},{hi}) n={k.sum():6d} single {single[k].mean():6.1%}')
for lo, hi in [(-1, -0.02), (-0.02, -0.01), (-0.01, -0.005), (-0.005, 0), (0, 0.005), (0.005, 0.02), (0.02, 1)]:
    k = (spread >= lo) & (spread < hi) & (snr >= 10)
    print(f'spread [{lo},{hi}) snr>=10 n={k.sum():6d} single {single[k].mean():6.1%}  |dm|>.1 {np.mean(np.abs(dm[k & np.isfinite(dm)]) > 0.1):5.1%}')

print('\n--- good rows 22-25 mag: single vs repeated, column medians / single share by quartile')
g = (flag == '') & (mag >= 22) & (mag < 25)
for c in ['snr_psf', 'cp_chisq_rel', 'cp_qfit_z', 'cp_spread_model', 'cp_sharpness', 'cp_crowding', 'cp_pass_number',
          'cp_compactness_core', 'cp_ellipticity_sq_resid', 'cp_bright_q', 'cp_significance', 'cp_x_err']:
    if c not in t.colnames: continue
    v = np.asarray(t[c], float)
    qs = np.nanpercentile(v[g], [0, 20, 40, 60, 80, 100])
    sh = [single[g & (v >= a) & (v <= b)].mean() for a, b in zip(qs[:-1], qs[1:])]
    print(f'{c:24s} med single {np.nanmedian(v[g & single]):9.4g} repeated {np.nanmedian(v[g & ~single]):9.4g}   single by quintile: '
          + ' '.join(f'{s:4.0%}' for s in sh) + '   edges ' + ' '.join(f'{e:.3g}' for e in qs))
dq_cols = [c for c in t.colnames if c.startswith('cp_')]
print('cp columns:', dq_cols)
rel = np.asarray(t['cp_chisq_rel'], float); bq = np.asarray(t['cp_bright_q'], float)
for name, sel in [('default', flag == ''), ('strict', (flag == '') & (rel <= 1.5) & (bq <= 0.1))]:
    print('1043', name, f'kept {sel.sum()} single {single[sel].mean():5.1%}', ' by mag', ' '.join(
        f'{a}:{(sel & (mag >= a) & (mag < a + 2)).sum()}/{single[sel & (mag >= a) & (mag < a + 2)].mean():4.1%}' for a in (16, 18, 20, 22, 24)),
        f' |dm|>.1 {np.mean(np.abs(dm[sel & np.isfinite(dm)]) > 0.1):5.1%}')
