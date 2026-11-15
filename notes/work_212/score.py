"""Repeatability score of CrowdPhot cuts on the 8 crop catalogs (sky match 0.06")."""
import sys, glob
import numpy as np
from astropy.table import Table, vstack
from scipy.spatial import cKDTree
sys.path.insert(0, '/workspace/roman_mast_tools/.claude/worktrees/issue-212')
import roman_crowdphot as rcp

files = sorted(glob.glob(sys.argv[1] + '/*_cp.csv'))
cols = ['cp_bright_q', 'ra', 'dec', 'x', 'y', 'mag_ab', 'mag_err', 'snr_psf', 'cp_chisq', 'cp_spread_model', 'cp_qfit_z',
        'cp_crowding', 'cp_sharpness', 'cp_pass_number', 'cp_chisq_rel', 'cp_flag', 'exp', 'dq_pix', 'flux_psf', 'flux_psf_err']
ts = []
for i, f in enumerate(files):
    t = Table.read(f)
    t = t[[c for c in cols if c in t.colnames]]
    t['iexp'] = i
    if hasattr(t['cp_flag'], 'filled'):
        t['cp_flag'] = t['cp_flag'].filled('')
    ts.append(t)
t = vstack(ts)
ra0, dec0 = np.median(t['ra']), np.median(t['dec'])
X = (np.asarray(t['ra']) - ra0) * np.cos(np.radians(dec0)) * 3600
Y = (np.asarray(t['dec']) - dec0) * 3600
# incremental match, 0.06"
star = np.full(len(t), -1)
sx, sy, sn = [], [], []
R = 0.06
for i in range(len(files)):
    ii = np.flatnonzero(np.asarray(t['iexp']) == i)
    if sx:
        tree = cKDTree(np.c_[np.asarray(sx) / np.asarray(sn), np.asarray(sy) / np.asarray(sn)])
        d, j = tree.query(np.c_[X[ii], Y[ii]], distance_upper_bound=R)
        order = np.argsort(d)
        taken = set()
        for k in order:
            if np.isfinite(d[k]) and j[k] not in taken:
                taken.add(j[k]); star[ii[k]] = j[k]
    for k in ii:
        if star[k] < 0:
            star[k] = len(sx); sx.append(0.0); sy.append(0.0); sn.append(0)
        s = star[k]; sx[s] += X[k]; sy[s] += Y[k]; sn[s] += 1
t['star'] = star
print(len(t), 'detections', len(sx), 'stars', file=sys.stderr)
mag = np.asarray(t['mag_ab'], float); err = np.asarray(t['mag_err'], float)
ok = np.isfinite(mag) & (err < 0.2)
nper = np.bincount(star[ok], minlength=len(sx))
use = ok & (nper[star] >= 4)
med = np.full(len(sx), np.nan)
idx = np.flatnonzero(use)
o = np.argsort(star[idx], kind='stable'); idx = idx[o]
spl = np.split(idx, np.flatnonzero(np.diff(star[idx])) + 1)
for g in spl:
    med[star[g[0]]] = np.median(mag[g])
z = (mag - med[star]) / err
t['z'] = z; t['use'] = use
t.write(sys.argv[2], overwrite=True)

def rstd(a):
    a = a[np.isfinite(a)]
    return 1.4826 * np.median(np.abs(a - np.median(a))) if a.size > 10 else np.nan

flag = np.asarray(t['cp_flag']).astype(str)
rel = np.asarray(t['cp_chisq_rel'], float); chisq = np.asarray(t['cp_chisq'], float)
spread = np.asarray(t['cp_spread_model'], float); snr = np.asarray(t['snr_psf'], float)
base = use & (mag > 18) & (mag < 22)
cuts = {
    'none': np.ones(len(t), bool),
    'chisq<5 (abs)': chisq < 5,
    'chisq_rel<1.5': rel < 1.5, 'chisq_rel<2': rel < 2, 'chisq_rel<3': rel < 3, 'chisq_rel<5': rel < 5,
    'spread>-0.005': spread > -0.005, 'spread>-0.01': spread > -0.01, '|spread|<0.05': np.abs(spread) < 0.05,
    'snr>=5': snr >= 5,
    'cp_flag==""': flag == '',
}
print(f'{"cut":22s} {"kept":>6s} {"|z|>4":>6s}  rstd z 18-19 19-20 20-21 21-22   kept 16-18 18-20 20-22 22-24 (all detections)')
for name, c in cuts.items():
    k = base & c
    zz = z[k]
    rs = [rstd(z[k & (mag >= a) & (mag < a + 1)]) for a in (18, 19, 20, 21)]
    kept = [np.mean(c[(mag >= a) & (mag < a + 2) & np.isfinite(mag)]) for a in (16, 18, 20, 22)]
    print(f'{name:22s} {k.sum() / base.sum():6.1%} {np.mean(np.abs(zz) > 4):6.2%}  '
          + ' '.join(f'{v:5.2f}' for v in rs) + '   ' + ' '.join(f'{v:5.0%}' for v in kept))
# outlier fraction by chisq_rel and by spread bins
print('\noutlier fraction (|z|>4, 18-22 mag) by cp_chisq_rel:')
for a, b in [(0, 0.5), (0.5, 1), (1, 1.5), (1.5, 2), (2, 3), (3, 5), (5, 10), (10, np.inf)]:
    k = base & (rel >= a) & (rel < b)
    print(f'  [{a},{b}) n={k.sum():6d} ({k.sum()/base.sum():5.1%}) out={np.mean(np.abs(z[k]) > 4):6.2%} rstd={rstd(z[k]):.2f}')
print('by cp_spread_model:')
for a, b in [(-1, -0.02), (-0.02, -0.01), (-0.01, -0.005), (-0.005, 0), (0, 0.005), (0.005, 0.01), (0.01, 0.02), (0.02, 1)]:
    k = base & (spread >= a) & (spread < b)
    print(f'  [{a},{b}) n={k.sum():6d} ({k.sum()/base.sum():5.1%}) out={np.mean(np.abs(z[k]) > 4):6.2%} rstd={rstd(z[k]):.2f}')
print('by abs chisq:')
for a, b in [(0, 1), (1, 2), (2, 3), (3, 5), (5, 10), (10, np.inf)]:
    k = base & (chisq >= a) & (chisq < b)
    print(f'  [{a},{b}) n={k.sum():6d} ({k.sum()/base.sum():5.1%}) out={np.mean(np.abs(z[k]) > 4):6.2%}')
print('median cp_chisq per mag:', ' '.join(f'{a}:{np.nanmedian(chisq[(mag>=a)&(mag<a+1)]):.2f}' for a in range(14, 25)))
print('bright end rstd z (no cut) per mag:', ' '.join(f'{a}:{rstd(z[use&(mag>=a)&(mag<a+1)]):.1f}' for a in range(14, 23)))
