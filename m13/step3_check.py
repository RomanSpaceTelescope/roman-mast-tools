import os; TAG = os.environ.get('M13_TAG', 'v4')
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.table import Table
from astropy.io import fits
from scipy.spatial import cKDTree
def veto(x, y, f, R=60, ratio=1/30):
    t = cKDTree(np.c_[x, y]); kill = np.zeros(len(x), bool)
    for i, nb in enumerate(t.query_ball_point(np.c_[x, y], R)):
        kill[i] = any(f[j] * ratio > f[i] for j in nb if j != i)
    return kill
rng = np.random.default_rng(1); n = 400
tx, ty = rng.uniform(40, 984, n), rng.uniform(40, 984, n); tf = 10 ** rng.uniform(4, 6, n)
c = Table.read(f'step3/synthetic_{TAG}/catalog.csv'); x, y, f = np.asarray(c['x']) - 1, np.asarray(c['y']) - 1, np.asarray(c['flux'])
d, _ = cKDTree(np.c_[tx, ty]).query(np.c_[x, y]); sp = d > 0.5
for R, q in ((60, 1/30), (60, 1/50), (40, 1/30)):
    k = veto(x, y, f, R, q); print(f'synthetic veto R={R} ratio=1/{1/q:.0f}: spurious {sp.sum()} -> {(sp & ~k).sum()}, real lost {(~sp & k).sum()} of {(~sp).sum()}')
m = Table.read(f'step3/master_box_{TAG}.csv')
k = veto(np.asarray(m['x']), np.asarray(m['y']), np.asarray(m['flux']))
print(f'box: {len(m)} sources, veto removes {k.sum()}')
m['wing_veto'] = k; m.write(f'step3/master_box_{TAG}.csv', overwrite=True)
# noise check: ERR vs measured residual scatter
DRZ = '/home/mrizzo/roman-mast-tools/s3-nexus/01055/exposures/v0105501001001004001_prog01055_filter_F146_dither01_stack720/drizzle_x4/sca_02.fits'
X0, Y0 = 2300 * 4, 1800 * 4
with fits.open(DRZ) as h:
    data = np.array(h[0].section[Y0:Y0 + 2048, X0:X0 + 2048], float); err = np.array(h['ERR'].section[Y0:Y0 + 2048, X0:X0 + 2048], float)
res = np.fromfile(f'step3/box_{TAG}/residual.f32', np.float32).reshape(data.shape)
mod = data - res
faint = np.isfinite(mod) & (mod - np.nanmedian(mod) < 0.2)   # far from fitted stars
dd = np.diff(res, axis=1)[:, ::5]    # differences of pixels 5 apart: kill large-scale structure
print(f'ERR median {np.nanmedian(err):.4f}; residual MAD*1.48 all {1.4826*np.median(np.abs(res-np.median(res))):.3f}, '
      f'away from stars {1.4826*np.median(np.abs(res[faint]-np.nanmedian(res[faint]))):.3f}; data median {np.nanmedian(data):.2f}')
from scipy.ndimage import uniform_filter
sm = uniform_filter(res, 64); print(f'residual smoothed 64px: std {sm.std():.3f} -> large-scale part')
# zoom cells: data + residual with circles
for (cx, cy, w, tag) in ((1024, 1024, 160, 'centre'), (300, 1700, 160, 'corner'), (1024, 1024, 600, 'wide')):
    s = np.s_[cy - w // 2:cy + w // 2, cx - w // 2:cx + w // 2]
    fig, ax = plt.subplots(1, 2, figsize=(14, 7))
    lo, hi = np.percentile(data[s], [5, 99.7])
    ax[0].imshow(np.arcsinh((data[s] - lo) / 0.5), origin='lower', cmap='gray', vmin=0, vmax=np.arcsinh((hi - lo) / 0.5))
    rl = 5 * 1.4826 * np.median(np.abs(res[s] - np.median(res[s])))
    ax[1].imshow(res[s], origin='lower', cmap='gray', vmin=-rl, vmax=rl)
    inn = (np.abs(m['x'] - cx) < w / 2) & (np.abs(m['y'] - cy) < w / 2)
    for a in ax:
        a.scatter(m['x'][inn & ~k] - cx + w / 2, m['y'][inn & ~k] - cy + w / 2, s=40 if w < 300 else 8, facecolors='none', edgecolors='r', lw=.7)
        a.scatter(m['x'][inn & k] - cx + w / 2, m['y'][inn & k] - cy + w / 2, s=40 if w < 300 else 8, facecolors='none', edgecolors='c', lw=.7)
    ax[0].set_title(f'drizzle {tag} {w}x{w} drz px ({inn.sum()} sources; cyan = wing veto)'); ax[1].set_title('CrowdPhot residual')
    plt.tight_layout(); fig.savefig(f'step3/zoom_{TAG}_{tag}.png', dpi=70); plt.close(fig)
f = np.asarray(m['flux_nat'])[~k]
print('native flux percentiles (5,50,95):', np.percentile(f, [5, 50, 95]).round(1), ' SNR median', np.median((m['flux'] / m['flux_err'])[~k]).round(1))
