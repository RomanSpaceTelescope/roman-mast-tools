import os; os.environ.setdefault('M13_TAG', 'v4')
TAGM = os.environ['M13_TAG']
exec(open('step3.py').read().split('# %% synthetic')[0])
from astropy.table import Table
m = Table.read(WORK / f'master_box_{TAGM}.csv')
m['saturated'] = np.array([str(v) == 'True' for v in m['saturated']])
# azimuthal mean of the unit model vs radius (drz px)
n = A.shape[0]; c = n // 2
yy, xx = np.mgrid[:n, :n]; rr = np.hypot(xx - c, yy - c) / UP
rb = np.arange(0, HALF + 1)
prof = np.array([A[(rr >= r) & (rr < r + 1)].mean() for r in rb])   # per drz px, per unit flux
T = float(os.environ.get('M13_MASK_T', 0.5))
def mask_radius(f):
    above = np.flatnonzero(prof * f > T)
    return rb[above[-1]] + 1 if len(above) else 0
sat = m[m['saturated']]
R = np.array([mask_radius(f) for f in sat['flux']])
print('saturated', len(sat), 'mask radius (native px) pct 0/50/100:', np.percentile(R / 4, [0, 50, 100]))
near = np.zeros(len(m), bool)
t = cKDTree(np.c_[m['x'], m['y']])
for (x, y), r in zip(np.c_[sat['x'], sat['y']], R):
    near[t.query_ball_point((x, y), r)] = True
near &= ~np.asarray(m['saturated'])
yy2, xx2 = np.mgrid[:2048:4, :2048:4]
cov = np.zeros(xx2.shape, bool)
for (x, y), r in zip(np.c_[sat['x'], sat['y']], R):
    cov |= np.hypot(xx2 - x, yy2 - y) < r
m['near_saturated'] = near
print(f'{near.sum()} of {len(m)} sources inside a mask ({near.mean():.1%}); masked area {cov.mean():.1%}')
m.write(WORK / f'master_box_{TAGM}.csv', overwrite=True)
# zoom: kept (red) vs masked (cyan) on data and residual
with fits.open(DRZ) as h:
    data = np.array(h[0].section[Y0:Y1, X0:X1], np.float64)
res = np.fromfile(WORK / f'box_{TAGM}' / 'residual.f32', np.float32).reshape(data.shape)
for cx, cy, w, tag in ((1024, 1024, 600, 'wide'), (1024, 1024, 2048, 'box'), (300, 1700, 300, 'corner')):
    s = np.s_[max(cy - w // 2, 0):cy + w // 2, max(cx - w // 2, 0):cx + w // 2]
    ox, oy = max(cx - w // 2, 0), max(cy - w // 2, 0)
    fig, ax = plt.subplots(1, 2, figsize=(15, 7.5))
    lo, hi = np.nanpercentile(data[s], [5, 99.7])
    ax[0].imshow(np.arcsinh((data[s] - lo) / 0.5), origin='lower', cmap='gray', vmin=0, vmax=np.arcsinh((hi - lo) / 0.5))
    ax[1].imshow(res[s], origin='lower', cmap='gray', vmin=-2.5, vmax=2.5)
    inn = (m['x'] >= ox) & (m['x'] < ox + w) & (m['y'] >= oy) & (m['y'] < oy + w)
    ms = 30 if w <= 300 else (6 if w <= 600 else 1)
    for a in ax:
        a.scatter(m['x'][inn & ~near] - ox, m['y'][inn & ~near] - oy, s=ms, facecolors='none', edgecolors='r', lw=.6)
        a.scatter(m['x'][inn & near] - ox, m['y'][inn & near] - oy, s=ms, facecolors='none', edgecolors='c', lw=.6)
        for (x, y), r in zip(np.c_[sat['x'], sat['y']], R):
            if ox - r < x < ox + w + r and oy - r < y < oy + w + r:
                a.add_patch(plt.Circle((x - ox, y - oy), r, fill=False, ec='y', lw=.6))
        a.set_xlim(0, w); a.set_ylim(0, w)
    ax[0].set_title(f'{tag}: kept {(inn & ~near).sum()} (red), masked {(inn & near).sum()} (cyan), yellow = masks')
    ax[1].set_title('CrowdPhot residual')
    plt.tight_layout(); fig.savefig(WORK / f'mask_{TAGM}_{tag}.png', dpi=70); plt.close(fig)
