"""Stars-only CMDs of M13 on SCA 2 (1055), white background.

python notes/work_1055/plot_cmd_stars.py CATALOG.csv OUT_PREFIX
"""
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

cat, out = sys.argv[1], sys.argv[2]
F = ('f087', 'f158', 'f213')
cols = ['ra', 'dec', 'class'] + [f'{f}_{k}' for f in F for k in ('mag', 'mag_err')]
d = pd.read_csv(cat, usecols=cols)
d = d[d['class'] == 'star']
M13 = (250.4235, 36.4613)                       # Harris (2010)
r = np.hypot((d.ra - M13[0]) * np.cos(np.radians(M13[1])), d.dec - M13[1]) * 60  # arcmin
d = d.assign(r=r)
MAXERR = 0.1


def good(*fs):
    m = np.ones(len(d), bool)
    for f in fs:
        m &= (d[f'{f}_mag_err'] < MAXERR).to_numpy() & np.isfinite(d[f'{f}_mag']).to_numpy()
    return m


def hess(ax, x, y, xr, yr, label):
    h = ax.hist2d(x, y, bins=(160, 160), range=(xr, yr), cmap='Greys', norm=LogNorm(), rasterized=True)
    ax.set_xlim(xr); ax.set_ylim(yr[1], yr[0])
    ax.text(0.03, 0.97, f'N = {len(x):,}', transform=ax.transAxes, va='top', fontsize=8)
    ax.set_title(label, fontsize=10)
    return h


fig, axes = plt.subplots(2, 2, figsize=(10, 10), facecolor='white')
(a1, a2), (a3, a4) = axes

m = good('f087', 'f213')
c = d.f087_mag[m] - d.f213_mag[m]
hess(a1, c, d.f213_mag[m], (-1.5, 2.0), (14, 24.5), 'F213 vs F087 − F213 (longest baseline)')
a1.set_xlabel('F087 − F213 (AB)'); a1.set_ylabel('F213 (AB)')

m = good('f087', 'f158')
hess(a2, d.f087_mag[m] - d.f158_mag[m], d.f087_mag[m], (-1.0, 1.8), (15, 25.5), 'F087 vs F087 − F158')
a2.set_xlabel('F087 − F158 (AB)'); a2.set_ylabel('F087 (AB)')

m = good('f087', 'f158', 'f213')
hess(a3, d.f087_mag[m] - d.f158_mag[m], d.f158_mag[m] - d.f213_mag[m], (-0.8, 1.6), (-1.0, 0.4),
     'colour–colour: F158 − F213 vs F087 − F158')
a3.set_ylim(-1.0, 0.4)
a3.set_xlabel('F087 − F158 (AB)'); a3.set_ylabel('F158 − F213 (AB)')

# radial split: core (blends, crowding) vs outer part of the SCA
m = good('f087', 'f213')
rr = d.r[m].to_numpy()
cut = np.nanmedian(rr)
for sel, col, lab in ((rr < cut, 'tab:red', f'r < {cut:.1f}′'), (rr >= cut, 'tab:blue', f'r ≥ {cut:.1f}′')):
    x = (d.f087_mag[m] - d.f213_mag[m]).to_numpy()[sel]
    y = d.f213_mag[m].to_numpy()[sel]
    a4.scatter(x, y, s=0.3, c=col, alpha=0.15, lw=0, rasterized=True, label=lab)
a4.set_xlim(-1.5, 2.0); a4.set_ylim(24.5, 14)
a4.set_xlabel('F087 − F213 (AB)'); a4.set_ylabel('F213 (AB)')
a4.set_title('inner vs outer half (radius from M13 centre)', fontsize=10)
a4.legend(markerscale=20, fontsize=8, loc='upper right')

for ax in axes.flat:
    ax.grid(alpha=0.3)
fig.suptitle(f'M13 (APT 1055), SCA 2, CrowdPhot on data + dumo — stars, mag errors < {MAXERR}', fontsize=11)
fig.tight_layout()
fig.savefig(out + '.png', dpi=150, facecolor='white')
fig.savefig(out + '.pdf', facecolor='white')

# numbers for the interpretation: ridge line (median colour per F213 bin) and radii
m = good('f087', 'f213')
x = (d.f087_mag[m] - d.f213_mag[m]).to_numpy(); y = d.f213_mag[m].to_numpy()
print('r range arcmin', np.nanmin(d.r), np.nanmax(d.r), 'median', cut)
for lo in np.arange(14, 24.5, 0.5):
    s = (y >= lo) & (y < lo + 0.5)
    if s.sum() > 20:
        print(f'F213 {lo:4.1f}-{lo+0.5:4.1f}: n={s.sum():6d} ridge F087-F213={np.median(x[s]):+.3f} '
              f'width(MAD)={1.4826*np.median(np.abs(x[s]-np.median(x[s]))):.3f}')
