"""Per-tile measured aperture correction (roman-phot --mosaic-apcorr measured) for the 5 deep-1084 filters:
map on the 8x8 tile grid, and vs point-source density and median NEXP.
Usage: python scripts/phot1084/apcorr_maps.py PHOT_ROOT OUTPNG"""
import sys, json, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.stats import spearmanr
plt.rcParams.update({'font.family': 'serif'})
R, outp = sys.argv[1:3]
F = ['F087_n12', 'F106_n24', 'F129_n48', 'F158_n213', 'F184_n108']
fig, ax = plt.subplots(3, 5, figsize=(19, 12), gridspec_kw=dict(hspace=0.45, wspace=0.35)); res = {}
for k, f in enumerate(F):
    d = f'{R}/filter_{f}/filter_{f}_'
    s = pd.read_csv(d + 'summary.csv')
    p = pd.read_csv(d + 'point_sources.csv', usecols=['sca', 'tile', 'nexp', 'snr'])
    t = p.groupby('sca').agg(tile=('tile', 'first'), nexp=('nexp', 'median'))
    s = s.merge(t, left_on='sca', right_index=True)
    s['ix'] = s.tile.str[1:3].astype(int); s['iy'] = s.tile.str[4:6].astype(int)
    s['ratio'] = s.ap_corr_used / s.ap_corr_stpsf
    m = np.full((8, 8), np.nan); m[s.iy, s.ix] = np.where(s.ap_corr_source == 'measured', s.ratio, np.nan)
    im = ax[0, k].imshow(m, origin='lower', cmap='magma', vmin=0.9, vmax=1.45)
    for _, r in s.iterrows():
        ax[0, k].text(r.ix, r.iy, f'{r.ratio:.2f}', ha='center', va='center', fontsize=6,
                      color='w' if r.ratio < 1.2 else 'k')
    ax[0, k].set(title=f'{f.split("_")[0]}: measured / STPSF', xlabel='tile x', ylabel='tile y')
    ms = s[s.ap_corr_source == 'measured']
    r1 = spearmanr(ms.n_point, ms.ratio)[0]; r2 = spearmanr(ms.nexp, ms.ratio)[0]
    ax[1, k].scatter(ms.n_point, ms.ratio, s=12, c='k')
    ax[1, k].set(xlabel='point sources in tile', ylabel='ap_corr measured / STPSF', title=f'Spearman ρ = {r1:+.2f}')
    ax[2, k].scatter(ms.nexp, ms.ratio, s=12, c='k')
    ax[2, k].set(xlabel='median NEXP of point sources', ylabel='ap_corr measured / STPSF', title=f'Spearman ρ = {r2:+.2f}')
    res[f] = dict(n_measured=len(ms), ratio_median=float(ms.ratio.median()), rho_npoint=float(r1), rho_nexp=float(r2))
fig.colorbar(im, ax=ax[0, :], shrink=0.8, label='measured / STPSF')
fig.savefig(outp, dpi=130, bbox_inches='tight'); print(json.dumps(res, indent=1))
