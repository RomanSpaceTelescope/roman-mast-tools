# Step 5: light curves from the forced photometry of all exposures (step4.py with M13_ALL)
import json, os, sys
from pathlib import Path
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.table import Table, vstack
from astropy.time import Time

W = Path(os.environ.get('M13_WORK4', '/home/mrizzo/roman-mast-tools/s3-nexus/01055/analysis/m13_work/step4_all'))
OUT = Path('/home/mrizzo/roman-mast-tools/s3-nexus/01055/analysis/m13_timeseries_sca02')
m = Table.read(OUT / 'master_box_x2300-2812_y1800-2312.csv')
for c in ('saturated', 'near_saturated'):
    m[c] = np.array([str(v) == 'True' for v in m[c]])
cl = ~m['saturated'] & ~m['near_saturated']

parts = sorted((W / 'parts').glob('*.csv'))
T = vstack([Table.read(p) for p in parts])
exps = sorted(set(T['exposure'])); ne = len(exps)
print(f'{ne} exposures, {len(T)} rows')
F = np.full((len(m), ne), np.nan); E = F.copy()
t = np.zeros(ne)
for j, e in enumerate(exps):
    s = T[T['exposure'] == e]
    ok = s['match_dist'] < 1e-3                       # CrowdPhot dropped the others (~14 %): missing
    F[s['id'][ok], j] = s['flux'][ok]; E[s['id'][ok], j] = s['flux_err'][ok]
    t[j] = Time(str(s['start'][0]).replace(' ', 'T')).mjd
astro = {e: json.load(open(W / 'parts' / f'{e}_astro.json')) for e in exps}

# %% zeropoints: clipped median of flux / star median over bright clean stars (SNR > 50), iterated
ref = np.nanmedian(F, 1)
snr = ref / np.nanmedian(E, 1)
br = cl & (snr > 50) & (ref > 300) & (ref < 20000)
zp = np.ones(ne)
for it in range(3):
    R = F[br] / zp / ref[br, None]
    for j in range(ne):
        r = R[:, j][np.isfinite(R[:, j])]
        for _ in range(3):
            med = np.median(r); s = 1.4826 * np.median(np.abs(r - med)); r = r[np.abs(r - med) < 3 * s]
        zp[j] *= np.median(r)
    ref = np.nanmedian(F / zp, 1)
Fz, Ez = F / zp, E / zp
scat_zp = np.array([1.4826 * np.nanmedian(np.abs(Fz[br, j] / ref[br] - 1)) for j in range(ne)])
print(f'zeropoints: median {np.median(zp):.4f}, range {zp.min():.4f}-{zp.max():.4f}, rms {np.std(zp):.4f}')
print(f'per-exposure robust scatter of bright stars: median {np.median(scat_zp):.4f}, '
      f'worst {np.sort(scat_zp)[-5:].round(4)}')

# %% per-star statistics
nobs = np.isfinite(Fz).sum(1)
med = np.nanmedian(Fz, 1)
rob = 1.4826 * np.nanmedian(np.abs(Fz - med[:, None]), 1) / med
std = np.nanstd(Fz, 1) / med
# error model: CrowdPhot err is 3-5x too small for bright stars, so scale to the robust scatter per mag bin
mag = -2.5 * np.log10(med)
bins = np.arange(np.nanpercentile(mag, 0.5), np.nanpercentile(mag, 99.5) + 0.25, 0.25)
ib = np.digitize(mag, bins)
floor = np.full(len(m), np.nan)
for b in np.unique(ib):
    s = (ib == b) & cl & (nobs > ne / 2)
    if s.sum() > 10:
        floor[ib == b] = np.nanmedian(rob[s])
sig = floor[:, None]                                    # per-point fractional σ = typical scatter at that mag
chi2 = np.nansum(((Fz / med[:, None] - 1) / sig) ** 2, 1) / np.maximum(nobs - 1, 1)
p95, p5 = np.nanpercentile(Fz / med[:, None], 95, 1), np.nanpercentile(Fz / med[:, None], 5, 1)
amp = p95 - p5
var0 = cl & (nobs > 0.8 * ne) & (chi2 > 5) & (amp > 5 * floor)
# detector systematics: the 12 visits of each observation are 12 dither positions, repeated in all 10
# observations, so a defect under a star shows up as a visit-position offset; a real variable changes
# between observations (~1.75 h each) instead. Spread of the 12 position medians vs the 10 observation medians.
Rn = Fz / med[:, None]
obs = np.array([e[13:16] for e in exps]); vis = np.array([e[16:19] for e in exps])
grp_spread = lambda key: np.nanstd(np.stack([np.nanmedian(Rn[:, key == k], 1) for k in np.unique(key)], 1), 1)
s_pos, s_obs = grp_spread(vis), grp_spread(obs)
# blends: CrowdPhot drops ~14 % of forced sources per exposure; a neighbour's flux then goes to the star
from scipy.spatial import cKDTree
tr = cKDTree(np.c_[m['x_nat'], m['y_nat']])
trade = np.zeros(len(m))
miss = ~np.isfinite(F)
for i in np.flatnonzero(var0):
    for j in tr.query_ball_point((m['x_nat'][i], m['y_nat'][i]), 3.0):
        if j == i or not (0.03 < miss[j].mean() < 0.97):
            continue
        trade[i] = max(trade[i], abs(np.nanmedian(Rn[i, miss[j]]) - np.nanmedian(Rn[i, ~miss[j]])))
edge = (m['x_nat'] < 2320) | (m['x_nat'] > 2792) | (m['y_nat'] < 1820) | (m['y_nat'] > 2292)
var = var0 & (s_obs > 3 * floor / np.sqrt(72)) & (s_obs > 1.5 * s_pos) & (trade < 3 * floor) & ~edge
print(f'{(nobs > 0.8 * ne).sum()} stars in > 80 % of exposures; {var0.sum()} with chi2r > 5 and amp > 5 sigma; '
      f'{var.sum()} left after the dither-position, blend and box-edge vetoes')

out = Table({'id': m['id'] if 'id' in m.colnames else np.arange(len(m)), 'x_nat': m['x_nat'], 'y_nat': m['y_nat'],
             'flux_master': m['flux_nat'], 'saturated': m['saturated'], 'near_saturated': m['near_saturated'],
             'n_obs': nobs, 'flux_median': med, 'mag_inst': mag, 'rms_robust': rob, 'rms_std': std,
             'rms_expected': floor, 'chi2r': chi2, 'amp_5_95': amp, 'spread_obs': s_obs, 'spread_dither': s_pos,
             'blend_trade': trade, 'box_edge': edge, 'chi2_candidate': var0, 'variable': var})
out.write(W / 'star_stats.csv', overwrite=True)
Table({'exposure': exps, 'mjd': t, 'zp': zp, 'scatter_bright': scat_zp,
       'shift_x': [astro[e]['shift_x'] for e in exps], 'shift_y': [astro[e]['shift_y'] for e in exps],
       'astro_rms': [astro[e]['rms_after'] for e in exps]}).write(W / 'exposure_zp.csv', overwrite=True)
np.savez_compressed(W / 'lightcurves.npz', F=Fz, E=Ez, mjd=t, zp=zp, exps=np.array(exps))

# %% plots
fig, ax = plt.subplots(2, 1, figsize=(9, 6), sharex=True)
th = (t - t[0]) * 24
ax[0].plot(th, zp, '.', ms=3); ax[0].set_ylabel('zeropoint (flux ratio)')
ax[1].plot(th, scat_zp, '.', ms=3); ax[1].set(ylabel='bright-star scatter', xlabel='hours since first exposure')
fig.tight_layout(); fig.savefig(W / 'zeropoints.png', dpi=90)

fig, ax = plt.subplots(figsize=(8, 5))
g = nobs > 0.8 * ne
ax.semilogy(mag[cl & g], rob[cl & g], '.', ms=1.5, alpha=.4, label='clean: robust rms')
ax.semilogy(mag[~cl & g], rob[~cl & g], '.', ms=1.5, c='gray', alpha=.3, label='near saturated')
ax.semilogy(mag[cl & g], np.nanmedian(Ez, 1)[cl & g] / med[cl & g], '.', ms=1, c='r', alpha=.2, label='CrowdPhot flux_err')
ax.semilogy(mag[var], rob[var], 'o', mfc='none', c='k', ms=5, label='variable candidates')
ax.set(xlabel='-2.5 log10(native flux DN/s)', ylabel='fractional rms', ylim=(5e-4, 3),
       title=f'M13 SCA02 F146, {ne} exposures'); ax.legend(fontsize=8)
fig.savefig(W / 'rms_vs_mag.png', dpi=90)

sel = var0 & (s_obs > 3 * floor / np.sqrt(72)) & ~edge         # vetoes off: look at the strongest between-observation changes
top = np.flatnonzero(sel)[np.argsort(-(s_obs / floor)[sel])][:12]
if len(top):
    fig, axs = plt.subplots(len(top), 1, figsize=(10, 1.6 * len(top)), sharex=True)
    for a, i in zip(np.atleast_1d(axs), top):
        a.errorbar(th, Fz[i] / med[i], yerr=floor[i], fmt='.', ms=2, elinewidth=.3)
        vk = np.array([e[13:19] for e in exps])
        for k in np.unique(vk):
            a.plot(np.mean(th[vk == k]), np.nanmedian(Fz[i, vk == k]) / med[i], 'o', c='C3', ms=3)
        a.set_ylabel(f'#{i}', fontsize=8)
        a.text(.01, .8, f'x {m["x_nat"][i]:.0f} y {m["y_nat"][i]:.0f}  F {med[i]:.0f}  amp {amp[i]:.2f}  χ²r {chi2[i]:.0f}',
               transform=a.transAxes, fontsize=7)
    np.atleast_1d(axs)[-1].set_xlabel('hours since first exposure')
    fig.tight_layout(); fig.savefig(W / 'lc_examples.png', dpi=90)
