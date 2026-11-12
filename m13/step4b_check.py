import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.table import Table
T = Table.read('step4b/forced_photometry.csv')
m = Table.read('/home/mrizzo/roman-mast-tools/s3-nexus/01055/analysis/m13_timeseries_sca02/master_box_x2300-2812_y1800-2312.csv')
for c in ('saturated', 'near_saturated'): m[c] = np.array([str(v) == 'True' for v in m[c]])
exps = sorted(set(T['exposure'])); ne = len(exps)
F = np.full((len(m), ne), np.nan); E = F.copy(); D = F.copy()
for j, e in enumerate(exps):
    t = T[T['exposure'] == e]; F[t['id'], j] = t['flux']; E[t['id'], j] = t['flux_err']; D[t['id'], j] = t['match_dist']
good = D < 1e-3
print(f'matched (<1e-3 px) fraction: {good.mean():.4f}; lost per exposure ~{(~good).sum(0).mean():.0f}')
F[~good] = np.nan
cl = ~m['saturated'] & ~m['near_saturated']
# zeropoints from bright clean stars
ref = np.nanmedian(F, 1)
br = cl & (ref > 300) & (ref < 20000)
zp = np.nanmedian(F[br] / ref[br, None], 0)
print('exposure zeropoints (flux/median):', np.round(zp, 4))
Fz = F / zp
ratio_master = np.nanmedian(Fz, 1) / m['flux_nat']
print('forced native flux / master (drizzle) flux, clean, by master flux:')
for lo, hi in ((10, 30), (30, 100), (100, 300), (300, 1000), (1000, 5000), (5000, 1e6)):
    s = cl & (m['flux_nat'] >= lo) & (m['flux_nat'] < hi)
    print(f'   {lo:6.0f}-{hi:7.0f}: n {s.sum():5d}  median {np.nanmedian(ratio_master[s]):.3f}  '
          f'rms/flux over 11 exp {np.nanmedian(np.nanstd(Fz[s], 1) / np.nanmedian(Fz[s], 1)):.4f}  '
          f'expected {np.nanmedian(np.nanmedian(E[s], 1) / np.nanmedian(Fz[s], 1)):.4f}  '
          f'pair(0001-0002)/sqrt2 {np.nanmedian(np.abs(Fz[s, 0] - Fz[s, 1]) / np.nanmedian(Fz[s], 1)) * 1.4826 / np.sqrt(2):.4f}')
mag = -2.5 * np.log10(np.nanmedian(Fz, 1))
rms = np.nanstd(Fz, 1) / np.nanmedian(Fz, 1); exp_ = np.nanmedian(E, 1) / np.nanmedian(Fz, 1)
fig, ax = plt.subplots(figsize=(8, 5))
ax.semilogy(mag[cl], rms[cl], '.', ms=1.5, alpha=.5, label='clean: rms over 11 exposures')
ax.semilogy(mag[cl], exp_[cl], '.', ms=1, c='r', alpha=.3, label='CrowdPhot flux_err')
ax.semilogy(mag[~cl], rms[~cl], '.', ms=1.5, c='gray', alpha=.3, label='near saturated')
ax.set(xlabel='-2.5 log10(native flux DN/s)', ylabel='fractional rms', ylim=(1e-3, 3)); ax.legend()
fig.savefig('step4b/rms_vs_mag.png', dpi=80)
np.savez('step4b/lc.npz', F=F, E=E, zp=zp, exps=exps)
