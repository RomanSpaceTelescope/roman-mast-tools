# Aperture vs CrowdPhot: scatter per star over the exposures both have, isolated clean stars first
import sys
from pathlib import Path
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.table import Table
from scipy.spatial import cKDTree

W = Path(__file__).resolve().parent
m = Table.read(W.parent / 'm13_timeseries_sca02' / 'master_box_x2300-2812_y1800-2312.csv')
cl = np.array([str(a) != 'True' and str(b) != 'True' for a, b in zip(m['saturated'], m['near_saturated'])])
fm = np.asarray(m['flux_nat'], float)
tr = cKDTree(np.c_[m['x_nat'], m['y_nat']])
# isolated: no master neighbour brighter than 10 % of the star within 4 px
iso = np.array([all(fm[j] < 0.1 * fm[i] for j in tr.query_ball_point((m['x_nat'][i], m['y_nat'][i]), 4) if j != i)
                for i in range(len(m))])
lc = np.load(W / 'step4_all' / 'lightcurves.npz')
exps = [str(e) for e in lc['exps']]
done = sorted(p.stem for p in (W / 'aper' / 'parts').glob('*.csv'))
cols = [exps.index(e) for e in done]
ne = len(cols)
RAP = sys.argv[1] if len(sys.argv) > 1 else '1.5'
A = np.full((len(m), ne), np.nan); B = A.copy(); S = A.copy()
for k, e in enumerate(done):
    t = Table.read(W / 'aper' / 'parts' / f'{e}.csv')
    ok = np.asarray(t[f'bad{RAP}']) == 0
    A[t['id'][ok], k] = t[f'f{RAP}'][ok]; S[t['id'], k] = t['sky']
C = lc['F'][:, cols] * lc['zp'][cols]                  # raw CrowdPhot flux, then the same zeropointing for both
def zp_norm(F):
    ref = np.nanmedian(F, 1)
    br = cl & iso & (ref > 300) & (ref < 20000)
    zp = np.nanmedian(F[br] / ref[br, None], 0)
    F = F / zp
    return F / np.nanmedian(F, 1)[:, None], zp
An, zA = zp_norm(A); Cn, zC = zp_norm(C)
rob = lambda R: 1.4826 * np.nanmedian(np.abs(R - 1), 1)
rA, rC = rob(An), rob(Cn)
print(f'{ne} exposures; zeropoint rms aperture {np.std(zA):.4f}, CrowdPhot {np.std(zC):.4f}, corr {np.corrcoef(zA, zC)[0, 1]:.2f}')
print(f'aperture r={RAP} px; robust fractional rms, median per bin of master flux')
print('  flux DN/s     |  isolated clean: n  aper   crowd  |  all clean: n  aper   crowd')
for lo, hi in ((30, 100), (100, 300), (300, 1000), (1000, 3000), (3000, 20000)):
    s = (fm >= lo) & (fm < hi)
    a, b = s & cl & iso, s & cl
    print(f'  {lo:5.0f}-{hi:5.0f}   |  {a.sum():5d}  {np.nanmedian(rA[a]):.4f} {np.nanmedian(rC[a]):.4f}  |'
          f'  {b.sum():5d}  {np.nanmedian(rA[b]):.4f} {np.nanmedian(rC[b]):.4f}')
fig, ax = plt.subplots(1, 2, figsize=(12, 5))
mag = -2.5 * np.log10(fm)
for a_, s, lab in ((ax[0], cl & iso, 'isolated clean'), (ax[1], cl & ~iso, 'clean with a > 10 % neighbour < 4 px')):
    a_.semilogy(mag[s], rC[s], '.', ms=1.5, alpha=.4, label='CrowdPhot forced')
    a_.semilogy(mag[s], rA[s], '.', ms=1.5, alpha=.4, label=f'aperture r {RAP} px')
    a_.set(xlabel='-2.5 log10(master flux DN/s)', ylabel='robust fractional rms', ylim=(3e-3, 3), title=lab)
    a_.legend(fontsize=8)
fig.suptitle(f'M13 SCA02 F146, {ne} exposures'); fig.tight_layout()
fig.savefig(W / 'aper' / f'compare_r{RAP}.png', dpi=90)
np.savez_compressed(W / 'aper' / f'lightcurves_aper_r{RAP}.npz', F=An, exps=np.array(done), sky=S)
