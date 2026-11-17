# Observed F146-F213 vs F146 on the v2 4-band catalog (record-selected sources), with and without the WFI zp
# correction, against blackbody expectation (5200-6600 K) from roman_ice.band_weights.
#   python colour_check.py <out_full4> <outdir>
import sys; sys.path.insert(0, '/home/mrizzo/roman-mast-tools')
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import roman_zp_correct as zc, roman_ice
src, out = Path(sys.argv[1]), Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
m = pd.read_csv(src / 'catalog_mag.csv', usecols=['mag_F146', 'mag_F213', 'magerr_F146', 'magerr_F213'])
s = pd.read_csv(src / 'catalog_select.csv', usecols=['pass_F146', 'pass_F213'])
t = zc.load(); d146, d213 = t.get('F146', 2), t.get('F213', 2)
ok = s.pass_F146.astype(bool).values & s.pass_F213.astype(bool).values & np.isfinite(m.mag_F146) & np.isfinite(m.mag_F213)
f, c = m.mag_F146.values[ok], (m.mag_F146 - m.mag_F213).values[ok]
print(f'{ok.sum()} sources pass both F146 and F213 selection; zp shift to F146-F213 = {d146 - d213:+.4f}')
h, k, cc = 6.626e-34, 1.381e-23, 2.998e8
def bbcol(T):
    def mag(b):
        g, w = roman_ice.band_weights(b); nu = cc / (g * 1e-6)
        return -2.5 * np.log10((nu**3 / np.expm1(h * nu / (k * T))) @ w)
    return mag('F146') - mag('F213')
edges = np.arange(15, 22.01, 0.5); rows = []
for lo, hi in zip(edges[:-1], edges[1:]):
    q = (f >= lo) & (f < hi)
    if q.sum() > 50: rows.append((0.5 * (lo + hi), q.sum(), np.median(c[q]), 1.4826 * np.median(abs(c[q] - np.median(c[q])))))
R = pd.DataFrame(rows, columns=['F146', 'n', 'median_col', 'mad_col']); R['median_col_zp'] = R.median_col + d146 - d213
print(R.to_string(index=False, float_format='%.3f')); R.to_csv(out / 'colour_check.csv', index=False)
print('blackbody F146-F213:', {T: round(bbcol(T), 3) for T in (4500, 5200, 5800, 6600)})
fig, a = plt.subplots(1, 2, figsize=(11, 4.5))
a[0].hist2d(f, c, bins=[np.arange(15, 22.1, .05), np.arange(-1.2, .6, .01)], cmap='magma', norm=matplotlib.colors.LogNorm())
a[0].errorbar(R.F146, R.median_col_zp, R.mad_col, color='cyan', fmt='o-', ms=3, label='median (zp corrected) ± MAD')
for T, ls in ((5200, ':'), (5800, '--'), (6600, '-.')): a[0].axhline(bbcol(T) , color='w', ls=ls, lw=.8, label=f'blackbody {T} K')
a[0].set_xlabel('F146 (AB)'); a[0].set_ylabel('F146 - F213 (AB)'); a[0].legend(fontsize=7); a[0].set_title('M13 SCA02, record-selected')
a[1].plot(R.F146, R.median_col, 'o-', label='no zp correction'); a[1].plot(R.F146, R.median_col_zp, 's-', label='zp corrected')
a[1].axhspan(bbcol(5200), bbcol(6600), color='gray', alpha=.3, label='blackbody 5200-6600 K')
a[1].set_xlabel('F146 (AB)'); a[1].set_ylabel('median F146 - F213'); a[1].legend(); a[1].grid(alpha=.3)
fig.tight_layout(); fig.savefig(out / 'colour_check.png', dpi=130)
