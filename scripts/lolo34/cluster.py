"""Abell cluster on SCA 2, pointing 1: lamp-on − lamp-off − k P around the cluster.
usage: python scripts/lolo34/cluster.py RUN_DIR FIG_DIR"""
import os, sys
import numpy as np
from astropy.io import fits
from scipy import ndimage
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.getcwd())
import roman_lolo_fit as L

run, fd = sys.argv[1], sys.argv[2]; os.makedirs(fd, exist_ok=True)
ud = f'{run}/0102406034001002001_f106_p1/sca_02'
infos = L.read_inventory(f'{run}/lolo_files.csv')
ls = {s.label: s for s in L.find_sets(infos)}['0102406034001002001_f106_p1']
O = [L.read_arrays(f, None, 'data') for f in ls.exposures(ls.off_visit, 2)]
bad = L.bad_mask(O[0][2], O[1][2])
Om = (O[0][0] + O[1][0]) / 2; sky = float(np.nanmedian(Om[~bad]))
Oerr = np.hypot(O[0][1], O[1][1]) / 2
# locate the cluster: peak of the heavily smoothed extended light
sm = ndimage.gaussian_filter(np.where(bad, sky, np.clip(Om - sky, -1, 50)), 60)
cy, cx = np.unravel_index(np.argmax(sm[300:-300, 300:-300]), sm.shape[0:1] * 0 + (3488, 3488)); cy += 300; cx += 300
H = 400; ys, xs = np.s_[cy - H:cy + H], np.s_[cx - H:cx + H]
print('cluster centre', cx, cy)
lev = [60, 300, 600, 1200, 3000]
D, hdr = {}, {}
for c in lev:
    h = fits.open(f'{ud}/delta_minus_pedestal_counts{c}.fits'); D[c] = h[0].data.astype(float); hdr[c] = h[0].header
S = Om - sky
src, _ = L.source_mask(Om, Oerr, bad, nsig=3, grow=0)
# galaxy vs star pixels in the cutout: segments with concentration
from photutils.segmentation import detect_sources, SourceCatalog
cut = np.where(bad, 0, S)[ys, xs]
seg = detect_sources(ndimage.gaussian_filter(cut, 1), 3 * 0.02, npixels=15)
cat = SourceCatalog(cut, seg)
tab = cat.to_table(['label', 'xcentroid', 'ycentroid', 'area', 'max_value', 'segment_flux'])
conc = np.asarray(tab['max_value']) / np.asarray(tab['segment_flux'])
star_lab = np.asarray(tab['label'])[(conc > 0.12)]
starm = np.isin(seg.data, star_lab)
starm = ndimage.binary_dilation(starm, iterations=3)
galm = (seg.data > 0) & ~starm & ~bad[ys, xs]

fig, ax = plt.subplots(2, 3, figsize=(16, 10.5))
a = ax[0, 0]
a.imshow(np.arcsinh(cut / 0.05), origin='lower', cmap='gray', vmin=0, vmax=np.arcsinh(5 / .05))
a.contour(starm, [0.5], colors='C1', linewidths=.5)
a.set_title(f'lamp-off mean (asinh), SCA 2 p1, x0={cx - H}, y0={cy - H}\norange: masked stars')
for a, c in zip(ax.ravel()[1:], lev):
    d = ndimage.gaussian_filter(np.where(bad, 0, D[c])[ys, xs], 1.5)
    v = 0.15 if c < 1200 else 0.4
    a.imshow(d, origin='lower', cmap='RdBu_r', vmin=-v, vmax=v)
    a.contour(ndimage.gaussian_filter(cut, 8), [0.3, 3], colors='k', linewidths=.6)
    a.set_title(f'LED {c} (pedestal {hdr[c]["PHI_MED"]:.0f} DN/s): on − off − kP\n'
                f'smoothed σ=1.5 px, ±{v} DN/s; contours: lamp-off 0.3, 3 DN/s')
for a in ax.ravel(): a.set_xticks([]); a.set_yticks([])
fig.tight_layout(); fig.savefig(f'{fd}/cluster_maps.png', dpi=100); plt.close(fig)

# residual fraction vs lamp-off rate, galaxy pixels vs star pixels, against the CRNL model
edges = np.geomspace(0.05, 200, 18)
fig, ax = plt.subplots(1, 2, figsize=(15, 5.5))
for j, c in enumerate(lev):
    d = D[c][ys, xs]; s = S[ys, xs]
    for a, m, nm in ((ax[0], galm, 'galaxy pixels'),):
        xm, ym, em = [], [], []
        for lo, hi in zip(edges[:-1], edges[1:]):
            q = m & (s >= lo) & (s < hi) & np.isfinite(d)
            if q.sum() < 30: continue
            v = d[q]; med = np.median(v)
            xm.append(np.median(s[q])); ym.append(med); em.append(1.2533 * 1.4826 * np.median(np.abs(v - med)) / np.sqrt(q.sum()))
        xm, ym, em = map(np.array, (xm, ym, em))
        a.errorbar(xm, 100 * ym / xm, 100 * em / xm, fmt='o-', ms=4, color=f'C{j}', label=f'LED {c}')
        # model: what α = 0.998 / 1.002 would give at this pedestal (thin lines)
        P = hdr[c]['PHI_MED']; ss = np.geomspace(0.05, 200, 50) + sky
        for al, lsy in ((0.998, ':'), (1.002, '--')):
            Pt = L.true_pedestal(np.full_like(ss, P), sky, al, 1.0)
            mdl = L.delta_model(ss, Pt, al) - P
            a.plot(ss - sky, 100 * mdl / (ss - sky), lsy, color=f'C{j}', lw=.8)
        a.set_title(f'{nm} in the cluster cutout')
    # absolute residual: offset c (DN/s) + fractional slope m
    q = galm & np.isfinite(d) & (s > 0.3) & (s < 100)
    xm, ym = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        qq = q & (s >= lo) & (s < hi)
        if qq.sum() > 30: xm.append(np.median(s[qq])); ym.append(np.median(d[qq]))
    xm, ym = np.array(xm), np.array(ym)
    m_, c_ = np.polyfit(xm, ym, 1)
    ax[1].plot(xm, ym, 'o', color=f'C{j}', ms=5, label=f'LED {c}: offset {c_:+.3f} DN/s, slope {100 * m_:+.2f} %')
    ax[1].plot(xm, c_ + m_ * xm, '-', color=f'C{j}', lw=.8)
    print(f'LED {c}: galaxy pixels 0.3-100 DN/s: offset {c_:+.4f} DN/s, slope {100 * m_:+.3f} %')
ax[1].set(xscale='log', xlabel='lamp-off rate above sky (DN/s/px)', ylabel='median on − off − kP (DN/s)',
          title='galaxy pixels: residual in DN/s, fit offset + slope × rate'); ax[1].axhline(0, color='k', lw=.8)
ax[1].grid(alpha=.3); ax[1].legend(fontsize=8)
for a in ax[:1]:
    a.axhline(0, color='k', lw=.8); a.set(xscale='log', ylim=(-4, 4), xlabel='lamp-off rate above sky (DN/s/px)',
                                         ylabel='(on − off − kP) / lamp-off rate (%)'); a.grid(alpha=.3)
ax[0].plot([], [], 'k:', label='model α = 0.998'); ax[0].plot([], [], 'k--', label='model α = 1.002')
ax[0].legend(fontsize=8)
fig.suptitle('Abell cluster, SCA 2 p1: fractional residual of extended vs stellar pixels per lamp level')
fig.tight_layout(); fig.savefig(f'{fd}/cluster_resid_vs_rate.png', dpi=110); plt.close(fig)
print('galaxy px', galm.sum(), 'star px', starm.sum())
