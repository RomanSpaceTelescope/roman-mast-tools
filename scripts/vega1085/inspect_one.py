"""Look at Vega on one cached SCA: log image, image minus the ring median
(halo removed) with the grating arms marked, and the radial halo profile.
Usage: python inspect_one.py CACHE_DIR VISIT_FILT OUT.png"""
import os, sys, json, glob, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_psf_grating as g
plt.rcParams['font.family'] = 'serif'
cache, key, out = sys.argv[1:4]
meta = json.load(open(os.path.join(cache, key + '.json')))
base = os.path.join(cache, f"{key}_wfi{meta['sca']:02d}")
data, dq = np.load(base + '_data.npy'), np.load(base + '_dq.npy')
good = (np.isfinite(data) & ((dq & g._bad_bits()) == 0)).astype(np.float32)
img = np.where(good > 0, data, 0).astype(np.float32)
y, x = meta['y'], meta['x']
rs = np.sqrt(meta['n_sat'] / np.pi)
c = g.spike_center(img, good, y, x, rs)
if c: y, x = c[0], c[1]
print('centre', x, y, 'r_sat', rs, c)
H = 1100
yy, xx = np.mgrid[-H:H + 1, -H:H + 1]
Y, X = yy + int(round(y)), xx + int(round(x))
ok = (Y >= 0) & (Y < 4088) & (X >= 0) & (X < 4088)
st = np.full(yy.shape, np.nan); gd = np.zeros(yy.shape)
st[ok] = img[Y[ok], X[ok]]; gd[ok] = good[Y[ok], X[ok]]
st[gd < 1] = np.nan
R = np.hypot(Y - y, X - x).astype(int)
sky = np.nanmedian(img[good > 0])
prof = np.array([np.nanmedian(st[R == i]) if np.any(np.isfinite(st[R == i])) else np.nan for i in range(R.max() + 1)])
res = st - prof[R]
fig, ax = plt.subplots(1, 3, figsize=(20, 6.5))
ax[0].imshow(np.log10(np.clip(st - sky, 1e-2, None)), origin='lower', cmap='magma', vmin=-1.5, vmax=2.5,
             extent=[-H, H, -H, H]); ax[0].set_title(f"{meta['file']}\nlog10(image − sky)")
s = np.nanpercentile(np.abs(res[np.hypot(yy, xx) > 150]), 90)
ax[1].imshow(res, origin='lower', cmap='RdBu_r', vmin=-s, vmax=s, extent=[-H, H, -H, H])
ax[1].set_title('image − ring median (halo removed)')
lo, hi, _ = g.band(meta['filter'])
for a, k, col in ((60, 375, 'C1'), (0, 592, 'C0')):
    for aa in (a, a + 180):
        for rr in (k * lo, k * hi):
            ph = np.radians(aa); ax[1].plot(rr * np.cos(ph), rr * np.sin(ph), 'o', mfc='none', mec=col, ms=10)
r = np.arange(prof.size)
ax[2].loglog(r, prof - sky, 'k'); ax[2].axvline(rs, ls=':', c='gray')
for k, col, n in ((375, 'C1', 'A'), (592, 'C0', 'B')):
    ax[2].axvspan(k * lo, k * hi, color=col, alpha=0.2, label=f'{n} band (nominal k)')
ax[2].set_xlabel('r (px)'); ax[2].set_ylabel('ring median − sky (DN/s)'); ax[2].legend()
ax[2].set_title('halo profile'); ax[2].set_xlim(20, 1500)
plt.tight_layout(); plt.savefig(out, dpi=90)
np.save(out.replace('.png', '_prof.npy'), prof - sky)
