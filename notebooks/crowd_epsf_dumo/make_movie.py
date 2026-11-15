"""Movie of the CrowdPhot ePSF through one visit: ePSF (log), ePSF minus visit median, and EE50/EE80 + dither track.
Usage: python -I make_movie.py EXPOSURES_DIR OUT.gif [--sca 01]   (EXPOSURES_DIR = .../01006/exposures)"""
import argparse, glob, os, csv
import numpy as np
from astropy.io import fits
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import PillowWriter
ap = argparse.ArgumentParser(); ap.add_argument('exp_dir'); ap.add_argument('out')
ap.add_argument('--sca', default='01'); ap.add_argument('--fps', type=float, default=2)
a = ap.parse_args()
fs = sorted(glob.glob(f'{a.exp_dir}/*_f106/*_f106_sca{a.sca}_epsf.fits'))
S, M, P = [], [], []
for f in fs:
    with fits.open(f) as h:
        d = h[0].data.astype(float); hd = h[0].header
    S.append(d / d.sum()); M.append((hd.get('EE50', np.nan), hd.get('EE80', np.nan), hd.get('NSTARS', -1)))
    md = glob.glob(os.path.dirname(f) + '/*_metadata.csv')
    r = next(csv.DictReader(open(md[0]))) if md else {}
    P.append((float(r.get('ra_deg', 'nan')), float(r.get('dec_deg', 'nan'))))
S = np.array(S); med = np.median(S, 0); M = np.array(M); P = np.array(P)
off = np.c_[(P[:, 0] - P[0, 0]) * np.cos(np.radians(P[0, 1])), P[:, 1] - P[0, 1]] * 3600
pk = S.max(); lo = np.log10(pk) - 4.5; dv = np.nanpercentile(np.abs(S - med), 99.5)
fig, ax = plt.subplots(1, 3, figsize=(15, 5), dpi=100)
im0 = ax[0].imshow(np.log10(np.clip(S[0], 10**lo, None)), origin='lower', cmap='magma', vmin=lo, vmax=np.log10(pk))
im1 = ax[1].imshow(S[0] - med, origin='lower', cmap='RdBu', vmin=-dv, vmax=dv); plt.colorbar(im1, ax=ax[1], fraction=.046)
ax[0].set_title('ePSF (log10, unit sum)'); ax[1].set_title('ePSF - visit median')
n = np.arange(len(S)); ax[2].plot(n, M[:, 0], 'o-', label='EE50 (px)'); ax[2].plot(n, M[:, 1] / 2, 's-', label='EE80 / 2 (px)')
ax[2].set_xlabel('exposure in visit'); ax[2].legend(loc='upper left'); ax[2].grid(alpha=.3)
ax2 = ax[2].twinx(); ax2.plot(n, np.hypot(*off.T), color='gray', alpha=.5); ax2.set_ylabel('boresight offset from exp 1 (arcsec)')
cur = ax[2].axvline(0, color='k'); tt = fig.suptitle('')
fig.tight_layout()
w = PillowWriter(fps=a.fps)
with w.saving(fig, a.out, dpi=100):
    for i in range(len(S)):
        im0.set_data(np.log10(np.clip(S[i], 10**lo, None))); im1.set_data(S[i] - med); cur.set_xdata([i, i])
        tt.set_text(f'SCA{a.sca} F106  {os.path.basename(fs[i]).split("_")[0]}   exp {i+1}/{len(S)}   N*={M[i,2]}   offset {np.hypot(*off[i]):.0f}"')
        w.grab_frame()
print('wrote', a.out, len(S), 'frames')
