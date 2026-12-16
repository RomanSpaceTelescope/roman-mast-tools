#!/usr/bin/env python
"""Rectify one grism L2 along the GDPS order-1 trace of one target (rows = detector rows, columns = x - x_trace).
Usage: smp20_rect.py L2 RA DEC OUT.npz [halfwidth=30]
Saves rect (nrow x 2hw+1), rows, wl (um), xtr (model trace x), and sky-subtracted copy. Raw model, no shift."""
import sys, warnings, numpy as np, asdf; warnings.filterwarnings('ignore')
import roman_gdps as g
l2, ra, dec, out = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]; HW = int(sys.argv[5]) if len(sys.argv) > 5 else 30
with asdf.open(l2) as f:
    img = np.array(f['roman']['data'], float); dq = np.array(f['roman']['dq']); meta = f['roman']['meta']
    gmode = str(meta.get('guide_star', {}).get('guide_mode', '')); tw = str(meta['cal_step'].get('tweakreg', ''))
bad = (dq & 1) > 0
ptg = g.pointing_from_l2(l2); sca = ptg['sca']
m = g.load_model(n_wl=300)
t = g.trace_sources(m, [ra], [dec], ptg, orders=['1'], ids=[0])
t = t[t['sca'] == sca] if (t['sca'] == sca).any() else t
o = np.argsort(t['y_sca']); ty, tx, tl = (np.array(t[k])[o] for k in ('y_sca', 'x_sca', 'wavelength'))
rows = np.arange(max(int(np.ceil(ty.min())), 0), min(int(ty.max()), 4087) + 1)
xc = np.interp(rows, ty, tx); wl = np.interp(rows, ty, tl)
R = np.full((len(rows), 2 * HW + 1), np.nan)
for i, (r, x) in enumerate(zip(rows, xc)):
    xi = int(round(x)); a, b = xi - HW, xi + HW + 1
    if a < 0 or b > 4088: continue
    v = img[r, a:b].copy(); v[bad[r, a:b]] = np.nan; R[i] = v
np.savez(out, rect=R, rows=rows, wl=wl, xtr=xc, sca=sca, ref=np.array([t['ref_x'][0], t['ref_y'][0]]), gmode=gmode, tweakreg=tw, l2=l2)
print(sca, gmode, tw, 'rows', rows[0], rows[-1], 'wl', wl.min(), wl.max(), 'ref', t['ref_x'][0], t['ref_y'][0])
