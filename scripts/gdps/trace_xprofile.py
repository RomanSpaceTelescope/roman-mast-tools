#!/usr/bin/env python
"""Does the GDPS trace land on the data? Stack the L2 across the order-1 traces of bright Gaia stars.

For every source: sample the image at (x_trace(y)+dx, y) over the trace's in-chip y range, dx in
[-DX, DX]; subtract the per-star median over dx; average over stars. A peak at dx = 0 means the
pointing + optical model put the trace on the spectra. Run for two pointings:
  v1   : wfi_cen_pointing from the V1 keywords (what roman-gdps --l2 uses)
  file : the file's own target_ra/target_dec/pa_aperture
Usage: trace_xprofile.py L2.asdf catalog.ecsv out.png [max_mag] [order]
"""
import sys
import numpy as np
import asdf
from astropy.table import Table
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.ndimage import map_coordinates
import roman_gdps as g

l2, cat, out = sys.argv[1:4]
maxmag = float(sys.argv[4]) if len(sys.argv) > 4 else 17.5
order = sys.argv[5] if len(sys.argv) > 5 else '1'
f = asdf.open(l2); img = np.array(f['roman']['data'], float); p = f['roman']['meta']['pointing']
sca = g.pointing_from_l2(l2)['sca']
c = Table.read(cat); c = c[c['phot_g_mean_mag'] < maxmag]; c.sort('phot_g_mean_mag')
model = g.load_model(n_wl=200)
ptgs = {'v1': g.pointing_from_l2(l2),
        'file target': dict(ptg_ra=p['target_ra'], ptg_dec=p['target_dec'], ptg_pa=p['pa_aperture'],
                            va_scale=f['roman']['meta']['velocity_aberration']['scale_factor'])}
DX = 60; dxs = np.arange(-DX, DX + 1)
fig, ax = plt.subplots(figsize=(7, 4.2))
for name, ptg in ptgs.items():
    t = g.trace_sources(model, c['ra'], c['dec'], ptg, orders=[order], ids=c['source_id'], sca=sca)
    prof = []
    for sid in np.unique(t['id']):
        s = t[t['id'] == sid]; x, y = np.array(s['x_sca']), np.array(s['y_sca']); ok = np.isfinite(x) & np.isfinite(y); x, y = x[ok], y[ok]
        if len(y) < 5: continue
        if y.max() - y.min() < 200: continue
        yy = np.arange(max(0, int(np.ceil(y.min()))), min(4087, int(np.floor(y.max()))) + 1)
        if len(yy) < 200: continue
        xx = np.interp(yy, y[np.argsort(y)], x[np.argsort(y)])
        if xx.min() < DX or xx.max() > 4087 - DX: continue
        row = np.array([np.nanmean(map_coordinates(img, [yy, xx + d], order=1)) for d in dxs])
        prof.append(row - np.median(row))
    prof = np.array(prof)
    m = np.nanmean(prof, axis=0)
    pk = dxs[np.argmax(m)]
    print(f'{name}: {len(prof)} traces, peak at dx={pk:+d} px, peak/rms-of-wings={m.max()/np.std(m[np.abs(dxs)>30]):.1f}')
    ax.plot(dxs, m, label=f'{name} ({len(prof)} traces, peak dx={pk:+d})')
ax.axvline(0, color='k', lw=0.5, ls=':'); ax.set_xlabel('x offset from predicted order-%s trace [px]' % order)
ax.set_ylabel('mean L2 rate (median-subtracted)'); ax.set_title(f'GDPS trace vs data, SCA {sca}, G<{maxmag}')
ax.legend(); fig.tight_layout(); fig.savefig(out, dpi=130)
