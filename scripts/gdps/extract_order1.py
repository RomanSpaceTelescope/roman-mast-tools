#!/usr/bin/env python
"""Order-1 boxcar extraction of point sources on one grism L2, along the GDPS-model trace (+ a measured shift).

The dispersion runs along y: for each detector row on the trace, sum x_trace +/- HW px, subtract the median of the
side bands (HW+4 .. HW+12 px each side), drop rows with DQ-flagged pixels (DO_NOT_USE). Wavelength per row from the model.
Output: ecsv (id, G, wavelength, flux [L2 units * px], err, npix_bad) + a PNG of the brightest spectra.
Usage: extract_order1.py L2 GAIA.ecsv DX,DY OUTSTEM [gmax=17] [hw=3]
"""
import sys, warnings, numpy as np, asdf; warnings.filterwarnings('ignore')
from astropy.table import Table, vstack
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
import roman_gdps as g
l2, cat, sh, stem = sys.argv[1:5]; gmax = float(sys.argv[5]) if len(sys.argv) > 5 else 17; HW = int(sys.argv[6]) if len(sys.argv) > 6 else 3
dx, dy = (float(v) for v in sh.split(','))
with asdf.open(l2) as f:
    img = np.array(f['roman']['data'], float); err = np.array(f['roman']['err'], float); dq = np.array(f['roman']['dq'])
bad = (dq & 1) > 0
ptg = g.pointing_from_l2(l2); sca = ptg['sca']
c = Table.read(cat); c = c[c['phot_g_mean_mag'] < gmax]; c.sort('phot_g_mean_mag')
model = g.load_model(n_wl=300)
tab = g.trace_sources(model, c['ra'], c['dec'], ptg, orders=['1'], ids=c['source_id'], sca=sca)
tab['x_sca'] += dx; tab['y_sca'] += dy
gm = dict(zip(c['source_id'], c['phot_g_mean_mag'])); out = []
for sid in np.unique(tab['id']):
    t = tab[tab['id'] == sid]; o = np.argsort(t['y_sca']); ty, tx, tw = (np.array(t[k])[o] for k in ('y_sca', 'x_sca', 'wavelength'))
    ok = np.isfinite(ty) & np.isfinite(tx)
    if ok.sum() < 10: continue
    ty, tx, tw = ty[ok], tx[ok], tw[ok]
    rows = np.arange(max(int(np.ceil(ty.min())), 0), min(int(ty.max()), 4087) + 1)
    if len(rows) < 20: continue
    xc = np.interp(rows, ty, tx); wl = np.interp(rows, ty, tw)
    F, E, NB = [], [], []
    for r, x in zip(rows, xc):
        xi = int(round(x))
        if xi - HW - 12 < 0 or xi + HW + 12 > 4087: F.append(np.nan); E.append(np.nan); NB.append(-1); continue
        core = slice(xi - HW, xi + HW + 1); sb = np.r_[img[r, xi - HW - 12:xi - HW - 4], img[r, xi + HW + 5:xi + HW + 13]]
        nb = int(bad[r, core].sum()); sky = np.nanmedian(sb)
        F.append(np.nansum(img[r, core] - sky) if nb == 0 else np.nan); E.append(np.sqrt(np.nansum(err[r, core] ** 2))); NB.append(nb)
    out.append(Table(dict(id=np.full(len(rows), sid), G=np.full(len(rows), gm[sid]), row=rows, x=xc, wavelength=wl,
                          flux=F, err=E, npix_bad=NB)))
res = vstack(out); res.write(stem + '.ecsv', overwrite=True)
ids = [i for i in dict.fromkeys(res['id']) if np.isfinite(res['flux'][res['id'] == i]).sum() > 100][:9]
fig, axs = plt.subplots(3, 3, figsize=(12, 9), sharex=True)
for ax, i in zip(axs.flat, ids):
    s = res[res['id'] == i]; k = np.isfinite(s['flux'])
    ax.plot(s['wavelength'][k], s['flux'][k], lw=0.7, color='k'); ax.set_title(f'Gaia {i}  G={s["G"][0]:.1f}', fontsize=9)
for ax in axs[-1]: ax.set_xlabel('wavelength [µm]')
for ax in axs[:, 0]: ax.set_ylabel('order-1 counts [DN/s per row]')
fig.suptitle(f'{l2.split("/")[-1]}: order-1 boxcar ±{HW} px, shift ({dx:+g},{dy:+g}) px'); fig.tight_layout(); fig.savefig(stem + '.png', dpi=120)
print(f'SCA {sca}: {len(np.unique(res["id"]))} spectra, {len(ids)} plotted -> {stem}.png')
