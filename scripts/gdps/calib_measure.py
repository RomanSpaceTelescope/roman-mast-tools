#!/usr/bin/env python
"""How good is the GDPS optical model on one grism L2? Per Gaia star, no shift applied (raw model vs data):

 order 0: centroid of the order-0 blob near the model's order-0 position -> dx0, dy0 [px]
 order 1: cross-dispersion (x) centroid of the trace in 50-row bins, 1.05-1.85 um -> dx1 (median), dx1 slope [px/um]
 band edges: boxcar spectrum (±6 px), rows where it crosses half the interior level at the blue and red ends,
             and the model wavelength there -> lam_blue, lam_red [um], plus dlam/drow there (to undo a y shift later)
Also writes the star's field-frame position (fx, fy, deg) for focal-plane fits.
Usage: calib_measure.py L2 GAIA.ecsv OUT.csv [gmax=17.5]
"""
import sys, warnings, numpy as np, asdf, pandas as pd; warnings.filterwarnings('ignore')
from astropy.table import Table
import roman_gdps as g
l2, cat, out = sys.argv[1:4]; gmax = float(sys.argv[4]) if len(sys.argv) > 4 else 17.5
with asdf.open(l2) as f:
    img = np.array(f['roman']['data'], float); dq = np.array(f['roman']['dq'])
    t_obs = f['roman']['meta']['exposure']['start_time']; yr = t_obs.jyear if hasattr(t_obs, 'jyear') else float(t_obs)
img[(dq & 1) > 0] = np.nan; N = img.shape[0]
ptg = g.pointing_from_l2(l2); sca = ptg['sca']
c = Table.read(cat); c = c[c['phot_g_mean_mag'] < gmax]
# Gaia DR3 (epoch 2016.0) -> exposure epoch with proper motions (~10 yr x ~10 mas/yr ~ 1 px)
dt = yr - np.array(c['ref_epoch'], float); pmra = np.nan_to_num(np.array(c['pmra'], float)); pmde = np.nan_to_num(np.array(c['pmdec'], float))
c['dec'] = np.array(c['dec'], float) + pmde * dt / 3.6e6; c['ra'] = np.array(c['ra'], float) + pmra * dt / 3.6e6 / np.cos(np.radians(c['dec']))
model = g.load_model(n_wl=400)
fx, fy = model.coords.calculate_fpa_pos(ra=np.array(c['ra'], float), dec=np.array(c['dec'], float), pointing_ra=ptg['ptg_ra'],
                                        pointing_dec=ptg['ptg_dec'], pointing_pa=ptg['ptg_pa'], va_scale_factor=ptg['va_scale'])
fx, fy = np.atleast_1d(fx), np.atleast_1d(fy)

def tr(order):
    return model.get_beam_trace(xref_fpa=fx, yref_fpa=fy, order=order)

t0, t1 = tr('0'), tr('1'); wl = np.asarray(model.wl_grid)
rows = []
for i in range(len(c)):
    r = dict(source_id=int(c['source_id'][i]), G=float(c['phot_g_mean_mag'][i]), fx=fx[i], fy=fy[i], sca=sca)
    if int(t1[i]['sca']) != sca and int(t0[i]['sca']) != sca: continue
    # ---- order 0
    x0, y0 = (float(v) for v in np.ravel(t0[i]['ref_trace_sca'])[:2]); r.update(x0_model=x0, y0_model=y0)
    H = 25; fin = np.isfinite(x0) and np.isfinite(y0); xi, yi = (int(round(x0)), int(round(y0))) if fin else (-999, -999)
    if fin and int(t0[i]['sca']) == sca and H <= xi < N - H and H <= yi < N - H:
        s = img[yi - H:yi + H + 1, xi - H:xi + H + 1]; s = s - np.nanmedian(s)
        sig = 1.4826 * np.nanmedian(np.abs(s - np.nanmedian(s)))
        if np.isfinite(s).sum() > 0.9 * s.size:
            k = np.nanargmax(np.where(np.isfinite(s), s, -np.inf)); py, px = divmod(k, s.shape[1])
            if 2 <= px < 2 * H - 1 and 2 <= py < 2 * H - 1 and s[py, px] > 15 * sig:
                b = np.clip(np.nan_to_num(s[py - 2:py + 3, px - 2:px + 3]), 0, None); yy, xx = np.mgrid[-2:3, -2:3]
                r.update(dx0=px + (b * xx).sum() / b.sum() - H + xi - x0, dy0=py + (b * yy).sum() / b.sum() - H + yi - y0,
                         snr0=s[py, px] / sig)
    # ---- order 1
    if int(t1[i]['sca']) != sca: rows.append(r); continue
    ty, tx = np.ravel(t1[i]['trace_sca_y']), np.ravel(t1[i]['trace_sca_x']); o = np.argsort(ty); ty, tx, tw = ty[o], tx[o], wl[o]
    ok = np.isfinite(ty) & np.isfinite(tx); ty, tx, tw = ty[ok], tx[ok], tw[ok]
    if len(ty) < 20: rows.append(r); continue
    W = 15; cen = []
    for lo in np.arange(np.interp(1.05, tw, ty) if tw[0] < tw[-1] else 0, np.interp(1.85, tw, ty), 50):
        lo = int(lo); hi = lo + 50
        if lo < 0 or hi > N: continue
        xm = int(round(np.interp(lo + 25, ty, tx)))
        if xm - W - 8 < 0 or xm + W + 8 >= N: continue
        p = np.nanmedian(img[lo:hi, xm - W:xm + W + 1], 0) - np.nanmedian(np.r_[img[lo:hi, xm - W - 8:xm - W].ravel(), img[lo:hi, xm + W + 1:xm + W + 9].ravel()])
        k = int(np.nanargmax(p)); 
        if not (2 <= k <= 2 * W - 2) or not np.isfinite(p[k - 2:k + 3]).all(): continue
        q = np.clip(p[k - 2:k + 3], 0, None)
        if q.sum() <= 0: continue
        cen.append((np.interp(lo + 25, ty, tw), xm - W + k + (q * np.arange(-2, 3)).sum() / q.sum() - np.interp(lo + 25, ty, tx)))
    if len(cen) >= 4:
        cen = np.array(cen); a = np.polyfit(cen[:, 0], cen[:, 1], 1)
        r.update(dx1=np.median(cen[:, 1]), dx1_slope=a[0], dx1_rms=np.std(cen[:, 1] - np.polyval(a, cen[:, 0])), n1=len(cen))
    # ---- band edges (boxcar ±6 px around model x + dx1)
    sh = r.get('dx1', 0.0); rr = np.arange(max(int(ty[0]), 0), min(int(ty[-1]), N - 1)); 
    if len(rr) < 100: rows.append(r); continue
    xc = np.interp(rr, ty, tx) + sh; F = np.full(len(rr), np.nan)
    for j, (row, x) in enumerate(zip(rr, xc)):
        x = int(round(x))
        if x - 18 < 0 or x + 19 > N: continue
        F[j] = np.nansum(img[row, x - 6:x + 7]) - 13 * np.nanmedian(np.r_[img[row, x - 18:x - 9], img[row, x + 10:x + 19]])
    lam = np.interp(rr, ty, tw); inner = (lam > 1.1) & (lam < 1.8)
    if np.isfinite(F[inner]).sum() < 50: rows.append(r); continue
    Fs = pd.Series(F).rolling(9, center=True, min_periods=5).median().values
    for name, band, ref in (('blue', (lam > 0.9) & (lam < 1.15), np.nanmedian(Fs[(lam > 1.05) & (lam < 1.15)])),
                            ('red', (lam > 1.75) & (lam < 2.0), np.nanmedian(Fs[(lam > 1.78) & (lam < 1.86)]))):
        idx = np.where(band & np.isfinite(Fs))[0]
        if len(idx) < 20 or not ref > 0: continue
        f = Fs[idx] / ref; up = f > 0.5
        # the edge: last crossing below->above (blue) or above->below (red), going along wavelength
        lw = lam[idx]; o = np.argsort(lw); lw, f = lw[o], f[o]
        cr = np.where((f[:-1] - 0.5) * (f[1:] - 0.5) < 0)[0]
        if len(cr) == 0: continue
        j = cr[0] if name == 'blue' else cr[-1]
        if f[0 if name == 'blue' else -1] > 0.3: continue     # band end not reached on chip
        le = lw[j] + (0.5 - f[j]) * (lw[j + 1] - lw[j]) / (f[j + 1] - f[j])
        r[f'lam_{name}'] = le; r[f'dlam_drow_{name}'] = np.gradient(lam, rr)[np.argmin(abs(lam - le))]  # signed: um per +1 row
    rows.append(r)
df = pd.DataFrame(rows); df['file'] = l2.split('/')[-1]; df.to_csv(out, index=False)
print(f'{l2.split("/")[-1]}: {len(df)} stars, order0 {df.get("dx0", pd.Series()).notna().sum()}, '
      f'order1 {df.get("dx1", pd.Series()).notna().sum()}, edges {df.get("lam_red", pd.Series()).notna().sum()}')
