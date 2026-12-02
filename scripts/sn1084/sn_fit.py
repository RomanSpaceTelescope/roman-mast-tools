"""Light curves, SN-template fits and host photometric redshifts for the promising candidates (note §9).
1. host: smoothed peak of the deep F158 n185 mosaic within 15 px (1.6") of the SN (r >= 2 px) minimising distance / sqrt(peak);
   aperture photometry r = 5 px (0.54") in the deep F087/F106/F129/F158/F184 mosaics (same p01084 grid),
   sky = annulus 15-25 px median; error = rms of 200 random r=5 apertures in a 200-px box (source-clipped) + 5 % floor.
2. photo-z: eazy fsps_QSF_12_v3 templates (12), non-negative sum fitted on z = 0.05-4, synthetic fluxes through the
   SCA-mean WFI effective areas (calib/wfi_effective_area_0090.npz); flat prior; p(z) = exp(-chi2/2).
3. SN fits (sncosmo, F158 only): SALT3 Ia (x1 in [-3,3], c fixed 0: one band cannot constrain colour) and Nugent
   templates (IIP, IIL, Ibc), each on a z grid weighted by the host p(z); report best chi2 and the implied
   peak absolute magnitude (Bessell B for Ia; rest-frame Bessell R for CC) so that luminosity can be compared with each class.
  python scripts/sn1084/sn_fit.py --cids 25190,3131,31660,31594"""
import argparse, glob, os, numpy as np, pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage, optimize
import sncosmo
from astropy.cosmology import Planck18 as cosmo
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
ap = argparse.ArgumentParser(); ap.add_argument('--cids', required=True)
ap.add_argument('--root', default='/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084')
ap.add_argument('--fig', default='/home/mrizzo/roman-mast-tools/notes/figures/sn1084/real'); a = ap.parse_args()
cids = [int(c) for c in a.cids.split(',')]
T = f'{a.root}/transients/events'; cd = pd.read_csv(f'{T}/candidates.csv').set_index('cid')
lc = pd.read_csv(f'{T}/lightcurves.csv')
TO_UJY = 2.8440360952309165e-07 * 1e6          # (MJy/sr * px) -> uJy  (pixarea from diff.py meta)
BANDS = {'F087': 'filter_F087_n12', 'F106': 'filter_F106_n12', 'F129': 'filter_F129_n36', 'F158': 'filter_F158_n185', 'F184': 'filter_F184_n84'}
# ---- WFI bandpasses (SCA mean), registered in sncosmo
EA = np.load('/home/mrizzo/roman-mast-tools/calib/wfi_effective_area_0090.npz'); wl = EA['wave']
wA = wl * 1e4 if wl.max() < 100 else wl                # microns -> Angstrom if needed
BP = {}
for b in BANDS:
    t = np.nanmean(EA[b], axis=0); m = t > 0.002 * t.max()
    BP[b] = sncosmo.Bandpass(wA[m], t[m], name=f'wfi_{b.lower()}'); sncosmo.register(BP[b], force=True)
# ---- 1. host photometry
def phot_band(path, ra, dec, H=110):
    with fits.open(path, memmap=True) as h:
        w = WCS(h[0].header); x, y = w.world_to_pixel_values(ra, dec); ix, iy = int(round(float(x))), int(round(float(y)))
        cut = np.array(h[0].data[iy - H:iy + H + 1, ix - H:ix + H + 1], float)
    return cut, x - ix, y - iy
yy, xx = np.mgrid[-110:111, -110:111]
def ap_flux(cut, cx, cy, r=5):
    rr = np.hypot(xx - cx, yy - cy); sky = np.nanmedian(cut[(rr >= 15) & (rr <= 25)])
    return np.nansum(cut[rr <= r] - sky), sky
hosts = {}
for cid in cids:
    c = cd.loc[cid]
    deep, fx, fy = phot_band(f'{a.root}/mosaics_selfcal/{BANDS["F158"]}/{BANDS["F158"]}_bin1.fits', c.ra, c.dec)
    sm = ndimage.gaussian_filter(np.nan_to_num(deep - np.nanmedian(deep)), 1.5)
    pk = (sm == ndimage.maximum_filter(sm, 5)); r0 = np.hypot(xx - fx, yy - fy)
    cand = np.nonzero(pk & (r0 <= 15) & (r0 >= 2))
    if len(cand[0]) == 0: cand = np.nonzero(pk & (r0 <= 15))
    k = np.argmin(r0[cand] / np.sqrt(np.clip(sm[cand], 1e-6, None)));   # nearest relative to brightness (DLR-like), not simply the brightest
    hy, hx = cand[0][k] - 110, cand[1][k] - 110
    off = np.hypot(hx - fx, hy - fy) * 0.108
    phot = {}
    for b, d in BANDS.items():
        cut, _, _ = phot_band(f'{a.root}/mosaics_selfcal/{d}/{d}_bin1.fits', c.ra, c.dec)
        f, sky = ap_flux(cut, hx, hy)
        rng = np.random.default_rng(cid); smc = ndimage.gaussian_filter(np.nan_to_num(cut - sky), 2)
        clip = smc < 3 * 1.4826 * np.nanmedian(np.abs(smc))
        fs = []
        for _ in range(400):
            px, py = rng.integers(-95, 96, 2)
            rr = np.hypot(xx - px, yy - py) <= 5
            if clip[rr].all() and np.isfinite(cut[rr]).all(): fs.append(np.nansum(cut[rr] - sky))
            if len(fs) >= 200: break
        e = 1.4826 * np.median(np.abs(np.array(fs) - np.median(fs))) if len(fs) > 20 else np.nan
        phot[b] = (f * TO_UJY, np.hypot(e * TO_UJY, 0.05 * abs(f) * TO_UJY))
    hosts[cid] = dict(hx=hx, hy=hy, fx=fx, fy=fy, off_arcsec=off, phot=phot, deep=deep)
    print(cid, f'host offset {off:.2f}"', {b: f'{v[0]:.3f}±{v[1]:.3f} uJy' for b, v in phot.items()}, flush=True)
# ---- 2. photo-z
TD = '/home/mrizzo/.conda/envs/roman-mast-tools/lib/python3.12/site-packages/eazy/data/eazy-photoz/templates/fsps_full'
tpl = [np.loadtxt(f) for f in sorted(glob.glob(f'{TD}/fsps_QSF_12_v3_0??.dat'))]
zg = np.arange(0.05, 4.0, 0.01); c_AA = 2.998e18
def synth(tw, tf, z, b):           # f_nu (arbitrary) through bandpass b of a template redshifted to z (no IGM: z < 4, lam > 0.8um)
    lo = tw * (1 + z); fnu = tf * lo ** 2 / c_AA; w, t = BP[b].wave, BP[b].trans
    return np.trapezoid(np.interp(w, lo, fnu) * t / w, w) / np.trapezoid(t / w, w)
MOD = np.array([[[synth(t[:, 0], t[:, 1], z, b) for b in BANDS] for t in tpl] for z in zg])   # (z, tpl, band)
pz = {}
for cid in cids:
    F = np.array([hosts[cid]['phot'][b][0] for b in BANDS]); E = np.array([hosts[cid]['phot'][b][1] for b in BANDS])
    ok = np.isfinite(E) & (E > 0) & np.isfinite(F)          # bands that cover the host (F106 is a small mosaic)
    hosts[cid]['ok'] = ok
    chi = np.array([optimize.nnls((MOD[i][:, ok] / E[ok]).T, F[ok] / E[ok])[1] ** 2 for i in range(len(zg))])
    p = np.exp(-(chi - chi.min()) / 2); p /= np.trapezoid(p, zg)
    cdf = np.cumsum(p) * 0.01
    pz[cid] = dict(chi=chi, p=p, zbest=zg[np.argmin(chi)], z16=np.interp(.16, cdf, zg), z50=np.interp(.5, cdf, zg), z84=np.interp(.84, cdf, zg))
    print(cid, 'photo-z best %.2f  median %.2f [%.2f, %.2f]  chi2min %.1f' % (pz[cid]['zbest'], pz[cid]['z50'], pz[cid]['z16'], pz[cid]['z84'], chi.min()), flush=True)
# ---- 3. SN template fits on a z grid
MODELS = {'Ia (SALT3)': 'salt3', 'IIP (Nugent)': 'nugent-sn2p', 'IIL (Nugent)': 'nugent-sn2l', 'Ibc (Nugent)': 'nugent-sn1bc'}
zfit = np.arange(0.1, 2.51, 0.05); fits_out = {}
for cid in cids:
    l = lc[lc.cid == cid].sort_values('mjd')
    data = sncosmo.photdata.PhotometricData if False else None
    from astropy.table import Table
    tab = Table(dict(time=l.mjd.values, band=['wfi_f158'] * len(l), flux=l.dflux.values * TO_UJY,
                     fluxerr=l.dflux_err.values * TO_UJY, zp=[23.9] * len(l), zpsys=['ab'] * len(l)))
    res = {}
    for name, src in MODELS.items():
        rows = []
        for z in zfit:
            m = sncosmo.Model(source=src); m.set(z=z)
            pars = ['t0', 'x0', 'x1'] if src.startswith('salt') else ['t0', 'amplitude']
            bounds = {'t0': (l.mjd.min() - 60, l.mjd.max() + 10)}
            if src.startswith('salt'): bounds['x1'] = (-3, 3); m.set(c=0)
            best = None
            for t0 in np.arange(l.mjd.min() - 50, l.mjd.max() + 10, 5):   # multi-start in t0 (one band, sparse)
                m.set(t0=t0)
                try:
                    r, fm = sncosmo.fit_lc(tab, m, pars, bounds=bounds, guess_amplitude=True, guess_t0=False, modelcov=False)
                except Exception:
                    continue
                if best is None or r.chisq < best[0].chisq: best = (r, fm)
            if best is None: continue
            r, fm = best
            if src.startswith('salt'): Mabs = fm.source_peakabsmag('bessellb', 'ab', cosmo=cosmo)
            else: Mabs = fm.source_peakabsmag('bessellr', 'ab', cosmo=cosmo)
            rows.append(dict(z=z, chisq=r.chisq, ndof=r.ndof, M=Mabs, t0=fm.get('t0'), model=fm))
        res[name] = rows
    fits_out[cid] = (tab, res)
    print(cid, {n: f"chi2 {min(r['chisq'] for r in v):.1f}" for n, v in res.items() if v}, flush=True)
pd.to_pickle(dict(hosts={k: {kk: vv for kk, vv in v.items() if kk != 'deep'} for k, v in hosts.items()}, pz=pz,
                  fits={cid: {n: [{k: v for k, v in r.items() if k != 'model'} for r in rows] for n, rows in res.items()} for cid, (tab, res) in fits_out.items()}),
               f'{T}/sn_fit.pkl')
# ---- figures: one row per candidate: host stamp | host SED + best template | p(z) | light curve + best-fit models | M_peak(z)
REF_M = {'Ia (SALT3)': (-19.3, 0.3), 'IIP (Nugent)': (-16.8, 1.0), 'IIL (Nugent)': (-17.8, 0.9), 'Ibc (Nugent)': (-17.6, 0.9)}   # Richardson+14 / Ia standard
COL = {'Ia (SALT3)': '#d62728', 'IIP (Nugent)': '#1f77b4', 'IIL (Nugent)': '#2ca02c', 'Ibc (Nugent)': '#9467bd'}
lam = {b: np.trapezoid(BP[b].wave * BP[b].trans, BP[b].wave) / np.trapezoid(BP[b].trans, BP[b].wave) / 1e4 for b in BANDS}
summary = []
fig, ax = plt.subplots(len(cids), 5, figsize=(19, 3.4 * len(cids)), gridspec_kw={'width_ratios': [0.8, 1.1, 1, 1.4, 1.1]}, squeeze=False)
for r_, cid in enumerate(cids):
    h = hosts[cid]; P = pz[cid]; tab, res = fits_out[cid]; c = cd.loc[cid]
    A = ax[r_, 0]; d = h['deep'][110 - 30:110 + 31, 110 - 30:110 + 31]; d = d - np.nanmedian(d)
    A.imshow(np.arcsinh(d / (3 * np.nanstd(d[:10, :10]) + 1e-9)), origin='lower', cmap='gray_r')
    A.plot(30 + h['fx'], 30 + h['fy'], '+', color='#d62728', ms=12, mew=1.5); A.add_patch(plt.Circle((30 + h['hx'], 30 + h['hy']), 5, fill=False, color='#1f77b4'))
    A.set_xticks([]); A.set_yticks([]); A.set_title(f'#{cid} deep F158 (6.6")\n+ SN, ○ host aperture, offset {h["off_arcsec"]:.2f}"', fontsize=8)
    A = ax[r_, 1]; F = np.array([h['phot'][b][0] for b in BANDS]); E = np.array([h['phot'][b][1] for b in BANDS])
    ok = h['ok']; i = np.argmin(P['chi']); coef = optimize.nnls((MOD[i][:, ok] / E[ok]).T, F[ok] / E[ok])[0]
    L = np.array([lam[b] for b in BANDS]); A.errorbar(L[ok], F[ok], E[ok], fmt='o', color='k', label='host (r = 0.54")')
    lo = np.linspace(0.75, 2.0, 300)
    sed = sum(cf * np.interp(lo * 1e4, t[:, 0] * (1 + zg[i]), t[:, 1] * (t[:, 0] * (1 + zg[i])) ** 2 / c_AA) for cf, t in zip(coef, tpl))
    A.plot(lo, sed, color='#1f77b4', lw=1, label=f'best template, z = {zg[i]:.2f}'); A.plot(L, coef @ MOD[i], 's', mfc='none', color='#1f77b4')
    A.set_ylim(0, 1.6 * np.nanmax(F[ok] + E[ok])); A.set_xlabel('λ (μm)'); A.set_ylabel('f_ν (μJy)'); A.legend(fontsize=7); A.set_title(f'host SED ({ok.sum()} WFI bands)', fontsize=8)
    A = ax[r_, 2]; A.plot(zg, P['p'], color='k'); A.axvspan(P['z16'], P['z84'], color='0.85')
    A.set_xlabel('z'); A.set_ylabel('p(z)'); A.set_title(f"host photo-z {P['z50']:.2f} (+{P['z84'] - P['z50']:.2f} −{P['z50'] - P['z16']:.2f})", fontsize=8)
    A = ax[r_, 3]; t0 = 61314.47
    A.errorbar(tab['time'] - t0, tab['flux'], tab['fluxerr'], fmt='o', color='k', zorder=5, label='F158 ΔF')
    tt = np.linspace(tab['time'].min() - 40, tab['time'].max() + 30, 300); best_row = {}
    for name, rows in res.items():
        if not rows: continue
        # posterior-weighted choice: minimise chi2 - 2 ln p(z)
        sc = [rw['chisq'] - 2 * np.log(np.interp(rw['z'], zg, P['p']) + 1e-300) for rw in rows]; rw = rows[int(np.argmin(sc))]; best_row[name] = rw
        A.plot(tt - t0, rw['model'].bandflux('wfi_f158', tt, zp=23.9, zpsys='ab'), color=COL[name], lw=1.2,
               label=f"{name}: z={rw['z']:.2f}, χ²={rw['chisq']:.1f}/{rw['ndof']}, M={rw['M']:.1f}")
    A.axhline(0, color='k', lw=.5); A.set_xlabel('days since 2026-10-01'); A.set_ylabel('F158 flux (μJy)'); A.legend(fontsize=6.5, loc='upper left')
    A.set_title('F158 light curve and template fits (z weighted by host p(z))', fontsize=8); A.set_xlim(tt.min() - t0, tt.max() - t0)
    A = ax[r_, 4]
    for name, rows in res.items():
        if not rows: continue
        A.plot([rw['z'] for rw in rows], [rw['M'] for rw in rows], color=COL[name], lw=1.2, label=name)
        m0, s0 = REF_M[name]; A.axhspan(m0 - s0, m0 + s0, color=COL[name], alpha=.12)
    A.axvspan(P['z16'], P['z84'], color='0.85', zorder=0); A.invert_yaxis(); A.set_xlim(0.1, 2.5)
    A.set_xlabel('z'); A.set_ylabel('implied peak M (AB)'); A.set_title('luminosity needed vs class range (bands)', fontsize=8); A.legend(fontsize=6.5)
    for name, rw in best_row.items():
        m0, s0 = REF_M[name]
        summary.append(dict(cid=cid, ra=c.ra, dec=c.dec, host_off_arcsec=round(h['off_arcsec'], 2), z_phot=round(P['z50'], 2), z16=round(P['z16'], 2), z84=round(P['z84'], 2),
                            model=name, z_fit=rw['z'], chisq=round(rw['chisq'], 1), ndof=rw['ndof'], M_peak=round(rw['M'], 2),
                            M_class=m0, lum_tension_sigma=round((rw['M'] - m0) / s0, 1), t0_day=round(rw['t0'] - t0, 1)))
fig.tight_layout(); fig.savefig(f'{a.fig}/sn_fits.png', dpi=110)
S = pd.DataFrame(summary); S.to_csv(f'{T}/sn_fit_summary.csv', index=False); print(S.to_string(index=False))
