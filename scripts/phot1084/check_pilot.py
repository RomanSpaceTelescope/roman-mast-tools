"""Checks on the roman-phot --mosaic-dir pilot (PID 1084 deep F158, 2 tiles).

1. growth curve of bright isolated stars measured on the mosaic tile itself
   -> real EE(r)/EE(r_ref) vs the single STPSF ap_corr roman-phot used
2. mag_psf - mag_aper (aperture-corrected) vs mag
3. Roman F158 - Gaia RP vs G - RP (zero point)
4. duplicates across the x03y03 / x03y04 seam
Usage: python scripts/phot1084/check_pilot.py PHOT_DIR TILE_FITS OUT_DIR
"""
import sys, json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from photutils.aperture import CircularAperture, CircularAnnulus, aperture_photometry
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})

phot_dir, tile_path, out = sys.argv[1:4]
lab = 'filter_F158_n213'
p = pd.read_csv(f'{phot_dir}/{lab}_point_sources.csv')
res = {}

# ---- 1. growth curve on the tile -------------------------------------
with fits.open(tile_path, memmap=True) as h:
    sci = h[0].data.astype(float); nexp = h['NEXP'].data
    hdr = h[0].header
tname = tile_path.split('_')[-1].replace('.fits', '')
t = p[(p.tile == tname)].copy()
x0, y0 = hdr['MOSX0'], hdr['MOSY0']
t['xt'] = t.x_mosaic - x0; t['yt'] = t.y_mosaic - y0     # 0-based tile px (checked below)
# isolated, unsaturated, bright, clean
xy = t[['xt', 'yt']].to_numpy()
from scipy.spatial import cKDTree
d, _ = cKDTree(xy).query(xy, k=2)
sel = (t.snr > 200) & (t.snr < 3000) & (d[:, 1] > 40) & (t.bs_flag.isna()) \
      & (t.xt > 60) & (t.yt > 60) & (t.xt < sci.shape[1]-60) & (t.yt < sci.shape[0]-60)
s = t[sel]
radii = np.array([1, 1.5, 2, 3, 4, 5, 6, 8, 10, 13, 16, 20, 25])
pos = s[['xt', 'yt']].to_numpy()
ann = CircularAnnulus(pos, 30, 40)
bk = np.array([np.nanmedian(m.multiply(sci)[m.data > 0]) for m in ann.to_mask(method='center')])
fl = np.array([aperture_photometry(sci, CircularAperture(pos, r))['aperture_sum'] - bk*np.pi*r*r
               for r in radii]).T
gc = fl / fl[:, radii == 25]
g_med = np.nanmedian(gc, axis=0)
ee3_25 = float(g_med[radii == 3][0]); ee3_10 = float((g_med[radii == 3] / g_med[radii == 10])[0])
res.update(n_growth=int(len(s)), ee3_over_ee25=ee3_25, ee3_over_ee10=ee3_10,
           apcorr_used=float(p.ap_corr.iloc[0]), ee3_stpsf=float(1/p.ap_corr.iloc[0]))
# sanity: does our photometry at r=3 match roman-phot aperture_sum?
res['r3_ratio_to_rp'] = float(np.nanmedian(fl[:, radii == 3].ravel() / s.flux_bkgsub.to_numpy()))

fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for g in gc[:60]: ax[0].plot(radii*0.11, g, c='0.8', lw=0.5)
ax[0].plot(radii*0.11, g_med, 'k-o', ms=3, label=f'mosaic stars (N={len(s)}), median')
ax[0].axhline(1/p.ap_corr.iloc[0], c='C3', ls='--', label=f'STPSF EE(0.33″) used = {1/p.ap_corr.iloc[0]:.3f}')
ax[0].axvline(0.33, c='0.5', ls=':')
ax[0].set(xlabel='radius [arcsec]', ylabel='EE(r) / EE(2.75″)', ylim=(0, 1.05),
          title=f'F158 growth curve, tile {tname}'); ax[0].legend(fontsize=8)

# ---- 2. PSF vs aperture -----------------------------------------------
ok = p.mag_psf.notna() & p.mag_aper.notna() & p.bs_flag.isna()
dm = p.mag_psf[ok] - p.mag_aper[ok]
ax[1].hexbin(p.mag_aper[ok], dm, gridsize=80, bins='log', extent=(16, 29, -1, 1), cmap='Greys')
br = ok & (p.mag_aper < 22)
res['psf_minus_aper_bright_median'] = float(np.nanmedian((p.mag_psf - p.mag_aper)[br]))
ax[1].axhline(0, c='C3'); ax[1].set(xlabel='mag_aper (STPSF apcorr) [AB]', ylabel='mag_psf − mag_aper',
          title=f'median (<22) = {res["psf_minus_aper_bright_median"]:+.3f}')
fig.tight_layout(); fig.savefig(f'{out}/pilot_growth_psf_vs_aper.png', dpi=150)

# ---- 3. Gaia ----------------------------------------------------------
json.dump(res, open(f'{out}/pilot_checks.json', 'w'), indent=1)   # save before the network step
sys.path.insert(0, '.'); from roman_phot import query_gaia_region   # MAST mirror (ESA TAP gave 500)
g = query_gaia_region(p.ra.median(), p.dec.median(), 0.12, g_limit=20.5).to_pandas()
g = g.rename(columns={'phot_g_mean_mag': 'g', 'phot_rp_mean_mag': 'rp', 'phot_bp_mean_mag': 'bp'})
cr = SkyCoord(p.ra.values*u.deg, p.dec.values*u.deg); cg = SkyCoord(g.ra.values*u.deg, g.dec.values*u.deg)
i, sep, _ = cg.match_to_catalog_sky(cr)
m = sep < 0.2*u.arcsec
gm = g[m].reset_index(drop=True); pm = p.iloc[i[m]].reset_index(drop=True)
res['gaia_matched'] = int(m.sum()); res['gaia_sep_med_mas'] = float(np.median(sep[m].to(u.mas).value))
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
col = gm.g - gm.rp
for k, (mc, lbl) in enumerate((('mag_psf', 'PSF'), ('mag_aper', 'aperture, STPSF apcorr'))):
    d = pm[mc] - gm.rp
    good = pm.bs_flag.isna() & (gm.g > 15.5) & d.notna()
    ax[k].scatter(col[good], d[good], s=4, c='k', alpha=0.5)
    b = good & (col > 0.6) & (col < 1.0)
    med = float(np.median(d[b])); res[f'gaia_{mc}_minus_rp_at_GRP0.8'] = med
    ax[k].axhline(med, c='C3', ls='--', label=f'median at G−RP 0.6–1.0: {med:+.3f} (N={b.sum()})')
    ax[k].set(xlabel='G − RP', ylabel=f'F158 ({lbl}) − RP', xlim=(0.2, 1.8), ylim=(-2.5, 0.5),
              title=f'Gaia DR3 match ({m.sum()} stars)'); ax[k].legend(fontsize=8)
fig.tight_layout(); fig.savefig(f'{out}/pilot_gaia_zp.png', dpi=150)

# ---- 4. seam duplicates ----------------------------------------------
a, b2 = p[p.tile == 'x03y03'], p[p.tile == 'x03y04']
dd, _ = cKDTree(b2[['x_mosaic', 'y_mosaic']].to_numpy()).query(a[['x_mosaic', 'y_mosaic']].to_numpy())
res['seam_pairs_within_2px'] = int((dd < 2).sum())
print(json.dumps(res, indent=1)); json.dump(res, open(f'{out}/pilot_checks.json', 'w'), indent=1)
