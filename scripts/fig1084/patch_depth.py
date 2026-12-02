"""F158 5σ limiting magnitude in the two cutout boxes, from roman-stack-depth's
random empty-sky apertures (r = 0.25") on the F158_n185 mosaic tiles."""
import glob, re, numpy as np, pandas as pd
from astropy.io import fits; from astropy.wcs import WCS
M = 's3-nexus/01084/mosaics_selfcal/'; P = M + 'filter_F158_n185/'
H = lambda h, m, s: 15 * (h + m / 60 + s / 3600); D = lambda d, m, s: d + m / 60 + s / 3600
BOX = {'Cutout 1': (H(17, 40, 0.1), H(17, 40, 46.2), D(73, 5, 7), D(73, 8, 15)),
       'Cutout 2': (H(17, 33, 15.8), H(17, 34, 18.6), D(72, 57, 8), D(73, 0, 30))}
a = pd.concat([pd.read_csv(f) for f in glob.glob(P + 'depth/parts/mos_*.csv')])
ij = a.tile.str.extract(r'_x(\d+)y(\d+)\.fits').astype(int)
a['X'] = a.x + 4096 * ij[0].values; a['Y'] = a.y + 4096 * ij[1].values   # tile → mosaic px
w = WCS(fits.getheader(P + 'filter_F158_n185_bin1.fits'))
a['ra'], a['dec'] = w.wcs_pix2world(a.X, a.Y, 0)
ee = np.nanmedian(pd.read_csv(M + 'filter_F158_n91/stack-depth/depth_exposures.csv').ee)
rob = lambda f: 1.4826 * np.median(np.abs(f - np.median(f)))
dep = lambda s, e=1.0: 23.9 - 2.5 * np.log10(5 * s / e)
signexp = a.groupby('nexp').flux_ujy.agg(rob)                     # whole-mosaic σ(NEXP)
print(f'EE(r=0.25") = {ee:.3f};  r_ap = {a.r_ap_px.iloc[0]:.2f} px')
rows = []
for k, (r0, r1, d0, d1) in BOX.items():
    b = a[(a.ra > r0) & (a.ra < r1) & (a.dec > d0) & (a.dec < d1)]
    s = rob(b.flux_ujy); se = s / np.sqrt(2 * (len(b) - 1))
    s_rel = signexp.reindex(b.nexp).values                         # same NEXP, whole mosaic
    rows.append(dict(box=k, n_ap=len(b), nexp_med=b.nexp.median(), sigma_ujy=s,
                     depth_ap=dep(s), depth_ps=dep(s, ee),
                     depth_ps_err=2.5 / np.log(10) * se / s,
                     depth_ps_from_nexp=dep(np.sqrt(np.nanmean(s_rel ** 2)), ee)))
r = pd.DataFrame(rows); r.to_csv(P + 'cutout_depth.csv', index=False); print(r.to_string())
