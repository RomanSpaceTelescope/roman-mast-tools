"""Measure WCS offset of a cal image vs Gaia DR3 via pairwise-offset histogram."""
import sys, numpy as np, roman_datamodels as rdm
from photutils.detection import DAOStarFinder
from astropy.stats import sigma_clipped_stats
sys.path.insert(0, '.')
from roman_phot import query_gaia_region
f = sys.argv[1]
m = rdm.open(f); d = np.asarray(m.data, float); dq = np.asarray(m.dq)
d[dq & 1 > 0] = np.nan
_, med, sd = sigma_clipped_stats(d[::4, ::4])
src = DAOStarFinder(fwhm=2.0, threshold=20 * sd)(np.nan_to_num(d - med))
src = src[np.argsort(-src['flux'])][:1500]
ra, dec = m.meta.wcs(src['xcentroid'], src['ycentroid'])
rc, dc = m.meta.wcs(2043.5, 2043.5)
g = query_gaia_region(rc, dc, 0.25, g_limit=19.0)
cd = np.cos(np.radians(dc))
dx = ((np.array(g['ra'])[None] - ra[:, None]) * cd * 3600).ravel()
dy = ((np.array(g['dec'])[None] - dec[:, None]) * 3600).ravel()
for R, b in [(600, 2.0), (None, 0.1)]:
    if R is None:
        sel = (abs(dx - ox) < 1.5) & (abs(dy - oy) < 1.5); R = 1.5
        H, xe, ye = np.histogram2d(dx[sel], dy[sel], bins=int(2*R/b), range=[[ox-R, ox+R], [oy-R, oy+R]])
    else:
        sel = (abs(dx) < R) & (abs(dy) < R)
        H, xe, ye = np.histogram2d(dx[sel], dy[sel], bins=int(2*R/b), range=[[-R, R], [-R, R]])
    i, j = np.unravel_index(H.argmax(), H.shape)
    ox, oy = (xe[i] + xe[i+1]) / 2, (ye[j] + ye[j+1]) / 2
    print(f'  peak {H.max():.0f} pairs (median bin {np.median(H):.1f}) at dRA*cosd={ox:+.2f}" dDec={oy:+.2f}"')
# refine with matched pairs
sel = np.hypot(dx - ox, dy - oy) < 0.3
print(f'{f.split("/")[-1]}: {len(src)} stars, {len(g)} Gaia, {sel.sum()} matches; '
      f'offset (Gaia - WCS) dRA*cosd={np.median(dx[sel]):+.2f}" dDec={np.median(dy[sel]):+.2f}" '
      f'scatter {np.std(dx[sel]):.2f}/{np.std(dy[sel]):.2f}"')
print(f'  corrected centre: RA {rc + np.median(dx[sel])/3600/cd:.5f} Dec {dc + np.median(dy[sel])/3600:+.5f}')
