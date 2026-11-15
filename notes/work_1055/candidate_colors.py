"""Colours of the M13 SCA 2 variable candidates (F146 DIA / aperture light curves) from the
4-filter CrowdPhot (data + dumo) catalog.

python notes/work_1055/candidate_colors.py SHARE_DIR CATALOG.csv OUT_PREFIX
"""
import sys
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.coordinates import SkyCoord
import astropy.units as u
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

share, cat_path, out = sys.argv[1:4]
IDS = [113065, 224443, 270512, 270619, 276261, 355784, 355793, 355794, 365282, 406667, 406668,
       449521, 449531, 473599, 480246, 480247, 481245, 512991, 521876, 582044, 586541, 593258]
LABEL = {224443: 'eclipse', 355793: 'eclipse', 473599: 'eclipse', 481245: 'eclipse',
         521876: 'eclipse', 582044: 'eclipsing binary', 586541: 'eclipse'}

rows = {}
for kind in ('dia', 'aperture'):
    s = fits.getdata(f'{share}/m13_sca02_f146_{kind}/m13_sca02_f146_{kind}.fits', 'STARS')
    sid = np.asarray(s['star_id'])
    for i in IDS:
        k = np.flatnonzero(sid == i)
        if len(k) and i not in rows:
            r = s[k[0]]
            rows[i] = dict(star_id=i, src=kind, ra=float(r['ra']), dec=float(r['dec']),
                           x_ref=float(r['x_ref']), y_ref=float(r['y_ref']),
                           f146_lc_mag=float(r['mag_ab']), candidate_type=str(r['candidate_type']),
                           catalogue_name=str(r['catalogue_name']).strip())
c = pd.DataFrame([rows[i] for i in IDS if i in rows])
missing = [i for i in IDS if i not in rows]
if missing:
    print('not found in either STARS table:', missing)

F = ('f087', 'f146', 'f158', 'f213')
cols = ['roman_source_id', 'ra', 'dec', 'class', 'n_filters'] + \
       [f'{f}_{k}' for f in F for k in ('mag', 'mag_err')]
d = pd.read_csv(cat_path, usecols=cols)
cc = SkyCoord(c.ra.values * u.deg, c.dec.values * u.deg)
dc = SkyCoord(d.ra.values * u.deg, d.dec.values * u.deg)
idx, sep, _ = cc.match_to_catalog_sky(dc)
m = d.iloc[idx].reset_index(drop=True)
c['sep_arcsec'] = sep.arcsec
for k in ['roman_source_id', 'class'] + [f'{f}_{x}' for f in F for x in ('mag', 'mag_err')]:
    c[k] = m[k].values
# second-nearest catalog source: is the match unique (crowding)?
idx2, sep2, _ = cc.match_to_catalog_sky(dc, nthneighbor=2)
c['sep2_arcsec'] = sep2.arcsec
c.loc[c.sep_arcsec > 0.25, [f'{f}_{x}' for f in F for x in ('mag', 'mag_err')]] = np.nan
c['f087_f158'] = c.f087_mag - c.f158_mag
c['f087_f213'] = c.f087_mag - c.f213_mag
c['f158_f213'] = c.f158_mag - c.f213_mag
c['dmag_f146'] = c.f146_mag - c.f146_lc_mag
# same star? within 0.25" and the catalog F146 within 0.3 mag of the light curve's reference mag
c['match_ok'] = (c.sep_arcsec <= 0.25) & (c.dmag_f146.abs() < 0.3)
M13 = (250.4235, 36.4613)
c['r_arcmin'] = np.hypot((c.ra - M13[0]) * np.cos(np.radians(M13[1])), c.dec - M13[1]) * 60

# ridge line of the cluster stars: median F087-F213 per 0.25 mag of F213 (mag_err < 0.1)
st = d[(d['class'] == 'star') & (d.f087_mag_err < 0.1) & (d.f213_mag_err < 0.1)]
x = (st.f087_mag - st.f213_mag).to_numpy(); y = st.f213_mag.to_numpy()
edges = np.arange(16.5, 23.5, 0.25)
mid, rid, wid = [], [], []
for lo in edges:
    s = (y >= lo) & (y < lo + 0.25)
    if s.sum() > 50:
        med = np.median(x[s]); mid.append(lo + 0.125); rid.append(med)
        wid.append(1.4826 * np.median(np.abs(x[s] - med)))
mid, rid, wid = map(np.asarray, (mid, rid, wid))
c['ridge_f087_f213'] = np.interp(c.f213_mag, mid, rid, left=np.nan, right=np.nan)
c['ridge_width'] = np.interp(c.f213_mag, mid, wid, left=np.nan, right=np.nan)
c['dcol_sigma'] = (c.f087_f213 - c.ridge_f087_f213) / c.ridge_width


def where(r):
    if not r.match_ok:
        return 'match doubtful (blend/neighbour)'
    if not np.isfinite(r.f213_mag) or not np.isfinite(r.f087_mag):
        return 'no F087+F213 match'
    if r.f213_mag < 18.3:
        p = 'subgiant/lower RGB'
    elif r.f213_mag < 19.3:
        p = 'turnoff'
    elif r.f213_mag < 21.5:
        p = 'upper MS'
    else:
        p = 'lower MS'
    ds = r.dcol_sigma
    if np.isfinite(ds):
        if ds > 3:
            p += f', {ds:+.1f} sigma red of ridge'
        elif ds < -3:
            p += f', {ds:+.1f} sigma blue of ridge'
        else:
            p += ' (on the ridge)'
    return p


c['cmd_location'] = c.apply(where, axis=1)
c.to_csv(out + '.csv', index=False, float_format='%.12g')  # %.4f rounded ra/dec by up to 0.2"

pd.set_option('display.width', 250)
show = ['star_id', 'src', 'f146_lc_mag', 'sep_arcsec', 'sep2_arcsec', 'f087_mag', 'f146_mag', 'f158_mag', 'f213_mag',
        'dmag_f146', 'r_arcmin',
        'f087_f158', 'f158_f213', 'f087_f213', 'dcol_sigma', 'cmd_location']
print(c[show].to_string(index=False, float_format=lambda v: f'{v:.3f}'))

# CMD with the candidates (confident matches only)
all_c, c = c, c[c.match_ok]
fig, axes = plt.subplots(1, 2, figsize=(12, 6.5), facecolor='white')
for ax, (cx, cy, xl, yl, xr, yr) in zip(axes, [
        ('f087_f213', 'f213_mag', 'F087 − F213 (AB)', 'F213 (AB)', (-1.5, 2.0), (14, 24)),
        ('f087_f158', 'f087_mag', 'F087 − F158 (AB)', 'F087 (AB)', (-1.0, 1.8), (15, 25.5))]):
    a, b = cx.split('_')[0], cx.split('_')[1]
    sx = st[f'{a}_mag'] - st[f'{b}_mag'] if True else None
    sy = st[cy]
    ok = np.isfinite(sx) & np.isfinite(sy)
    ax.hist2d(sx[ok], sy[ok], bins=160, range=(xr, yr), cmap='Greys', norm=LogNorm(), rasterized=True)
    if cx == 'f087_f213':
        ax.plot(rid, mid, color='tab:orange', lw=1, label='ridge line')
    ecl = c.star_id.isin(LABEL)
    ax.scatter(c[cx][~ecl], c[cy][~ecl], s=60, marker='*', c='tab:red', ec='k', lw=0.5, zorder=5, label='NEW')
    ax.scatter(c[cx][ecl], c[cy][ecl], s=50, marker='o', c='tab:blue', ec='k', lw=0.5, zorder=5, label='eclipse / EB')
    for _, r in c.iterrows():
        if np.isfinite(r[cx]) and np.isfinite(r[cy]):
            ax.annotate(str(r.star_id), (r[cx], r[cy]), xytext=(4, 2), textcoords='offset points', fontsize=6.5)
    ax.set_xlim(xr); ax.set_ylim(yr[1], yr[0]); ax.set_xlabel(xl); ax.set_ylabel(yl); ax.grid(alpha=0.3)
axes[0].legend(fontsize=8, loc='upper right')
fig.suptitle('M13 SCA 2: F146 variable candidates on the CMD (stars, mag errors < 0.1)', fontsize=11)
fig.tight_layout()
fig.savefig(out + '.png', dpi=160, facecolor='white')
fig.savefig(out + '.pdf', facecolor='white')
