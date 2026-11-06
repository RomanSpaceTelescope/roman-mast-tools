"""Ice factor P (measured = true × P, relative to no ice) per standards detection, from a public car-190 ice release
(roman_ice_public._factors_at: the release's own S(d)/S(0) band response × gray, at the star's superpixel and exposure start).
SED: flat F_nu (factor_flat_sed) and the release's ice-only term; the standards are WDs/G stars, so the colour term is small
next to the ice itself (checked in roman-ice-public: SED sensitivity < 0.1 % for 1043 stars).
python -I notes/work_absflux/standards_ice.py FLATCORR_DETECTIONS_CSV OUT_CSV [--version v3]"""
import argparse, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_ice_public as rip

ap = argparse.ArgumentParser()
ap.add_argument('src'); ap.add_argument('out'); ap.add_argument('--version', default='v3')
a = ap.parse_args()
m, core, man = rip.load_release(a.version)
last = pd.Timestamp(man['last_epoch_utc']).tz_localize(None)
d = pd.read_csv(a.src)
for c in ('ice_P', 'ice_P_flat', 'ice_gray', 'ice_only', 'ice_d_nm'):
    d[c] = np.nan
for (sca, filt, t), g in d.groupby(['sca', 'filter', 'exp_start']):
    lam, w0 = rip.band_grid(filt, sca, m)
    xd = np.clip(np.round(g.x.to_numpy() + rip.BORDER).astype(int), 0, 4095)
    yd = np.clip(np.round(g.y.to_numpy() + rip.BORDER).astype(int), 0, 4095)
    s = np.full(xd.size, int(sca))
    r = rip._factors_at(m, core, s, xd, yd, [str(t)], lam, w0, np.ones((xd.size, lam.size)))
    d.loc[g.index, 'ice_P'] = r['factor']
    d.loc[g.index, 'ice_P_flat'] = r['factor_flat_sed']
    d.loc[g.index, 'ice_gray'] = r['factor_gray']
    d.loc[g.index, 'ice_only'] = r['factor_ice']
    d.loc[g.index, 'ice_d_nm'] = r['d_nm']
d['ice_extrapolated'] = pd.to_datetime(d.exp_start) > last
d['ice_version'] = a.version
d.to_csv(a.out, index=False)
print('model last epoch', last, '; detections after it:', int(d.ice_extrapolated.sum()), 'of', len(d))
print(d.groupby('filter')[['ice_P', 'ice_only', 'ice_gray', 'ice_d_nm']].median().round(4).to_string())
print(d.groupby(d.exp_start.str[:10])[['ice_P']].median().round(4).T.to_string())
