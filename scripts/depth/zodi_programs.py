"""Which programs point at the faintest zodiacal sky? Reads metadata + summary for every digest exposure in a date range."""
import argparse, os
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
ap = argparse.ArgumentParser()
ap.add_argument('--since', default='2026-11-01'); ap.add_argument('--until', default='2026-12-01')
ap.add_argument('--out', required=True); a = ap.parse_args()
d = pd.read_json(os.path.expanduser('~/.roman-mast-tools/roman_phot_digest.jsonl'), lines=True)
d['t'] = pd.to_datetime(d.exposure_start, utc=True, errors='coerce')
d = d[d.status == 'ok'].sort_values('recorded_utc').drop_duplicates('exp_label', keep='last')
d = d[(d.t >= a.since) & (d.t < a.until)]
def one(r):
    b = r.out_dir + '/' + r.exp_label
    try: m = pd.read_csv(b + '_metadata.csv').iloc[0]
    except Exception: return None
    try:
        s = pd.read_csv(b + '_summary.csv'); ok = s[s['depth_flag'].isna()] if 'depth_flag' in s else s.iloc[0:0]
        dap = ok.depth_ap.median() if len(ok) else np.nan; dpsf = ok.depth_psf.median() if len(ok) else np.nan
    except Exception: dap = dpsf = np.nan
    z = m.get('zodi_exp_mjysr', np.nan); q = m.get('bkg_over_zodi_exp', np.nan)
    return dict(program=f'{int(r.program):05d}', exp_label=r.exp_label, filter=str(r['filter']).upper(), t=r.t,
                ra=m.get('ra_deg', r.ra_deg), dec=m.get('dec_deg', r.dec_deg), ecl_lon=m.get('ecl_lon_deg'), ecl_lat=m.get('ecl_lat_deg'),
                gal_b=m.get('gal_b_deg'), pitch=m.get('pitch_deg'), dur_s=(pd.Timestamp(m.exp_end) - pd.Timestamp(m.exp_start)).total_seconds(),
                zodi=z, sky=z * q if pd.notna(z) and pd.notna(q) else np.nan, rbt=m.get('rbt_exp_mjysr'), depth_ap=dap, depth_psf=dpsf)
with ThreadPoolExecutor(32) as ex: rows = [x for x in ex.map(one, (r for _, r in d.iterrows())) if x]
o = pd.DataFrame(rows); os.makedirs(a.out, exist_ok=True)
o = o[o['filter'].str.match(r'^F\d') & o.zodi.notna()].copy()
o['zodi_rel'] = o.zodi / o.groupby('filter').zodi.transform(lambda z: z.quantile(.02))
o['depth_ap_1h'] = o.depth_ap + 1.25 * np.log10(3600 / o.dur_s)
o.to_csv(f'{a.out}/zodi_programs_exposures.csv', index=False)
g = o.groupby('program').agg(n=('t', 'size'), filters=('filter', lambda f: ' '.join(sorted(set(f), key=lambda x: int(x[1:])))),
    first=('t', 'min'), ecl_lat=('ecl_lat', 'median'), abs_ecl_lat=('ecl_lat', lambda x: np.abs(x).median()), ecl_lon=('ecl_lon', 'median'),
    gal_b=('gal_b', 'median'), pitch=('pitch', 'median'), zodi_rel=('zodi_rel', 'median'),
    sky_over_zodi=('sky', 'median'), depth_ap_1h=('depth_ap_1h', 'median')).sort_values('zodi_rel')
g['sky_over_zodi'] = o.groupby('program').apply(lambda x: (x.sky / x.zodi).median())
g['first'] = g['first'].astype(str).str[:10]
g.round(2).to_csv(f'{a.out}/zodi_programs.csv'); print(len(o), 'imaging exposures'); print(g.round(2).to_string())
f158 = o[o['filter'] == 'F158'].groupby('program').zodi.median().sort_values(); print('\nF158 median zodi MJy/sr:\n', f158.round(3).to_string())
# Figure 1: relative zodi vs |ecliptic latitude|, one marker per exposure, coloured by program
progs = list(g.index); cm = plt.get_cmap('tab20', len(progs)); mk = 'osD^v<>ph*'
fig, ax = plt.subplots(1, 2, figsize=(15, 6))
for i, p in enumerate(progs):
    z = o[o.program == p]
    ax[0].scatter(np.abs(z.ecl_lat), z.zodi_rel, s=10, color=cm(i), marker=mk[i % 10], label=p, alpha=.7)
    ax[1].scatter(z.pitch, z.zodi_rel, s=10, color=cm(i), marker=mk[i % 10], alpha=.7)
for x, lab in zip(ax, ['|ecliptic latitude| (deg)', 'pitch (deg)']):
    x.set_yscale('log'); x.set_xlabel(lab); x.set_ylabel('zodipy zodi / faintest (2nd pct) in that filter'); x.grid(alpha=.3)
ax[0].legend(ncol=2, fontsize=7, title='program (sorted by median zodi)', title_fontsize=7)
fig.suptitle(f'Predicted zodiacal light of roman-phot exposures {a.since} – {a.until}')
fig.savefig(f'{a.out}/zodi_vs_ecllat.png', dpi=130, bbox_inches='tight')
# Figure 2: sky map (ecliptic), colour = relative zodi
fig = plt.figure(figsize=(12, 6.5)); axm = fig.add_subplot(111, projection='mollweide')
lon = np.radians(((o.ecl_lon + 180) % 360) - 180); sc = axm.scatter(-lon, np.radians(o.ecl_lat), c=np.log10(o.zodi_rel), cmap='viridis_r', s=12, vmin=0, vmax=1)
for p in progs:
    z = o[o.program == p]; axm.text(-np.radians(((z.ecl_lon.median() + 180) % 360) - 180), np.radians(z.ecl_lat.median()) + .06, p[1:], fontsize=7)
axm.grid(alpha=.3); cb = fig.colorbar(sc, shrink=.6); cb.set_label('log10 zodi / faintest')
axm.set_title('Ecliptic coordinates (lon increasing left), November 2026 roman-phot exposures')
fig.savefig(f'{a.out}/zodi_skymap.png', dpi=130, bbox_inches='tight')
