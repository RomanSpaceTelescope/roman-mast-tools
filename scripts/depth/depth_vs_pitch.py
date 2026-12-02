"""5σ depth vs pitch for roman-phot exposures taken since --since (from the digest)."""
import argparse, glob, os
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
ap = argparse.ArgumentParser()
ap.add_argument('--since', default='2026-11-17'); ap.add_argument('--out', required=True)
a = ap.parse_args()
d = pd.read_json(os.path.expanduser('~/.roman-mast-tools/roman_phot_digest.jsonl'), lines=True)
d['t'] = pd.to_datetime(d.exposure_start, utc=True, errors='coerce')
d = d[d.status == 'ok'].sort_values('recorded_utc').drop_duplicates('exp_label', keep='last')
d = d[d.t >= a.since]
def one(r):
    b = r.out_dir + '/' + r.exp_label
    try:
        m = pd.read_csv(b + '_metadata.csv').iloc[0]; s = pd.read_csv(b + '_summary.csv')
    except Exception as e:
        return None
    ok = s[s['depth_flag'].isna()] if 'depth_flag' in s else s.iloc[0:0]
    g = lambda c: ok[c].median() if c in ok and len(ok) else np.nan
    dur = (pd.Timestamp(m.exp_end) - pd.Timestamp(m.exp_start)).total_seconds()
    return dict(program=f'{int(r.program):05d}', exp_label=r.exp_label, filter=r['filter'].upper(), t=r.t,
                pitch=m.get('pitch_deg', m.get('pitch', np.nan)), roll=m.get('roll_deg', m.get('roll', np.nan)),
                dur_s=dur, n_sca_ok=len(ok), zp=s.zp_ab.median() if 'zp_ab' in s else np.nan,
                depth_ap=g('depth_ap'), depth_psf=g('depth_psf'), bkg_over_zodi=m.get('bkg_over_zodi_exp', np.nan),
                n_crowded=int((s.get('depth_flag') == 'crowded').sum()) if 'depth_flag' in s else 0)
with ThreadPoolExecutor(32) as ex:
    rows = [x for x in ex.map(one, (r for _, r in d.iterrows())) if x]
o = pd.DataFrame(rows); os.makedirs(a.out, exist_ok=True); o.to_csv(f'{a.out}/depth_vs_pitch.csv', index=False)
print(len(d), 'digest rows;', len(o), 'read;', o.depth_ap.notna().sum(), 'with depth_ap')
print(o.groupby(['program', 'filter']).agg(n=('t', 'size'), pitch=('pitch', 'median'), dur=('dur_s', 'median'),
      ap=('depth_ap', 'median'), psf=('depth_psf', 'median')).round(2).to_string())
o = o[o['filter'].str.startswith('F') & o.depth_ap.notna() & o.pitch.notna()]
filters = sorted(o['filter'].unique(), key=lambda f: int(f[1:]))
progs = sorted(o.program.unique()); mk = dict(zip(progs, 'osD^v<>ph*'))
fig, axs = plt.subplots(2, 4, figsize=(16, 8), sharex=True); axs = axs.ravel()
for ax, f in zip(axs, filters):
    q = o[o['filter'] == f]
    for p in progs:
        z = q[q.program == p]
        if len(z) == 0: continue
        sc = ax.scatter(z.pitch, z.depth_ap, c=np.log10(z.dur_s), cmap='viridis', vmin=1.3, vmax=2.6,
                        marker=mk[p], s=28, edgecolor='k', lw=0.3, label=p)
    ax.set_title(f); ax.invert_yaxis(); ax.grid(alpha=.3); ax.axvline(0, c='gray', lw=.8, ls='--')
    ax.legend(fontsize=7, title='program', title_fontsize=7)
for ax in axs[len(filters):]: ax.set_visible(False)
for ax in axs[4:]: ax.set_xlabel('pitch (deg)')
for ax in axs[::4]: ax.set_ylabel(r'5$\sigma$ aperture depth (AB, median over SCAs)')
cb = fig.colorbar(sc, ax=axs.tolist(), shrink=.6); cb.set_label('log10 exposure duration (s)')
fig.suptitle(f'roman-phot measured 5σ aperture depth vs pitch, exposures since {a.since}')
fig.savefig(f'{a.out}/depth_vs_pitch.png', dpi=130, bbox_inches='tight')
# normalised to 100 s (background-limited sqrt(t) scaling) — second figure
o = o.assign(ap100=o.depth_ap + 1.25 * np.log10(100 / o.dur_s))
fig, ax = plt.subplots(figsize=(8, 5.5)); cm = plt.get_cmap('turbo')
for i, f in enumerate(filters):
    q = o[o['filter'] == f]; ax.scatter(q.pitch, q.ap100, s=14, color=cm(i / max(1, len(filters) - 1)), label=f, alpha=.8)
ax.invert_yaxis(); ax.grid(alpha=.3); ax.set_xlabel('pitch (deg)'); ax.set_ylabel('5σ aperture depth scaled to 100 s (AB)')
ax.legend(ncol=2, fontsize=8); ax.set_title(f'depth scaled by 1.25 log10(100 s / duration), since {a.since}')
fig.savefig(f'{a.out}/depth_vs_pitch_100s.png', dpi=130, bbox_inches='tight')
