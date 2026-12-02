"""Pixel-mode LOLO with and without ePSF re-centring (roman-lolo --recenter),
pass 27 F106 (hybrid pedestal), against star mode and against pass 34.
Reads fit.json only (login node).
usage: python scripts/lolo34/compare_recenter.py R27_OLD R27_RC R34_REF OUT_DIR [R34_RC]"""
import json, glob, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

old, rc, r34, out = sys.argv[1:5]
r34rc = sys.argv[5] if len(sys.argv) > 5 else None
os.makedirs(out, exist_ok=True)
c44 = lambda a: 100 * (10 ** (4.4 * (a - 1)) - 1)


def load(run, tag):
    rows = []
    for f in sorted(glob.glob(f'{run}/*/sca_*/fit.json')):
        d = json.load(open(f))
        if tag.startswith('p34') and '6034' not in d['set']:
            continue
        p = int(d['set'][-1]) if '_p' in d['set'] else 0
        for m in ('star', 'pixel'):
            j = (d.get('joint') or {}).get(m)
            if not j:
                continue
            rows.append(dict(run=tag, sca=d['sca'], p=p, mode=m, level='joint',
                             crnl=c44(j['alpha']), err=1013 * j['alpha_err'], chi2r=j['chi2r']))
            for lv in d['levels']:
                rcm = lv.get('recentered_motion') or {}
                rcs = lv.get('recenter') or {}
                if not lv.get(m):
                    continue
                rows.append(dict(run=tag, sca=d['sca'], p=p, mode=m, level=lv['counts'],
                                 crnl=c44(lv[m]['alpha']), err=1013 * lv[m]['alpha_err'],
                                 chi2r=lv[m]['chi2r'],
                                 sx=lv['shift_x'], sy=lv['shift_y'], w=lv['width_change'],
                                 sx_rc=rcm.get('shift_x', np.nan), sy_rc=rcm.get('shift_y', np.nan),
                                 d1x=(rcs.get('1') or {}).get('dx', np.nan),
                                 d2x=(rcs.get('2') or {}).get('dx', np.nan),
                                 d1y=(rcs.get('1') or {}).get('dy', np.nan),
                                 d2y=(rcs.get('2') or {}).get('dy', np.nan),
                                 n_src=(rcs.get('1') or {}).get('n_sources', np.nan)))
    return pd.DataFrame(rows)


runs = [load(old, 'p27 old'), load(rc, 'p27 recenter'), load(r34, 'p34 ref')]
if r34rc:
    runs.append(load(r34rc, 'p34 recenter'))
D = pd.concat(runs)
D.to_csv(f'{out}/recenter_all.csv', index=False)
L = D[D.level != 'joint']
J = D[D.level == 'joint']

# ---- 1. money plot: pixel CRNL per level vs lamp-off -> lamp-on x shift
fig, ax = plt.subplots(1, 2, figsize=(12, 4.8), sharey=True)
mk = {300: 'o', 600: 's', 1200: '^'}
for a, tag in zip(ax, ('p27 old', 'p27 recenter')):
    for lev, q in L[(L.run == tag)].groupby('level'):
        pix, st = q[q['mode'] == 'pixel'].set_index('sca'), q[q['mode'] == 'star'].set_index('sca')
        a.scatter(1e3 * pix.sx, pix.crnl - st.crnl, marker=mk.get(lev, 'o'), s=36,
                  label=f'LED {lev}', alpha=.85)
    a.axhline(0, c='k', lw=.6); a.axvline(0, c='k', lw=.6)
    a.set_xlabel('star centroid shift lamp-off → lamp-on, x (mpx, before correction)')
    a.set_title(f'{tag}: pixel − star CRNL per (SCA, level)')
    a.grid(alpha=.3)
ax[0].set_ylabel('pixel − star CRNL (% per 4.4 dex)')
ax[0].legend()
plt.tight_layout(); plt.savefig(f'{out}/pixel_minus_star_vs_shift.png', dpi=130); plt.close()

# ---- 2. per-SCA joint CRNL: star, pixel old, pixel recentered, pass 34
g = []
for (s, m, run), q in J[J.run.str.startswith('p34')].groupby(['sca', 'mode', 'run']):
    w = 1 / q.err ** 2; mu = (w * q.crnl).sum() / w.sum()
    g.append(dict(sca=s, mode=m, run=run, crnl=mu))
G = pd.DataFrame(g)
fig, ax = plt.subplots(figsize=(11, 4.8))
sc = np.arange(1, 19)
def ser(run, mode, src=J):
    q = src[(src.run == run) & (src['mode'] == mode)].set_index('sca').reindex(sc)
    return q.crnl.values
lines = [('p27 old', 'pixel', '#d1495b', 'pixel, no re-centring'),
         ('p27 recenter', 'pixel', '#00798c', 'pixel, re-centred'),
         ('p27 recenter', 'star', '#444444', 'star (aperture)')]
for k, (run, m, c, lab) in enumerate(lines):
    ax.plot(sc + (k - 1) * .15, ser(run, m), 'o-', c=c, label=f'pass 27 {lab}', lw=1)
ax.plot(sc, ser('p34 ref', 'star', G), 'x--', c='#edae49', label='pass 34 star (3 pointings)')
ax.axhline(0, c='k', lw=.5)
ax.set_xticks(sc); ax.set_xlabel('SCA'); ax.set_ylabel('joint CRNL (% per 4.4 dex)')
ax.set_title('Pass 27 F106: re-centring brings pixel mode onto star mode'); ax.grid(alpha=.3)
ax.legend(fontsize=8, ncol=2)
plt.tight_layout(); plt.savefig(f'{out}/crnl_per_sca_recenter.png', dpi=130); plt.close()

# ---- 3. shift before / after
q = L[(L.run == 'p27 recenter') & (L['mode'] == 'pixel')]
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
for a, (b, af, lab) in zip(ax, (('sx', 'sx_rc', 'x'), ('sy', 'sy_rc', 'y'))):
    for lev, r in q.groupby('level'):
        a.scatter(r.sca, 1e3 * r[b], marker=mk.get(lev, 'o'), c='#d1495b', alpha=.8,
                  label=f'before, LED {lev}')
        a.scatter(r.sca, 1e3 * r[af], marker=mk.get(lev, 'o'), c='#00798c', alpha=.8,
                  label=f'after, LED {lev}')
    a.axhline(0, c='k', lw=.5); a.set_xlabel('SCA'); a.set_ylabel(f'centroid shift {lab} (mpx)')
    a.grid(alpha=.3)
ax[0].legend(fontsize=7, ncol=2)
fig.suptitle('Star moment shift lamp-off → lamp-on, before / after re-centring')
plt.tight_layout(); plt.savefig(f'{out}/shift_before_after.png', dpi=130); plt.close()

# ---- tables
rows = []
for run in D.run.unique():
    for m in ('pixel', 'star'):
        a = ser(run, m) if not run.startswith('p34') else ser(run, m, G)
        b34 = ser('p34 ref', m, G)
        bst = ser(run, 'star') if not run.startswith('p34') else ser(run, 'star', G)
        ok = np.isfinite(a) & np.isfinite(b34)
        rows.append(dict(run=run, mode=m, median=np.nanmedian(a), rms=np.nanstd(a),
                         r_vs_p34_same_mode=np.corrcoef(a[ok], b34[ok])[0, 1] if not run.startswith('p34') else np.nan,
                         rms_minus_star=np.nanstd(a - bst) if m == 'pixel' else np.nan,
                         median_minus_star=np.nanmedian(a - bst) if m == 'pixel' else np.nan))
S = pd.DataFrame(rows); S.to_csv(f'{out}/summary.csv', index=False)
print(S.round(3).to_string())
lv = L[L['mode'] == 'pixel'].groupby(['run', 'level']).crnl.median().unstack()
lv.to_csv(f'{out}/pixel_per_level_median.csv'); print(lv.round(2))
st = L[L['mode'] == 'star'].groupby(['run', 'level']).crnl.median().unstack()
print('star per level\n', st.round(2))
# pixel - star per level rms
q = L.pivot_table(index=['run', 'sca', 'level'], columns='mode', values='crnl').reset_index()
q['d'] = q.pixel - q.star
print('pixel-star per level: median / rms\n', q.groupby(['run', 'level']).d.agg(['median', 'std']).round(2))
