"""Money plot: does the sky step like the stars? new/old (roman_0104 time-dependent flats vs old one-flat
reduction), per filter vs time, EP3-EP4. Stars: new R0 - old R0 field trend. Sky: roman-phot
bkg_level_mjysr new/old per exposure x SCA, normalised to EP3 P1 per SCA, median over SCAs (16-84 % band).

python -I scripts/ice_reproc1043/plot_sky_vs_star_step.py NEW_ROOT OLD_ROOT NEW_R0 OLD_R0 OUT_PREFIX
"""
import glob
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
FILT = ['f062', 'f087', 'f106', 'f129', 'f146', 'f158', 'f184', 'f213']
T0 = 61311.2362                               # EP3 P1, MJD


def sky(root):
    r = []
    for f in glob.glob(f'{root}/010430[34]*/*_summary.csv'):
        d = pd.read_csv(f, usecols=['sca', 'bkg_level_mjysr'])
        lab = f.split('/')[-2]
        d['exp'], d['key'], d['filt'] = lab, 1000 * int(lab[5:7]) + int(lab[7:10]), lab[-4:]
        r.append(d)
    return pd.concat(r).set_index(['exp', 'sca'])


def trend(d):
    t = pd.read_csv(f'{d}/01043_aper_dumo_trend.csv').query('sca == 0 and cell_x == -1')
    return t.pivot_table(index='epoch_key', columns='filter', values='pct'), \
        t.groupby('epoch_key').mjd.first()


def main(new_root, old_root, new_r0, old_r0, out):
    n, o = sky(new_root), sky(old_root)
    j = n.join(o[['bkg_level_mjysr']], rsuffix='_o', how='inner').reset_index()
    j['r'] = j.bkg_level_mjysr / j.bkg_level_mjysr_o
    m = j.groupby(['filt', 'key', 'sca']).r.median().reset_index()
    ref = m[m.key == 3001].set_index(['filt', 'sca']).r
    m['step'] = 100 * (m.r / m.set_index(['filt', 'sca']).index.map(ref).values - 1)
    q = m.groupby(['filt', 'key']).step.agg(med='median', lo=lambda x: np.percentile(x, 16),
                                            hi=lambda x: np.percentile(x, 84)).reset_index()
    tn, mjd = trend(new_r0)
    to, _ = trend(old_r0)
    star = tn - to
    fig, axs = plt.subplots(4, 4, figsize=(13, 8.5), sharex=True,
                            gridspec_kw={'height_ratios': [3, 1.3, 3, 1.3]})
    rows = []
    for i, f in enumerate(FILT):
        a, b = axs[2 * (i // 4), i % 4], axs[2 * (i // 4) + 1, i % 4]
        g = q[q.filt == f].sort_values('key')
        g = g.assign(day=g.key.map(mjd) - T0).dropna(subset=['day'])
        s = star[f].reindex(g.key).values
        a.fill_between(g.day, g.lo, g.hi, color='C0', alpha=0.2, lw=0, label='sky, SCA 16–84 %')
        a.plot(g.day, g.med, 's-', ms=4, color='C0', label='sky (median SCA)')
        a.plot(g.day, s, 'o--', ms=3, color='C3', label='stars (field)')
        a.axhline(0, color='k', lw=0.5)
        a.set_title(f.upper())
        a.grid(alpha=0.3)
        d = s - g.med.values
        b.plot(g.day, d, 'o-', ms=3, color='k')
        b.axhline(0, color='k', lw=0.5)
        b.set_ylim(-1.5, 0.5)
        b.grid(alpha=0.3)
        rows.append({'filter': f.upper(), 'max_step_pct': np.nanmax(np.abs(g.med)),
                     'star_minus_sky_rms_pct': np.sqrt(np.nanmean(d ** 2)),
                     'star_minus_sky_last_pct': d[-1]})
    for k in (0, 2):
        axs[k, 0].set_ylabel('new / old − 1 (%)')
        axs[k + 1, 0].set_ylabel('stars − sky (%)')
    for b in axs[3]:
        b.set_xlabel('days since EP3 P1 (2026-09-28)')
    axs[0, 0].legend(fontsize=7)
    fig.suptitle('PID 1043, roman_0104 (time-dependent flats) vs old reduction: sky and stars step together')
    fig.tight_layout()
    fig.savefig(f'{out}.png', dpi=150)
    s = pd.DataFrame(rows).set_index('filter')
    s.to_csv(f'{out}_stats.csv')
    print(s.round(2).to_string())


if __name__ == '__main__':
    main(*sys.argv[1:6])
