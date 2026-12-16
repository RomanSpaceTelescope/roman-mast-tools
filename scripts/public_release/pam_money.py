"""PAM money plot: L4 − roman-phot (aperture) vs y on the SCA, without and
with the point-source pixel-area map, + within-SCA cell spread per filter.
Usage: python pam_money.py <pam_check root> <out.png>"""
import sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
root, out = sys.argv[1], sys.argv[2]
rd = lambda m, f: pd.read_csv(f'{root}/{m}/01043/analysis/l4_stats/l4_stats_{f}.csv')
m0, m1 = rd('nopam', 'matches'), rd('pam', 'matches')
fig, ax = plt.subplots(1, 3, figsize=(13, 4))
for a, m, title in ((ax[0], m0, 'without PAM (v0.9)'), (ax[1], m1, 'with PAM (1.0.0, default)')):
    g = m[(m.clean.astype(bool)) & (m['filter'] == 'F158')]
    for sca, c in zip((1, 10, 15), ('#1f5fa8', '#c2552a', '#3c8d3c')):
        s = g[g.sca == sca]
        bins = np.arange(0, 4089, 256)
        k = np.digitize(s.y, bins)
        med = [np.nanmedian(s.d_aper[k == i]) * 1000 for i in range(1, len(bins))]
        a.plot(s.y, s.d_aper * 1000, '.', ms=1, alpha=0.15, color=c)
        a.plot(bins[:-1] + 128, med, '-o', ms=3, color=c, label=f'WFI{sca:02d}')
    a.set_ylim(-40, 40); a.axhline(0, color='k', lw=0.5)
    a.set_xlabel('y on the SCA (pixels)'); a.set_title(f'F158: {title}')
ax[0].set_ylabel('L4 − roman-phot, aperture (mmag)'); ax[0].legend(loc='upper left', markerscale=2)
for mode, mk, lab in (('nopam', 's', 'without PAM'), ('pam', 'o', 'with PAM')):
    c = rd(mode, 'cells'); c = c[c.n >= 20]
    sd = c.groupby(['filter', 'sca'])['daper_median'].std() * 1000
    f = sorted(sd.index.get_level_values(0).unique(), key=lambda s: int(s[1:]))
    for i, fi in enumerate(f):
        v = sd.loc[fi].values
        ax[2].plot(np.full(len(v), i) + (-0.12 if mode == 'nopam' else 0.12), v, mk,
                   color='#888' if mode == 'nopam' else '#1f5fa8',
                   label=lab if i == 0 else None)
ax[2].set_xticks(range(len(f))); ax[2].set_xticklabels(f)
ax[2].set_ylabel('spread of 1024-px cell medians\nwithin an SCA (mmag)'); ax[2].set_ylim(0, 12)
ax[2].set_title('1043 EP6 P1, SCAs 1/10/15, all filters'); ax[2].legend()
fig.tight_layout(); fig.savefig(out, dpi=150)
print('wrote', out)
