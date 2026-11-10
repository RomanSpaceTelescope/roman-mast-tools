"""ePSF FWHM (roman-phot summary `epsf_fwhm`, native px) per SCA and filter, programs 1012 and 1015."""
import glob, os, sys
import pandas as pd, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

root = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo'
out = sys.argv[1] if len(sys.argv) > 1 else root + '/analysis/epsf_fwhm'
os.makedirs(out, exist_ok=True)
G = os.path.exists(f'{out}/epsf_fwhm_gauss_all.csv')
rows = []
for prog in ('01012', '01015'):
    for f in glob.glob(f'{root}/{prog}/exposures/*/*_summary.csv'):
        d = pd.read_csv(f, usecols=['sca', 'epsf_fwhm'])
        d['filter'] = f.split('_')[-2].upper(); d['program'] = prog[1:]
        d['exp'] = os.path.basename(os.path.dirname(f))
        rows.append(d)
df = pd.concat(rows).dropna(subset=['epsf_fwhm'])
if G:  # Gaussian-fit FWHM (gauss_fwhm.py) replaces the half-max-area one
    df = pd.read_csv(f'{out}/epsf_fwhm_gauss_all.csv', dtype={'program': str})
    df['epsf_fwhm'] = df['fwhm_gauss']
df = df[df['filter'].str.startswith('F')]
df.to_csv(f'{out}/epsf_fwhm_all.csv', index=False)
g = df.groupby(['program', 'filter', 'sca'])['epsf_fwhm'].agg(['median', 'std', 'count']).reset_index()
g.to_csv(f'{out}/epsf_fwhm_median.csv', index=False)
print(g.groupby(['program', 'filter'])['count'].sum())

sp = f'{out}/stpsf_fwhm_gauss.csv' if G else f'{out}/stpsf_fwhm.csv'
st = pd.read_csv(sp) if os.path.exists(sp) else None
if st is not None and 'fwhm_gauss' in st: st['fwhm_pix'] = st['fwhm_gauss']
allf = sorted(g['filter'].unique(), key=lambda s: int(s[1:]))
fcol = dict(zip(allf, plt.cm.turbo(np.linspace(0.1, 0.9, len(allf)))))
progs = sorted(g.program.unique())
fig, axes = plt.subplots(len(progs), 1, figsize=(9, 4 * len(progs)), sharex=True, squeeze=False)
for ax, p in zip(axes[:, 0], progs):
    filts = sorted(g[g.program == p]['filter'].unique(), key=lambda s: int(s[1:]))
    for f in filts:
        c = fcol[f]
        s = g[(g.program == p) & (g['filter'] == f)]
        ax.errorbar(s.sca, s['median'], yerr=s['std'].fillna(0), marker='o', ms=4, lw=1, capsize=2, color=c, label=f)
        if st is not None:
            t = st[st['filter'] == f].sort_values('sca')
            ax.plot(t.sca, t.fwhm_pix, ls='--', marker='s', ms=3, mfc='none', lw=1, color=c,
                    label=f'{f} STPSF')
    ax.set_title(f'Program {p}'); ax.set_ylabel(('Gaussian-fit ' if G else '') + 'ePSF FWHM (native px)'); ax.grid(alpha=.3)
    ax.legend(ncol=4, fontsize=8)
    sec = ax.secondary_yaxis('right', functions=(lambda x: x * 0.11, lambda x: x / 0.11))
    sec.set_ylabel('ePSF FWHM (arcsec, 0.11"/px)')
axes[-1, 0].set_xlabel('SCA'); axes[-1, 0].set_xticks(range(1, 19))
fig.tight_layout(); fig.savefig(f'{out}/epsf_fwhm_1012_1015' + ('_gauss' if G else '') + '.png', dpi=150)
