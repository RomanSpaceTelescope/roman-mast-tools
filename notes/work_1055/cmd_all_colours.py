"""All six colours of F087/F146/F158/F213 vs F146 for the M13 SCA 2 clean stars against MIST v2.5 (12.6 Gyr, [Fe/H] -1.5,
[a/Fe] +0.4, (m-M)0 14.35, E(B-V) 0.02): ridge - isochrone per 0.5 mag, and the faint-MS colour offset vs distance from the centre.
python -I cmd_all_colours.py EXPORT.csv GROUPS.csv ISO_DIR OUT_PREFIX"""
import sys
import itertools
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, '/home/mrizzo/roman-mast-tools/notes/work_1055')
import importlib.util
spec = importlib.util.spec_from_file_location('iso', '/home/mrizzo/roman-mast-tools/notes/work_1055/plot_cmd_isochrone.py')

src, groups, isod, pre = sys.argv[1:5]
DM, AV = 14.35, 3.1 * 0.02
AF = {'f087': 0.40, 'f146': 0.18, 'f158': 0.16, 'f213': 0.10}
F = ('f087', 'f146', 'f158', 'f213')
RA0, DE0 = 250.42346, 36.46131


def read_iso(path):
    cols, blocks, cur = None, [], []
    for line in open(path):
        if line.startswith('# EEP'):
            cols = line[1:].split()
            if cur:
                blocks.append(cur); cur = []
        elif not line.startswith('#') and line.strip():
            cur.append([float(v) for v in line.split()])
    blocks.append(cur)
    return [pd.DataFrame(b, columns=cols) for b in blocks if b]


iso = min(read_iso(f'{isod}/feh_m150_afe_p4_vvcrit0.0_full.iso.Roman'),
          key=lambda d: abs(d.log10_isochrone_age_yr.iat[0] - np.log10(12.5e9)))
iso = iso[iso.phase.isin([0, 2])]
im = {f: iso[f'Roman_{f.upper()}'].to_numpy() + AV * AF[f] for f in F}
iy = im['f146'] + DM
e = pd.read_csv(src, low_memory=False)
g = pd.read_csv(groups)[['roman_source_id', 'group']]
e = e[e.target_id.isna()].merge(g, on='roman_source_id')
e['r'] = np.hypot((e.ra - RA0) * np.cos(np.radians(DE0)), e.dec - DE0) * 3600
seq = e.group.isin(['main sequence', 'turnoff', 'subgiant branch', 'red giant branch'])
to = np.argmin(np.where(iy < 21, im['f087'] - im['f213'], 9))
pairs = list(itertools.combinations(F, 2))
fig, axs = plt.subplots(2, 3, figsize=(16, 11), facecolor='white')
rows, rad = [], []
for ax, (a, b) in zip(axs.flat, pairs):
    c = e[f'{a}_mag'] - e[f'{b}_mag']
    ic = im[a] - im[b]
    ax.scatter(c, e.f146_mag, s=0.3, c='0.25', alpha=0.4, lw=0, rasterized=True)
    ax.plot(ic, iy, color='#d62728', lw=1.4, label='MIST 12.6 Gyr, [Fe/H] −1.5')
    for lo in np.arange(16.0, 24.0, 0.5):
        s = seq & (e.f146_mag >= lo) & (e.f146_mag < lo + 0.5)
        if s.sum() < 30:
            continue
        m0 = lo + 0.25
        br = slice(0, to + 1) if m0 > iy[to] else slice(to, None)
        o = np.argsort(iy[br])
        xi = np.interp(m0, iy[br][o], ic[br][o], left=np.nan, right=np.nan)
        rows.append(dict(colour=f'{a}-{b}', f146=m0, ridge=c[s].median(), iso=xi, diff=c[s].median() - xi, n=int(s.sum())))
    # radial trend of the faint MS (F146 20.8-23.2), relative to the MS ridge in 0.25 mag bins
    ms = (e.group == 'main sequence') & (e.f146_mag > 20.8) & (e.f146_mag < 23.2)
    rid = c[ms].groupby(np.floor(e.f146_mag[ms] / 0.25)).median()
    dd = (c - rid.reindex(np.floor(e.f146_mag / 0.25)).values)[ms]
    t = dd.groupby(pd.cut(e.r[ms], [0, 90, 120, 150, 200, 300, 600]), observed=True).median()
    rad.append(pd.Series(t.values, index=[str(i) for i in t.index], name=f'{a}-{b}'))
    lo_, hi_ = np.nanpercentile(c[seq], [0.2, 99.8])
    ax.set_xlim(min(lo_, np.nanmin(ic[iy < 24.5])) - 0.1, hi_ + 0.15)
    ax.set_ylim(24.6, 14.5)
    ax.set_xlabel(f'{a.upper()} − {b.upper()} (AB)'); ax.set_ylabel('F146 (AB)'); ax.grid(alpha=0.25)
    ax.legend(fontsize=7, loc='lower left')
fig.suptitle('M13 (1055) SCA 2 clean stars vs MIST v2.5 Roman, (m−M)0 = 14.35, E(B−V) = 0.02, no fit', fontsize=10)
fig.tight_layout()
for ext in ('png', 'pdf'):
    fig.savefig(f'{pre}_cmd_all_colours_isochrone.{ext}', dpi=130, facecolor='white')
r = pd.DataFrame(rows)
r.to_csv(f'{pre}_ridge_minus_isochrone.csv', index=False)
pd.set_option('display.width', 200)
print('ridge - isochrone colour (mag), by F146:')
print(r.pivot(index='f146', columns='colour', values='diff').round(3).to_string())
print('\nfaint-MS colour offset vs radius (arcsec), relative to the MS ridge:')
print(pd.concat(rad, axis=1).T.round(3).to_string())
