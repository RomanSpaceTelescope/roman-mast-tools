"""Group CMD (plot_cmd_groups.py output) with MIST v2.5 Roman isochrones overlaid.
MIST: AB mags, [a/Fe] = +0.4, v/vcrit = 0. Shifts: distance modulus DM, extinction A_f = Av * AF[f] (Cardelli-like ratios
at the WFI pivots; Av = 3.1 E(B-V)). Phases: 0 MS, 2 RGB, 3 core-He burning (one mass per age: no HB mass-loss spread), 4 E-AGB.
python -I plot_cmd_isochrone.py EXPORT.csv GROUPS.csv ISO_DIR OUT_PREFIX"""
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

src, groups, isod, pre = sys.argv[1:5]
DM, EBV = 14.35, 0.02            # M13: Baumgardt & Vasiliev 2021 distance 7.42 kpc; Harris E(B-V)
AV = 3.1 * EBV
AF = {'F087': 0.40, 'F146': 0.18, 'F213': 0.10}    # A_lambda / A_V near the pivots (CCM89, approx.)
AGES = (11.0, 12.5, 14.0)
FEH = {'m150': -1.50, 'm175': -1.75, 'm125': -1.25}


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


def at_age(isos, gyr):
    la = np.log10(gyr * 1e9)
    return min(isos, key=lambda d: abs(d.log10_isochrone_age_yr.iat[0] - la))


def cmd(d):
    x = (d.Roman_F087 + AV * AF['F087']) - (d.Roman_F213 + AV * AF['F213'])
    y = d.Roman_F146 + DM + AV * AF['F146']
    return x.to_numpy(), y.to_numpy()


e = pd.read_csv(src, low_memory=False)
g = pd.read_csv(groups)
STYLE = {'main sequence': '#9db4d8', 'turnoff': '#efc0a0', 'subgiant branch': '#a8d3b0', 'red giant branch': '#e2a5a7',
         'AGB candidates': '#b9b0d8', 'blue stragglers': '#8adbe6', 'horizontal branch': '#8c9fe0',
         'binary / red of MS': '#c9bcae', 'other': '#dddddd'}
fig, axs = plt.subplots(1, 2, figsize=(15, 10), facecolor='white', gridspec_kw=dict(width_ratios=[1.25, 1]))
for ax in axs:
    for name, col in STYLE.items():
        k = g[g.group == name]
        ax.scatter(k.f087_f213, k.f146_mag, s=0.6 if len(k) > 5000 else 3, c=col, lw=0, rasterized=True,
                   label=f'{name} ({len(k):,})' if ax is axs[0] else None)
cols = {11.0: '#1b9e77', 12.5: '#d62728', 14.0: '#7570b3'}
for tag, ls in (('m150', '-'), ('m175', '--')):
    isos = read_iso(f'{isod}/feh_{tag}_afe_p4_vvcrit0.0_full.iso.Roman')
    for age in AGES:
        if tag == 'm175' and age != 12.5:
            continue
        d = at_age(isos, age)
        a = 10 ** (d.log10_isochrone_age_yr.iat[0] - 9)
        for ax in axs:
            for ph, lw in ((0, 1.6), (2, 1.6), (4, 1.0)):
                s = d.phase.isin([ph] if ph else [-1, 0]) if ph != 0 else d.phase == 0
                x, y = cmd(d[s])
                ax.plot(x, y, color=cols[age], ls=ls, lw=lw,
                        label=(f'MIST [Fe/H] {FEH[tag]:+.2f}, {a:.1f} Gyr' if (ph == 0 and ax is axs[0]) else None))
            x, y = cmd(d[d.phase == 3])
            ax.plot(x, y, color=cols[age], ls=':', lw=2.0,
                    label=(f'  core-He burning (one mass)' if (ax is axs[0] and tag == 'm150' and age == 12.5) else None))
ax0, ax1 = axs
ax0.set_xlim(-2.05, 1.05); ax0.set_ylim(24.6, 13.5)
ax1.set_xlim(-1.0, 0.0); ax1.set_ylim(21.0, 15.5)
for ax in axs:
    ax.set_xlabel('F087 − F213 (AB)'); ax.set_ylabel('F146 (AB)'); ax.grid(alpha=0.25)
ax0.legend(fontsize=7, loc='lower left', framealpha=0.9, markerscale=4)
ax0.set_title('M13 (1055) SCA 2: clean stars by group + MIST v2.5 Roman isochrones', fontsize=10)
ax1.set_title('zoom: turnoff, subgiant and giant branches', fontsize=10)
fig.suptitle(f'isochrones shifted by (m−M)0 = {DM}, E(B−V) = {EBV} ([α/Fe] = +0.4; solid MS/RGB, thin E-AGB, '
             'dotted core-He burning)', fontsize=9)
fig.tight_layout()
for ext in ('png', 'pdf'):
    fig.savefig(f'{pre}_cmd_isochrone_f146_vs_f087-f213.{ext}', dpi=150, facecolor='white')

# how well does it fit? ridge (MS + SGB + RGB stars) vs the 12.5 Gyr [Fe/H] -1.5 isochrone, colour difference at fixed F146
d = at_age(read_iso(f'{isod}/feh_m150_afe_p4_vvcrit0.0_full.iso.Roman'), 12.5)
seq = g[g.group.isin(['main sequence', 'turnoff', 'subgiant branch', 'red giant branch'])]
b = np.arange(16.0, 23.75, 0.5)
x, y = cmd(d[d.phase.isin([0, 2])])
to = np.argmin(np.where(y < 21, x, 9))            # isochrone turnoff
print(f'isochrone turnoff (12.5 Gyr, -1.5): F146 {y[to]:.2f}, colour {x[to]:.2f}')
print(' F146  ridge  iso   ridge-iso')
for lo in b:
    s = (seq.f146_mag >= lo) & (seq.f146_mag < lo + 0.5)
    if s.sum() < 30:
        continue
    r = seq.f087_f213[s].median()
    br = slice(0, to + 1) if lo + 0.25 > y[to] else slice(to, None)   # MS below the turnoff, RGB above
    xx, yy = x[br], y[br]
    o = np.argsort(yy)
    xi = np.interp(lo + 0.25, yy[o], xx[o], left=np.nan, right=np.nan)
    print(f'{lo + 0.25:5.2f}  {r:6.3f} {xi:6.3f}  {r - xi:+.3f}')
