"""Per standard: CALSPEC spectrum vs Roman photometry (F_nu), spectrum scaled by the median Roman/CALSPEC ratio.

python -I plot_seds.py DETECTIONS.csv CALSPEC_DIR OUT.png [dmag column: dmag_model|dmag_model_dumo]
"""
import os, sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.getcwd())
import standards as st, roman_ice
src, cdir, out = sys.argv[1:4]
col = sys.argv[4] if len(sys.argv) > 4 else 'dmag_model'
magcol = 'mag_psf_dumo' if col.endswith('dumo') else 'mag_ab'
d = pd.read_csv(src)
d = d[(d.table != 'none') & (d.exp_start >= '2026-10-01')].dropna(subset=[col])
d = d[d.dmag_model.abs() < 0.6]
FILT = st.FILTERS
cols = plt.get_cmap('turbo')(np.linspace(0.05, 0.95, 8))


def pivot(f):
    lam, s = roman_ice.throughput(f, 1)
    return np.sqrt(np.trapezoid(s * lam, lam) / np.trapezoid(s / lam, lam))


def smooth(lam, fnu, R=300):
    """Resample onto a log grid of resolution R (mean in each bin), in uJy."""
    edges = np.exp(np.arange(np.log(lam[0]), np.log(lam[-1]), 1 / R))
    idx = np.digitize(lam, edges)
    n = np.bincount(idx, minlength=len(edges) + 1)
    sm = np.bincount(idx, fnu, minlength=len(edges) + 1)
    ok = n > 0
    lc = np.bincount(idx, lam, minlength=len(edges) + 1)
    return lc[ok] / n[ok], sm[ok] / n[ok] * 1e29


piv = {f: pivot(f) for f in FILT}
names = [n for n in st.STANDARDS if n in set(d.standard)]
fig = plt.figure(figsize=(18, 5.2 * ((len(names) + 1) // 2)))
outer = fig.add_gridspec((len(names) + 1) // 2, 2, hspace=0.22, wspace=0.15, top=0.96)
for k, name in enumerate(names):
    r, c = divmod(k, 2)
    inner = outer[r, c].subgridspec(2, 1, height_ratios=[3, 1], hspace=0.05)
    ax = fig.add_subplot(inner[0]); rx = fig.add_subplot(inner[1], sharex=ax)
    sp = st.calspec_fnu(cdir, name)
    g = d[d.standard == name]
    # per filter: median over SCAs of the per-SCA median (exposures), spread over SCAs
    per = g.groupby(['filter', 'sca']).agg(m=(magcol, 'median'), dm=(col, 'median')).reset_index()
    ratio_all = np.median(10 ** (-0.4 * per.dm))
    to_uJy = 1e29
    for lab, (lam, fnu), sty in (('CALSPEC STIS/WFC3/NIC', sp['stis'], dict(color='0.25', lw=0.8)),
                                 ('CALSPEC model (R~300)', sp['model'], dict(color='tab:blue', lw=0.7, ls='--'))):
        m = (lam > 0.4) & (lam < 2.6)
        ax.plot(*smooth(lam[m], fnu[m]), label=lab, **sty)
    lam, fnu = sp['stis']; m = (lam > 0.4) & (lam < 2.6)
    sl, sf = smooth(lam[m], fnu[m])
    ax.plot(sl, sf * ratio_all, color='tab:red', lw=0.9, alpha=0.8,
            label=f'STIS × {ratio_all:.3f} (median Roman/CALSPEC)')
    for i, f in enumerate(FILT):
        p = per[per['filter'] == f]
        if not len(p):
            continue
        fl = 3631e6 * 10 ** (-0.4 * p.m.values)               # uJy per SCA
        syn = 3631e6 * 10 ** (-0.4 * (p.m.values - p.dm.values))
        lo, mid, hi = np.percentile(fl, [16, 50, 84])
        ax.errorbar(piv[f], mid, yerr=[[mid - lo], [hi - mid]], fmt='o', color=cols[i], ms=7, mec='k', zorder=5,
                    label=f if k == 0 else None)
        ax.plot(piv[f], np.median(syn), 's', mfc='none', mec=cols[i], ms=10, zorder=4)
        rr = fl / syn
        rx.plot(np.full(len(rr), piv[f]) + np.random.default_rng(i).uniform(-0.012, 0.012, len(rr)), rr, '.',
                color=cols[i], ms=4, alpha=0.6)
        q = np.percentile(rr, [16, 50, 84])
        rx.errorbar(piv[f], q[1], yerr=[[q[1] - q[0]], [q[2] - q[1]]], fmt='o', color=cols[i], mec='k', ms=7)
    rx.axhline(1, color='0.4', lw=0.8); rx.axhline(ratio_all, color='tab:red', lw=0.8, ls='--')
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(0.45, 2.5)
    ax.text(0.02, 0.06, f'{name}  ({st.STANDARDS[name][6]})', transform=ax.transAxes, fontweight='bold', fontsize=13)
    ax.set_ylabel(r'$F_\nu$ ($\mu$Jy)'); ax.grid(color='0.85', which='both', lw=0.5)
    plt.setp(ax.get_xticklabels(), visible=False)
    rx.set_ylabel('Roman / CALSPEC'); rx.set_ylim(0.85, 1.4); rx.grid(color='0.85', lw=0.5)
    rx.set_xticks([0.5, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0]); rx.set_xticklabels(['0.5', '0.6', '0.8', '1.0', '1.2', '1.5', '2.0'])
    rx.set_xlabel(r'$\lambda$ ($\mu$m)')
    # G stars peak at the top of the panel: legend in the empty lower right
    wd = 'WD' in st.STANDARDS[name][6]
    ax.legend(fontsize=8, ncol=2 if wd else 1, loc='upper right' if wd else 'lower right')
fig.suptitle(f'Roman ({magcol}; circles = median over SCAs, bars = 16-84 % over SCAs; open squares = synthetic '
             'CALSPEC through each SCA\'s throughput) vs CALSPEC', fontsize=12, y=0.975)
fig.savefig(out, dpi=100, bbox_inches='tight')
