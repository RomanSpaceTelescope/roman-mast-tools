"""Run-for-record money plot, LOLO CRNL (program 1024, F106, dumo, star mode, 3 px aperture).
(a) focal plane: CRNL at LED 1200 (the level where passes 27 and 34 agree), mean of all 8 lamp-on exposures
(b) median CRNL per level, every exposure a point: the pass-to-pass systematic
(c) pass 27 residual after the per-level fit, one line per SCA (faint third = 0)
(d) aperture 1 / 3 / 5 px flux change vs star flux: light moving in the core vs net flux change
(e) scatter budget: formal / exposure / pointing / pass
(f) pass 27 all filters: residual shape per filter + injected power law
inputs: per-exposure table (perexp_compare.py), scatter_budget.csv, phot_sensitivity.csv, pass 27 dumo run.
usage: python run_for_record.py PEREXP_DIR PHOTSENS_CSV RUN27 OUT_PNG ALLFILT_RESID_CSV INJECT_CURVES_CSV"""
import json, glob, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import matplotlib.patches as mp
from matplotlib.colors import Normalize
sys.path.insert(0, '.')
from roman_phot import _WFI_SCA_LAYOUT
pe, ps_csv, run27, out, allf_csv, inj_csv = sys.argv[1:7]
D = pd.read_csv(f'{pe}/perexp_crnl.csv'); B = pd.read_csv(f'{pe}/scatter_budget.csv'); PS = pd.read_csv(ps_csv)
COL = {300: '#4c72b0', 600: '#dd8452', 1200: '#55a868', 3000: '#8172b2'}
FLAG = (17, 18, 8)
fig = plt.figure(figsize=(21, 12.5))
gs = fig.add_gridspec(2, 3, hspace=.32, wspace=.22)

# (a) focal plane at LED 1200: equal weight per pass, error = stat ⊕ half the pass difference
ax = fig.add_subplot(gs[0, 0]); q = D[D.counts == 1200]
a27 = q[q.passn == 27].groupby('sca').crnl.agg(['mean', 'std', 'count']); a34 = q[q.passn == 34].groupby('sca').crnl.agg(['mean', 'std', 'count'])
A = pd.DataFrame({'p27': a27['mean'], 'e27': a27['std'] / np.sqrt(a27['count']), 'p34': a34['mean'], 'e34': a34['std'] / np.sqrt(a34['count'])})
A['mean'] = (A.p27 + A.p34) / 2; A['sys'] = (A.p27 - A.p34).abs() / 2; A['stat'] = .5 * np.hypot(A.e27, A.e34)
A['tot'] = np.hypot(A.stat, A.sys); A['sig'] = A['mean'] / A.tot
A.round(3).to_csv(out.replace('.png', '_led1200_per_sca.csv'))
vmax = 3; norm, cmap = Normalize(-vmax, vmax), plt.cm.RdBu_r
for sca, (cx, cy, _) in _WFI_SCA_LAYOUT.items():
    r = A.loc[sca]; sg = abs(r.sig)
    ax.add_patch(mp.Rectangle((cx - 20, cy - 20), 40, 40, fc=cmap(norm(r['mean'])), ec='k', lw=.8))
    ax.text(cx, cy + 10, f'SCA {sca:02d}', ha='center', fontsize=7.5, weight='bold')
    ax.text(cx, cy + 0, f"{r['mean']:+.2f}", ha='center', fontsize=9.5)
    ax.text(cx, cy - 9, f"±{r.tot:.2f}", ha='center', fontsize=6.5)
    ax.text(cx, cy - 17, f"{r.sig:+.1f}σ", ha='center', fontsize=6.5)
xs = [p[0] for p in _WFI_SCA_LAYOUT.values()]; ys = [p[1] for p in _WFI_SCA_LAYOUT.values()]
ax.set_xlim(max(xs) + 40, min(xs) - 40); ax.set_ylim(min(ys) - 40, max(ys) + 40); ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([])
fig.colorbar(plt.cm.ScalarMappable(norm, cmap), ax=ax, shrink=.7, label='CRNL (% per 4.4 dex)')
ax.set_title(f"(a) CRNL per SCA at LED 1200 (passes agree in the median)\n"
             f"pass 27 and pass 34 weighted equally; error = stat ⊕ ½|27 − 34|\n"
             f"(median {A.stat.median():.2f} ⊕ {A.sys.median():.2f})\nmedian over SCAs {A['mean'].median():+.2f}", fontsize=10, loc='left')

# (b) median per level, each exposure
ax = fig.add_subplot(gs[0, 1])
lv = sorted(D.counts.unique()); xpos = {c: i for i, c in enumerate(lv)}
for (pn, pt, e), g in D.groupby(['passn', 'pointing', 'exp']):
    m = g.groupby('counts').crnl.median()
    x = np.array([xpos[c] for c in m.index]) + (-.2 if pn == 27 else .05 + .05 * (pt - 1)) + .02 * (e - 1)
    ax.plot(x, m.values, 'o' if pn == 27 else 's', ms=7, c='#c0392b' if pn == 27 else '#2471a3', mfc='none' if pn == 34 else None,
            label=('pass 27: field l = 73°, b = +9°, 145 s, 2 exposures' if pn == 27 else 'pass 34: field l = 272°, b = −39°, 47 s, 6 exposures (3 pointings)') if (pt, e) == (1, 1) else None)
for c in lv:
    b = B[B.counts == c].iloc[0]
    if np.isfinite(b.get('pass27_minus_34_median', np.nan)):
        ax.annotate(f"Δ(27−34) = {b.pass27_minus_34_median:+.1f}", (xpos[c], 1.2), ha='center', fontsize=9)
ax.axhline(0, c='k', lw=.6); ax.set_xticks(range(len(lv))); ax.set_xticklabels([f'LED {c}' for c in lv])
ax.set_ylabel('median CRNL over 18 SCAs (% per 4.4 dex)'); ax.set_ylim(-6.5, 2); ax.legend(fontsize=9, loc='lower right')
ax.set_title('(b) exposures within a pass agree; the two passes disagree at LED ≤ 600\n(one point per lamp-on exposure; the passes differ in field, exposure time and visit)', fontsize=10)

# (c) pass 27 residual after per-level fit, per SCA
ax = fig.add_subplot(gs[0, 2]); e = np.geomspace(3, 2500, 16); xc = np.sqrt(e[:-1] * e[1:])
allr = {}
for f in sorted(glob.glob(f'{run27}/*f106/sca_*/dumo/fit.json')):
    d = json.load(open(f)); s = pd.read_csv(f.rsplit('/', 1)[0] + '/stars.csv'); s = s[s.kept_joint == 1]
    for i, l in enumerate(d['levels']):
        t = s[s.level == i]; r = 100 * (t.delta_sum - t.model_sum) / t.pedestal_sum
        fa = t.flux_off < t.flux_off.quantile(1 / 3); r = r - np.median(r[fa])
        m = [np.median(r[(t.flux_off >= lo) & (t.flux_off < hi)]) if ((t.flux_off >= lo) & (t.flux_off < hi)).sum() >= 15 else np.nan
             for lo, hi in zip(e[:-1], e[1:])]
        ax.plot(xc, m, '-', c=COL[l['counts']], lw=.6, alpha=.45)
        allr.setdefault(l['counts'], []).append(pd.DataFrame({'F': t.flux_off.values, 'r': r.values}))
for c, L in allr.items():
    g = pd.concat(L); m = [g.r[(g.F >= lo) & (g.F < hi)].median() for lo, hi in zip(e[:-1], e[1:])]
    ax.plot(xc, m, 'o-', c=COL[c], lw=2.2, ms=5, label=f'LED {c}: median of 18 SCAs')
ax.axhline(0, c='k', lw=.6); ax.set_xscale('log'); ax.set_ylim(-.12, .2); ax.legend(fontsize=9, loc='upper left')
ax.set_xlabel('lamp-off aperture flux F (DN/s, r = 3 px)'); ax.set_ylabel('(Δ − CRNL model) / ΣP, %')
ax.set_title('(c) pass 27: residual after the per-level power-law fit (thin = one SCA)\neach SCA and level set to 0 on its faintest third of stars (F ≲ 10 DN/s);\nLED 300 shape is the same on all 18 SCAs and in all 7 filters (panel f)', fontsize=10)

# (d) aperture size
ax = fig.add_subplot(gs[1, 0]); xx = np.sqrt(PS.F_lo * PS.F_hi)
for c in (300, 600):
    q = PS[PS.counts == c]; x = np.sqrt(q.F_lo * q.F_hi)
    for r, st in ((1, ':'), (3, '-'), (5, '--')):
        ax.errorbar(x, q[f'ap{r}'], q[f'ap{r}_err'], fmt='o' + st, c=COL[c], ms=4, lw=1.6 if r == 3 else 1,
                    label=f'LED {c}, r = {r} px')
ax.axhline(0, c='k', lw=.6); ax.set_xscale('log'); ax.set_ylim(-1.45, .35); ax.legend(fontsize=8, ncol=2, loc='lower right')
ax.set_xlabel('lamp-off aperture flux F (DN/s)'); ax.set_ylabel('lamp-on / lamp-off − 1, % of star flux')
ax.set_title('(d) pass 27, aperture photometry vs aperture radius\nr = 1 px sees light moving out of the peak pixel (−0.35 % at LED 600);\nr = 3 and 5 px agree: what remains is a net flux change, not aperture loss\n(faint end F < 100 also biased low by selection on the lamp-off image)', fontsize=10)

# (e) scatter budget
ax = fig.add_subplot(gs[1, 1]); x = np.arange(len(B)); w = .15
items = [('formal_err', 'formal fit error (median, one exposure)', '#bbbbbb'), ('exposure_rms_p27', 'exposure-to-exposure, pass 27', '#c0392b'),
         ('exposure_rms_p34', 'exposure-to-exposure, pass 34', '#2471a3'), ('pointing_rms_p34', 'pointing-to-pointing, pass 34', '#76b7e5')]
for i, (col, lab, cc) in enumerate(items):
    ax.bar(x + (i - 2) * w, B[col], w, color=cc, label=lab)
off = B.get('pass27_minus_34_median', pd.Series(np.nan, index=B.index)).abs()
ax.bar(x + 2 * w, off, w, color='k', label='|pass 27 − pass 34| (median offset): field + exposure time + visit')
for xi, v in zip(x, off):
    if np.isfinite(v): ax.text(xi + 2 * w, v + .08, f'{v:.1f}', ha='center', fontsize=9)
ax.set_xticks(x); ax.set_xticklabels([f'LED {c}' for c in B.counts]); ax.set_ylabel('% per 4.4 dex')
ax.set_ylim(0, 6.2); ax.legend(fontsize=8, loc='upper right'); ax.set_title('(e) where the CRNL uncertainty comes from (per SCA)\nwithin a visit ≈ formal error; between passes up to 20× larger\n(the passes differ in field, exposure time and visit)', fontsize=10)

# (f) pass 27, all 7 filters (one LED each, P ≈ 30 DN/s): the same residual shape; grey = injected pure power law
ax = fig.add_subplot(gs[1, 2])
RES = pd.read_csv(allf_csv); INJ = pd.read_csv(inj_csv, index_col=0)
PIV = {'F062': .620, 'F087': .869, 'F106': 1.060, 'F129': 1.293, 'F146': 1.464, 'F158': 1.577, 'F184': 1.842}
LED = {'F062': 1, 'F087': 2, 'F106': 3, 'F129': 4, 'F146': 3, 'F158': 5, 'F184': 6}
FC = dict(zip(PIV, plt.cm.turbo(np.linspace(.05, .95, len(PIV)))))
for f in PIV:
    q = RES[RES['filter'] == f]
    ax.plot(q.F, q.resid, 'o-', color=FC[f], lw=2.4 if f == 'F106' else 1.5, ms=3.5, label=f'{f} (LED {LED[f]})')
ax.fill_between(INJ.index, INJ['inj_noisy a=0.999'] - .005, INJ['inj_noisy a=0.999'] + .005, color='0.75', alpha=.6,
                label='pure power law injected\ninto the F106 stamps, refitted')
ax.axhline(0, c='k', lw=.6); ax.set_xscale('log'); ax.set_ylim(-.12, .2); ax.legend(fontsize=8, ncol=2, loc='upper left')
ax.set_xlabel('lamp-off aperture flux F (DN/s, r = 3 px)'); ax.set_ylabel('(Δ − CRNL model) / ΣP, %  (median of 18 SCAs)')
ax.set_title('(f) pass 27, 7 filters = 7 visits, 6 LEDs, all at pedestal ≈ 30 DN/s:\n'
             'the same dip in every one → set by the pedestal level, not the visit or wavelength;\n'
             'the fit returns a pure power law flat (grey): the dip is in the detector response', fontsize=10)
fig.suptitle('Roman WFI count-rate non-linearity (CRNL) from lamp-on / lamp-off, program 1024 passes 27 + 34, F106, '
             'dumo ramp fit, star mode (3 px aperture)', fontsize=14)
fig.savefig(out, dpi=130, bbox_inches='tight'); print(out)
# companion table
t = D.groupby(['sca', 'counts', 'passn']).crnl.agg(['mean', 'std', 'count']).round(3)
t.to_csv(out.replace('.png', '_per_sca.csv')); print(t.unstack(['counts', 'passn'])['mean'].round(2).to_string())
