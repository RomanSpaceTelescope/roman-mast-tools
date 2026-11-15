"""Clean k calibration on 11 UMi alone (1028 EP14 P17 SCA 1, F129, 24 exposures) from its trace table.
Per exposure x arm: edges from a robust (soft-L1) fit
of a sloped box with Gaussian-blurred edges, so narrow spikes/dips (bad pixels, neighbours) barely pull it. k = r_edge / lambda_edge (F129 half-max edges); error = scatter over exposures."""
import sys, os, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
run, out = sys.argv[1], sys.argv[2]
t = pd.read_csv(f'{run}/traces/grating_traces_F129.csv.gz')
t = t[t.n_sat > 20000]
d = pd.read_csv(f'{run}/grating_dispersion.csv'); LO, HI = d.lam_lo_um.iloc[0], d.lam_hi_um.iloc[0]

from scipy.optimize import least_squares
from scipy.special import erf
def model(p, r):
    base, amp, a, b, sig, slope = p
    m = .5*(a + b)
    return base + amp*(1 + slope*(r - m)/(b - a)) * .5*(erf((r - a)/(np.sqrt(2)*sig)) - erf((r - b)/(np.sqrt(2)*sig)))
def edges(r, f, a0, b0):
    """Robust (soft-L1) fit of a sloped box with Gaussian-blurred edges; edges a, b = half level points."""
    ok = np.isfinite(f); r, f = r[ok], f[ok]
    w = b0 - a0; inb = (r > a0 + .1*w) & (r < b0 - .1*w)
    sc = 1.4826*np.nanmedian(np.abs(np.diff(f)))/np.sqrt(2)          # point-to-point noise
    p0 = [0, np.nanmedian(f[inb]), a0, b0, 1.5, -.3]
    res = least_squares(lambda p: (model(p, r) - f)/sc, p0, loss='soft_l1', f_scale=2,
                        bounds=([-np.inf, 0, a0 - .1*w, b0 - .1*w, .3, -2], [np.inf, np.inf, a0 + .1*w, b0 + .1*w, 15, 2]))
    return res.x[2], res.x[3], res.x[1], res.x
rows = []; prof = {}
for feat, arms in [('A', ['A1', 'A2']), ('B', ['B1', 'B2'])]:
    s = t[t.feature == feat]; a0, b0 = s[s.in_band == 1].r_px.min(), s[s.in_band == 1].r_px.max()
    for arm in arms:
        sa = s[s.arm == arm]
        P = sa.pivot_table(index='label', columns='r_px', values='flux'); prof[arm] = P
        for lab, f in P.iterrows():
            ra, rb, amp, px = edges(P.columns.to_numpy(float), f.to_numpy(float), a0, b0)
            rows.append(dict(feature=feat, arm=arm, label=lab, r_blue=ra, r_red=rb, level=amp, edge_sigma=px[4], slope=px[5]))
e = pd.DataFrame(rows); e['k_blue'] = e.r_blue / LO; e['k_red'] = e.r_red / HI
e.to_csv(out + '_edges.csv', index=False)
summ = []
for feat, g in e.groupby('feature'):
    n = g.label.nunique()
    for c in ['r_blue', 'r_red', 'k_blue', 'k_red', 'level', 'edge_sigma', 'slope']:
        v = g.groupby('label')[c].mean()          # both arms averaged per exposure: exposures independent
        summ.append(dict(feature=feat, q=c, value=v.mean(), err=v.std()/np.sqrt(len(v)), scatter=v.std(), n_exp=len(v)))
S = pd.DataFrame(summ); S.to_csv(out + '_summary.csv', index=False); print(S.round(4).to_string(index=False))
arm_diff = e.groupby(['feature', 'arm'])[['r_blue', 'r_red']].mean(); print(arm_diff.round(2))
val = lambda f, q: S[(S.feature == f) & (S.q == q)].iloc[0]
kA = np.mean([val('A', 'k_blue').value, val('A', 'k_red').value]); kB = np.mean([val('B', 'k_blue').value, val('B', 'k_red').value])

# K4 III template (IRTF HD 207991; 11 UMi itself has no 1.1-1.5 um spectrum), as roman-grating-spec models it:
# F_lambda x lambda (photons) x lambda^-2 (efficiency) x F129 throughput (SCA 1), blurred by the fitted edge sigma
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../../..'))
import roman_grating_spec as rgs
TL, TF, _ = rgs.load_template(irtf='K4-III_HD207991', cache_dir=os.environ.get('ROMAN_GRATING_TEMPLATES', os.path.expanduser('~/.cache/roman-grating-spec')))
TELL = rgs.parse_ranges(rgs.TELLURIC_DEFAULT)
tmpl = {}
for feat, arms, k in [('A', ['A1', 'A2'], None), ('B', ['B1', 'B2'], None)]:
    k = kA if feat == 'A' else kB
    r = prof[arms[0]].columns.to_numpy(float); lam = r / k
    y = np.nanmedian(np.vstack([prof[a].reindex(columns=r).values for a in arms]), 0)
    sig = val(feat, 'edge_sigma').value / k
    ib = (lam > LO + .01) & (lam < HI - .01)
    m0 = rgs.model_trace(lam, TL, TF, 'F129', 1, -2.0, sig); a0 = rgs.fit_scale(y, m0, ib)
    clean = ib.copy()
    for lo_, hi_ in TELL: clean &= ~((lam > lo_) & (lam < hi_))
    dp, dpe = rgs.powerlaw_index(lam, y / (a0 * m0), clean)
    m1 = rgs.model_trace(lam, TL, TF, 'F129', 1, -2.0 + dp, sig); a1 = rgs.fit_scale(y, m1, ib)
    tmpl[feat] = (r, a0 * m0, a1 * m1, dp, dpe)
    print(f'{feat}: data / (K4 III x lambda^-2) ~ lambda^{dp:.2f} +- {dpe:.2f}')

fig = plt.figure(figsize=(15, 9)); gs = fig.add_gridspec(2, 3, width_ratios=[1.25, 1.25, 1])
for i, (feat, arms, k) in enumerate([('A', ['A1', 'A2'], kA), ('B', ['B1', 'B2'], kB)]):
    ax = fig.add_subplot(gs[i, 0:2])
    for arm, col in zip(arms, ['C0', 'C3']):
        P = prof[arm]; r = P.columns.to_numpy(float)
        for _, f in P.iterrows(): ax.plot(r, f.values, color=col, lw=.3, alpha=.25)
        ax.plot(r, np.nanmedian(P.values, 0), color=col, lw=1.6, label=f'{arm}: median of {len(P)} exposures')
    for q, ls in [('r_blue', '--'), ('r_red', '--')]:
        v = val(feat, q); ax.axvline(v.value, color='k', ls=ls, lw=.8)
        ax.text(v.value, ax.get_ylim()[1] if False else 0, f' {v.value:.2f}±{v.err:.2f}', rotation=90, va='bottom', fontsize=8)
    r_, m0_, m1_, dp_, dpe_ = tmpl[feat]
    ax.plot(r_, m0_, color='k', lw=1.3, ls='--', label='K4 III (IRTF HD 207991) × λ × λ$^{-2}$ × F129')
    ax.plot(r_, m1_, color='k', lw=1.3, label=f'same × λ$^{{{dp_:.2f}\\pm{dpe_:.2f}}}$ (fitted)')
    for lo_, hi_ in TELL:
        if lo_ * k < r_.max() and hi_ * k > r_.min(): ax.axvspan(lo_ * k, hi_ * k, color='grey', alpha=.12, lw=0)
    ax.axhline(0, color='grey', lw=.5); ax.set_xlabel('r from the star (px)'); ax.set_ylabel('strip flux (DN/s per radial px)')
    sec = ax.secondary_xaxis('top', functions=(lambda x, k=k: x / k, lambda l, k=k: l * k)); sec.set_xlabel(f'λ = r / k  (µm, k = {k:.1f} px/µm)')
    lev = val(feat, 'level').value; ax.set_ylim(-0.35*lev, 1.8*lev)
    ax.set_title(f'feature {feat}: F129 half-max band {LO}-{HI} µm, fitted edges (dashed); grey = template telluric gap', fontsize=10)
    ax.legend(loc='upper right', fontsize=8)
ax = fig.add_subplot(gs[0, 2]); lam = np.linspace(0, 1.6, 10)
for feat, col, k in [('A', 'C0', kA), ('B', 'C3', kB)]:
    for q, lm, mk in [('r_blue', LO, 'o'), ('r_red', HI, 's')]:
        g = e[e.feature == feat].groupby('label')[q].mean()
        ax.plot(np.full(len(g), lm), g, mk, color=col, alpha=.3, ms=3)
        ax.errorbar(lm, g.mean(), g.std(), fmt=mk, color=col, ms=7, mec='k')
    ax.plot(lam, k*lam, color=col, lw=1, label=f'{feat}: r = {k:.1f} λ')
ax.set(xlabel='band edge λ (µm)', ylabel='edge radius r (px)', xlim=(0, 1.6), ylim=(0, 950), title='r = k λ through the origin (o blue, □ red edge)')
ax.legend(fontsize=9)
ax = fig.add_subplot(gs[1, 2])
for feat, col, off in [('A', 'C0', 0), ('B', 'C3', .2)]:
    g = e[e.feature == feat].groupby('label')[['k_blue', 'k_red']].mean()
    k0 = g.values.mean()
    x = np.arange(len(g))
    ax.plot(x, (g.k_blue/k0 - 1)*100, 'o', color=col, ms=4, mfc='none', label=f'{feat} blue edge')
    ax.plot(x, (g.k_red/k0 - 1)*100, 's', color=col, ms=4, label=f'{feat} red edge')
ax.axhline(0, color='grey', lw=.5); ax.set(xlabel='exposure (1-24)', ylabel='k / mean k − 1  (%)', title='k per exposure (arms averaged)'); ax.legend(fontsize=8, ncol=2)
txt = '\n'.join(f"{f}: k_blue {val(f,'k_blue').value:.2f}±{val(f,'k_blue').err:.2f}, k_red {val(f,'k_red').value:.2f}±{val(f,'k_red').err:.2f} px/µm" for f in 'AB')
fig.suptitle('11 UMi only: grating k calibration, 1028 EP14 P17 SCA 1, F129, 24 exposures\n' + txt, fontsize=11)
fig.tight_layout(); fig.savefig(out + '.png', dpi=110); print('wrote', out + '.png')
