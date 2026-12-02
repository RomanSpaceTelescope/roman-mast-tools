"""Diagnose panel (c) of money_star_pass27_*.png: why does LED 300 dip and LED 600 rise?
Tests (all per level, all 18 SCAs, kept_joint stars):
  T1 per-SCA curves: is the dip on every SCA (instrument) or a few (population)?
  T2 split by pedestal level (tercile of ΣP within SCA) and by radius on SCA: pedestal-shape error
     would make the residual depend on ΣP / position, not on star flux.
  T3 residual in units of the star's own flux, r = (Δ − M)/F; a pure flux change ε gives r = const.
     Compare with the on2 − on1 null (null_sum / F): same exposures-to-exposures flux changes?
  T4 alternative models fitted to the binned residual: CRNL-only, CRNL + ε·F, CRNL + ε·F + γ·F·log F.
usage: python panel_c_diagnose.py RUN OUTDIR [data|dumo]"""
import json, glob, sys, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
run, out = sys.argv[1:3]; img = sys.argv[3] if len(sys.argv) > 3 else 'dumo'
sub = 'dumo/' if img == 'dumo' else ''
os.makedirs(out, exist_ok=True)
rows = []
for f in sorted(glob.glob(f'{run}/*f106/sca_*/{sub}fit.json')):
    d = json.load(open(f)); ud = f.rsplit('/', 1)[0]
    s = pd.read_csv(f'{ud}/stars.csv'); s = s[s.kept_joint == 1].copy()
    s['sca'] = d['sca']; s['counts'] = s.level.map({i: lv['counts'] for i, lv in enumerate(d['levels'])})
    s['P_med'] = s.level.map({i: lv['P_median'] for i, lv in enumerate(d['levels'])})
    rows.append(s)
S = pd.concat(rows, ignore_index=True)
F = S.flux_off
S['res_P'] = 100 * (S.delta_sum - S.model_sum) / S.pedestal_sum          # % of pedestal (panel c, minus model)
S['res_F'] = 100 * (S.delta_sum - S.model_sum) / F                       # % of star flux
S['null_F'] = 100 * S.null_sum / F                                        # on2 − on1, % of star flux
S['r'] = np.hypot(S.x - 2044, S.y - 2044)
# recentre each (sca, level) on its faint third, as panel (c) does
for (sc, lv), g in S.groupby(['sca', 'level']):
    fa = g.flux_off < g.flux_off.quantile(1 / 3)
    S.loc[g.index, 'res_P'] -= np.median(g.res_P[fa])
    S.loc[g.index, 'P_terc'] = pd.qcut(g.pedestal_sum, 3, labels=[0, 1, 2]).astype(int)
e = np.geomspace(3, 2500, 16); xc = np.sqrt(e[:-1] * e[1:])
LV = [int(v) for v in sorted(S.counts.unique())]; cols = dict(zip(LV, ['#4c72b0', '#dd8452', '#55a868']))

def binned(g, col):
    m, er = [], []
    for lo, hi in zip(e[:-1], e[1:]):
        v = g[col][(g.flux_off >= lo) & (g.flux_off < hi)]
        if len(v) < 15: m.append(np.nan); er.append(np.nan); continue
        md = np.median(v); m.append(md); er.append(1.858 * np.median(np.abs(v - md)) / np.sqrt(len(v)))
    return np.array(m), np.array(er)

summary = {}
# ---- T1 per SCA
fig, axs = plt.subplots(1, 3, figsize=(17, 5), sharey=True)
for ax, c in zip(axs, LV):
    dip = {}
    for sc, g in S[S.counts == c].groupby('sca'):
        m, _ = binned(g, 'res_P'); ax.plot(xc, m, '-', lw=.8, alpha=.7)
        k = (xc > 40) & (xc < 400); dip[int(sc)] = float(np.nanmean(m[k]))
    m, er = binned(S[S.counts == c], 'res_P'); ax.errorbar(xc, m, er, fmt='ko', ms=5, zorder=5, label='all SCAs')
    neg = sum(v < 0 for v in dip.values())
    ax.set_title(f'LED {c}: residual 40–400 DN/s < 0 on {neg}/18 SCAs'); ax.axhline(0, c='k', lw=.5)
    ax.set_xscale('log'); ax.set_xlabel('lamp-off aperture flux F (DN/s)'); ax.set_ylim(-.25, .25)
    summary[f'dip_per_sca_{c}'] = dip
axs[0].set_ylabel('(Δ − CRNL model)/ΣP, % (faint third = 0)'); axs[0].legend()
fig.suptitle('T1: residual after the per-level CRNL fit, one line per SCA'); fig.tight_layout()
fig.savefig(f'{out}/T1_per_sca.png', dpi=120); plt.close(fig)

# ---- T2 pedestal tercile and radius
fig, axs = plt.subplots(2, 3, figsize=(17, 9), sharex=True)
for j, c in enumerate(LV):
    g = S[S.counts == c]
    for t, ls in zip(range(3), ['-', '--', ':']):
        m, er = binned(g[g.P_terc == t], 'res_P'); axs[0, j].errorbar(xc, m, er, fmt='o' + ls, ms=4, label=f'ΣP tercile {t}')
    rq = np.quantile(g.r, [0, 1/3, 2/3, 1])
    for t in range(3):
        k = (g.r >= rq[t]) & (g.r <= rq[t + 1]); m, er = binned(g[k], 'res_P')
        axs[1, j].errorbar(xc, m, er, fmt='o-', ms=4, label=f'radius {rq[t]:.0f}–{rq[t+1]:.0f} px')
    for a in axs[:, j]:
        a.axhline(0, c='k', lw=.5); a.set_xscale('log'); a.set_ylim(-.2, .2); a.legend(fontsize=8)
    axs[0, j].set_title(f'LED {c}'); axs[1, j].set_xlabel('F (DN/s)')
axs[0, 0].set_ylabel('residual %ΣP, split by pedestal level'); axs[1, 0].set_ylabel('residual %ΣP, split by SCA radius')
fig.suptitle('T2: a pedestal-shape error would separate these curves; the same curve = flux effect'); fig.tight_layout()
fig.savefig(f'{out}/T2_pedestal_radius.png', dpi=120); plt.close(fig)

# ---- T3 residual in % of star flux, vs null
fig, axs = plt.subplots(1, 2, figsize=(14, 5.2))
for c in LV:
    g = S[S.counts == c]
    m, er = binned(g, 'res_F'); axs[0].errorbar(xc, m, er, fmt='o-', c=cols[c], label=f'LED {c}: (Δ − model)/F')
    m2, er2 = binned(g, 'null_F'); axs[1].errorbar(xc, m2, er2, fmt='s-', c=cols[c], label=f'LED {c}: (on2 − on1)/F')
    summary[f'resF_{c}'] = dict(zip(np.round(xc, 1).tolist(), np.round(m, 3).tolist()))
    summary[f'nullF_{c}'] = dict(zip(np.round(xc, 1).tolist(), np.round(m2, 3).tolist()))
for a in axs: a.axhline(0, c='k', lw=.5); a.set_xscale('log'); a.set_xlabel('F (DN/s)'); a.set_ylim(-3, 3); a.legend(fontsize=8)
axs[0].set_ylabel('% of the star\'s own flux')
axs[0].set_title('T3a: residual in units of star flux (flux change ε → flat line)')
axs[1].set_title('T3b: the two lamp-on exposures of one level vs each other')
fig.tight_layout(); fig.savefig(f'{out}/T3_flux_units.png', dpi=120); plt.close(fig)

# ---- T4 alternative models on the per-star data (least squares on res_P, weights 1/err^2, robust clip)
fits = {}
for c in LV:
    g = S[S.counts == c]; y = g.res_P.values; x = g.flux_off.values / g.pedestal_sum.values * 100  # F/ΣP in %
    w = 1 / (100 * g.delta_err / g.pedestal_sum).values ** 2
    lx = np.log(g.flux_off.values / 100)
    designs = {'offset only': [np.ones_like(x)],
               'ε·F': [np.ones_like(x), x],
               'ε·F + γ·F·lnF': [np.ones_like(x), x, x * lx],
               'ε·F + γ·F·lnF + δ·F·ln²F': [np.ones_like(x), x, x * lx, x * lx ** 2]}
    fits[c] = {}
    for name, cl in designs.items():
        A = np.array(cl).T; keep = np.ones(len(y), bool)
        for _ in range(3):
            p, *_ = np.linalg.lstsq(A[keep] * np.sqrt(w[keep, None]), y[keep] * np.sqrt(w[keep]), rcond=None)
            r = y - A @ p; s = 1.4826 * np.median(np.abs(r[keep])); keep = np.abs(r) < 5 * s
        chi = float(((r[keep]) ** 2 * w[keep]).sum()); fits[c][name] = {'p': p.tolist(), 'chi2': chi, 'n': int(keep.sum()), 'model': A @ p}
summary['T4'] = {c: {k: {'p': v['p'], 'dchi2_vs_offset': fits[c]['offset only']['chi2'] - v['chi2']} for k, v in fits[c].items()} for c in LV}
fig, axs = plt.subplots(1, 3, figsize=(17, 5), sharey=True)
for ax, c in zip(axs, LV):
    g = S[S.counts == c].copy(); m, er = binned(g, 'res_P'); ax.errorbar(xc, m, er, fmt='ko', label='data − CRNL fit')
    for name, st in zip(list(fits[c])[1:], ['--', '-', ':']):
        g['mm'] = fits[c][name]['model']; mm, _ = binned(g, 'mm')
        ax.plot(xc, mm, st, lw=1.5, label=f"{name} (Δχ² {summary['T4'][c][name]['dchi2_vs_offset']:.0f})")
    ax.axhline(0, c='k', lw=.5); ax.set_xscale('log'); ax.set_title(f'LED {c}'); ax.legend(fontsize=8); ax.set_xlabel('F (DN/s)')
axs[0].set_ylabel('residual %ΣP')
fig.suptitle('T4: extra terms on top of the power-law CRNL'); fig.tight_layout()
fig.savefig(f'{out}/T4_models.png', dpi=120); plt.close(fig)
json.dump(summary, open(f'{out}/summary.json', 'w'), indent=1, default=float)
print(json.dumps({k: v for k, v in summary.items() if not k.startswith('dip')}, indent=1, default=float))
for c in LV: print(c, 'dip<0 SCAs:', sum(v < 0 for v in summary[f'dip_per_sca_{c}'].values()))
