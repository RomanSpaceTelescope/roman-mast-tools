"""Band-edge estimators on the v4 joint-scale profiles, data and forward model.
estimators: 'half-median' (zero baseline), 'local-baseline' (v4), 'local step fit' (erf step on a sloped
inner line + flat outer level, +-40 nm around each edge), 'global tilted tophat' (quadratic x erf edges + 2 outer levels).
usage: edgefit.py SPEC_DIR JOINT_CSV TEMPLATE OUT_PREFIX"""
import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.special import erf
from scipy.ndimage import gaussian_filter1d
import roman_psf_grating as g
from roman_ice import throughput
spec, jcsv, tmpl, out = sys.argv[1:5]
J = pd.read_csv(jcsv); F = 'F087'; DROP = '0102814018001005001'; POWER = -2.0
t = np.loadtxt(tmpl, comments='#', usecols=(0, 1)); t = t[np.isfinite(t[:, 1]) & (t[:, 1] > 0)]
Phi = lambda x: 0.5 * (1 + erf(x / np.sqrt(2)))


def model_prof(sca, k, sig_px, r):
    """template x lambda^(1+p) x SCA throughput, blurred; flat-extrapolated below the template start (0.8126 um)."""
    lt, tt = throughput(F, sca); step = 0.0002
    lam = np.arange(0.65, 1.10, step)
    ft = np.interp(lam, t[:, 0], t[:, 1])                    # np.interp holds the first value below 0.8126
    m = gaussian_filter1d(ft * lam ** (1 + POWER) * np.interp(lam, lt, tt, left=0, right=0), sig_px / k / step)
    return np.interp(r / k, lam, m)


def step_local(r, prof, e0, k, side, half_nm=40):
    sel = np.isfinite(prof) & (np.abs(r - e0) < half_nm * 1e-3 * k)
    x, y = r[sel], prof[sel]
    s = 1 if side == 'blue' else -1
    f = lambda x, base, p0, p1, e, w: base + (p0 + p1 * (x - e) - base) * Phi(s * (x - e) / w)
    inner = y[s * (x - e0) > 10]
    p, _ = curve_fit(f, x, y, p0=[0.0, np.median(inner), 0.0, e0, 2.0], maxfev=20000)
    return p[3], p


def tophat_global(r, prof, eb, er):
    sel = np.isfinite(prof) & (r > eb - 0.06 * (er - eb) / 0.22 * 1) & (r < er + 0.06 * (er - eb) / 0.22)
    x, y = r[sel], prof[sel]; xm = 0.5 * (eb + er); hw = 0.5 * (er - eb)
    def f(x, cb, cr, a0, a1, a2, b, rr, wb, wr):
        u = (x - xm) / hw
        top = a0 + a1 * u + a2 * u ** 2
        return cb * (1 - Phi((x - b) / wb)) + cr * Phi((x - rr) / wr) + top * Phi((x - b) / wb) * (1 - Phi((x - rr) / wr))
    p, _ = curve_fit(f, x, y, p0=[0, 0, 1, -0.2, 0, eb, er, 2, 2], maxfev=40000)
    return p[5], p[6]


rows = []
fig, axs = plt.subplots(len(J), 4, figsize=(18, 2.8 * len(J)), squeeze=False)
for i, w in J.iterrows():
    sca = int(w.sca)
    z = np.load(f'{spec}/grating_spec_{F}_sca{sca:02d}_traces.npz'); r = z['r'].astype(float)
    okl = np.array([DROP not in lb for lb in z['labels']])
    lt, tt = throughput(F, sca); hm = np.flatnonzero(tt >= 0.5 * tt.max()); tpb, tpr = lt[hm[0]], lt[hm[-1]]
    for j, f in enumerate('AB'):
        k = w[f'k_{f}']; sig = w[f'sigma_{f}_px']
        tr = np.concatenate([z[x][okl] for x in (f + '1', f + '2')])
        inb = (r / k > w.lam_blue_um + 0.01) & (r / k < w.lam_red_um - 0.01)
        data = np.nanmedian(tr / np.nanmedian(tr[:, inb], axis=1)[:, None], axis=0)
        mod = model_prof(sca, k, sig, r); mod = mod / np.median(mod[inb])
        for src, prof in (('data', data), ('model', mod)):
            e = {}
            e['half-median'] = g.edges(r, prof, F, k)
            e['local-baseline'] = g.edges(r, prof, F, k, baseline='local')
            b0, r0 = e['local-baseline']
            try:
                e['local step fit'] = (step_local(r, prof, b0, k, 'blue')[0], step_local(r, prof, r0, k, 'red')[0])
            except Exception as ex:
                e['local step fit'] = (np.nan, np.nan)
            try:
                e['global tilted tophat'] = tophat_global(r, prof, b0, r0)
            except Exception:
                e['global tilted tophat'] = (np.nan, np.nan)
            for est, (eb, er) in e.items():
                rows.append(dict(sca=sca, feat=f, src=src, est=est, lam_blue=eb / k, lam_red=er / k,
                                 tp_blue=tpb, tp_red=tpr, r_blue=eb, r_red=er, k=k))
        for c, (lo_, hi_) in enumerate(((-0.03, 0.03), (-0.03, 0.03))):
            pass
        # plots: blue and red edge zooms, data (colour) vs model (black), local step fits
        for c, (edge, side) in enumerate(((e['local-baseline'][0], 'blue'), (e['local-baseline'][1], 'red'))):
            ax = axs[i, 2 * j + c]
            lam = r / k
            ax.plot(lam, data, '.', ms=3, color=g.FEATURE_COLORS[f], label=f'{f} data')
            ax.plot(lam, mod, 'k-', lw=0.9, label='model')
            ed = [rw for rw in rows if rw['sca'] == sca and rw['feat'] == f and rw['src'] == 'data']
            for rw, col in zip(ed, ('C0', 'C1', 'C2', 'C3')):
                ax.axvline(rw['lam_' + side], color=col, lw=0.8, label=rw['est'])
            ax.axvline(tpb if side == 'blue' else tpr, color='0.5', ls='--', lw=0.8, label='throughput half-max')
            c0 = (tpb if side == 'blue' else tpr)
            ax.set_xlim(c0 - 0.03, c0 + 0.03); ax.set_ylim(-0.1, 1.45)
            ax.set_title(f'SCA {sca:02d} {f} {side} edge', fontsize=9)
            if i == 0 and j == 0 and c == 0:
                ax.legend(fontsize=6)
fig.tight_layout(); fig.savefig(out + '.png', dpi=80)
df = pd.DataFrame(rows); df.to_csv(out + '.csv', index=False)
df['blue_minus_tp_nm'] = (df.lam_blue - df.tp_blue) * 1e3; df['red_minus_tp_nm'] = (df.lam_red - df.tp_red) * 1e3
pv = df.pivot_table(index=['sca', 'feat', 'est'], columns='src', values=['blue_minus_tp_nm', 'red_minus_tp_nm'])
pv[('blue', 'data-model')] = pv[('blue_minus_tp_nm', 'data')] - pv[('blue_minus_tp_nm', 'model')]
pv[('red', 'data-model')] = pv[('red_minus_tp_nm', 'data')] - pv[('red_minus_tp_nm', 'model')]
print(pv.round(2).to_string())
s = df[df.src == 'data'].pivot_table(index=['sca', 'est'], columns='feat', values=['lam_blue', 'lam_red'])
print('\nA-B (nm), data'); print(((s['lam_blue']['A'] - s['lam_blue']['B']) * 1e3).round(2).unstack().to_string())
print(((s['lam_red']['A'] - s['lam_red']['B']) * 1e3).round(2).unstack().to_string())
