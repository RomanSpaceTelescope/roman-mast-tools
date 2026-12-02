"""Checks 1 + 2 for panel (c): where in the star does the lamp-on excess sit (core or wings), and is there a
local pedestal offset at stars? Uses the per-star stamps of dump_star_stamps.py:
  R = on − off − P (residual, DN/s), T = lamp-off star − sky (DN/s), 15×15 px.
Per lamp level and per flux bin (F = Σ T, r ≤ 3 px), the trimmed-mean stack of R/F and T/F is fitted (r ≤ 5 px) as
  R/F = a·T/F + w·W + c + e·B/F
  a: flux gain (fraction of F);  W = −(2T + x∂T/∂x + y∂T/∂y)/F, flux-conserving broadening, w = fractional size change;
  c: constant per pixel (local pedestal offset, in units of F);  B = ∂(CRNL model)/∂α at α = 1 (P = P_med, sky from file).
Each term's share of the 3 px aperture sum (what panel c measures) is reported.
usage: python stamp_profiles.py STAMP_DIR OUTDIR"""
import glob, sys, os, re, json
import numpy as np, pandas as pd
from scipy.stats import trim_mean
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, '.')
import roman_lolo_fit as L
sd, out = sys.argv[1:3]; os.makedirs(out, exist_ok=True)
n0 = 7; o = np.arange(-n0, n0 + 1); yy, xx = np.meshgrid(o, o, indexing='ij'); rr = np.hypot(xx, yy)
AP, FIT = rr <= 3, rr <= 5
edges = [10, 30, 100, 300, 1000, 4000]
eps = 1e-3
data = {}
for f in sorted(glob.glob(f'{sd}/*_sca*_c*.npz')):
    m = re.search(r'_sca(\d+)_c(\d+)\.npz', f); sca, c = int(m[1]), int(m[2])
    z = np.load(f); R, T = z['R'].astype(float), z['T'].astype(float)
    F = T[:, AP].sum(1)
    Ps = float(z['P_med']); sky = float(z['sky'])
    S = T + sky
    B = (L.delta_model(S, L.true_pedestal(np.full_like(S, Ps), sky, 1 + eps, 1.0), 1 + eps) - Ps) / eps
    d = data.setdefault(c, {'R': [], 'T': [], 'B': [], 'F': [], 'sca': [], 'P': []})
    for k, v in (('R', R), ('T', T), ('B', B), ('F', F)): d[k].append(v)
    d['sca'].append(np.full(len(F), sca)); d['P'].append(Ps)
LV = sorted(data)
rows, prof = [], {}
def stack(X):  # trimmed mean per pixel
    return trim_mean(X, 0.1, axis=0)
for c in LV:
    d = {k: (np.concatenate(v) if k != 'P' else np.median(v)) for k, v in data[c].items()}
    for lo, hi in zip(edges[:-1], edges[1:]):
        k = (d['F'] >= lo) & (d['F'] < hi)
        if k.sum() < 50: continue
        Fk = d['F'][k][:, None, None]
        r_ = stack(d['R'][k] / Fk); t_ = stack(d['T'][k] / Fk); b_ = stack(d['B'][k] / Fk)
        gy, gx = np.gradient(t_); W = -(2 * t_ + xx * gx + yy * gy)
        A = np.stack([t_[FIT], W[FIT], np.ones(FIT.sum()), b_[FIT]], 1)
        p, *_ = np.linalg.lstsq(A, r_[FIT], rcond=None)
        # bootstrap errors over stars
        rng = np.random.default_rng(0); idx = np.flatnonzero(k); bs = []
        for _ in range(30):
            j = rng.choice(idx, len(idx)); Fj = d['F'][j][:, None, None]
            rb = stack(d['R'][j] / Fj)
            bs.append(np.linalg.lstsq(A, rb[FIT], rcond=None)[0])
        pe = np.std(bs, 0)
        ap = {n: 100 * v for n, v in zip(['flux', 'width', 'offset', 'crnl'],
              [p[0] * t_[AP].sum(), p[1] * W[AP].sum(), p[2] * AP.sum(), p[3] * b_[AP].sum()])}
        rows.append({'counts': c, 'F_lo': lo, 'F_hi': hi, 'n': int(k.sum()), 'P_med': d['P'],
                     'a_flux_pct': 100 * p[0], 'a_err': 100 * pe[0], 'w_size': p[1], 'w_err': pe[1],
                     'c_offset_pctF_per_px': 100 * p[2], 'c_err': 100 * pe[2],
                     'c_offset_DN_per_px': p[2] * np.median(d['F'][k]),
                     'c_offset_pct_of_P': 100 * p[2] * np.median(d['F'][k]) / d['P'],
                     'e_alpha_m1': p[3], 'e_err': pe[3],
                     'aperture_total_pctF': 100 * r_[AP].sum(),
                     **{f'ap_{n}_pctF': v for n, v in ap.items()}})
        prof[(c, lo)] = (r_, t_, W, b_, p)
        # model-free: residual summed in rings (% of F), far ring as local offset; shape overlap of T and B
        ring = {'core_r0': rr < 0.5, 'ring_r1': (rr >= 0.5) & (rr < 1.5), 'mid_r1.5-3': (rr >= 1.5) & (rr <= 3),
                'out_r3-5': (rr > 3) & (rr <= 5), 'far_r5-7': (rr > 5) & (rr <= 7)}
        mf = {f'mf_{n}_pctF': 100 * r_[m].sum() for n, m in ring.items()}
        far = (rr > 5) & (rr <= 7); Rfar = d['R'][k][:, far]
        mf['far_offset_DN_per_px'] = float(np.median(trim_mean(Rfar, 0.1, axis=0)))
        mf['far_offset_pct_of_P'] = 100 * mf['far_offset_DN_per_px'] / d['P']
        mf['far_offset_in_aperture_pctF'] = 100 * mf['far_offset_DN_per_px'] * AP.sum() / np.median(d['F'][k])
        tv, bv = t_[FIT] - t_[FIT].mean(), b_[FIT] - b_[FIT].mean()
        mf['corr_T_B'] = float(tv @ bv / np.sqrt((tv @ tv) * (bv @ bv)))
        rows[-1].update(mf)
D = pd.DataFrame(rows); D.to_csv(f'{out}/stamp_decomposition.csv', index=False)
pd.set_option('display.width', 250); print(D.round(4).to_string())

# radial profiles: residual vs the three shapes, bright and mid bins
rb = np.arange(0, 7.5, 1.0)
def radial(img):
    return np.array([img[(rr >= a) & (rr < a + 1)].mean() for a in rb])
fig, axs = plt.subplots(2, len(LV), figsize=(5.5 * len(LV), 9), sharex=True)
for j, c in enumerate(LV):
    for i, lo in enumerate([300, 30]):
        ax = axs[i, j]
        if (c, lo) not in prof: continue
        r_, t_, W, b_, p = prof[(c, lo)]
        ax.plot(rb + .5, 100 * radial(r_), 'ko-', label='measured R/F')
        for img, sc, lab, st in [(t_, p[0], 'flux gain a·T', 'C0--'), (W, p[1], 'width w·W', 'C1--'),
                                  (np.ones_like(t_), p[2], 'local offset c', 'C2--'), (b_, p[3], 'CRNL e·B', 'C3--')]:
            ax.plot(rb + .5, 100 * sc * radial(img), st, label=lab)
        ax.plot(rb + .5, 100 * radial(p[0] * t_ + p[1] * W + p[2] + p[3] * b_), 'm-', lw=1, label='sum')
        ax.axhline(0, c='k', lw=.5); ax.axvline(3, c='0.6', ls=':')
        q = D[(D.counts == c) & (D.F_lo == lo)].iloc[0]
        ax.set_title(f"LED {c}, F {lo}–{edges[edges.index(lo)+1]} DN/s (n={q.n})\n"
                     f"aperture: flux {q.ap_flux_pctF:+.2f}, width {q.ap_width_pctF:+.2f}, offset {q.ap_offset_pctF:+.2f}, CRNL {q.ap_crnl_pctF:+.2f} % of F", fontsize=9)
        ax.set_ylabel('% of star flux per pixel (annulus mean)'); ax.legend(fontsize=7)
for ax in axs[-1]: ax.set_xlabel('radius (px); dotted = 3 px aperture')
fig.suptitle('Where is the lamp-on excess? Stacked residual stamps, pass 27 F106 dumo, all 18 SCAs'); fig.tight_layout()
fig.savefig(f'{out}/radial_profiles.png', dpi=120); plt.close(fig)

# aperture budget vs flux, per level
fig, axs = plt.subplots(1, len(LV), figsize=(5.5 * len(LV), 4.8), sharey=True)
for ax, c in zip(axs, LV):
    q = D[D.counts == c]; x = np.sqrt(q.F_lo * q.F_hi)
    ax.plot(x, q.aperture_total_pctF, 'ko-', lw=2, label='measured (aperture)')
    for n, st in [('flux', 'C0'), ('width', 'C1'), ('offset', 'C2'), ('crnl', 'C3')]:
        ax.plot(x, q[f'ap_{n}_pctF'], 'o--', c=st, label=n)
    ax.axhline(0, c='k', lw=.5); ax.set_xscale('log'); ax.set_xlabel('F (DN/s)'); ax.set_title(f'LED {c}'); ax.legend(fontsize=8)
axs[0].set_ylabel('share of the aperture residual, % of F')
fig.suptitle('Aperture residual split into flux gain / width / local offset / CRNL'); fig.tight_layout()
fig.savefig(f'{out}/aperture_budget.png', dpi=120); plt.close(fig)
D = pd.DataFrame(rows); D.to_csv(f'{out}/stamp_decomposition.csv', index=False)
print(D[['counts', 'F_lo', 'n'] + [c for c in D if c.startswith('mf_') or c.startswith('far_') or c == 'corr_T_B']].round(4).to_string())
# model-free money plot: ring sums vs F per level
fig, axs = plt.subplots(1, 2, figsize=(14, 5.2))
names = ['core_r0', 'ring_r1', 'mid_r1.5-3', 'out_r3-5', 'far_r5-7']; cl = dict(zip(LV, ['#4c72b0', '#dd8452', '#55a868', '#8172b2']))
for c in LV:
    q = D[D.counts == c]; x = np.sqrt(q.F_lo * q.F_hi)
    axs[0].plot(x, q['mf_core_r0_pctF'], 'o-', c=cl[c], label=f'LED {c}: centre pixel')
    axs[0].plot(x, q['mf_ring_r1_pctF'] + q['mf_mid_r1.5-3_pctF'], 's--', c=cl[c], label=f'LED {c}: 0.5–3 px')
    axs[1].plot(x, q['far_offset_pct_of_P'], 'o-', c=cl[c], label=f'LED {c}')
for a in axs: a.axhline(0, c='k', lw=.5); a.set_xscale('log'); a.set_xlabel('lamp-off aperture flux F (DN/s)'); a.legend(fontsize=8)
axs[0].set_ylabel('residual (on − off − P), % of star flux'); axs[0].set_title('check 1: centre pixel vs the rest of the 3 px aperture')
axs[1].set_ylabel('residual at r = 5–7 px, % of pedestal per pixel'); axs[1].set_title('check 2: local pedestal offset around stars')
fig.tight_layout(); fig.savefig(f'{out}/core_vs_ring_and_offset.png', dpi=120)
