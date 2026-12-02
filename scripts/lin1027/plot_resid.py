"""Figures for the CRDS classical-linearity residual, PID 1027 obs 014 exp 1, all SCAs.

usage: python scripts/lin1027/plot_resid.py NPZ_DIR OUTDIR [EX_SCA=1] [LABEL] [COMPARE_NPZ_DIR]
Reads sca??.npz from superpix_resid.py. Metric per superpixel: max_i>=3 |eps_i| (rate per difference vs mean rate).
"""
import sys, os, glob, json
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..'))
from roman_phot import _WFI_SCA_LAYOUT
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
src, od = sys.argv[1], sys.argv[2]; EX = int(sys.argv[3]) if len(sys.argv) > 3 else 1
LAB = sys.argv[4] if len(sys.argv) > 4 else 'PID 1027 RCS LED 6 flat'
CMP = sys.argv[5] if len(sys.argv) > 5 else None
os.makedirs(od, exist_ok=True)
D = {int(np.load(f)['sca']): dict(np.load(f)) for f in sorted(glob.glob(f'{src}/sca??.npz'))}
HALF = 4096 * 0.01 / 2
summ = {}
for s, z in D.items():
    mc = 100 * np.nanmax(np.abs(z['eps_corr'][2:]), 0); mr = 100 * np.nanmax(np.abs(z['eps_raw'][2:]), 0)
    mc[z['good_frac'] < 0.5] = np.nan; mr[z['good_frac'] < 0.5] = np.nan
    # raw curvature at a common charge (independent of where each SCA saturates): r(Q2)/r(Q1) - 1, interpolated per superpixel
    Q1, Q2 = float(os.environ.get('Q1', 1e4)), float(os.environ.get('Q2', 5e4))
    Qz, Rz = z['Q'].reshape(z['Q'].shape[0], -1), z['rate_raw'].reshape(z['Q'].shape[0], -1)
    cur = np.full(Qz.shape[1], np.nan)
    for j in range(Qz.shape[1]):
        g = np.isfinite(Qz[:, j]) & np.isfinite(Rz[:, j]); g[:2] = False
        if g.sum() > 3 and Qz[g, j].max() >= Q2 and Qz[g, j].min() <= Q1:
            cur[j] = np.interp(Q2, Qz[g, j], Rz[g, j]) / np.interp(Q1, Qz[g, j], Rz[g, j]) - 1
    cur = -100 * cur.reshape(mr.shape); cur[z['good_frac'] < 0.5] = np.nan
    z['mc'], z['mr'] = mc, cur
    summ[s] = dict(lin_ref=str(z['lin_ref']), rate=float(np.nanmedian(z['rate_corr'])), Q_end=float(np.nanmax(np.nanmedian(z['Q'].reshape(z['Q'].shape[0], -1), 1))),
                   corr_med=float(np.nanmedian(mc)), corr_p95=float(np.nanpercentile(mc, 95)), corr_max=float(np.nanmax(mc)),
                   raw_med=float(np.nanmedian(mr)), raw_drop_med=float(np.nanmedian(z['mr'])) if 'mr' in z else None)
json.dump(summ, open(f'{od}/lin_resid_summary.json', 'w'), indent=1)

# 1. focal-plane maps
fig, axs = plt.subplots(1, 2, figsize=(17, 6.2))
for a, key, vmax, ttl, cm in [(axs[0], 'mr', float(os.environ.get('RAWMAX', 4)), f'before: raw rate drop from Q={Q1/1e3:.0f}k to {Q2/1e3:.0f}k DN', 'magma'),
                              (axs[1], 'mc', 1.0, 'after: CRDS classical linearity correction', 'viridis')]:
    for s, z in D.items():
        cx, cy, _ = _WFI_SCA_LAYOUT[s]
        im = a.imshow(z[key], origin='lower', extent=(cx + HALF, cx - HALF, cy - HALF, cy + HALF), vmin=0, vmax=vmax, cmap=cm,
                      interpolation='nearest')
        a.text(cx, cy, f'{s}\n{np.nanmedian(z[key]):.2f}%', ha='center', va='center', fontsize=8, color='w',
               bbox=dict(fc='k', alpha=.45, lw=0, pad=1))
    a.set_xlim(140, -140); a.set_ylim(-108, 68); a.set_aspect('equal')
    a.set_xlabel('focal plane X (mm)'); a.set_ylabel('focal plane Y (mm)'); a.set_title(ttl)
    plt.colorbar(im, ax=a, fraction=.035, label=(r'$1-r(Q_2)/r(Q_1)$ (%)' if key == 'mr' else r'max$_i\,|r_i/\bar r-1|$ (%)'))
q = np.nanmedian([v['Q_end'] for v in summ.values()])
fig.suptitle(f'Largest fractional count-rate residual over the ramp, 128x128-px superpixels ({LAB}, '
             f'≈{np.nanmedian([v["rate"] for v in summ.values()]):.0f} DN/s, 0–{q/1e3:.1f}k DN, differences 3–end)')
fig.tight_layout(); fig.savefig(f'{od}/lin_resid_fpa.png', dpi=130); plt.close(fig)

# 2. example: how well the calibration removes the curvature (SCA EX, typical superpixel)
z = D[EX]; tm = z['tm']; dt = np.diff(tm)
k = np.unravel_index(np.nanargmin(np.abs(z['mc'] - np.nanmedian(z['mc']))), z['mc'].shape)
rr, rc, Q = z['rate_raw'][:, k[0], k[1]], z['rate_corr'][:, k[0], k[1]], z['Q'][:, k[0], k[1]]
ok = np.isfinite(rc); rr, rc, Q, tm, dt = rr[ok], rc[ok], Q[ok], tm[:ok.sum() + 1], dt[:ok.sum()]
Sr = np.concatenate([[0], np.cumsum(rr * dt)]); Sc = np.concatenate([[0], np.cumsum(rc * dt)]); t = tm - tm[0]
fig, axs = plt.subplots(1, 3, figsize=(18, 5.2))
a = axs[0]
for S, r, lab, c in [(Sr, rr, 'raw', 'C3'), (Sc, rc, 'linearity-corrected', 'C0')]:
    a.plot(t, S, 'o', color=c, ms=4, label=lab)
    a.plot(t, r[2:5].mean() * t, '--', color=c, lw=1, label=f'{lab}: early-rate line')
a.set(xlabel='time since first read (s)', ylabel='accumulated signal (DN)', title='(a) ramp of one superpixel'); a.legend(fontsize=8)
a = axs[1]
a.plot(Q, 100 * (rr / np.nanmean(rr[2:]) - 1), 'o-', color='C3', label='raw')
a.plot(Q, 100 * (rc / np.nanmean(rc[2:]) - 1), 'o-', color='C0', label='corrected')
a.axhline(0, color='k', lw=.5); a.axvspan(0, Q[1] + 0.5 * (Q[2] - Q[1]), color='0.85', label='first-read diffs (excluded)')
a.set(xlabel='accumulated charge Q (DN)', ylabel='rate / mean rate (diffs 3–18) − 1 (%)', title='(b) count rate per difference'); a.legend(fontsize=8)
a = axs[2]
E = z['eps_corr'].reshape(z['eps_corr'].shape[0], -1)[:, (z['good_frac'] >= .5).ravel()]
Qa = np.nanmedian(z['Q'].reshape(z['Q'].shape[0], -1), 1)
kc = np.isfinite(E).mean(1) >= .8; E, Qa = E[kc], Qa[kc]
a.fill_between(Qa, 100 * np.nanpercentile(E, 2.5, 1), 100 * np.nanpercentile(E, 97.5, 1), color='C0', alpha=.25, label='95 % of superpixels')
a.plot(Qa, 100 * np.nanmedian(E, 1), 'o-', color='C0', label=f'median of {E.shape[1]} superpixels')
a.plot(Q, 100 * z['eps_corr'][:, k[0], k[1]][ok], 'k.--', lw=.7, label='superpixel of (a),(b)')
a.axhline(0, color='k', lw=.5); a.axvspan(0, Q[1] + 0.5 * (Q[2] - Q[1]), color='0.85')
a.set(xlabel='accumulated charge Q (DN)', ylabel=r'$\epsilon_i = r_i/\bar r - 1$ (%)', title='(c) residual after correction, whole SCA')
a.set_ylim(-1.5, 1.5); a.legend(fontsize=8)
Qmax = np.nanmax(Qa)
for a in axs: a.grid(alpha=.3)
fig.suptitle(f'SCA {EX}, superpixel (y,x)=({k[0]},{k[1]}) — CRDS {summ[EX]["lin_ref"]}: raw curvature '
             f'{100*(rr[-1]/np.nanmean(rr[2:])-1):+.1f} % (vs mean rate) → residual within ±{np.nanmax(np.abs(100*z["eps_corr"][2:, k[0], k[1]])):.2f} %')
fig.tight_layout(); fig.savefig(f'{od}/lin_resid_example_sca{EX:02d}.png', dpi=130); plt.close(fig)

# 3. median residual curve per SCA + distribution of the max residual
fig, axs = plt.subplots(1, 2, figsize=(15, 5.2))
cm = plt.get_cmap('tab20')
for s, z in D.items():
    E = z['eps_corr'].reshape(z['eps_corr'].shape[0], -1); Qa = np.nanmedian(z['Q'].reshape(E.shape[0], -1), 1)
    E = E[:, (z['good_frac'] >= .5).ravel()]; vf = np.isfinite(E).mean(1)
    Em = 100 * np.nanmedian(E, 1); Em[vf < .5] = np.nan
    axs[0].plot(Qa[2:], Em[2:], 'o-', ms=2.5, color=cm(s - 1), label=f'SCA {s}')
    v = z['mc'][np.isfinite(z['mc'])]
    axs[1].hist(v, bins=np.linspace(0, 2.0, 81), histtype='step', color=cm(s - 1), lw=1.2)
if CMP:
    for f in sorted(glob.glob(f'{CMP}/sca??.npz')):
        z = np.load(f); E = z['eps_corr'].reshape(z['eps_corr'].shape[0], -1); Qa = np.nanmedian(z['Q'].reshape(E.shape[0], -1), 1)
        Em = 100 * np.nanmedian(E, 1); Em[np.isfinite(E).mean(1) < .5] = np.nan
        axs[0].plot(Qa[2:], Em[2:] - np.nanmean(Em[2:]) + 0, '-', color='0.4', lw=.6, alpha=.6,
                    label='PID 1027 (220 DN/s), 18 SCAs' if f.endswith('01.npz') else None)
axs[0].axhline(0, color='k', lw=.5); axs[0].legend(fontsize=7, ncol=3)
axs[0].set(xlabel='accumulated charge Q (DN)', ylabel='median ε over superpixels (%)', title='(a) linearity residual vs charge, per SCA')
axs[1].set(xlabel=r'max$_i|\epsilon_i|$ per superpixel (%)', ylabel='superpixels', title='(b) distribution of the max residual, per SCA')
for a in axs: a.grid(alpha=.3)
fig.suptitle(LAB); fig.tight_layout(); fig.savefig(f'{od}/lin_resid_per_sca.png', dpi=130)
for s, v in summ.items(): print(s, json.dumps(v))
