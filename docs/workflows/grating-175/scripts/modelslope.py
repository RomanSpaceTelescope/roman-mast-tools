"""data / model power law per SCA x feature over the template-covered band; corrected model near the edges.
usage: modelslope.py SPEC_DIR JOINT_CSV TEMPLATE OUT_PREFIX"""
import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d
import roman_psf_grating as g
from roman_ice import throughput
spec, jcsv, tmpl, out = sys.argv[1:5]
J = pd.read_csv(jcsv); F = 'F087'; DROP = '0102814018001005001'
t = np.loadtxt(tmpl, comments='#', usecols=(0, 1)); t = t[np.isfinite(t[:, 1]) & (t[:, 1] > 0)]
W = (0.82, 0.965)                                         # template-covered, away from the red edge


def model(sca, k, sig, r, power=-2.0):
    lt, tt = throughput(F, sca); st = 0.0002; lam = np.arange(0.65, 1.10, st)
    m = np.interp(lam, t[:, 0], t[:, 1]) * lam ** (1 + power) * np.interp(lam, lt, tt, left=0, right=0)
    return np.interp(r / k, lam, gaussian_filter1d(m, sig / k / st))


rows = []
fig, axs = plt.subplots(len(J), 2, figsize=(14, 2.6 * len(J)), squeeze=False)
for i, w in J.iterrows():
    sca = int(w.sca); z = np.load(f'{spec}/grating_spec_{F}_sca{sca:02d}_traces.npz'); r = z['r'].astype(float)
    okl = np.array([DROP not in lb for lb in z['labels']])
    for j, f in enumerate('AB'):
        k, sig = w[f'k_{f}'], w[f'sigma_{f}_px']; lam = r / k
        tr = np.concatenate([z[x][okl] for x in (f + '1', f + '2')])
        inb = (lam > W[0]) & (lam < W[1])
        d = np.nanmedian(tr / np.nanmedian(tr[:, inb], axis=1)[:, None], axis=0)
        m = model(sca, k, sig, r); m = m / np.median(m[inb])
        ok = inb & np.isfinite(d) & (d > 0)
        p, c = np.polyfit(np.log(lam[ok]), np.log(d[ok] / m[ok]), 1)
        mc = m * np.exp(c) * lam ** p
        rms0 = np.nanstd((d / m)[ok]); rms1 = np.nanstd((d / mc)[ok])
        near_b = (lam > w.lam_blue_um + 0.005) & (lam < w.lam_blue_um + 0.02)   # 5-20 nm inside the blue edge
        near_r = (lam > w.lam_red_um - 0.02) & (lam < w.lam_red_um - 0.005)
        rows.append(dict(sca=sca, feat=f, p_extra=p, total_eff_power=-2 + p, rms_before=rms0, rms_after=rms1,
                         blue_data_over_model=np.nanmedian((d / m)[near_b]), blue_data_over_corr=np.nanmedian((d / mc)[near_b]),
                         red_data_over_model=np.nanmedian((d / m)[near_r]), red_data_over_corr=np.nanmedian((d / mc)[near_r])))
        ax = axs[i, j]
        ax.plot(lam, d, '.', ms=2.5, color=g.FEATURE_COLORS[f], label=f'{f} data')
        ax.plot(lam, m, 'k-', lw=0.8, label='model, η ∝ λ^-2')
        ax.plot(lam, mc, '-', color='C2', lw=0.9, label=f'× λ^{p:+.2f} (fit {W[0]}–{W[1]} µm)')
        ax.axvspan(0.70, 0.8126, color='0.92', zorder=0)
        ax.set_xlim(0.72, 1.02); ax.set_ylim(-0.1, 1.5); ax.set_title(f'SCA {sca:02d} {f}', fontsize=9)
        ax.legend(fontsize=7, loc='lower center')
fig.suptitle('grey = below the IRTF template (0.8126 µm): model held flat there')
fig.tight_layout(); fig.savefig(out + '.png', dpi=80)
df = pd.DataFrame(rows); df.to_csv(out + '.csv', index=False); print(df.round(3).to_string(index=False))
