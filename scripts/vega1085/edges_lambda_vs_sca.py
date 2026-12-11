"""Band-edge wavelength vs SCA (PID 1085 Vega grating streaks) against the
per-SCA STPSF throughput.

Data:  λ_edge = (r_edge · s_i − ρ0) / θ  per exposure and feature (A, B; both
       arms averaged), r_edge from analyze.step_edge (edges_tmpl.csv),
       s_i the local pixel scale along the arm, θ and ρ0 the 'full' dispersion
       refit of that filter and feature (dispersion_refit.json).
Model: the same step fit on CALSPEC Vega × λ^(1+p) × T_SCA(λ) (per-SCA STPSF
       throughput, $STPSF_PATH), blurred like the data and sampled in the same
       radius steps, so spectral slope and blur bias data and model alike.
Usage: python edges_lambda_vs_sca.py OUT FIGDIR   (needs STPSF_PATH)
"""
import os, sys, json, warnings
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from analyze import step_edge, K0
import roman_psf_grating as g
from roman_ice import throughput
from astropy.io import fits
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
warnings.filterwarnings('ignore')

SCALE_COL = {'A': 'scale_60', 'B': 'scale_0'}
CASES = [('F062', 'B'), ('F087', 'A'), ('F087', 'B'), ('F146', 'A'), ('F146', 'B')]
_V = fits.getdata(os.path.expanduser('~/.cache/roman-grating-spec/alpha_lyr_stis_012.fits'))
VWL, VFL = _V['WAVELENGTH'] / 1e4, _V['FLUX']


def model_edges(filt, sca, feat, theta, rho0, s, p, sig_um):
    """Step-fit edges (µm) of the model profile on this exposure's radius grid."""
    lo, hi, _ = g.band(filt)
    r = np.arange(K0[feat] * (lo - 0.15), K0[feat] * (hi + 0.15), 1.0)
    lam = (r * s - rho0) / theta
    fine = np.arange(lam.min() - 0.05, lam.max() + 0.05, 0.0002)
    lt, tt = throughput(filt, sca)
    m = np.interp(fine, VWL, VFL) * fine ** (1 + p) * np.interp(fine, lt, tt, left=0, right=0)
    m = gaussian_filter1d(m, sig_um / 0.0002)
    prof = np.interp(lam, fine, m)
    k = theta / s
    rb, _, _ = step_edge(r, prof, k * lo, -1)
    rr, _, _ = step_edge(r, prof, k * hi, +1)
    tol = lambda x: (x * s - rho0) / theta if x else np.nan
    return tol(rb), tol(rr)


def stpsf_halfmax(filt, sca):
    lt, tt = throughput(filt, sca)
    h = np.flatnonzero(tt >= 0.5 * tt.max())
    return lt[h[0]], lt[h[-1]]


def main():
    out, figs = sys.argv[1:3]
    if not os.environ.get('STPSF_PATH'):
        sys.exit('set STPSF_PATH (source ~/env.sh): per-SCA throughput needed')
    D = json.load(open(os.path.join(out, 'dispersion_refit.json')))
    E = pd.read_csv(os.path.join(out, 'edges_tmpl.csv'), dtype={'visit': str})
    PS = pd.read_csv(os.path.join(out, 'platescale.csv'), dtype={'visit': str})
    M = E[E.arm.isin(['A', 'B'])].merge(PS, on=['visit', 'filt', 'sca'], how='left')
    rows = []
    for filt, feat in CASES:
        d = D[f'{filt}_{feat}']['full']
        th, r0, p, sig = d['theta'], d['rho0'], d['p'], d['sigma_um']
        for r in M[(M.filt == filt) & (M.feature == feat)].itertuples():
            s = getattr(r, SCALE_COL[feat])
            if not np.isfinite(s):
                s = PS[SCALE_COL[feat]].median()
            mb, mr = model_edges(filt, r.sca, feat, th, r0, s, p, sig)
            hb, hr = stpsf_halfmax(filt, r.sca)
            rows.append({'filt': filt, 'feature': feat, 'sca': r.sca, 'pass': r._2,
                         'lam_blue': (r.r_blue * s - r0) / th if np.isfinite(r.r_blue) else np.nan,
                         'lam_red': (r.r_red * s - r0) / th if np.isfinite(r.r_red) else np.nan,
                         'model_blue': mb, 'model_red': mr, 'stpsf_blue_halfmax': hb, 'stpsf_red_halfmax': hr})
    T = pd.DataFrame(rows)
    T.to_csv(os.path.join(out, 'edges_lambda_vs_sca.csv'), index=False)

    filters = ['F062', 'F087', 'F146']
    fig, ax = plt.subplots(2, 3, figsize=(17, 8.5), sharex=True)
    stats = {}
    for j, filt in enumerate(filters):
        for i, (side, name) in enumerate((('blue', 'blue edge'), ('red', 'red edge'))):
            a = ax[i, j]
            t = T[T.filt == filt]
            mod = t.groupby('sca')[f'model_{side}'].median()
            hm = t.groupby('sca')[f'stpsf_{side}_halfmax'].median()
            ref = np.nanmedian(mod)
            a.plot(mod.index, (mod - ref) * 1e4, 'k-', lw=1.6, label='STPSF T_SCA (same step fit on the model)')
            a.plot(hm.index, (hm - np.nanmedian(hm)) * 1e4, c='0.6', ls='--', lw=1,
                   label='STPSF half-max (0.001 µm grid)')
            for feat, mk, c in (('A', 'o', '#e8743b'), ('B', 's', '#3b8fe8')):
                q = t[t.feature == feat]
                if q[f'lam_{side}'].notna().sum() < 4:
                    continue
                dd_all = (q[f'lam_{side}'] - q[f'model_{side}']) * 1e4
                mad = 1.4826 * np.nanmedian(np.abs(dd_all - np.nanmedian(dd_all)))
                q = q[np.abs(dd_all - np.nanmedian(dd_all)) < max(5 * mad, 15)]   # failed edges (F146 red: 2 µm is faint)
                gq = q.groupby('sca')[f'lam_{side}']
                mean, sd = gq.median(), gq.std()
                off = np.nanmedian(q[f'lam_{side}'] - q[f'model_{side}']) * 1e4
                dd = (q[f'lam_{side}'] - q[f'model_{side}']).values * 1e4
                stats[f'{filt}_{feat}_{side}'] = {'offset_A': float(off), 'rms_after_model_A': float(np.nanstd(dd - np.nanmedian(dd))),
                                                  'rms_raw_A': float(np.nanstd(q[f'lam_{side}'] * 1e4)),
                                                  'n': int(np.isfinite(dd).sum()), 'n_rejected': int(len(dd_all) - len(q)),
                                                  'stpsf_p2p_A': float((mod.max() - mod.min()) * 1e4)}
                a.errorbar(mean.index + (0.15 if feat == 'B' else -0.15), (mean - ref) * 1e4 - off, yerr=sd * 1e4,
                           fmt=mk, c=c, ms=5, capsize=2,
                           label=f'feature {feat} (median of 2 passes, shifted {off:+.0f} Å)')
            a.axhline(0, c='k', lw=0.4)
            a.set_title(f'{filt} {name}: λ ≈ {ref:.4f} µm', fontsize=10)
            a.set_ylabel('Δλ_edge vs SCA median (Å)'); a.grid(alpha=0.3)
            if i == 1:
                a.set_xlabel('SCA'); a.set_xticks(range(1, 19))
            a.legend(fontsize=7, loc='best')
    fig.suptitle('PID 1085 Vega: band-edge wavelength per SCA from the grating streaks vs the per-SCA STPSF throughput\n'
                 'data: λ = (r_edge · local pixel scale − ρ0) / θ; each feature shifted by its median offset from the model (printed)',
                 fontsize=11)
    plt.tight_layout()
    plt.savefig(os.path.join(figs, 'money_edge_lambda_vs_sca.png'), dpi=120)
    json.dump(stats, open(os.path.join(out, 'edges_lambda_vs_sca.json'), 'w'), indent=1)
    for k, v in stats.items():
        print(k, {a: round(b, 1) for a, b in v.items()})


if __name__ == '__main__':
    main()
