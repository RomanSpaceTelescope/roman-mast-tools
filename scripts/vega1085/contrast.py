"""Absolute contrast of the grating features of Vega (PID 1085).

L2 pixels are MJy/sr; × pixel solid angle (meta.photometry.pixel_area,
2.78e-13 sr) gives MJy. Summing the streak gives the feature's flux in the
same calibrated units as Vega's own total, which for a source of any SED is
the photon-weighted mean  <f_ν> = ∫ f_ν T/λ dλ / ∫ T/λ dλ  (CALSPEC Vega × the
SCA throughput). Hence

  η(λ)  = streak flux per µm / Vega's flux per µm
        = prof(r)·(dr/dλ)·Ω  /  [f_ν(λ) T(λ)/λ / ∫ T/λ dλ]
          (prof: optimal-extraction amplitude in MJy/sr per radial px, tmpl
          background; dr/dλ = θ / local pixel scale; λ = (r·s − ρ0)/θ from
          the lines-only dispersion fit, dispersion_refit.json)
  C     = ∫ η v dλ / ∫ v dλ   (v = Vega's flux density per µm): the fraction
          of Vega's in-band light in one arm; gaps (saturated radii, bad
          pixels) filled with the median η shape of that filter and feature.

Usage: python contrast.py OUT FIGDIR
"""
import os, sys, glob, json, warnings
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.ndimage import binary_dilation
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_psf_grating as g
from roman_ice import throughput
from astropy.io import fits
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
warnings.filterwarnings('ignore', category=RuntimeWarning)

MODE = 'tmpl'
PIX_SR = 2.784722051476368e-13          # meta.photometry.pixel_area (sr)
ARMS = ('A1', 'A2', 'B1', 'B2')
SCALE_COL = {'A': 'scale_60', 'B': 'scale_0'}
FILTERS = ('F062', 'F087', 'F146')
FC = {'F062': '#4060c0', 'F087': '#30a060', 'F146': '#c04040'}
_V = fits.getdata(os.path.expanduser('~/.cache/roman-grating-spec/alpha_lyr_stis_012.fits'))
VWL, VFL = _V['WAVELENGTH'] / 1e4, _V['FLUX']               # µm, erg/s/cm²/Å
VFNU = VFL * (VWL * 1e4) ** 2 / 2.99792458e18 * 1e23         # Jy


def vega_per_um(lam, filt, sca):
    """Vega's calibrated flux density per µm (Jy/µm) and <f_ν> (Jy) on this SCA."""
    lt, tt = throughput(filt, sca)
    fine = np.arange(lt.min(), lt.max(), 0.0005)
    T = np.interp(fine, lt, tt)
    norm = np.trapezoid(T / fine, fine)
    fnu = np.interp(fine, VWL, VFNU)
    mean = np.trapezoid(fnu * T / fine, fine) / norm
    v = np.interp(lam, fine, fnu * T / fine / norm, left=0, right=0)
    return v, mean


def main():
    out, figs = sys.argv[1:3]
    print('throughput source:', os.environ.get('STPSF_PATH') or 'embedded WFI01 table for every SCA')
    D = json.load(open(os.path.join(out, 'dispersion_refit.json')))
    PS = pd.read_csv(os.path.join(out, 'platescale.csv'), dtype={'visit': str})
    disp = {}
    for f in FILTERS:
        for feat in 'AB':
            k = f'{f}_{feat}' if f'{f}_{feat}' in D else f'F087_{feat}'   # F062 A: saturated, use F087 A
            disp[(f, feat)] = (D[k]['full']['theta'], D[k]['full']['rho0'], k)
    rows, ETA = [], {}
    for p in sorted(glob.glob(os.path.join(out, 'parts', '*.npz'))):
        z = np.load(p)
        m = json.loads(str(z['meta']))
        f, sca, vis = m['filter'].upper(), int(m['sca']), m['visit']
        lo, hi, _ = g.band(f)
        ps = PS[PS.visit == vis]
        grid = np.arange(lo - 0.03, hi + 0.03, 0.002)
        for arm in ARMS:
            feat = arm[0]
            th, r0, _ = disp[(f, feat)]
            s = float(ps[SCALE_COL[feat]].iloc[0]) if len(ps) else PS[SCALE_COL[feat]].median()
            prof = z[f'{arm}_{MODE}'].copy()
            prof[binary_dilation(z[f'{arm}_satfrac'] > 0, iterations=3)] = np.nan
            lam = (z['r'] * s - r0) / th
            dr_dl = th / s                                          # px per µm
            streak = np.interp(grid, lam, prof, left=np.nan, right=np.nan) * dr_dl * PIX_SR * 1e6   # Jy/µm
            v, fmean = vega_per_um(grid, f, sca)
            eta = np.where(v > 0.05 * v.max(), streak / v, np.nan)
            ETA.setdefault((f, feat), []).append((len(rows), sca, arm, eta, v, grid))
            rows.append({'filt': f, 'sca': sca, 'visit': vis, 'arm': arm, 'feature': feat,
                         'vega_fnu_Jy': fmean, 'cover': float(np.isfinite(eta[v > 0.05 * v.max()]).mean())})
    R = pd.DataFrame(rows)
    # gap-filled contrast per trace: missing η from the median shape × this trace's scale
    C = np.full(len(rows), np.nan)
    for (f, feat), L in ETA.items():
        E = np.array([e for _, _, _, e, _, _ in L])
        shape = np.nanmedian(E, 0)
        for (idx, sca, arm, eta, v, grid) in L:
            ok = np.isfinite(eta) & np.isfinite(shape)
            a = np.nanmedian(eta[ok] / shape[ok]) if ok.sum() > 10 else np.nan
            fill = np.where(np.isfinite(eta), eta, a * shape)
            w = v > 0.05 * v.max()
            C[idx] = np.trapezoid(np.where(w, fill * v, 0), grid) / np.trapezoid(np.where(w, v, 0), grid)
    R['contrast'] = C
    R['dmag'] = -2.5 * np.log10(R.contrast.clip(lower=1e-12))
    R.to_csv(os.path.join(out, 'contrast.csv'), index=False)
    feat_tab = R.groupby(['filt', 'feature']).agg(C_arm_median=('contrast', 'median'),
                                                   C_arm_sd=('contrast', 'std'),
                                                   cover=('cover', 'median'), n=('contrast', 'size'))
    feat_tab['C_feature(2 arms)'] = 2 * feat_tab.C_arm_median
    feat_tab['dmag_arm'] = -2.5 * np.log10(feat_tab.C_arm_median)
    print(feat_tab.to_string(float_format=lambda x: f'{x:.3g}'))
    arm_tab = R.groupby(['filt', 'arm']).contrast.median().unstack()
    print(arm_tab.to_string(float_format=lambda x: f'{x:.3g}'))

    # ---------------- figure: η(λ) for all filters + contrast per SCA ----------------
    fig = plt.figure(figsize=(17, 10))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.25, 1], hspace=0.3, wspace=0.25)
    fits_out = {}
    for i, feat in enumerate('AB'):
        ax = fig.add_subplot(gs[0, i])
        allx, ally = [], []
        for f in FILTERS:
            L = ETA[(f, feat)]
            E = np.array([e for _, _, _, e, _, _ in L]); grid = L[0][5]
            for e in E:
                ax.plot(grid, e, c=FC[f], lw=0.25, alpha=0.25)
            med = np.nanmedian(E, 0)
            lo, hi, _ = g.band(f)
            ok = np.isfinite(med) & (grid > lo + 0.02) & (grid < hi - 0.02) & (med > 0)
            # y-range from the trace spread in band (5-95 %), every filter, so nothing is clipped
            ally += list(np.nanpercentile(E[:, ok], 5, 0)) + list(np.nanpercentile(E[:, ok], 95, 0))
            ax.plot(grid, med, c=FC[f], lw=2,
                    label=f'{f}: arm contrast {feat_tab.loc[(f, feat), "C_arm_median"]:.2e}'
                          + (' (saturated, red half)' if (f == 'F062' and feat == 'A') else ''))
        for f in FILTERS:
            if f == 'F062' and feat == 'A':
                continue
            L = ETA[(f, feat)]; grid = L[0][5]
            med = np.nanmedian(np.array([e for _, _, _, e, _, _ in L]), 0)
            lo, hi, piv = g.band(f)
            ok = np.isfinite(med) & (grid > lo + 0.02) & (grid < hi - 0.02) & (med > 0)
            pf = np.polyfit(np.log(grid[ok] / piv), np.log(med[ok]), 1)
            fits_out[f'{f}_{feat}'] = {'eta_at_pivot': float(np.exp(pf[1])), 'pivot_um': piv, 'power': float(pf[0])}
            xx = np.linspace(lo, hi, 50)
            ax.plot(xx, np.exp(np.polyval(pf, np.log(xx / piv))), 'k--', lw=0.9)
            ax.text(piv, np.exp(pf[1]) * 1.6, f'λ$^{{{pf[0]:.1f}}}$', ha='center', fontsize=9)
        ax.set_xscale('log'); ax.set_yscale('log')
        ax.set_xticks([0.5, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0]); ax.set_xticklabels(['0.5', '0.6', '0.8', '1.0', '1.2', '1.5', '2.0'])
        ax.set_xlim(0.45, 2.1)
        ally = np.array(ally); ally = ally[np.isfinite(ally) & (ally > 0)]
        ax.set_ylim(ally.min() / 1.5, ally.max() * 1.5)
        ax.set_xlabel('λ (µm)'); ax.set_ylabel('η(λ): fraction of Vega\'s light per arm')
        ax.set_title(f'feature {feat}: efficiency η(λ) per arm', fontsize=10)
        ax.legend(fontsize=7.5, loc='lower left'); ax.grid(alpha=0.3, which='both')
    # contrast vs SCA
    ax = fig.add_subplot(gs[0, 2])
    tab = feat_tab.reset_index()
    for feat, mk in (('A', 'o'), ('B', 's')):
        t = tab[tab.feature == feat]
        ax.errorbar([FILTERS.index(f) + (0.08 if feat == 'B' else -0.08) for f in t.filt], t['dmag_arm'],
                    yerr=1.0857 * t.C_arm_sd / t.C_arm_median, fmt=mk, ms=7, capsize=3, label=f'feature {feat} (one arm)')
    ax.set_xticks(range(3)); ax.set_xticklabels(FILTERS); ax.invert_yaxis()
    ax.set_ylabel('Δm = −2.5 log₁₀(C) below Vega'); ax.grid(alpha=0.3)
    ax.set_title('in-band contrast of one arm (median, ± sd)', fontsize=9)
    ax.text(0.02, 0.03, 'F062 A: red half only (blue half saturated)', transform=ax.transAxes, fontsize=8)
    ax.legend(fontsize=8)
    for j, f in enumerate(FILTERS):
        ax = fig.add_subplot(gs[1, j])
        for arm, c in zip(ARMS, ('#e8743b', '#b04a10', '#3b8fe8', '#10508f')):
            t = R[(R.filt == f) & (R.arm == arm)].groupby('sca').contrast.median()
            ax.plot(t.index, t.values, 'o-', c=c, ms=4, lw=0.8, label=arm)
        ax.set_yscale('log'); ax.set_xticks(range(1, 19)); ax.set_xlabel('SCA')
        ax.set_ylabel('arm contrast C'); ax.set_title(f'{f}: contrast per arm vs SCA (mean of 2 passes)')
        ax.grid(alpha=0.3, which='both'); ax.legend(fontsize=7, ncol=4)
    fig.suptitle('PID 1085: absolute brightness of the PSF grating features relative to Vega '
                 '(L2 MJy/sr × pixel area vs CALSPEC Vega through each SCA\'s throughput)', y=0.96)
    plt.savefig(os.path.join(figs, 'money_grating_contrast.png'), dpi=120, bbox_inches='tight')
    json.dump({'features': {f'{a}_{b}': {k: float(v) for k, v in r.items()} for (a, b), r in feat_tab.iterrows()},
               'eta_powerlaw': fits_out, 'pixel_area_sr': PIX_SR,
               'dispersion': {f'{a}_{b}': v for (a, b), v in disp.items()}},
              open(os.path.join(out, 'contrast_summary.json'), 'w'), indent=1, default=str)
    print(fits_out)


if __name__ == '__main__':
    main()
