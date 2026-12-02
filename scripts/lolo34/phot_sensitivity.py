"""How much does the lamp-on PSF-core change move the photometry? (pass 27 F106 dumo stamps)
Stamps (dump_star_stamps.py): T = lamp-off star − sky, R = on − off − P, so the lamp-on star = T + R. 15×15 px,
centred on the lamp-off peak pixel; same pixel grid in both images.
(1) Aperture size: Σ_r(T + R − c) / Σ_r T − 1 for r = 1, 2, 3, 5 px; c = median of R at 6–7 px (local offset).
(2) PSF fits: amplitude + constant over r ≤ 4 px, weights 1/sig². PSFs per SCA from bright stars (F > 100):
    PSF_off = stack of T/F,  PSF_on(level) = stack of (T + R)/ΣT of the same stars.
    'fixed'        : PSF_off fitted to the off and to the on stamp
    'per-exposure' : PSF_off to off, PSF_on to on
    ratio = A_on / A_off − 1.
Stacks are of integer-centred stars, so they are a bit broader than a true PSF; the same for both images.
usage: python phot_sensitivity.py STAMP_DIR OUTDIR"""
import glob, re, sys, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sd, out = sys.argv[1:3]; os.makedirs(out, exist_ok=True)
o = np.arange(-7, 8); yy, xx = np.meshgrid(o, o, indexing='ij'); rr = np.hypot(xx, yy)
RAD = [1, 2, 3, 5]; NORM_R = [2, 3, 4, 7]; FITR = rr <= 4; ANN = (rr >= 6) & (rr <= 7)

def fit_amp(img, sig, psf):
    """per-star weighted LSQ of img on [psf, 1] over FITR; returns amplitude."""
    y = img[:, FITR]; w = 1 / np.maximum(sig[:, FITR], 1e-6) ** 2
    p = psf[FITR]; one = np.ones_like(p)
    w = np.where(np.isfinite(y) & np.isfinite(w), w, 0); y = np.nan_to_num(y)
    Spp, Sp1, S11 = (w * p * p).sum(1), (w * p).sum(1), w.sum(1)
    Spy, S1y = (w * p * y).sum(1), (w * y).sum(1)
    det = Spp * S11 - Sp1 ** 2
    return (Spy * S11 - Sp1 * S1y) / det

rows = []
for f in sorted(glob.glob(f'{sd}/*_sca*_c*.npz')):
    m = re.search(r'_sca(\d+)_c(\d+)\.npz', f); sca, c = int(m[1]), int(m[2])
    z = np.load(f); R, T, sig = (z[k].astype(float) for k in ('R', 'T', 'sig'))
    cR = np.nanmedian(R[:, ANN], 1)[:, None, None]
    ON = T + R - cR
    F = np.nansum(T[:, rr <= 3], 1)
    d = {'sca': sca, 'c': c, 'F': F}
    for r in RAD:
        a = rr <= r; d[f'ap{r}'] = 100 * (np.nansum(ON[:, a], 1) / np.nansum(T[:, a], 1) - 1)
    br = F > 100
    psf_off = np.nanmean(T[br] / F[br, None, None], 0)
    psf_on = np.nanmean(ON[br] / F[br, None, None], 0)
    A_off = fit_amp(T, sig, psf_off)
    d['psf_fixed'] = 100 * (fit_amp(ON, sig, psf_off) / A_off - 1)
    # rebuilt PSF: the normalisation radius sets the flux scale (same radius for psf_off and psf_on)
    for nr in NORM_R:
        pn = psf_on * psf_off[rr <= nr].sum() / psf_on[rr <= nr].sum()
        d[f'psf_perexp_n{nr}'] = 100 * (fit_amp(ON, sig, pn) / A_off - 1)
    d['psf_perexp'] = d['psf_perexp_n7']
    d['psf_shape_change_ap3'] = 100 * (psf_on[rr <= 3].sum() / psf_off[rr <= 3].sum() - 1)
    rows.append(pd.DataFrame(d))
D = pd.concat(rows, ignore_index=True)
e = np.array([10, 30, 100, 300, 1000, 4000]); xc = np.sqrt(e[:-1] * e[1:])
cols = ['ap1', 'ap2', 'ap3', 'ap5', 'psf_fixed'] + [f'psf_perexp_n{n}' for n in NORM_R]
tab = []
for c in sorted(D.c.unique()):
    for lo, hi in zip(e[:-1], e[1:]):
        g = D[(D.c == c) & (D.F >= lo) & (D.F < hi)]
        if len(g) < 30: continue
        rec = {'counts': c, 'F_lo': lo, 'F_hi': hi, 'n': len(g)}
        for k in cols:
            v = g[k].replace([np.inf, -np.inf], np.nan).dropna(); md = v.median()
            rec[k] = md; rec[k + '_err'] = 1.858 * (v - md).abs().median() / np.sqrt(len(v))
        # SCA-to-SCA spread of the bin median (what a field-wide vs per-SCA correction faces)
        for k in ['ap3', 'psf_fixed'] + [f'psf_perexp_n{n}' for n in NORM_R]:
            rec[k + '_sca_rms'] = g.groupby('sca')[k].median().std()
        tab.append(rec)
Tb = pd.DataFrame(tab); Tb.to_csv(f'{out}/phot_sensitivity.csv', index=False)
pd.set_option('display.width', 250); print(Tb[['counts', 'F_lo', 'n'] + cols].round(3).to_string()); print(Tb[['counts', 'F_lo'] + [c for c in Tb if c.endswith('_sca_rms')]].round(3).to_string())
LV = sorted(D.c.unique())
fig, axs = plt.subplots(2, len(LV), figsize=(5.8 * len(LV), 9.5), sharex=True)
for j, c in enumerate(LV):
    q = Tb[Tb.counts == c]; x = np.sqrt(q.F_lo * q.F_hi)
    for r, mk in zip(RAD, 'v^os'):
        axs[0, j].errorbar(x, q[f'ap{r}'], q[f'ap{r}_err'], fmt=mk + '-', label=f'aperture r = {r} px')
    axs[1, j].errorbar(x, q['ap3'], q['ap3_err'], fmt='ko-', label='aperture r = 3 px')
    axs[1, j].errorbar(x, q['psf_fixed'], q['psf_fixed_err'], fmt='s-', c='C3', label='PSF fit, fixed lamp-off PSF')
    for nr, cc in zip(NORM_R, ['C9', 'C2', 'C4', 'C8']):
        axs[1, j].errorbar(x, q[f'psf_perexp_n{nr}'], q[f'psf_perexp_n{nr}_err'], fmt='D--', c=cc, ms=4, label=f'PSF rebuilt from lamp-on, normalised r ≤ {nr} px')
    axs[0, j].set_title(f'LED {c}: aperture photometry, lamp-on / lamp-off − 1')
    axs[1, j].set_title(f'LED {c}: PSF-fit vs aperture')
    for a in axs[:, j]: a.axhline(0, c='k', lw=.5); a.set_xscale('log'); a.legend(fontsize=8)
    axs[1, j].set_xlabel('lamp-off aperture flux (DN/s)')
for a in axs[:, 0]: a.set_ylabel('flux change, % of star flux')
fig.suptitle('Does the lamp-on PSF-core change move photometry? Pass 27 F106 dumo, 18 SCAs, isolated stars (local 6–7 px offset removed)')
fig.tight_layout(); fig.savefig(f'{out}/phot_sensitivity.png', dpi=120)
