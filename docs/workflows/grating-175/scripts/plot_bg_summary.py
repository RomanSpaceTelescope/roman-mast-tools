"""Clean summary of bg_methods_11umi.py: side (the PR's), ring (tool default), Fourier background + clipped
Gaussian optimal extraction, joint fit + clip; with the K4 III template (IRTF HD 207991 x lambda x lambda^-2 x
F129, as roman-grating-spec models it) scaled to each, and data / template below."""
import os, sys, json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import warnings; warnings.simplefilter('ignore', RuntimeWarning)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../../..'))
import roman_grating_spec as rgs
pre = sys.argv[1]
z = np.load(pre + '.npz'); meta = json.loads(str(z['meta']))
SHOW = [('side', 'C0', 'side strips + box sum (PR)'), ('ring', 'C1', 'ring median + box sum (tool default)'),
        ('fourier+opt+clip', 'C3', 'Fourier ring + Gaussian optimal, clipped'), ('joint+clip', 'k', 'joint Gaussian + line, clipped')]
K = {'A': 374.7, 'B': 590.4}; LO, HI = 1.13, 1.45
TL, TF, _ = rgs.load_template(irtf='K4-III_HD207991', cache_dir=os.environ.get('ROMAN_GRATING_TEMPLATES', os.path.expanduser('~/.cache/roman-grating-spec')))
TELL = rgs.parse_ranges(rgs.TELLURIC_DEFAULT)
fig, ax = plt.subplots(3, 2, figsize=(15, 10), gridspec_kw=dict(height_ratios=[2.2, 1, 1]), sharex='col')
for j, (f, arms) in enumerate([('A', ['A1', 'A2']), ('B', ['B1', 'B2'])]):
    r = z[f'{arms[0]}__r']; lam = r / K[f]
    sig = np.mean([meta[a]['sigma'] for a in arms])
    m = rgs.model_trace(lam, TL, TF, 'F129', 1, -2.0, 2.45 / K[f])
    ib = (lam > LO + .01) & (lam < HI - .01)
    clean = ib.copy()
    for lo_, hi_ in TELL: clean &= ~((lam > lo_) & (lam < hi_))
    for meth, col, lab in SHOW:
        T = np.vstack([z[f'{a}__{meth}'] for a in arms]); med = np.nanmedian(T, 0)
        nz = 1.4826 * np.nanmedian(np.abs(T - med), 0) / np.sqrt(np.isfinite(T).sum(0))
        a_ = rgs.fit_scale(med, m, clean)
        p, pe = rgs.powerlaw_index(lam, med / (a_ * m), clean)
        lw = 0.8 if meth in ('side', 'ring') else 1.5
        ax[0, j].plot(r, med, color=col, lw=lw, label=f'{lab}: extra λ^{p:+.2f}±{pe:.2f}')
        ratio = med / (a_ * m)
        ax[1, j].plot(r, np.where(m > .3 * np.nanmax(m), ratio, np.nan), color=col, lw=lw)
        ax[2, j].plot(r, nz, color=col, lw=lw)
    a_ = rgs.fit_scale(np.nanmedian(np.vstack([z[f'{a}__fourier+opt+clip'] for a in arms]), 0), m, clean)
    ax[0, j].plot(r, a_ * m, color='grey', lw=2.5, alpha=.45, zorder=0, label='K4 III × λ × λ$^{-2}$ × F129 (scaled)')
    for a in ax[:, j]:
        a.axvline(K[f] * LO, color='grey', ls=':'); a.axvline(K[f] * HI, color='grey', ls=':')
        for lo_, hi_ in TELL:
            if lo_ * K[f] < r.max() and hi_ * K[f] > r.min(): a.axvspan(lo_ * K[f], hi_ * K[f], color='grey', alpha=.1, lw=0)
    top = np.nanmax(a_ * m)
    ax[0, j].set_ylim(-.15 * top, 1.45 * top); ax[0, j].axhline(0, color='grey', lw=.5)
    ax[0, j].set_title(f'feature {f}: median of {len(arms)} arms × 24 exposures (k = {K[f]} px/µm)', fontsize=10)
    ax[0, j].legend(fontsize=7.5, loc='upper right'); ax[0, j].set_ylabel('DN/s per radial px')
    ax[1, j].axhline(1, color='grey', lw=.5); ax[1, j].set_ylim(0.5, 1.5); ax[1, j].set_ylabel('data / template')
    ax[2, j].set_ylabel('error of the median'); ax[2, j].set_xlabel('r from the star (px)')
    ax[2, j].set_ylim(0, np.nanpercentile(1.4826 * np.nanmedian(np.abs(np.vstack([z[f'{a}__side'] for a in arms]) - np.nanmedian(np.vstack([z[f'{a}__side'] for a in arms]), 0)), 0) / np.sqrt(48), 97) * 1.3)
    sec = ax[0, j].secondary_xaxis('top', functions=(lambda x, k=K[f]: x / k, lambda l, k=K[f]: l * k)); sec.set_xlabel('λ (µm)')
fig.suptitle('11 UMi, 1028 EP14 P17 SCA 1, F129: background + extraction (raw DN/s; grey band = template telluric gap)', fontsize=11)
fig.tight_layout(); fig.savefig(pre + '_summary.png', dpi=110); print('wrote', pre + '_summary.png')
