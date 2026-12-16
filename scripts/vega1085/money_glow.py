"""1085 Vega money plots with the recommended extraction (mf_glow, §11 of the note),
read from OUT/matched/matched_<F>_<feat>.npz (written by matched_extract.py).

  money_vega_grating_mfglow.png   spectra: 72 traces coloured by SCA, weighted median,
                                  CALSPEC Vega × λ^-1 × T; data/model with the method band
  money_matched_eta.png           η(λ) per arm: mf_glow bold, grey band = spread of
                                  mf_data / mf_stpsf / mf_glow (the extraction systematic),
                                  old fixed-P extraction dotted for reference
  money_grating_contrast_mfglow.png  in-band contrast per SCA (mf_glow), median ± systematic
Usage: python money_glow.py OUT FIGDIR   (STPSF_PATH set: per-SCA throughput)
"""
import os, sys, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import roman_psf_grating as g
from refit_dispersion import model as vega_model_median
from matched_extract import CASES, wmedian, trace_weights
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
FC = {'F062': '#4060c0', 'F087': '#30a060', 'F146': '#c04040'}
SYS = ('mf_data', 'mf_stpsf', 'mf_glow')


def load(out):
    Z = {}
    for f, feat in CASES:
        z = np.load(os.path.join(out, 'matched', f'matched_{f}_{feat}.npz'))
        Z[(f, feat)] = {k: z[k] for k in z.files}
    return Z


def spectra(Z, figs):
    fig = plt.figure(figsize=(18, 10))
    gs = fig.add_gridspec(4, 3, height_ratios=[3, 1, 3, 1], hspace=0.55, wspace=0.18)
    cm = plt.cm.viridis
    for (f, feat), z in Z.items():
        j, i = ['F062', 'F087', 'F146'].index(f), 'AB'.index(feat)
        lo, hi, _ = g.band(f); grid = z['grid']
        ib = (grid > lo + 0.015) & (grid < hi - 0.015)
        mod = vega_model_median(grid, f, -2.0, 0.003)
        mod = mod / np.nanmedian(mod[ib])
        a0 = fig.add_subplot(gs[2 * i, j]); a1 = fig.add_subplot(gs[2 * i + 1, j], sharex=a0)
        meds = {}
        for m in SYS:
            N = z[f'flux_{m}'] / np.nanmedian(z[f'flux_{m}'][:, ib], 1, keepdims=True)
            meds[m] = wmedian(N, trace_weights(N, ib))
            if m == 'mf_glow':
                for t, s in zip(N, z['sca']):
                    a0.plot(grid, t, c=cm((s - 1) / 17), lw=0.3, alpha=0.3)
        med = meds['mf_glow']
        sc = np.nansum(med[ib] * mod[ib]) / np.nansum(mod[ib] ** 2)
        a0.plot(grid, med, 'k', lw=1.6, label=f'weighted median of {len(z["sca"])} traces (mf_glow)')
        a0.plot(grid, sc * mod, c='#e03030', lw=1.2, ls='--', label='CALSPEC Vega × λ$^{-1}$ × T$_{SCA}$(λ)')
        R = np.array([meds[m] / (sc * mod) for m in SYS])
        ok = ib & np.isfinite(R[2]) & (R[2] > 0)
        p = np.polyfit(np.log(grid[ok]), np.log(R[2][ok]), 1)[0] if ok.sum() > 10 else np.nan
        a1.fill_between(grid, np.nanmin(R, 0), np.nanmax(R, 0), color='0.75', lw=0, label='spread of 3 extractions')
        a1.plot(grid, R[2], 'k', lw=1.1, label='mf_glow')
        a1.axhline(1, c='#e03030', lw=0.7, ls='--')
        wb = (grid > lo - 0.01) & (grid < hi + 0.01)
        a0.set_ylim(-0.1, 1.15 * np.nanmax(np.r_[med[wb], sc * mod[wb]])); a0.axhline(0, c='k', lw=0.4)
        a0.set_xlim(lo - 0.03, hi + 0.03); a1.set_ylim(0.75, 1.25)
        a0.set_title(f'{f}  feature {feat}   (data/model ∝ λ$^{{{p:+.2f}}}$)')
        if f == 'F062' and feat == 'A':
            a0.text(0.03, 0.75, 'streak saturated\n(blue half lost)', transform=a0.transAxes, fontsize=9)
        a0.legend(fontsize=7, loc='upper right'); plt.setp(a0.get_xticklabels(), visible=False)
        a1.set_xlabel('λ (µm)'); a1.set_ylabel('data / model'); a1.grid(alpha=0.3)
        if (f, feat) == ('F087', 'A'):
            a1.legend(fontsize=7, loc='lower left', ncol=2)
        a0.set_ylabel('normalised flux')
    sm = plt.cm.ScalarMappable(cmap=cm, norm=plt.Normalize(1, 18))
    fig.colorbar(sm, ax=fig.axes, fraction=0.012, pad=0.01, label='SCA (WFI)')
    fig.suptitle('PID 1085: Vega seen through the PSF grating streaks — core matched filter + glow templates', y=0.94)
    plt.savefig(os.path.join(figs, 'money_vega_grating_mfglow.png'), dpi=130, bbox_inches='tight'); plt.close()


def eta(Z, figs):
    fig, ax = plt.subplots(1, 2, figsize=(16, 6.5))
    for (f, feat), z in Z.items():
        a = ax['AB'.index(feat)]; grid = z['grid']; lo, hi, _ = g.band(f)
        w = (grid > lo - 0.005) & (grid < hi + 0.005)
        E = np.array([np.nanmedian(z[f'eta_{m}'], 0) for m in SYS])
        a.fill_between(grid[w], np.nanmin(E, 0)[w], np.nanmax(E, 0)[w], color=FC[f], alpha=0.22, lw=0)
        a.plot(grid[w], E[2][w], c=FC[f], lw=2.0, label=f'{f}: core matched filter + glow (mf_glow)')
        a.plot(grid[w], np.nanmedian(z['eta_old'], 0)[w], c=FC[f], lw=0.9, ls=':', label=f'{f}: old fixed P (±4 px)')
    for i, feat in enumerate('AB'):
        a = ax[i]
        a.fill_between([], [], color='0.6', alpha=0.4, label='band = spread of data-P / STPSF / mf_glow')
        a.set_xscale('log'); a.set_yscale('log'); a.grid(alpha=0.3, which='both')
        a.set_xticks([0.5, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0]); a.set_xticklabels(['0.5', '0.6', '0.8', '1.0', '1.2', '1.5', '2.0'])
        a.set_xlabel('λ (µm)'); a.set_ylabel("η(λ): fraction of Vega's light in one arm (total)")
        a.set_title(f'feature {feat}: grating efficiency per arm (72 traces, 18 SCAs)')
        a.legend(fontsize=7.5, loc='lower left')
    ax[0].text(0.6, 0.93, 'F062 A: saturated blue half', transform=ax[0].transAxes, fontsize=8)
    plt.tight_layout(); plt.savefig(os.path.join(figs, 'money_matched_eta.png'), dpi=130); plt.close()


def contrast(Z, figs):
    fig, ax = plt.subplots(1, 2, figsize=(14, 5.5), sharex=True)
    rows = []
    for (f, feat), z in Z.items():
        C = z['C_mf_glow']
        if not np.isfinite(C).any():
            continue
        a = ax['AB'.index(feat)]
        off = {'F062': -0.2, 'F087': 0, 'F146': 0.2}[f]
        a.plot(z['sca'] + off, C, 'o', c=FC[f], ms=4, alpha=0.7, mec='none', label=f'{f}: one arm, one exposure')
        meds = [np.nanmedian(z[f'C_{m}']) for m in SYS]
        a.axhline(meds[2], c=FC[f], lw=1.5)
        a.axhspan(min(meds), max(meds), color=FC[f], alpha=0.15, lw=0)
        rows.append(f'{f} {feat}: {meds[2]:.3g} (range {min(meds):.3g}–{max(meds):.3g})')
    for i, feat in enumerate('AB'):
        ax[i].set_yscale('log'); ax[i].grid(alpha=0.3, which='both'); ax[i].set_xticks(range(1, 19))
        ax[i].set_xlabel('SCA (WFI)'); ax[i].set_ylabel('in-band contrast per arm (streak / Vega)')
        ax[i].set_title(f'feature {feat}: line = median (mf_glow), band = extraction systematic')
        ax[i].legend(fontsize=7.5)
    plt.tight_layout(); plt.savefig(os.path.join(figs, 'money_grating_contrast_mfglow.png'), dpi=130); plt.close()
    print('\n'.join(rows))


if __name__ == '__main__':
    out, figs = sys.argv[1:3]
    Z = load(out)
    spectra(Z, figs); eta(Z, figs)   # contrast figure: money_contrast_glow.py (6-panel layout)
