"""Per-SCA ice-model check in the style of the CAR201 WFI16 plot: per filter, star
Δmag vs time (median, ± star scatter) with the model's predicted change.

    python -I plot_sca_model.py RAW_TREND_DIR CORR_TREND_DIR OUT_DIR [--label TEXT]

Model change at each epoch = raw − corrected (the corrected table is raw ÷ the model
factor), so it is only known at the epochs: drawn as a line through them, not a dense
time grid. Both tables come from the same stars and stitching, so this is exact.

Writes, to OUT_DIR:
  sca_model_scaNN.png   one per SCA (+ sca00 = field), 4 x 2 filter panels
  sca_model_all.png     all SCAs: per filter, 18 SCA curves of data − model vs time
                        (field data/model in the top row), one colour per SCA
  sca_model_resid.png   heat map per filter: SCA × epoch, data − model (mmag), own colour scale per filter
  sca_model.csv         the numbers behind them
"""
import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

FILTERS = ['f062', 'f087', 'f106', 'f129', 'f146', 'f158', 'f184', 'f213']


def load(d):
    csv = d if d.endswith('.csv') else sorted(glob.glob(os.path.join(d, '*_trend.csv')))[0]
    t = pd.read_csv(csv)
    t = t[t.cell_x < 0]
    mjd = t.dropna(subset=['mjd']).groupby('epoch').mjd.median()
    t = t.assign(mjd=t.epoch.map(mjd))
    return t.set_index(['filter', 'sca', 'epoch'])


def build(raw, corr):
    keys = ['dmag_mmag', 'dmag_err_mmag', 'scatter_mmag', 'n_stars', 'mjd', 'epoch_key']
    r = raw[keys]
    c = corr[['dmag_mmag', 'dmag_err_mmag', 'scatter_mmag']].add_prefix('corr_')
    m = r.join(c, how='inner').reset_index()
    m['model_mmag'] = m.dmag_mmag - m.corr_dmag_mmag
    m['resid_mmag'] = m.corr_dmag_mmag
    return m.sort_values(['filter', 'sca', 'mjd'])


def per_sca(m, sca, out, label, t0):
    d = m[m.sca == sca]
    fig, ax = plt.subplots(4, 2, figsize=(12, 9.5), sharex=True)
    for a, f in zip(ax.T.ravel(), FILTERS):
        s = d[d['filter'] == f]
        if s.empty:
            a.set_visible(False)
            continue
        x = s.mjd - t0
        a.plot(x, s.model_mmag, '-', color='tab:orange', lw=1.6, label='model (raw − corrected)')
        a.errorbar(x, s.dmag_mmag, yerr=s.scatter_mmag, fmt='o', color='0.25', ms=4,
                   ecolor='0.6', capsize=2, label='star median; ± star scatter')
        a.errorbar(x, s.dmag_mmag, yerr=s.dmag_err_mmag, fmt='none', ecolor='k', lw=1.2)
        chi = np.sqrt(np.nanmean(((s.dmag_mmag - s.model_mmag) / s.dmag_err_mmag)[s.dmag_err_mmag > 0] ** 2))
        rms = np.sqrt(np.nanmean(s.resid_mmag ** 2))
        a.set_title(f'{f.upper()}   resid rms {rms:.1f} mmag, rms/err {chi:.1f}', fontsize=10)
        a.set_ylabel('Δ mag (mmag)')
        a.grid(alpha=0.3)
    ax[0, 0].legend(fontsize=7, loc='best')
    for a in ax[-1]:
        a.set_xlabel(f'days from MJD {t0:.0f} (first epoch)')
    who = 'field (all SCAs)' if sca == 0 else f'WFI{sca:02d}'
    fig.suptitle(f'{label}\n{who}: star Δmag vs reference epoch (positive = fainter) and model; '
                 'black bar = error of the median', fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(out, f'sca_model_sca{sca:02d}.png'), dpi=110)
    plt.close(fig)


def all_scas(m, out, label, t0):
    cmap = plt.get_cmap('turbo')
    fig, ax = plt.subplots(2, 8, figsize=(22, 7), sharex=True,
                           gridspec_kw=dict(height_ratios=[1, 1.3]))
    for j, f in enumerate(FILTERS):
        fld = m[(m['filter'] == f) & (m.sca == 0)]
        a = ax[0, j]
        a.plot(fld.mjd - t0, fld.model_mmag, '-', color='tab:orange', lw=1.6, label='model')
        a.errorbar(fld.mjd - t0, fld.dmag_mmag, yerr=fld.dmag_err_mmag, fmt='o', color='k', ms=3,
                   label='field data')
        a.set_title(f.upper())
        a.grid(alpha=0.3)
        a = ax[1, j]
        for sca in range(1, 19):
            s = m[(m['filter'] == f) & (m.sca == sca)]
            a.plot(s.mjd - t0, s.resid_mmag, '.-', color=cmap((sca - 0.5) / 18), lw=0.8, ms=3)
        a.plot(fld.mjd - t0, fld.resid_mmag, 'k-', lw=2, label='field')
        a.axhline(0, color='k', lw=0.5)
        a.grid(alpha=0.3)
        a.set_xlabel('days')
    ax[0, 0].set_ylabel('field Δmag (mmag)')
    ax[1, 0].set_ylabel('data − model per SCA (mmag)')
    ax[0, 0].legend(fontsize=7)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0.5, 18.5))
    cb = fig.colorbar(sm, ax=ax[1, :], fraction=0.015, pad=0.01, ticks=range(1, 19))
    cb.set_label('SCA')
    fig.suptitle(f'{label}: field data vs model (top), residual per SCA (bottom)', fontsize=12)
    fig.savefig(os.path.join(out, 'sca_model_all.png'), dpi=110, bbox_inches='tight')
    plt.close(fig)


def resid_map(m, out, label):
    s = m[m.sca > 0]
    epochs = s.drop_duplicates('epoch').sort_values('mjd').epoch.tolist()
    fig, ax = plt.subplots(2, 4, figsize=(19, 10), sharey=True, gridspec_kw=dict(hspace=0.35))
    for a, f in zip(ax.ravel(), FILTERS):
        lim = max(np.nanpercentile(np.abs(s.resid_mmag[s['filter'] == f]), 98), 1)
        p = s[s['filter'] == f].pivot(index='sca', columns='epoch', values='resid_mmag')
        p = p.reindex(index=range(1, 19), columns=epochs)
        im = a.imshow(p.to_numpy(), cmap='RdBu_r', vmin=-lim, vmax=lim, aspect='auto')
        for (i, k), v in np.ndenumerate(p.to_numpy()):
            if np.isfinite(v):
                a.text(k, i, f'{v:.0f}', ha='center', va='center', fontsize=5.5)
        a.set_xticks(range(len(epochs)), epochs, rotation=90, fontsize=7)
        a.set_yticks(range(18), [f'{i}' for i in range(1, 19)], fontsize=7)
        a.set_title(f'{f.upper()}  (colour ±{lim:.0f} mmag)')
        fig.colorbar(im, ax=a, fraction=0.05, pad=0.02).set_label('data − model (mmag)', fontsize=7)
    for a in ax[:, 0]:
        a.set_ylabel('SCA')
    fig.suptitle(f'{label}: per-SCA residual after the ice model', fontsize=12)
    fig.savefig(os.path.join(out, 'sca_model_resid.png'), dpi=110, bbox_inches='tight')
    plt.close(fig)


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument('raw')
    p.add_argument('corr')
    p.add_argument('out')
    p.add_argument('--label', default='1043 ice model check')
    a = p.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    m = build(load(a.raw), load(a.corr))
    m.to_csv(os.path.join(a.out, 'sca_model.csv'), index=False, float_format='%.4f')
    t0 = np.floor(m.mjd.min())
    for sca in range(0, 19):
        per_sca(m, sca, a.out, a.label, t0)
    all_scas(m, a.out, a.label, t0)
    resid_map(m, a.out, a.label)
    print(f'[plot_sca_model] -> {a.out}')


if __name__ == '__main__':
    sys.exit(main())
