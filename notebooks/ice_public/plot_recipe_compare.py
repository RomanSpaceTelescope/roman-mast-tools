"""Compare ice correction factors of three models for one SCA, per star, as the change since
the star's own EP3 P1 factor (what roman-trend sees; constants cancel).

  v3        roman-ice-public factors v3 (BOSZ SED, per-SCA stpsf, flight QE noS0)
  ours      paterson_factors.py --recipe ours   (CAR-201 bundle, our band weight)
  car201    paterson_factors.py --recipe car201 (CAR-201 bundle, their recipe)

python -I plot_recipe_compare.py --sca 1 --out-dir DIR
Writes DIR/recipe_compare_scaNN_{changes,diff,scatter}.png and _summary.csv.
"""
import argparse
import os

import numpy as np
import pandas as pd

R = 's3-nexus/01043/analysis/ice_public'
RUNS = {'v3': f'{R}/v3boszqe_noS0_p7/factors', 'ours': f'{R}/paterson_qe_noS0_p7/factors',
        'car201': f'{R}/paterson_car201recipe_p7/factors'}
LABEL = {'v3': 'v3 (our model, our recipe)', 'ours': 'CAR-201 bundle, our recipe',
         'car201': 'CAR-201 bundle, their recipe'}
COLOR = {'v3': '#2a78d6', 'ours': '#1baf7a', 'car201': '#eb6834'}
FILTERS = ('f062', 'f087', 'f106', 'f129', 'f146', 'f158', 'f184', 'f213')
REF = 301


def load(sca):
    out = None
    for k, d in RUNS.items():
        t = pd.read_parquet(os.path.join(d, 'parts', f'factors_sca{sca:02d}.parquet'),
                            columns=['roman_source_id', 'exp_label', 'filter', 'factor'])
        t = t.rename(columns={'factor': k})
        out = t if out is None else out.merge(t, on=['roman_source_id', 'exp_label', 'filter'])
    out['filter'] = out['filter'].str.lower()
    s = out.exp_label.str[5:10]
    out['vkey'] = s.str[:2].astype(int) * 100 + s.str[2:].astype(int)
    return out


def changes(d):
    """% change of each model's factor vs the star's mean factor at EP3 P1 (same filter)."""
    ref = d[d.vkey == REF].groupby(['roman_source_id', 'filter'])[list(RUNS)].mean()
    d = d.join(ref, on=['roman_source_id', 'filter'], rsuffix='_ref').dropna(subset=['v3_ref'])
    for k in RUNS:
        d[f'c_{k}'] = 100 * (d[k] / d[f'{k}_ref'] - 1)
    # per star x pass mean (several exposures per pass)
    return d.groupby(['roman_source_id', 'filter', 'vkey'])[[f'c_{k}' for k in RUNS]].mean().reset_index()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--sca', type=int, default=1)
    ap.add_argument('--out-dir', required=True)
    a = ap.parse_args()
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'axes.edgecolor': '#b5b4ae', 'axes.labelcolor': '#52514e',
                         'xtick.color': '#52514e', 'ytick.color': '#52514e', 'axes.grid': True,
                         'grid.color': '#e8e7e2', 'grid.linewidth': 0.6})
    os.makedirs(a.out_dir, exist_ok=True)
    c = changes(load(a.sca))
    vk = sorted(c.vkey.unique())
    vlab = [f'{v // 100}.{v % 100}' for v in vk]
    pre = c.vkey < 402
    tag = f'WFI{a.sca:02d}'

    # 1) median change since EP3 P1 per model (the predicted ice signal), 16-84 % band
    fig, axs = plt.subplots(2, 4, figsize=(16, 7), sharex=True)
    for f, ax in zip(FILTERS, axs.ravel()):
        q = c[c['filter'] == f]
        for k in RUNS:
            g = q.groupby('vkey')[f'c_{k}']
            x = np.searchsorted(vk, g.median().index)
            ax.fill_between(x, g.quantile(0.16), g.quantile(0.84), color=COLOR[k], alpha=0.12, lw=0)
            ax.plot(x, g.median(), '-o', ms=3.5, lw=1.6, color=COLOR[k], label=LABEL[k])
        ax.axvline(np.searchsorted(vk, 402) - 0.5, color='#b5b4ae', ls='--', lw=0.8)
        ax.set_title(f.upper(), fontsize=10)
    for ax in axs[-1]:
        ax.set_xticks(range(len(vk)))
        ax.set_xticklabels(vlab, rotation=90, fontsize=7)
    for ax in axs[:, 0]:
        ax.set_ylabel('model factor change\nvs star\'s EP3 P1 (%)')
    axs[0, 0].legend(fontsize=7, frameon=False)
    fig.suptitle(f'{tag}: predicted ice signal per star (median, 16-84 %); dashed = roll; '
                 'post-roll stars are on new positions', fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(a.out_dir, f'recipe_compare_sca{a.sca:02d}_changes.png'), dpi=110)
    plt.close(fig)

    # 2) differences of the per-star change: their recipe - v3, their recipe - our recipe
    fig, axs = plt.subplots(2, 4, figsize=(16, 7), sharex=True)
    pairs = (('car201', 'v3', '#eb6834'), ('car201', 'ours', '#6250d6'), ('ours', 'v3', '#1baf7a'))
    rows = []
    for f, ax in zip(FILTERS, axs.ravel()):
        q = c[c['filter'] == f]
        for p1, p0, col in pairs:
            dd = q[f'c_{p1}'] - q[f'c_{p0}']
            g = dd.groupby(q.vkey)
            x = np.searchsorted(vk, g.median().index)
            ax.fill_between(x, g.quantile(0.16), g.quantile(0.84), color=col, alpha=0.12, lw=0)
            ax.plot(x, g.median(), '-o', ms=3.5, lw=1.6, color=col, label=f'{p1} - {p0}')
            for v, med, lo, hi in zip(g.median().index, g.median(), g.quantile(0.16), g.quantile(0.84)):
                rows.append(dict(filter=f, vkey=v, pair=f'{p1}-{p0}', median=med, p16=lo, p84=hi,
                                 n=int(g.size()[v])))
        ax.axhline(0, color='#52514e', lw=0.8)
        ax.axvline(np.searchsorted(vk, 402) - 0.5, color='#b5b4ae', ls='--', lw=0.8)
        ax.set_title(f.upper(), fontsize=10)
    for ax in axs[-1]:
        ax.set_xticks(range(len(vk)))
        ax.set_xticklabels(vlab, rotation=90, fontsize=7)
    for ax in axs[:, 0]:
        ax.set_ylabel('difference of predicted\nchange (% points)')
    axs[0, 0].legend(fontsize=7, frameon=False)
    fig.suptitle(f'{tag}: how much the predicted ice signal differs between models '
                 '(median and 16-84 % over stars)', fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(a.out_dir, f'recipe_compare_sca{a.sca:02d}_diff.png'), dpi=110)
    plt.close(fig)
    pd.DataFrame(rows).to_csv(os.path.join(a.out_dir, f'recipe_compare_sca{a.sca:02d}_summary.csv'),
                              index=False)

    # 3) star by star at the largest pre-roll change (EP3 P6): their recipe vs v3
    last = c[pre & (c.vkey == max(v for v in vk if v < 402 and v != 401))]
    fig, axs = plt.subplots(2, 4, figsize=(16, 7.5))
    for f, ax in zip(FILTERS, axs.ravel()):
        q = last[last['filter'] == f]
        ax.hexbin(q.c_v3, q.c_car201, gridsize=50, mincnt=1, cmap='Blues', bins='log')
        lo, hi = np.nanpercentile(np.r_[q.c_v3, q.c_car201], [0.5, 99.5])
        ax.plot([lo, hi], [lo, hi], color='#eb6834', lw=1)
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_title(f'{f.upper()}  (n = {len(q)})', fontsize=10)
        ax.set_xlabel('v3 change (%)')
    for ax in axs[:, 0]:
        ax.set_ylabel('their recipe change (%)')
    fig.suptitle(f'{tag}: per-star predicted change at EP3 P6 vs EP3 P1, their recipe vs v3 '
                 '(line = equal)', fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(a.out_dir, f'recipe_compare_sca{a.sca:02d}_scatter.png'), dpi=110)
    plt.close(fig)
    print(pd.DataFrame(rows).query('vkey < 402').groupby(['filter', 'pair'])['median']
          .agg(lambda v: v.abs().max()).unstack().round(3).to_string())


if __name__ == '__main__':
    main()
