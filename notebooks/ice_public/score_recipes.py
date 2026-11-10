"""Score ice models directly on the photometry: per star, observed raw aper_dumo flux change
since its own segment reference minus each model's predicted change (same pixels, so no flat
term). Segment 1: EP3 P1 -> EP4 P1 (ref EP3 P1); segment 2: EP4 P2 on (ref EP4 P2).

Per filter x pass: bias = median over SCAs of the SCA median residual; sca_rms = rms of SCA
medians about it; star_rstd = median over SCAs of the robust std (1.4826 MAD) over stars.
EP3 F062 exposure 1 is dropped (as the trends). No COG / aperture correction: it is per
exposure x SCA, the same for every model, so it moves all models' bias together.

python -I score_recipes.py --out-dir DIR
"""
import argparse
import os

import numpy as np
import pandas as pd

R = 's3-nexus/01043/analysis/ice_public'
RUNS = {'v3': f'{R}/v3boszqe_noS0_p7/factors', 'ours': f'{R}/paterson_qe_noS0_p7/factors',
        'car201': f'{R}/paterson_car201recipe_p7/factors'}
LABEL = {'raw': 'no correction', 'v3': 'v3 (ours)', 'ours': 'CAR-201 bundle, our recipe',
         'car201': 'CAR-201 bundle, their recipe'}
COLOR = {'raw': '#52514e', 'v3': '#2a78d6', 'ours': '#1baf7a', 'car201': '#eb6834'}
FILTERS = ('f062', 'f087', 'f106', 'f129', 'f146', 'f158', 'f184', 'f213')
DET = 's3-nexus/01043/catalog_ice/01043_detections.csv'
STARS = f'{R}/snapshot/stars.csv'


def rstd(v):
    v = v[np.isfinite(v)]
    return 1.4826 * np.median(np.abs(v - np.median(v))) if v.size > 5 else np.nan


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out-dir', required=True)
    ap.add_argument('--runs', nargs='+', help='NAME=FACTOR_DIR[:COLUMN] (default: v3, ours, car201)')
    ap.add_argument('--filters', nargs='+', default=list(FILTERS))
    a = ap.parse_args()
    global RUNS, FILTERS_USE
    cols_of = {k: 'factor' for k in RUNS}
    if a.runs:
        RUNS, cols_of = {}, {}
        for r in a.runs:
            name, rest = r.split('=', 1)
            path, _, col = rest.partition(':')
            RUNS[name], cols_of[name] = path, col or 'factor'
            COLOR.setdefault(name, None)
            LABEL.setdefault(name, name)
    FILTERS_USE = [f.lower() for f in a.filters]
    os.makedirs(a.out_dir, exist_ok=True)
    stars = set(pd.read_csv(STARS).roman_source_id)
    cols = ['roman_source_id', 'exp_label', 'filter', 'sca', 'kind', 'flux_aper_dumo']
    parts = []
    for ch in pd.read_csv(DET, usecols=cols, chunksize=3_000_000):
        ch = ch[(ch.kind == 'point') & ch.roman_source_id.isin(stars) & (ch.flux_aper_dumo > 0)
                & ch['filter'].str.lower().isin(FILTERS_USE)]
        parts.append(ch.drop(columns='kind'))
    det = pd.concat(parts, ignore_index=True)
    det['filter'] = det['filter'].str.lower()
    print(f'{len(det)} raw point detections', flush=True)
    rows = []
    for sca in range(1, 19):
        d = det[det.sca == sca]
        for k, path in RUNS.items():
            f = pd.read_parquet(os.path.join(path, 'parts', f'factors_sca{sca:02d}.parquet'),
                                columns=['roman_source_id', 'exp_label', cols_of[k]])
            d = d.merge(f.rename(columns={cols_of[k]: k}), on=['roman_source_id', 'exp_label'])
        s = d.exp_label.str[5:10]
        d = d.assign(vkey=s.str[:2].astype(int) * 100 + s.str[2:].astype(int),
                     expn=d.exp_label.str.split('_').str[1].astype(int))
        d = d[~((d['filter'] == 'f062') & (d.vkey < 400) & (d.expn == 1))]
        lg = pd.DataFrame({'roman_source_id': d.roman_source_id, 'filter': d['filter'],
                           'vkey': d.vkey, 'raw': np.log(d.flux_aper_dumo)})
        for k in RUNS:
            lg[k] = np.log(d.flux_aper_dumo / d[k])          # corrected log flux
        m = lg.groupby(['roman_source_id', 'filter', 'vkey']).mean().reset_index()
        for seg, (lo, hi, ref) in {1: (301, 401, 301), 2: (402, 999, 402)}.items():
            q = m[(m.vkey >= lo) & (m.vkey <= hi)]
            r = q[q.vkey == ref].set_index(['roman_source_id', 'filter'])
            q = q.join(r[['raw'] + list(RUNS)], on=['roman_source_id', 'filter'], rsuffix='_ref')
            q = q.dropna(subset=['raw_ref'])
            q = q[q.vkey != ref]
            for k in ['raw'] + list(RUNS):
                q[f'res_{k}'] = 100 * (np.exp(q[k] - q[f'{k}_ref']) - 1)
            for (flt, v), g in q.groupby(['filter', 'vkey']):
                for k in ['raw'] + list(RUNS):
                    x = g[f'res_{k}'].to_numpy()
                    rows.append(dict(sca=sca, segment=seg, filter=flt, vkey=v, model=k,
                                     median=np.median(x), rstd=rstd(x), n=len(x)))
        print(f'SCA {sca} done', flush=True)
    s = pd.DataFrame(rows)
    s.to_csv(os.path.join(a.out_dir, 'score_by_sca.csv'), index=False)
    g = s.groupby(['segment', 'filter', 'vkey', 'model'])
    f = pd.DataFrame(dict(bias=g['median'].median(),
                          sca_rms=g['median'].agg(lambda v: np.sqrt(np.mean((v - v.median()) ** 2))),
                          star_rstd=g['rstd'].median(), n_sca=g.size())).reset_index()
    f.to_csv(os.path.join(a.out_dir, 'score_by_pass.csv'), index=False)
    card = f.groupby(['segment', 'filter', 'model']).agg(
        bias_max=('bias', lambda v: np.max(np.abs(v))), sca_rms_mean=('sca_rms', 'mean'),
        star_rstd_mean=('star_rstd', 'mean')).reset_index()
    card.to_csv(os.path.join(a.out_dir, 'scorecard.csv'), index=False)

    if None in [COLOR.get(k) for k in RUNS]:
        pd.set_option('display.width', 250)
        print(card[card.segment == 1].pivot_table(index='model', columns='filter',
              values=['bias_max', 'sca_rms_mean', 'star_rstd_mean']).round(3).to_string())
        print(card[card.segment == 2].pivot_table(index='model', columns='filter',
              values=['bias_max', 'sca_rms_mean', 'star_rstd_mean']).round(3).to_string())
        return 0
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'axes.edgecolor': '#b5b4ae', 'axes.labelcolor': '#52514e',
                         'xtick.color': '#52514e', 'ytick.color': '#52514e', 'axes.grid': True,
                         'grid.color': '#e8e7e2', 'grid.linewidth': 0.6})
    models = ['raw'] + list(RUNS)
    # per filter: bias and SCA rms vs pass, both segments on one axis (gap at the roll)
    for metric, ylab in (('bias', 'field bias (%)'), ('sca_rms', 'SCA rms (%)'),
                         ('star_rstd', 'star scatter, robust std (%)')):
        fig, axs = plt.subplots(2, 4, figsize=(16, 7), sharex=True)
        vk = sorted(f.vkey.unique())
        for flt, ax in zip(FILTERS, axs.ravel()):
            for k in models:
                if metric != 'bias' and k == 'raw' and flt != 'f062':
                    pass
                for seg in (1, 2):
                    q = f[(f['filter'] == flt) & (f.model == k) & (f.segment == seg)].sort_values('vkey')
                    ax.plot(np.searchsorted(vk, q.vkey), q[metric], '-o', ms=3.5, lw=1.6,
                            color=COLOR[k], label=LABEL[k] if seg == 1 else None)
            ax.axvline(np.searchsorted(vk, 403) - 0.5, color='#b5b4ae', ls='--', lw=0.8)
            if metric == 'bias':
                ax.axhline(0, color='#52514e', lw=0.8)
                lim = np.nanmax(np.abs(f[(f['filter'] == flt) & (f.model != 'raw')][metric]))
                ax.set_ylim(-1.3 * lim, 1.3 * lim)
            else:
                ax.set_ylim(0, 1.3 * np.nanmax(f[(f['filter'] == flt) & (f.model != 'raw')][metric]))
            ax.set_title(flt.upper(), fontsize=10)
        for ax in axs[-1]:
            ax.set_xticks(range(len(vk)))
            ax.set_xticklabels([f'{v // 100}.{v % 100}' for v in vk], rotation=90, fontsize=7)
        for ax in axs[:, 0]:
            ax.set_ylabel(ylab)
        axs[0, 0].legend(fontsize=7, frameon=False)
        fig.suptitle(f'Observed minus predicted change per star, {ylab} (segment 1 vs EP3 P1, '
                     'segment 2 vs EP4 P2; dashed = segment break; raw is off-scale)', fontsize=11)
        fig.tight_layout()
        fig.savefig(os.path.join(a.out_dir, f'score_{metric}.png'), dpi=110)
        plt.close(fig)
    pd.set_option('display.width', 200)
    print(card.pivot_table(index=['segment', 'filter'], columns='model',
                           values=['bias_max', 'sca_rms_mean', 'star_rstd_mean']).round(3).to_string())


if __name__ == '__main__':
    main()
