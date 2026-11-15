"""Corrected (and raw) star flux changes by epoch and detector, one panel per filter.

Per star x filter x SCA x epoch: mean flux over the epoch's exposures (EP3 F062
exposure 1 dropped, as in the trends) x the roman-cog factor of each exposure x SCA,
relative to the star's own first epoch in its segment (EP3 P1, EP4 P2). Segment 2 is
shifted by the SCA's stitched change at the link epoch (EP4 P1) from the roman-trend
table, so every point is a change since EP3 P1 (same as roman-trend's region stitch).
Point = median over stars per SCA, bar = 16th-84th percentile across stars.

python -I notebooks/ice_public/plot_sca_epoch_changes.py --corr-table DIR --factors DIR \
    --trend-dir DIR --stars CSV --out-dir DIR [--flux aper_dumo] [--min-stars 20]
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd

ORDER = ['f062', 'f087', 'f106', 'f129', 'f158', 'f184', 'f146', 'f213']


def epoch_of(lab):
    s = lab.str
    return 'EP' + s[6:7] + ' P' + s[7:10].astype(int).astype(str)


def changes(a):
    flux = a.flux
    det = sorted(glob.glob(os.path.join(a.corr_table, '*_detections.parquet')))[0]
    d = pd.read_parquet(det, columns=['roman_source_id', 'exp_label', 'filter', 'sca', 'kind', 'x', 'y',
                                      f'flux_{flux}', f'flux_{flux}_err'])
    n0 = len(d)
    d = d[d.kind == 'point']                     # bright_star rows = saturated cores: out entirely
    stars = pd.read_csv(a.stars).roman_source_id
    d = d[d.roman_source_id.isin(stars)]
    f = pd.read_parquet(os.path.join(a.factors, 'factors.parquet'),
                        columns=['roman_source_id', 'exp_label', 'x', 'y', 'factor'])
    d = d.merge(f, on=['roman_source_id', 'exp_label', 'x', 'y'], how='inner')
    cog = glob.glob(os.path.join(a.trend_dir, '*_cog_corr.csv'))
    if cog:
        c = pd.read_csv(cog[0])[['exp_label', 'sca', 'factor']].rename(columns={'factor': 'cog'})
        d = d.merge(c, on=['exp_label', 'sca'], how='left')
        d['cog'] = d.cog.fillna(1.0)
    else:
        d['cog'] = 1.0
    d['fc'] = d[f'flux_{flux}'] * d.cog          # corrected (ice table already divided by factor)
    d['fr'] = d.fc * d.factor                     # raw = undo the ice factor
    d['ec'] = d[f'flux_{flux}_err'] * d.cog
    lab = d.exp_label.str
    drop = (d['filter'] == 'f062') & (lab[5:7] == '03') & (lab[20:24] == '0001')
    d = d[~drop & (d.fc > 0) & np.isfinite(d.fc)].copy()
    d['epoch'] = epoch_of(d.exp_label)
    lab = d.exp_label.str
    d['segment'] = np.where((lab[5:7] == '04') & (lab[7:10].astype(int) >= 2), 2, 1)
    print(f'{n0} detections -> {len(d)} after cuts', flush=True)
    g = d.groupby(['roman_source_id', 'filter', 'sca', 'segment', 'epoch'])
    e = g.agg(fc=('fc', 'mean'), fr=('fr', 'mean')).reset_index()
    e['ref'] = e.segment.map({1: 'EP3 P1', 2: 'EP4 P2'})
    r = e[e.epoch == e.ref][['roman_source_id', 'filter', 'sca', 'segment', 'fc', 'fr']]
    m = e[e.epoch != e.ref].merge(r, on=['roman_source_id', 'filter', 'sca', 'segment'],
                                  suffixes=('', '_ref'))
    m['corr_pct'] = (m.fc / m.fc_ref - 1) * 100
    m['raw_pct'] = (m.fr / m.fr_ref - 1) * 100
    return m


def stitch(m, a):
    """Shift segment 2 by the SCA's stitched change at EP4 P1 (corrected trend, and the raw
    trend for raw_pct when given)."""
    def link(tdir):
        t = pd.read_csv(glob.glob(os.path.join(tdir, '*_trend.csv'))[0])
        t = t[(t.cell_x == -1) & (t.epoch == 'EP4 P1')]
        return t.set_index(['filter', 'sca']).pct
    for col, tdir in (('corr_pct', a.trend_dir), ('raw_pct', a.raw_trend_dir)):
        if tdir is None:
            continue
        L = link(tdir)
        k = pd.MultiIndex.from_arrays([m['filter'], m.sca])
        off = L.reindex(k).to_numpy()
        s2 = (m.segment == 2).to_numpy()
        # (1+x)(1+L) - 1 in %
        m.loc[s2, col] = ((1 + m.loc[s2, col] / 100) * (1 + off[s2] / 100) - 1) * 100
    return m


def summarize(m, col, min_stars):
    q = m.groupby(['filter', 'sca', 'epoch'])[col].quantile([0.16, 0.5, 0.84]).unstack()
    q.columns = ['p16', 'p50', 'p84']
    q['n'] = m.groupby(['filter', 'sca', 'epoch']).size()
    q = q[q.n >= min_stars].reset_index()
    # reference epoch at 0 (point with no spread), like the trend plots
    ref = q[['filter', 'sca']].drop_duplicates().assign(epoch='EP3 P1', p16=0.0, p50=0.0, p84=0.0, n=0)
    return pd.concat([ref, q], ignore_index=True)


def plot(q, mjd, out, title, ylabel, note):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt
    q = q.assign(t=q.epoch.map(mjd))
    t0 = pd.Timestamp('1858-11-17')
    cmap = plt.get_cmap('tab20')
    fig, axs = plt.subplots(2, 4, figsize=(20, 10), sharex=True, sharey=True)
    lim = max(8.0, np.nanmax(np.abs(q[['p16', 'p84']].to_numpy())) * 1.1)
    for ax, f in zip(axs.flat, ORDER):
        u = q[q['filter'] == f]
        for sca in range(1, 19):
            v = u[u.sca == sca].sort_values('t')
            if v.empty:
                continue
            x = t0 + pd.to_timedelta(v.t + (sca - 9.5) * 0.04, unit='D')
            ax.errorbar(x, v.p50, yerr=[v.p50 - v.p16, v.p84 - v.p50], fmt='o', ms=2.5,
                        lw=0.8, capsize=1, color=cmap((sca - 1) % 20), label=f'WFI{sca:02d}')
        ax.axhspan(-0.5, 0.5, color='green', alpha=0.1)
        ax.axhline(0, color='grey', lw=0.8)
        ax.set_title(f.upper())
        ax.set_ylim(-lim, lim)
        ax.grid(axis='y', alpha=0.3)
        ax.xaxis.set_major_formatter(mdates.DateFormatter('%Y-%m-%d'))
        ax.tick_params(axis='x', rotation=45, labelsize=8)
    for ax in axs[1]:
        ax.set_xlabel('UTC date')
    fig.supylabel(ylabel)
    h, l = axs.flat[0].get_legend_handles_labels()
    fig.legend(h, l, loc='upper center', ncol=9, bbox_to_anchor=(0.5, 0.95), frameon=False)
    fig.suptitle(title, fontsize=15)
    fig.text(0.5, 0.01, note, ha='center', fontsize=9)
    fig.tight_layout(rect=(0.02, 0.06, 1, 0.9))
    fig.savefig(out, dpi=160)
    plt.close(fig)
    print('wrote', out, flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--corr-table', required=True)
    ap.add_argument('--factors', required=True)
    ap.add_argument('--trend-dir', required=True, help='corrected roman-trend output (link + cog)')
    ap.add_argument('--raw-trend-dir', help='raw roman-trend output (link for raw panels)')
    ap.add_argument('--stars', required=True)
    ap.add_argument('--flux', default='aper_dumo')
    ap.add_argument('--min-stars', type=int, default=20)
    ap.add_argument('--label', default='v3 (BOSZ SEDs), aper_dumo, COG 10 px')
    ap.add_argument('--out-dir', required=True)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    m = stitch(changes(a), a)
    m.to_parquet(os.path.join(a.out_dir, 'star_changes_cog.parquet'), index=False)
    seg = pd.read_csv(glob.glob(os.path.join(a.trend_dir, '*_segments.csv'))[0])
    mjd = seg.set_index('epoch').mjd
    note = ('Points: detector medians. Error bars: 16th-84th percentiles across individual stars, '
            'not median uncertainty. Green band: +-0.5%.\n'
            f'Model {a.label}. Point sources of the snapshot star list; saturated (bright-star) rows '
            'and EP3 F062 exposure 1 excluded; COG factor per exposure x SCA.\n'
            'Each star relative to its own EP3 P1 (EP4 P2 after the roll, then shifted by the SCA\'s '
            f'stitched EP4 P1 change). SCA x epoch with < {a.min_stars} stars omitted.')
    for col, name, title, yl in (
            ('corr_pct', 'sca_epoch_corrected', 'Corrected star changes by epoch and detector',
             'Corrected relative flux change (%)'),
            ('raw_pct', 'sca_epoch_raw', 'Uncorrected star changes by epoch and detector',
             'Relative flux change (%)')):
        q = summarize(m, col, a.min_stars)
        q.to_csv(os.path.join(a.out_dir, name + '.csv'), index=False)
        plot(q, mjd, os.path.join(a.out_dir, name + '.png'), title, yl, note)


if __name__ == '__main__':
    main()
