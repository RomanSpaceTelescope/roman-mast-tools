"""Redraw our per-star ice-corrected changes with the CAR-201 fitter's display convention
(fit_car201_zane_star_reflectance_modulation.group_centered_magnitude_series), next to ours.

ours  : change since the segment reference pass (EP3 P1; segment 2 from EP4 P2, unstitched here)
theirs: per star x filter x SCA, subtract the mean ln flux over the passes of its roll group
        (segment 1 = EP3 P1..EP4 P1, segment 2 = EP4 P2..P5), window EP3 P1 .. EP4 P5,
        >= 2 passes in the group. Then SCA medians and p16/p84 across stars.

python -I plot_their_convention.py --run NAME CHANGES.parquet [--run ...] --catalog CAT.csv
       --list car201_modulation_fit_stars.csv --out-dir DIR
"""
import argparse
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

EPOCHS = ['EP3 P1', 'EP3 P2', 'EP3 P3', 'EP3 P4', 'EP3 P5', 'EP3 P6', 'EP4 P1',
          'EP4 P2', 'EP4 P3', 'EP4 P4', 'EP4 P5']
FILTERS = ['f062', 'f087', 'f106', 'f129', 'f146', 'f158', 'f184', 'f213']


def long_table(ch, col):
    """ln flux per star x filter x SCA x segment x epoch, incl. the reference pass."""
    k = ['roman_source_id', 'filter', 'sca', 'segment']
    a = ch[k + ['epoch', col]].rename(columns={col: 'f'})
    r = ch[k + ['ref', col + '_ref']].rename(columns={'ref': 'epoch', col + '_ref': 'f'}).drop_duplicates(k)
    t = pd.concat([a, r], ignore_index=True)
    t = t[t.epoch.isin(EPOCHS) & (t.f > 0)]
    t['lnf'] = np.log(t.f)
    return t


def convention(t, how):
    k = ['roman_source_id', 'filter', 'sca', 'segment']
    g = t.groupby(k).lnf
    n = g.transform('size')
    t = t[n >= 2].copy()
    g = t.groupby(k).lnf
    if how == 'theirs':
        t['d'] = (t.lnf - g.transform('mean')) * 100
    else:
        first = t[t.epoch.isin(['EP3 P1', 'EP4 P2'])].set_index(k).lnf
        t = t.join(first.rename('ln0'), on=k).dropna(subset=['ln0'])
        t['d'] = (t.lnf - t.ln0) * 100
    return t


def summary(t, min_stars=10):
    q = t.groupby(['filter', 'sca', 'epoch']).d.agg(
        p16=lambda x: np.percentile(x, 16), p50='median', p84=lambda x: np.percentile(x, 84), n='size')
    return q[q.n >= min_stars].reset_index()


def plot(qs, out, title):
    fig, ax = plt.subplots(2, 4, figsize=(17, 7.5), sharex=True, sharey=True)
    x = {e: i for i, e in enumerate(EPOCHS)}
    for a, f in zip(ax.flat, FILTERS):
        for j, (lab, q, c) in enumerate(qs):
            v = q[q['filter'] == f]
            for s, w in v.groupby('sca'):
                w = w.assign(i=w.epoch.map(x)).sort_values('i')
                a.plot(w.i + (j - 0.5) * 0.25, w.p50, '-', color=c, lw=0.5, alpha=0.6)
            m = v.groupby('epoch').p50.median()
            a.plot([x[e] + (j - 0.5) * 0.25 for e in m.index], m.values, 'o', color=c, ms=5,
                   mec='k', mew=0.4, label=lab if f == 'f062' else None)
        a.axhspan(-0.5, 0.5, color='g', alpha=0.08)
        a.axvline(6.5, color='0.5', ls=':')
        a.axhline(0, color='0.6', lw=0.6)
        a.set_title(f.upper())
        a.set_ylim(-2.5, 2.5)
    for a in ax[1]:
        a.set_xticks(range(len(EPOCHS)), EPOCHS, rotation=60, fontsize=7)
    ax[0, 0].legend(fontsize=7)
    fig.supylabel('corrected change (%)  lines: SCAs, dots: median of SCAs')
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(out, dpi=120)
    plt.close(fig)


def stats(q):
    return q.groupby('filter').apply(lambda v: pd.Series(dict(
        sca_max=v.p50.abs().max(), sca_p90=np.percentile(v.p50.abs(), 90),
        field_bias=v.groupby('epoch').p50.median().abs().max(),
        star_half=((v.p84 - v.p16) / 2).median())), include_groups=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--run', nargs=2, action='append', metavar=('NAME', 'CHANGES'), required=True)
    ap.add_argument('--catalog', required=True)
    ap.add_argument('--list', required=True)
    ap.add_argument('--out-dir', required=True)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    s = pd.read_csv(a.list)
    s['sca'] = s.detector.str[3:].astype(int)
    c = pd.read_csv(a.catalog, usecols=['roman_source_id', 'gaia_source_id']).dropna()
    c['gaia_source_id'] = c.gaia_source_id.astype('int64')
    pairs = s.merge(c, left_on='gaia_dr3_source_id', right_on='gaia_source_id')[
        ['roman_source_id', 'sca']].drop_duplicates()
    rows = []
    cols = {'raw': '#888888', 'v3': '#1f77b4', 'theirs_recipe': '#d62728'}
    for sample in ('all', 'car201'):
        for how in ('ours', 'theirs'):
            qs = []
            for name, path in a.run:
                ch = pd.read_parquet(path)
                if sample == 'car201':
                    ch = ch.merge(pairs, on=['roman_source_id', 'sca'])
                for col, lab in (('fc', name),) + ((('fr', 'raw'),) if name == a.run[0][0] else ()):
                    q = summary(convention(long_table(ch, col), how))
                    qs.append((lab, q, cols.get(lab, 'C2')))
                    st = stats(q).reset_index()
                    st[['run', 'sample', 'convention']] = lab, sample, how
                    rows.append(st)
            qs.sort(key=lambda r: r[0] != 'raw')
            plot(qs, os.path.join(a.out_dir, f'conv_{how}_{sample}.png'),
                 f'{"CAR-201 display convention: centred per star within roll group" if how == "theirs" else "our convention: change since EP3 P1 / EP4 P2"}'
                 f' — {"their fit stars" if sample == "car201" else "all ~49k stars"}, EP3 P1 – EP4 P5')
            print('done', sample, how, flush=True)
    t = pd.concat(rows, ignore_index=True)
    t.to_csv(os.path.join(a.out_dir, 'convention_stats.csv'), index=False)
    print(t.round(2).to_string(index=False))


if __name__ == '__main__':
    main()
