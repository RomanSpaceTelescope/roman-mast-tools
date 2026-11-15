"""All-star scorecard and public-facing money plots for an ice-corrected run (v3 by default).

Input: plot_sca_epoch_changes.py's star_changes_cog.parquet (per star x filter x SCA x epoch:
corrected fc and raw fr flux, segment reference), the trend's segments.csv (epoch MJDs),
repeat_mag.csv (expected per-detection noise vs magnitude) and the catalog (star magnitudes).

Changes are always relative to the star's own EP3 P1 flux (no per-star centring), in two forms:
  stitched   : as in our scorecards, segment 2 (after the roll) linked at EP4 P1 per SCA
  unstitched : segment 2 flux / the same star's EP3 P1 flux, whatever SCA it is on now
               (= what a user applying the factors sees; roll steps and SCA-to-SCA flat
               differences are NOT removed)
Epochs after the model's last epoch are flagged "extrapolated".

python -I public_scorecard.py --changes P --segments S --repeat-mag R --catalog C \
       --model-last-utc 2026-10-29T15:03 --label v3 --out-dir DIR
"""
import argparse
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from astropy.time import Time  # noqa: E402

FILTERS = ['f062', 'f087', 'f106', 'f129', 'f146', 'f158', 'f184', 'f213']
MAG_BINS = np.arange(14.0, 24.01, 0.5)


def rstd(x):
    x = np.asarray(x)
    return 1.4826 * np.median(np.abs(x - np.median(x))) if x.size else np.nan


def zp_k(path):
    """calibrated-flux factor k = 10**(-0.4 dmag) per (filter, sca) from calib/wfi_zp_correction_*.ecsv."""
    z = pd.read_csv(path, comment='#', sep=r'\s+')
    z['filter'] = z['filter'].str.lower()
    return z.set_index(['filter', 'sca']).k


def build(ch, k):
    """long table: star, filter, sca, epoch, seg; stitched corr/raw % (as before); unstitched
    corr/raw % on calibrated fluxes (x k(filter, SCA), which the catalog CSV fluxes lack);
    lc = ln calibrated corrected flux minus the star's mean over ALL its epochs (%)."""
    key = ['roman_source_id', 'filter', 'sca']
    ch = ch.join(k.rename('k'), on=['filter', 'sca'])
    if ch.k.isna().any():
        raise SystemExit(f'no zp k for {ch[ch.k.isna()][["filter", "sca"]].drop_duplicates().values}')
    for c in ('fc', 'fr', 'fc_ref', 'fr_ref'):
        ch[c] = ch[c] * ch.k
    out = ch[key + ['segment', 'epoch', 'corr_pct', 'raw_pct', 'fc', 'fr']].copy()
    refs = ch.drop_duplicates(key + ['segment'])[key + ['segment', 'ref', 'fc_ref', 'fr_ref']].rename(
        columns={'ref': 'epoch', 'fc_ref': 'fc', 'fr_ref': 'fr'})
    refs['corr_pct'] = np.where(refs.segment == 1, 0.0, np.nan)   # seg-2 stitched value unknown
    refs['raw_pct'] = refs.corr_pct
    out = pd.concat([out, refs], ignore_index=True)
    base = (out[out.epoch == 'EP3 P1'].groupby(['roman_source_id', 'filter'])[['fc', 'fr']].median()
            .rename(columns={'fc': 'fc0', 'fr': 'fr0'}))
    out = out.join(base, on=['roman_source_id', 'filter'])
    out['corr_un'] = (out.fc / out.fc0 - 1) * 100
    out['raw_un'] = (out.fr / out.fr0 - 1) * 100
    ln = np.log(out.fc)
    out['lc'] = (ln - ln.groupby([out.roman_source_id, out['filter']]).transform('mean')) * 100
    lr = np.log(out.fr)
    out['lc_raw'] = (lr - lr.groupby([out.roman_source_id, out['filter']]).transform('mean')) * 100
    return out.drop(columns=['fc', 'fr', 'fc0', 'fr0'])


def metrics(t, col, min_sca=20):
    rows = []
    for (f, e), g in t.dropna(subset=[col]).groupby(['filter', 'epoch']):
        sca = g.groupby('sca')[col].agg(['median', 'size'])
        sca = sca[sca['size'] >= min_sca]['median']
        rows.append(dict(filter=f, epoch=e, n=len(g), field_bias=g[col].median(),
                         sca_rms=sca.std(), sca_maxabs=sca.abs().max(), star_rstd=rstd(g[col]),
                         star_rstd_bright=rstd(g.loc[g.mag < 19.5, col])))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--changes', required=True)
    ap.add_argument('--segments', required=True)
    ap.add_argument('--repeat-mag', required=True)
    ap.add_argument('--catalog', required=True)
    ap.add_argument('--model-last-utc', required=True)
    ap.add_argument('--zp-table', default='calib/wfi_zp_correction_2026-11-06.ecsv')
    ap.add_argument('--min-snr', type=float, default=100.0, help='per-detection SNR (catalog flux/flux_err / sqrt(nobs)) cut for plots 1, 3 and the snr rows')
    ap.add_argument('--label', default='v3')
    ap.add_argument('--out-dir', required=True)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)

    seg = pd.read_csv(a.segments)
    mjd = seg.set_index('epoch').mjd
    order = list(seg.sort_values('mjd').epoch)
    last = Time(a.model_last_utc.replace('+00:00', ''), scale='utc').mjd
    roll_x = 0.5 * (mjd[seg[seg.segment == 1].epoch].max() + mjd[seg[seg.segment == 2].epoch].min())

    ch = pd.read_parquet(a.changes)
    t = build(ch, zp_k(a.zp_table))
    cat = pd.read_csv(a.catalog, usecols=['roman_source_id'] + [f'{f}_{c}' for f in FILTERS
                                                                for c in ('mag', 'flux', 'flux_err', 'nobs')])
    mags = pd.concat([pd.DataFrame(dict(roman_source_id=cat.roman_source_id, filter=f, mag=cat[f'{f}_mag'],
                                        snr=cat[f'{f}_flux'] / cat[f'{f}_flux_err'] / np.sqrt(cat[f'{f}_nobs'].clip(lower=1)))) for f in FILTERS])
    t = t.merge(mags, on=['roman_source_id', 'filter'], how='left')
    t['extrap'] = t.epoch.map(mjd) > last
    ta = t
    t = ta[ta.snr > a.min_snr]
    snr_lab = f'SNR > {a.min_snr:g} per detection'
    print(f'{snr_lab}: {t.roman_source_id.nunique()} of {ta.roman_source_id.nunique()} stars, '
          f'{len(t) / len(ta) * 100:.0f} % of rows', flush=True)
    print(f'{len(t)} rows, {t.roman_source_id.nunique()} stars; '
          f'{t.extrap.mean() * 100:.1f} % after the model last epoch', flush=True)

    # ---- scorecard -----------------------------------------------------------------
    cards = []
    for col, kind in (('raw_pct', 'raw, same position'), ('corr_pct', 'corrected, same position'),
                      ('raw_un', 'raw, across pointings (calibration test)'),
                      ('corr_un', 'corrected, across pointings (calibration test)'),
                      ('lc_raw', 'raw, light-curve centred'), ('lc', 'corrected, light-curve centred')):
        for samp, tt in (('all stars', ta), (snr_lab, t)):
            m = metrics(tt, col)
            m['kind'] = kind
            m['sample'] = samp
            cards.append(m)
    card = pd.concat(cards, ignore_index=True)
    card['extrapolated'] = card.epoch.map(mjd) > last
    card['mjd'] = card.epoch.map(mjd)
    card.to_csv(os.path.join(a.out_dir, 'scorecard_by_epoch.csv'), index=False)

    summ = (card.groupby(['sample', 'kind', 'extrapolated', 'filter'])
            .agg(max_abs_bias=('field_bias', lambda x: x.abs().max()),
                 median_sca_rms=('sca_rms', 'median'),
                 median_star_rstd=('star_rstd', 'median'),
                 median_star_rstd_bright=('star_rstd_bright', 'median'))
            .reset_index())
    summ.to_csv(os.path.join(a.out_dir, 'scorecard_summary.csv'), index=False)
    print(summ.round(2).to_string(index=False), flush=True)

    # by magnitude, model range only, corrected unstitched + raw
    rm = pd.read_csv(a.repeat_mag)
    tin = ta[~ta.extrap].copy()
    tin['mbin'] = pd.cut(tin.mag, MAG_BINS)
    bym = []
    for col, kind in (('lc_raw', 'raw'), ('lc', 'corrected')):
        g = tin.dropna(subset=[col, 'mbin']).groupby(['filter', 'mbin'], observed=True)[col]
        q = g.agg(rstd=rstd, n='size').reset_index()
        q['mag'] = q.mbin.apply(lambda b: b.mid)
        q['kind'] = kind
        bym.append(q.drop(columns='mbin'))
    bym = pd.concat(bym, ignore_index=True)
    bym = bym[bym.n >= 50]
    bym.to_csv(os.path.join(a.out_dir, 'scatter_by_mag.csv'), index=False)

    # ---- money plot 1: what the correction does, over time -------------------------
    # points: median over all stars; error bars: 16-84 % of stars; small dots: median per SCA
    # (corrected); open markers: epochs after the model's last epoch
    fig, ax = plt.subplots(2, 4, figsize=(18, 8.5), sharex=True)
    t0 = mjd[order[0]]
    for x, f in zip(ax.flat, FILTERS):
        tf = t[t['filter'] == f]
        g = tf.dropna(subset=['corr_pct']).groupby(['epoch', 'sca']).corr_pct.agg(['median', 'size'])
        g = g[g['size'] >= 20].reset_index()
        x.plot(g.epoch.map(mjd) - t0 + 0.35, g['median'], '.', color='#1f77b4', ms=3, alpha=0.45,
               label=f'{a.label} corrected, median per SCA')
        for col, c, lab, dx in (('raw_pct', '0.45', 'uncorrected', -0.35),
                                ('corr_pct', '#1f77b4', f'{a.label} corrected', 0.0)):
            q = tf.dropna(subset=[col]).groupby('epoch')[col]
            q = pd.DataFrame(dict(p16=q.quantile(0.16), p50=q.median(), p84=q.quantile(0.84)))
            q = q.loc[[e for e in order if e in q.index]]
            xs = np.asarray(q.index.map(mjd) - t0) + dx
            ext = np.asarray(q.index.map(mjd) > last)
            x.errorbar(xs, q.p50, yerr=[q.p50 - q.p16, q.p84 - q.p50], fmt='none', ecolor=c,
                       elinewidth=0.9, capsize=2, alpha=0.8)
            x.plot(xs, q.p50, '-', color=c, lw=1)
            x.plot(xs[~ext], q.p50[~ext], 'o', color=c, ms=5, label=f'{lab}, median of all stars')
            x.plot(xs[ext], q.p50[ext], 'o', color=c, ms=5, mfc='white',
                   label='after model last epoch (open)' if col == 'corr_pct' else None)
        x.axhspan(-0.5, 0.5, color='g', alpha=0.08)
        x.axhline(0, color='0.6', lw=0.5)
        x.set_xlim(-1.5, mjd[order[-1]] - t0 + 1.5)
        x.set_ylim(-6, 6)
        x.set_title(f.upper())
    for x in ax[1]:
        x.set_xlabel('days since EP3 P1')
    for x in ax[:, 0]:
        x.set_ylabel('flux change at the same detector position (%)')
    ax[0, 0].legend(fontsize=6.5, loc='lower left')
    n = t.roman_source_id.nunique()
    snr_note = f'{snr_lab} in that filter ({n:,} stars)'
    fig.suptitle(f'Ice correction ({a.label}), program 1043: {snr_note}, calibrated fluxes.\n'
                 'Each star is compared with itself at the same detector position (same pointing); '
                 'the ice model corrects changes in time, not detector-to-detector calibration.\n'
                 'Points: median of all stars. Bars: 16-84 % of stars. Small dots: median per detector (SCA). '
                 'Open: after the model\'s last epoch. Green: +-0.5 %.', fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(a.out_dir, 'public_1_time.png'), dpi=120)
    plt.close(fig)

    # ---- money plot 2: how well, by brightness --------------------------------------
    fig, ax = plt.subplots(2, 4, figsize=(18, 8), sharex=True, sharey=True)
    for x, f in zip(ax.flat, FILTERS):
        for kind, c in (('raw', '0.5'), ('corrected', '#1f77b4')):
            q = bym[(bym['filter'] == f) & (bym.kind == kind)]
            x.plot(q.mag, q.rstd, 'o-', color=c, ms=4, label=f'{kind} ({a.label})' if kind != 'raw' else kind)
        r = rm[rm['filter'] == f]
        x.plot(r.mag, np.sqrt(2) * r.sigma_exp_mmag * 0.0921, 'k--', lw=1,
               label='noise of ONE detection x sqrt2 (upper bound: each epoch averages several exposures)')
        x.set_yscale('log')
        x.set_ylim(0.1, 20)
        x.grid(True, which='both', alpha=0.2)
        x.set_title(f.upper())
    for x in ax[1]:
        x.set_xlabel('catalog magnitude')
    for x in ax[:, 0]:
        x.set_ylabel('star-to-star scatter of change (%, robust)')
    ax[0, 0].legend(fontsize=7)
    fig.suptitle('Scatter of each star\'s flux about its own light-curve mean (no roll split, calibrated fluxes), model range, '
                 'no star selection. Bright-end plateau = systematic floor (ice model + flat field + zeropoint).')
    fig.tight_layout()
    fig.savefig(os.path.join(a.out_dir, 'public_2_by_mag.png'), dpi=120)
    plt.close(fig)

    # ---- money plot 3: focal plane: per-SCA residual per filter ----------------------
    rows = []
    for f in FILTERS:
        g = t[(t['filter'] == f) & ~t.extrap].dropna(subset=['corr_pct'])
        s = g.groupby(['sca', 'epoch']).corr_pct.median().groupby('sca').apply(lambda x: x.abs().max())
        for k, v in s.items():
            rows.append(dict(filter=f, sca=k, v=v))
    h = pd.DataFrame(rows).pivot(index='filter', columns='sca', values='v').loc[FILTERS]
    fig, x = plt.subplots(figsize=(12, 4.2))
    im = x.imshow(h.values, cmap='magma_r', vmin=0, vmax=2, aspect='auto')
    for i in range(h.shape[0]):
        for j in range(h.shape[1]):
            x.text(j, i, f'{h.values[i, j]:.1f}', ha='center', va='center', fontsize=7,
                   color='w' if h.values[i, j] > 1.2 else 'k')
    x.set_xticks(range(h.shape[1]), [f'{c:02d}' for c in h.columns])
    x.set_yticks(range(h.shape[0]), [f.upper() for f in FILTERS])
    x.set_xlabel('SCA')
    plt.colorbar(im, ax=x, label='worst |median corrected change| over epochs (%)')
    x.set_title(f'Where the {a.label} correction is weakest: per detector and filter, largest median residual '
                f'(roll step removed, model range only, {snr_lab})')
    fig.tight_layout()
    fig.savefig(os.path.join(a.out_dir, 'public_3_focalplane.png'), dpi=120)
    plt.close(fig)
    h.to_csv(os.path.join(a.out_dir, 'sca_worst_residual.csv'))
    print('wrote', a.out_dir)


if __name__ == '__main__':
    main()
