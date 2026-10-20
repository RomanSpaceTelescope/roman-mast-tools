#!/usr/bin/env python
"""roman-ice-rcs: the stars' throughput change next to the RCS LED flux ratios.

The car-190 RCS trending (RST_commissioning activities/car-190-rcs-spectro-
trending, make_sca_digests.py) writes one table per SCA,
digests_v4_<date>/time_series_SCA<n>.ecsv: per RCS epoch (`timestamp`, UTC)
the median over the SCA of the LED-on rate relative to its reference epoch,
`LED1`..`LED6`, after the photodiode, ACM and MCE-side corrections
(`LED<k>_tgcorr` also has the temperature-gain correction). Each LED is a
narrow band near one WFI filter (roman_telem_ice.RCS_LED_BANDS):

    LED1 624 nm F062   LED2 853 nm F087   LED3 1039 nm F106
    LED4 1270 nm F129  LED5 1481 nm F158  LED6 1670 nm F184

Here every LED series is re-referenced to the trend's reference epoch (both
interpolated linearly in time), read at each trend epoch, and set next to the
stars' change in the matching filter for the same SCA:

    {prefix}_rcs.csv    sca, filter, led, epoch, mjd, star pct (+ err), LED pct,
                        gap to the nearest RCS epoch (h)
    {prefix}_rcs.png    per filter: change vs time (stars = points, LED = line)
                        per SCA, and stars vs LED with the fitted slope

What to expect: an LED is monochromatic, the filter is a band average over
the stars' spectrum, so with a few hundred nm of ice (fringe period about one
F062 bandwidth) they need not agree in F062; in F087-F158 with thin ice they
should track each other (slope ~1). The LEDs carry per-SCA grey terms the
stars don't (ACM bridges, side bridge at the 2026-10-06 MCE swap), so compare
colours (one filter minus another) before grey levels. Epochs further than
--max-gap-h from an RCS epoch are left out.

Usage
-----
    roman-ice-rcs TREND.csv /path/to/rcs_trend_v4/digests/digests_v4_10_17_26
    roman-ice-rcs TREND.csv DIGESTS --column tgcorr      # LED<k>_tgcorr
"""

import argparse
import glob
import os
import re
import sys

import numpy as np

import roman_cmdlog


def _log(msg):
    print(f'[roman_ice_rcs] {msg}', file=sys.stderr, flush=True)


def led_bands():
    """{led: (filter lower case, centre nm)}."""
    from roman_telem_ice import RCS_LED_BANDS
    return {k: (v[0].lower(), v[1]) for k, v in RCS_LED_BANDS.items()}


def read_digests(path, column=''):
    """Long table (sca, led, mjd, ratio) from car-190 time_series_SCA<n>.ecsv
    files in a folder. column '' = LED<k>, 'tgcorr' = LED<k>_tgcorr."""
    import pandas as pd
    from astropy.table import Table
    from astropy.time import Time
    files = sorted(glob.glob(os.path.join(path, 'time_series_SCA*.ecsv')))
    if not files:
        raise SystemExit(f'[roman_ice_rcs] no time_series_SCA*.ecsv in {path}')
    parts = []
    for f in files:
        sca = int(re.search(r'SCA(\d+)', os.path.basename(f)).group(1))
        t = Table.read(f, format='ascii.ecsv')
        if 'timestamp' in t.colnames:
            mjd = Time(t['timestamp']).utc.mjd
        else:       # time_hours since the car-190 reference epoch, 2026-09-12 01:28 UTC
            mjd = Time('2026-09-12T01:28:00', scale='utc').mjd + np.asarray(t['time_hours']) / 24
        for k in led_bands():
            c = f'LED{k}' + (f'_{column}' if column else '')
            if c in t.colnames:
                parts.append(pd.DataFrame({'sca': sca, 'led': k, 'mjd': np.asarray(mjd, float),
                                           'ratio': np.asarray(t[c], float)}))
    d = pd.concat(parts, ignore_index=True)
    d = d[np.isfinite(d['ratio']) & (d['ratio'] > 0)].sort_values(['sca', 'led', 'mjd'])
    _log(f'{len(files)} SCA digests, {d.groupby(["sca", "led"]).size().median():.0f} epochs per '
         f'SCA and LED, MJD {d["mjd"].min():.2f}-{d["mjd"].max():.2f}')
    return d


def compare(tr, rcs, max_gap_h=12.0):
    """Star change vs LED change per SCA, filter and trend epoch (SCA rows of
    the trend only, segment 1)."""
    import pandas as pd
    bands = led_bands()
    f2led = {f: k for k, (f, _) in bands.items()}
    tr = tr[(tr['sca'] > 0) & (tr['cell_x'] < 0)]
    if 'segment' in tr:
        tr = tr[tr['segment'] == 1]
    if 'color_group' in tr:
        raise SystemExit("[roman_ice_rcs] give roman-trend's plain {prefix}_trend.csv, not the "
                         'colour-group table')
    tr = tr[tr['filter'].str.lower().isin(f2led)]
    ref = tr.loc[tr['epoch'] == tr['ref_epoch'], 'mjd']
    if ref.empty:
        raise SystemExit('[roman_ice_rcs] no reference-epoch rows in the trend table')
    mjd_ref = float(ref.median())
    out = []
    for (sca, f), g in tr.groupby(['sca', tr['filter'].str.lower()]):
        led = f2led[f]
        r = rcs[(rcs['sca'] == sca) & (rcs['led'] == led)]
        if len(r) < 2:
            continue
        x, y = r['mjd'].to_numpy(), r['ratio'].to_numpy()

        def at(m):
            if m < x[0] or m > x[-1]:
                return np.nan, np.nan
            return float(np.interp(m, x, y)), float(np.min(np.abs(x - m)) * 24)
        y_ref, gap_ref = at(mjd_ref)
        for e in g.itertuples(index=False):
            yv, gap = at(e.mjd)
            ok = np.isfinite(yv) and gap <= max_gap_h and gap_ref <= max_gap_h
            out.append(dict(sca=int(sca), filter=f.upper(), led=led, led_nm=bands[led][1],
                            epoch=e.epoch, is_ref=e.epoch == e.ref_epoch, mjd=e.mjd, star_pct=e.pct, star_pct_err=e.pct_err,
                            led_pct=100 * (yv / y_ref - 1) if ok else np.nan,
                            gap_h=max(gap, gap_ref)))
    return pd.DataFrame(out)


def slopes(c):
    """Per filter: least-squares slope star = a + s x LED (errors on the stars),
    correlation and rms of star - LED, over epochs after the reference."""
    import pandas as pd
    rows = []
    for f, g in c[~c['is_ref']].dropna(subset=['led_pct']).groupby('filter'):
        if len(g) < 3:
            continue
        w = 1 / np.maximum(g['star_pct_err'].to_numpy(), 0.01) ** 2
        A = np.vstack([np.ones(len(g)), g['led_pct']]).T
        coef = np.linalg.lstsq(A * np.sqrt(w)[:, None], g['star_pct'] * np.sqrt(w), rcond=None)[0]
        rows.append(dict(filter=f, n=len(g), slope=coef[1], offset_pct=coef[0],
                         corr=float(np.corrcoef(g['star_pct'], g['led_pct'])[0, 1]),
                         rms_diff_pct=float(np.sqrt(np.mean((g['star_pct'] - g['led_pct']) ** 2)))))
    return pd.DataFrame(rows)


def plot(c, s, path, *, title=''):
    import matplotlib.pyplot as plt
    import roman_catalog_plots as cp
    fs = [f for f in ('F062', 'F087', 'F106', 'F129', 'F158', 'F184') if f in set(c['filter'])]
    fig, axes = cp._grid(plt, 2 * len(fs), panel=(4.0, 3.2), ncols=4)
    cmap = plt.get_cmap('tab20')
    for i, f in enumerate(fs):
        g = c[c['filter'] == f]
        a, b = axes[2 * i], axes[2 * i + 1]
        for k, (sca, h) in enumerate(g.groupby('sca')):
            h = h.sort_values('mjd')
            col = cmap(k % 20)
            a.errorbar(h['mjd'], h['star_pct'], yerr=h['star_pct_err'], fmt='o', ms=3,
                       color=col, label=f'SCA {sca}')
            a.plot(h['mjd'], h['led_pct'], '-', color=col, lw=1)
            b.errorbar(h['led_pct'], h['star_pct'], yerr=h['star_pct_err'], fmt='o', ms=3,
                       color=col)
        led = int(g['led'].iloc[0])
        a.set_title(f'{f}: stars (dots) / LED{led} {int(g["led_nm"].iloc[0])} nm (lines)',
                    fontsize=9)
        a.set_xlabel('MJD')
        a.set_ylabel('change (%)')
        lim = np.nanmax(np.abs(np.r_[g['led_pct'], g['star_pct'], 0.1]))
        b.plot([-lim, lim], [-lim, lim], color='0.5', lw=0.8, ls='--')
        r = s[s['filter'] == f]
        if len(r):
            r = r.iloc[0]
            xx = np.array([-lim, lim])
            b.plot(xx, r['offset_pct'] + r['slope'] * xx, color='C1', lw=1.2)
            b.set_title(f'{f}: slope {r["slope"]:.2f}, corr {r["corr"]:.2f}, '
                        f'rms {r["rms_diff_pct"]:.2f} %', fontsize=9)
        b.set_xlabel(f'LED{led} change (%)')
        b.set_ylabel(f'{f} star change (%)')
    if fs:
        axes[0].legend(fontsize=6, ncol=2)
    for ax in axes[2 * len(fs):]:
        ax.set_visible(False)
    fig.suptitle(title or 'Stars vs RCS LEDs')
    fig.tight_layout()
    fig.savefig(path, dpi=120)
    plt.close(fig)


def build_parser():
    ap = argparse.ArgumentParser(
        prog='roman-ice-rcs',
        description="roman-trend's per-SCA change next to the car-190 RCS LED flux ratios "
                    '(time_series_SCA<n>.ecsv digests), per matching filter.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument('trend_csv', help="roman-trend's {prefix}_trend.csv")
    ap.add_argument('digests', help='car-190 digest folder with time_series_SCA<n>.ecsv')
    ap.add_argument('--column', choices=('', 'tgcorr'), default='',
                    help="'' = LED<k> (PD/ACM/side corrected), tgcorr = LED<k>_tgcorr "
                         '(+ temperature gain)')
    ap.add_argument('--max-gap-h', type=float, default=12.0,
                    help='Leave out trend epochs further than this from an RCS epoch')
    ap.add_argument('--out-dir', default=None, help='Output folder (default: next to the table)')
    return ap


@roman_cmdlog.logged('roman-ice-rcs')
def main(argv=None):
    import matplotlib
    matplotlib.use('Agg')
    import pandas as pd
    args = build_parser().parse_args(argv)
    tr = pd.read_csv(args.trend_csv)
    rcs = read_digests(args.digests, args.column)
    c = compare(tr, rcs, args.max_gap_h)
    if c.empty:
        raise SystemExit('[roman_ice_rcs] no SCA x filter of the trend has an LED series')
    s = slopes(c)
    base = re.sub(r'_trend(_color)?\.csv$', '', os.path.basename(args.trend_csv))
    out_dir = args.out_dir or os.path.dirname(os.path.abspath(args.trend_csv))
    os.makedirs(out_dir, exist_ok=True)
    out = lambda x: os.path.join(out_dir, f'{base}_{x}')     # noqa: E731
    c.to_csv(out('rcs.csv'), index=False, float_format='%.5g')
    s.to_csv(out('rcs_slopes.csv'), index=False, float_format='%.4g')
    plot(c, s, out('rcs.png'), title=f'{base}: stars vs RCS LEDs')
    _log(f'wrote {out("rcs.csv")}, {out("rcs_slopes.csv")}, {out("rcs.png")}')
    if len(s):
        print(s.to_string(index=False))
    return 0


if __name__ == '__main__':
    sys.exit(main())
