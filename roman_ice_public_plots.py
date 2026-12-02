"""Money plots for roman-ice-public (notebooks/ice_public_model_framework.md, M1-M8).

Read only roman-trend tables and the scorecard, so every figure can be redrawn
without recomputing:

    roman-ice-public plots --raw TREND_DIR --corr TREND_DIR [--scorecard CSV]
                           [--model-last-utc ISO] --out-dir DIR --label TEXT

M1 money_trend.png      per filter: data vs model (field), field residual with the
                        target band, per-SCA residuals
M2 money_corrected.png  per filter: per-SCA raw change vs corrected, +-0.5 % band
M5 money_tests.png      field bias and per-SCA rms per test (A / B / C) and filter
M6 money_versions.png   per filter: per-SCA rms and field bias vs run (scorecard)
M8 money_focalplane_<f>.png  cell residual maps per epoch (roman-phot mosaic layout)
"""
import os

import numpy as np
import pandas as pd

FILTERS = ('f062', 'f087', 'f106', 'f129', 'f146', 'f158', 'f184', 'f213')
DECON3_UTC = '2026-10-20T00:00'          # between EP4 P2 (10-18) and P3 (10-23)
PA_CHANGE_UTC = '2026-10-18T09:00'        # EP4 P1 08:35 -> P2 09:34
MJD0 = np.datetime64('1858-11-17T00:00:00')
TARGET_BIAS, TARGET_SCA = 0.2, 0.5
SEG_COLORS = ('C0', 'C9', 'C1', 'C4')


def fp_axes(fig, rect=(0.04, 0.04, 0.92, 0.6), tile=0.88, **kw):
    """{sca: Axes} placed at the SCAs' focal-plane positions inside `rect` (figure
    fraction: left, bottom, width, height), focal-plane x reversed as in roman-phot's
    mosaics (SCAs 16-18 on the left). `tile`: panel size as a fraction of an SCA."""
    from roman_phot import _WFI_SCA_LAYOUT as L
    w_mm = 40.88
    xs = [c[0] for c in L.values()]
    ys = [c[1] for c in L.values()]
    x_lo, x_hi = min(xs) - w_mm / 2, max(xs) + w_mm / 2
    y_lo, y_hi = min(ys) - w_mm / 2, max(ys) + w_mm / 2
    left, bottom, width, height = rect
    sx, sy = width / (x_hi - x_lo), height / (y_hi - y_lo)
    out = {}
    for sca, (cx, cy, _) in L.items():
        pw, ph = w_mm * tile * sx, w_mm * tile * sy
        x0 = left + (x_hi - cx) * sx - pw / 2
        y0 = bottom + (cy - y_lo) * sy - ph / 2
        out[sca] = fig.add_axes([x0, y0, pw, ph], **kw)
    return out


def _mjd(utc):
    return (np.datetime64(utc[:16]) - MJD0) / np.timedelta64(1, 'D')


def _trend(path, mjd_from=None):
    """roman-trend table; every row gets its epoch's MJD (SCA and cell rows have none;
    a table without any, e.g. from a parquet input whose exposures table roman-trend
    didn't find, takes them from `mjd_from`)."""
    import glob
    csv = path if path.endswith('.csv') else sorted(glob.glob(os.path.join(path, '*_trend.csv')))[0]
    t = pd.read_csv(csv)
    src = t if t.mjd.notna().any() or mjd_from is None else mjd_from
    mjd = src.dropna(subset=['mjd']).groupby('epoch').mjd.median()
    t['mjd'] = t.epoch.map(mjd)
    return t


XMAX = [36.0]   # last epoch (days since t0) + margin; set by run_plots from the data


def _decorate(a, t0, last=None):
    a.axvline(_mjd(DECON3_UTC) - t0, color='0.55', lw=0.9, ls='-')
    a.axvline(_mjd(PA_CHANGE_UTC) - t0, color='0.55', lw=0.9, ls=':')
    if last:
        x0 = _mjd(last) - t0
        a.axvspan(x0, max(x0, XMAX[0]) + 30, color='0.92', zorder=0)
    a.set_xlim(-1.5, XMAX[0])
    a.axhline(0, color='k', lw=0.5)
    a.grid(alpha=0.3)


def _field(t):
    return t[(t.sca == 0) & (t.cell_x < 0)]


def _scas(t):
    return t[(t.sca > 0) & (t.cell_x < 0)]


def money_trend(raw, corr, out, label, last=None):
    """M1 (the old _fit.png layout): rows = data vs model, field residual, per SCA."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    t0 = raw.mjd.min()
    fig, ax = plt.subplots(3, 8, figsize=(26, 10), sharex=True)
    for j, f in enumerate(FILTERS):
        r, c = _field(raw[raw['filter'] == f]), _field(corr[corr['filter'] == f])
        m = r.merge(c, on=['epoch', 'segment'], suffixes=('_raw', '_corr'))
        m = m.sort_values('mjd_raw')
        x = m.mjd_raw - t0
        model = m.pct_raw - m.pct_corr                       # predicted change
        for seg, g in m.groupby('segment'):
            gx = g.mjd_raw - t0
            ax[0, j].errorbar(gx, g.pct_raw, g.pct_err_raw, fmt='o', color=SEG_COLORS[(int(seg) - 1) % 4],
                              ms=5, label='data (field median)' if seg == 1 else f'data, segment {int(seg)}')
            ax[0, j].plot(gx, g.pct_raw - g.pct_corr, '-', color='C3',
                          label='public model, as is' if seg == 1 else None)
        ax[0, j].set_title(f.upper())
        ax[1, j].axhspan(-TARGET_BIAS, TARGET_BIAS, color='C2', alpha=0.12)
        ax[1, j].errorbar(x, m.pct_corr, m.pct_err_corr, fmt='o-', color='C3', ms=4)
        rms = np.sqrt(np.mean(m.pct_corr[m.epoch != m.ref_epoch_corr] ** 2))
        ax[1, j].set_title(f'field rms {rms:.2f} %', fontsize=9)
        s = _scas(corr[corr['filter'] == f])
        for sca, g in s.groupby('sca'):
            g = g.sort_values('mjd')
            ax[2, j].plot(g.mjd - t0, g.pct, lw=0.8, alpha=0.7)
        ax[2, j].axhspan(-TARGET_SCA, TARGET_SCA, color='C2', alpha=0.12)
        srms = s[s.epoch != s.ref_epoch].groupby('epoch').pct.apply(lambda v: np.sqrt(np.mean(v ** 2)))
        ax[2, j].set_title(f'per-SCA rms median {srms.median():.2f} %', fontsize=9)
        for i in range(3):
            _decorate(ax[i, j], t0, last)
        ax[2, j].set_xlabel('days since EP3 P1')
    ax[0, 0].set_ylabel('flux change (%)')
    ax[1, 0].set_ylabel('data / model - 1\n(field, %)')
    ax[2, 0].set_ylabel('data / model - 1\n(each SCA, %)')
    ax[0, 0].legend(fontsize=7)
    fig.suptitle(f'{label}: 1043 stars vs the public ice model (zero parameters). Solid grey = '
                 'decon 3, dotted = PA change, shaded = after the model\'s last RCS epoch; '
                 f'green = target (field +-{TARGET_BIAS} %, SCA +-{TARGET_SCA} %)', fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'money_trend.png'), dpi=110)
    plt.close(fig)


def money_corrected(raw, corr, out, label, last=None):
    """M2: per SCA, raw change (thin grey) and corrected (colour) on one axis."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    t0 = raw.mjd.min()
    fig, ax = plt.subplots(2, 4, figsize=(20, 9), sharex=True)
    for a, f in zip(ax.ravel(), FILTERS):
        for tab, kw in ((raw, dict(color='0.6', lw=0.7)), (corr, dict(lw=1.1))):
            for sca, g in _scas(tab[tab['filter'] == f]).groupby('sca'):
                g = g.sort_values('mjd')
                a.plot(g.mjd - t0, g.pct, **kw)
        a.axhspan(-TARGET_SCA, TARGET_SCA, color='C2', alpha=0.15)
        _decorate(a, t0, last)
        a.set_title(f.upper())
    for a in ax[-1]:
        a.set_xlabel('days since EP3 P1')
    for a in ax[:, 0]:
        a.set_ylabel('change since reference (%)')
    fig.suptitle(f'{label}: per-SCA change, raw (grey) and corrected by the public model '
                 f'(colour, one line per SCA); green = +-{TARGET_SCA} %')
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'money_corrected.png'), dpi=110)
    plt.close(fig)


def money_tests(score, runs, out, label):
    """M5: per test (A, B, C(+B)), field |bias| and per-SCA rms per filter."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    tests = [('A', 'A  time, same pixels'), ('B', 'B  after decon 3, same pixels'),
             ('C', 'C  across the PA change'), ('C+B', 'C+B  PA change and decon')]
    fig, ax = plt.subplots(2, len(tests), figsize=(5 * len(tests), 8), sharey='row')
    x = np.arange(len(FILTERS))
    for k, (tcode, title) in enumerate(tests):
        for i, run in enumerate(runs):
            s = score[(score.run == run) & (score.test == tcode)]
            if s.empty:
                continue
            g = s.groupby('filter')
            b = g.field_bias_pct.apply(lambda v: np.sqrt(np.mean(v ** 2))).reindex(FILTERS)
            r = g.sca_rms_pct.median().reindex(FILTERS)
            off = (i - (len(runs) - 1) / 2) * 0.8 / len(runs)
            ax[0, k].bar(x + off, b, 0.8 / len(runs), label=run)
            ax[1, k].bar(x + off, r, 0.8 / len(runs), label=run)
        ax[0, k].axhline(TARGET_BIAS, color='C2', ls='--')
        ax[1, k].axhline(TARGET_SCA, color='C2', ls='--')
        ax[0, k].set_title(title)
        for a in ax[:, k]:
            a.set_xticks(x, [f.upper() for f in FILTERS], rotation=45)
            a.grid(alpha=0.3, axis='y')
    ax[0, 0].set_ylabel('field bias, rms over epochs (%)')
    ax[1, 0].set_ylabel('per-SCA rms, median over epochs (%)')
    ax[0, 0].legend(fontsize=7)
    fig.suptitle(f'{label}: the three comparisons (green = target)')
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'money_tests.png'), dpi=110)
    plt.close(fig)


def money_versions(score, runs, out, label):
    """M6: per filter, field bias rms and per-SCA rms for each run, segment 1 only
    (v1/v2 don't model decon 3) and all epochs."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 2, figsize=(16, 8), sharex=True)
    x = np.arange(len(FILTERS))
    for col, (sel, ttl) in enumerate(((score.segment == 1, 'segment 1 (EP3 P1 - EP4 P1)'),
                                      (score.test != 'ref', 'all epochs'))):
        for i, run in enumerate(runs):
            s = score[sel & (score.run == run)]
            g = s.groupby('filter')
            b = g.field_bias_pct.apply(lambda v: np.sqrt(np.mean(v ** 2))).reindex(FILTERS)
            r = g.sca_rms_pct.median().reindex(FILTERS)
            ax[0, col].plot(x, b, 'o-', label=run)
            ax[1, col].plot(x, r, 'o-', label=run)
        ax[0, col].axhline(TARGET_BIAS, color='C2', ls='--')
        ax[1, col].axhline(TARGET_SCA, color='C2', ls='--')
        ax[0, col].set_title(ttl)
        for a in ax[:, col]:
            a.set_yscale('log')
            a.grid(alpha=0.3)
            a.set_xticks(x, [f.upper() for f in FILTERS])
    ax[0, 0].set_ylabel('field bias rms (%)')
    ax[1, 0].set_ylabel('per-SCA rms, median (%)')
    ax[0, 0].legend(fontsize=7)
    fig.suptitle(f'{label}: model releases and flux types (green = target)')
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'money_versions.png'), dpi=110)
    plt.close(fig)


def money_focalplane(corr, out, label, cell=1024):
    """M8: cell residual maps per filter, one row of focal planes per epoch."""
    import roman_phot
    n = 4096 // cell
    for f in FILTERS:
        c = corr[(corr['filter'] == f) & (corr.cell_x >= 0)]
        if c.empty:
            continue
        eps = [e for e in c.sort_values('mjd').epoch.unique() if e not in set(c.ref_epoch)]
        vlim = max(0.5, float(np.nanpercentile(np.abs(c.pct), 98)))
        for ep in eps:
            maps = {}
            for sca, g in c[c.epoch == ep].groupby('sca'):
                m = np.full((n, n), np.nan)
                m[g.cell_y.astype(int), g.cell_x.astype(int)] = g.pct
                maps[int(sca)] = m
            roman_phot.make_bkg_mosaic_png(
                maps, os.path.join(out, f'money_focalplane_{f}_{ep.replace(" ", "_")}.png'),
                superpixel=cell, title=f'{label}: {f.upper()} {ep}, data / model - 1 per {cell}-px cell',
                quiet=True, unit='%', cbar_label='data / model - 1 (%)', cmap='RdBu_r', vlim=vlim,
                light=True)


def run_plots(args):
    os.makedirs(args.out_dir, exist_ok=True)
    raw = _trend(args.raw)
    corr = _trend(args.corr, mjd_from=raw)
    if getattr(args, 'until', None):
        cut = _mjd(args.until)
        raw, corr = raw[~(raw.mjd > cut)], corr[~(corr.mjd > cut)]
    XMAX[0] = float(raw.mjd.max() - raw.mjd.min()) + 1.5
    money_trend(raw, corr, args.out_dir, args.label, args.model_last_utc)
    money_corrected(raw, corr, args.out_dir, args.label, args.model_last_utc)
    if args.scorecard:
        score = pd.read_csv(args.scorecard)
        runs = args.runs or list(dict.fromkeys(score.run))
        money_tests(score, runs, args.out_dir, args.label)
        money_versions(score, args.version_runs or runs, args.out_dir, args.label)
    if not args.no_maps:
        money_focalplane(corr, args.out_dir, args.label)
    print(f'[roman_ice_public] plots -> {args.out_dir}')
    return 0


# --------------------------------------------------------------------------- #
# M3 / M4: change vs wavelength (the old _iceprior_spectrum{,_resid}.png layout)
# --------------------------------------------------------------------------- #
SPEC_LAM_NM = np.arange(480.0, 2300.1, 2.0)


def _utc(mjd):
    return str(MJD0 + np.timedelta64(int(round(mjd * 86400e3)), 'ms'))


def model_spectra(version, t_ref, t, sample=8):
    """{sca: monochromatic change (%) P(t)/P(t_ref) - 1 on SPEC_LAM_NM}, median over an
    sample x sample superpixel grid per SCA, and the field median over SCAs."""
    import roman_ice_public as rip
    m, core, man = rip.load_release(version)
    g = ((np.arange(sample) + 0.5) * 4096 / sample).astype(int)
    gx, gy = [v.ravel() for v in np.meshgrid(g, g)]
    out = {}
    for sca in range(1, 19):
        P = m.response(np.full(gx.size, sca), gx, gy, [t_ref, t], SPEC_LAM_NM)   # (n, 2, L)
        out[sca] = (np.nanmedian(P[:, 1] / P[:, 0], axis=0) - 1) * 100
    out[0] = np.nanmedian(np.array([out[s] for s in range(1, 19)]), axis=0)
    return out


def pivots():
    import roman_ice
    p = {}
    for f in FILTERS:
        lam, s = roman_ice.throughput(f.upper())
        p[f] = float(np.sqrt(np.trapezoid(s * lam, lam) / np.trapezoid(s / lam, lam)))
    return p


def epoch_mjd(trend_dir):
    """{epoch: MJD} of every epoch, segment references included (*_segments.csv)."""
    import glob
    hits = sorted(glob.glob(os.path.join(trend_dir, '*_segments.csv')))
    if not hits:
        return {}
    t = pd.read_csv(hits[0])
    return dict(zip(t.epoch, t.mjd))


def money_spectrum(raw, corr, version, epoch, out, label, compare=None, mjds=None):
    """M3 + M4 at one epoch: field + 18 SCAs, change vs wavelength since the epoch's
    segment reference; data = raw change, band model = raw - corrected."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    r_ep = raw[raw.epoch == epoch]
    if r_ep.empty:
        return
    # roman-trend stitches later segments onto the first: every pct is the change
    # since ref_epoch (EP3 P1), not since the segment's own first epoch
    ref = r_ep.ref_epoch.iloc[0]
    mjds = mjds or {}
    t_ref = _utc(mjds.get(ref, raw[raw.epoch == ref].mjd.dropna().iloc[0] if (raw.epoch == ref).any() else np.nan))
    t = _utc(mjds.get(epoch, r_ep.mjd.dropna().iloc[0]))
    spec = model_spectra(version, t_ref, t)
    spec_cmp = model_spectra(compare, t_ref, t) if compare else None
    piv = pivots()
    lam_um = SPEC_LAM_NM / 1e3
    LED_UM = (0.622, 0.845, 1.032, 1.260, 1.482, 1.658)

    def pts(sca):
        rr = raw[(raw.epoch == epoch) & (raw.sca == sca) & (raw.cell_x < 0)].set_index('filter')
        cc = corr[(corr.epoch == epoch) & (corr.sca == sca) & (corr.cell_x < 0)].set_index('filter')
        f = [x for x in FILTERS if x in rr.index and x in cc.index]
        return (np.array([piv[x] for x in f]), rr.loc[f, 'pct'].to_numpy(),
                (rr.loc[f, 'pct'] - cc.loc[f, 'pct']).to_numpy(), cc.loc[f, 'pct'].to_numpy(),
                cc.loc[f, 'pct_err'].to_numpy())

    for kind in ('spectrum', 'spectrum_resid'):
        fig = plt.figure(figsize=(17, 14))
        top = fig.add_axes([0.2, 0.72, 0.6, 0.2])
        fpa = fp_axes(fig, rect=(0.03, 0.03, 0.94, 0.62), tile=0.78)
        axes = [top] + [fpa[s] for s in range(1, 19)]
        for k, a in enumerate(axes):
            sca = 0 if k == 0 else k
            x, data, band, res, err = pts(sca)
            for led in LED_UM:
                a.axvline(led, color='C2', lw=0.6, alpha=0.4)
            a.axvspan(0.6, 1.7, color='C2', alpha=0.05)
            if kind == 'spectrum':
                a.plot(lam_um, spec[sca], color='0.15', lw=1.0)
                if spec_cmp:
                    a.plot(lam_um, spec_cmp[sca], color='0.5', lw=0.8, ls='--')
                a.plot(x, data, 's', color='C0', ms=5 if k == 0 else 3.5)
                a.plot(x, band, 'o', mfc='none', mec='C1', ms=9 if k == 0 else 6)
                a.set_ylim(-13, 14)
            else:
                a.errorbar(x, res, err, fmt='s', color='C0', ms=5 if k == 0 else 3.5)
                a.text(0.03, 0.06, f'rms {np.sqrt(np.mean(res ** 2)):.2f} %', transform=a.transAxes,
                       fontsize=8 if k else 9)
                a.set_ylim(*((-0.6, 0.6) if k == 0 else (-2.5, 2.5)))
            a.axhline(0, color='k', lw=0.6)
            a.grid(alpha=0.3)
            a.set_xlim(0.45, 2.35)
            a.tick_params(labelsize=7 if k else 9)
            a.set_title('field (median over 18 SCAs)' if k == 0 else f'WFI{sca:02d}', fontsize=9 if k else 10)
        axes[0].set_xlabel('wavelength (um)')
        if kind == 'spectrum':
            axes[0].set_ylabel(f'change {ref} -> {epoch} (%)')
            axes[0].text(0.01, 0.04, f'line: {version} monochromatic' +
                         (f' (dashed: {compare})' if compare else '') +
                         '\nsquare: measured (1043 stars)\nring: band model\ngreen: RCS LEDs / LED range',
                         transform=axes[0].transAxes, fontsize=8, va='bottom')
            ttl = f'{label}: change vs wavelength, {ref} -> {epoch} (public model {version}, as is)'
        else:
            axes[0].set_ylabel('data - band model (%)')
            ttl = f'{label}: data - band model vs wavelength, {ref} -> {epoch}'
        fig.suptitle(ttl, fontsize=12)
        fig.savefig(os.path.join(out, f'money_{kind}_{epoch.replace(" ", "_")}.png'), dpi=110,
                    bbox_inches='tight')
        plt.close(fig)


def run_spectrum(args):
    os.makedirs(args.out_dir, exist_ok=True)
    raw = _trend(args.raw)
    corr = _trend(args.corr, mjd_from=raw)
    for ep in args.epochs:
        money_spectrum(raw, corr, args.version, ep, args.out_dir, args.label, args.compare,
                       mjds=epoch_mjd(args.raw))
        print(f'[roman_ice_public] spectrum {ep} -> {args.out_dir}', flush=True)
    return 0


# --------------------------------------------------------------------------- #
# per-star residual histograms, per SCA (focal-plane mosaic)
# --------------------------------------------------------------------------- #
def _epoch_of(exp_label):
    """'EP3 P1' from the visit id (digits 6-7 = execution plan, 8-10 = pass)."""
    s = pd.Series(exp_label)
    return 'EP' + s.str[6].astype(str) + ' P' + s.str[7:10].astype(int).astype(str)


def star_changes(corr_table, factors, flux='aper_dumo'):
    """Per star x filter x SCA x epoch: corrected and raw flux change (%) since the
    star's first epoch in its segment (EP3 P1 / EP4 P2; same SCA), and its error.
    EP3 F062 exposure 1 is left out (as in the trends)."""
    cols = ['roman_source_id', 'exp_label', 'filter', 'sca', 'x', 'y', f'flux_{flux}',
            f'flux_{flux}_err']
    d = pd.read_parquet(corr_table, columns=cols)
    f = pd.read_parquet(factors, columns=['roman_source_id', 'exp_label', 'x', 'y', 'factor'])
    d = d.merge(f, on=['roman_source_id', 'exp_label', 'x', 'y'], how='inner')
    d = d.rename(columns={f'flux_{flux}': 'fc', f'flux_{flux}_err': 'ec'})
    d['fr'] = d.fc * d.factor
    d['er'] = d.ec * d.factor
    lab = d.exp_label.str
    drop = (d['filter'] == 'f062') & (lab[5:7] == '03') & (lab[20:24] == '0001')
    d = d[~drop & (d.fc > 0)].reset_index(drop=True)
    lab = d.exp_label.str
    d['epoch'] = _epoch_of(d.exp_label).to_numpy()
    d['segment'] = np.where((lab[5:7] == '04') & (lab[7:10].astype(int) >= 2), 2, 1)
    g = d.groupby(['roman_source_id', 'filter', 'sca', 'segment', 'epoch'])
    e = g.agg(fc=('fc', 'mean'), fr=('fr', 'mean'), ec=('ec', lambda v: np.sqrt(np.sum(v ** 2)) / len(v)),
              n=('fc', 'size')).reset_index()
    ref = {1: 'EP3 P1', 2: 'EP4 P2'}
    e['ref'] = e.segment.map(ref)
    r = e[e.epoch == e.ref][['roman_source_id', 'filter', 'sca', 'segment', 'fc', 'fr', 'ec']]
    m = e[e.epoch != e.ref].merge(r, on=['roman_source_id', 'filter', 'sca', 'segment'],
                                  suffixes=('', '_ref'))
    m['corr_pct'] = (m.fc / m.fc_ref - 1) * 100
    m['raw_pct'] = (m.fr / m.fr_ref - 1) * 100
    m['err_pct'] = np.hypot(m.ec / m.fc, m.ec_ref / m.fc_ref) * 100
    return m[['roman_source_id', 'filter', 'sca', 'segment', 'epoch', 'corr_pct', 'raw_pct',
              'err_pct']]


def _rstd(v):
    v = np.asarray(v)
    return 1.4826 * np.median(np.abs(v - np.median(v))) if v.size else np.nan


def star_stats(ch, bright_err=0.5):
    rows = []
    for (f, sca, ep), g in ch.groupby(['filter', 'sca', 'epoch']):
        b = g[g.err_pct < bright_err]
        rows.append(dict(filter=f, sca=sca, epoch=ep, n=len(g), n_bright=len(b),
                         corr_median_pct=g.corr_pct.median(), raw_median_pct=g.raw_pct.median(),
                         corr_rstd_pct=_rstd(g.corr_pct), raw_rstd_pct=_rstd(g.raw_pct),
                         err_median_pct=g.err_pct.median(),
                         bright_corr_median_pct=b.corr_pct.median() if len(b) else np.nan,
                         bright_corr_rstd_pct=_rstd(b.corr_pct) if len(b) else np.nan,
                         bright_err_median_pct=b.err_pct.median() if len(b) else np.nan,
                         pull_median=float(np.median(g.corr_pct / g.err_pct)),
                         pull_rstd=_rstd(g.corr_pct / g.err_pct)))
    return pd.DataFrame(rows)


def money_star_hists(ch, out, label, epochs, bright_err=0.5):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    for f in FILTERS:
        for ep in epochs:
            u = ch[(ch['filter'] == f) & (ch.epoch == ep)]
            if u.empty:
                continue
            b = u[u.err_pct < bright_err]
            lim = max(1.5, float(np.nanpercentile(np.abs(b.raw_pct), 98)) if len(b) else 1.5)
            bins = np.linspace(-lim, lim, 61)
            fig = plt.figure(figsize=(17, 9.5))
            ax = fp_axes(fig, rect=(0.03, 0.05, 0.94, 0.85), tile=0.8)
            for sca, a in ax.items():
                g = b[b.sca == sca]
                if len(g) > 5:
                    a.hist(g.raw_pct.clip(-lim, lim), bins, histtype='step', color='0.55', lw=1)
                    a.hist(g.corr_pct.clip(-lim, lim), bins, color='C3', alpha=0.6)
                    a.axvline(g.corr_pct.median(), color='C3', lw=1)
                    a.text(0.02, 0.97, f'N {len(g)}\ncorr {g.corr_pct.median():+.2f} +- {_rstd(g.corr_pct):.2f}\n'
                           f'raw {g.raw_pct.median():+.2f}\nexp. err {g.err_pct.median():.2f}',
                           transform=a.transAxes, va='top', fontsize=7)
                a.axvline(0, color='k', lw=0.5)
                a.set_title(f'WFI{sca:02d}', fontsize=9, pad=2)
                a.tick_params(labelsize=7)
                a.set_yticks([])
            fig.suptitle(f'{label}: {f.upper()} {ep}, per-star change since the segment\'s first epoch '
                         f'(stars with error < {bright_err} %): grey = raw, red = corrected (median +- robust std, %)',
                         fontsize=11)
            fig.savefig(os.path.join(out, f'money_stars_{f}_{ep.replace(" ", "_")}.png'), dpi=100)
            plt.close(fig)


def money_star_summary(st, out, label):
    """Per filter: robust width of the corrected changes / expected error, per SCA x epoch."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 4, figsize=(20, 8))
    for a, f in zip(ax.ravel(), FILTERS):
        u = st[st['filter'] == f]
        p = u.pivot_table(index='sca', columns='epoch', values='bright_corr_rstd_pct')
        e = u.pivot_table(index='sca', columns='epoch', values='bright_err_median_pct')
        ratio = (p / e)
        im = a.imshow(ratio.values, vmin=0.5, vmax=3, cmap='viridis', aspect='auto')
        a.set_xticks(range(ratio.shape[1]), ratio.columns, rotation=60, fontsize=7)
        a.set_yticks(range(ratio.shape[0]), ratio.index, fontsize=7)
        a.set_title(f'{f.upper()}: star scatter / expected')
    fig.colorbar(im, ax=ax, shrink=0.8, label='robust std of corrected change / median error')
    fig.suptitle(f'{label}: per-star scatter after correction relative to the noise (bright stars)')
    fig.savefig(os.path.join(out, 'money_stars_scatter_ratio.png'), dpi=110)
    plt.close(fig)


def run_stars(args):
    os.makedirs(args.out_dir, exist_ok=True)
    import glob
    table = sorted(glob.glob(os.path.join(args.corr_table, '*_detections.parquet')))[0]
    ch = star_changes(table, os.path.join(args.factors, 'factors.parquet'), args.flux)
    ch.to_parquet(os.path.join(args.out_dir, 'star_changes.parquet'), index=False)
    st = star_stats(ch, args.bright_err)
    st.to_csv(os.path.join(args.out_dir, 'star_stats.csv'), index=False)
    money_star_hists(ch, args.out_dir, args.label, args.epochs, args.bright_err)
    money_star_summary(st, args.out_dir, args.label)
    print(f'[roman_ice_public] {len(ch)} star changes -> {args.out_dir}', flush=True)
    return 0
