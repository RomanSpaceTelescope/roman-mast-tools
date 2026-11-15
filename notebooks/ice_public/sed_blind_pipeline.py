"""Single-exposure pipeline ice correction with no SED (flat F_nu), back to the ice state at the
zeropoint epoch t_cal, vs the full-SED v3 truth. notes/ice_sed_blind_formalism_2026-11-10.md

Per detection (same pixel, same band weight):
  truth    F_S(t) / F_S(t_cal)       (star's own SED)
  pipeline F_flat(t) / F_flat(t_cal)  (flat F_nu)
  dm = +2.5 log10(truth / pipeline)   (> 0: after the pipeline correction the star reads faint)
F(t) is read from the v3 factor table; F(t_cal) is recomputed here with roman_ice_public.

  python -I sed_blind_pipeline.py run --sca N --t-cal 2026-10-27T05:40:00 --out-dir D
  python -I sed_blind_pipeline.py summary --out-dir D
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..')))
import roman_ice_public as rip  # noqa: E402

R = 's3-nexus/01043/analysis/ice_public'
FAC = f'{R}/v3boszqe_noS0_p7/factors/parts/factors_sca{{:02d}}.parquet'
SEDS = f'{R}/model_seds/full/01043_seds.npz'
QE = '/mnt/roman-science-internal/eswitzer/QE_reference/QE2a_flight_qe_sca256_v3.h5'
PIVOT_UM = {'F062': 0.620, 'F087': 0.869, 'F106': 1.060, 'F129': 1.293, 'F146': 1.464,
            'F158': 1.577, 'F184': 1.842, 'F213': 2.125}
COLS = ['roman_source_id', 'exp_label', 'filter', 'sca', 'x', 'y', 'factor', 'factor_flat_sed',
        'factor_gray', 'd_nm', 't_mid', 'superpixel', 'reportable']


def run(a):
    t = pd.read_parquet(FAC.format(a.sca), columns=COLS)
    m, core, _ = rip.load_release('v3')
    seds, qe = rip.SEDs(SEDS), rip.FlightQE(QE)
    out = []
    for i, (lab, g) in enumerate(t.groupby('exp_label', sort=True)):
        g = g.reset_index(drop=True)
        if i == 0:   # check: at the detection's own time we must reproduce the table
            f0 = rip.detection_factors(m, core, g, g.t_mid.iloc[0], seds, qe=qe, qe_mode='noS0')
            for k in ('factor', 'factor_flat_sed'):
                r = np.nanmax(np.abs(f0[k] / g[k].to_numpy() - 1))
                rip._log(f'check {lab} {k}: max |ratio - 1| = {r:.2e}')
                if r > 1e-9:
                    raise SystemExit('reproduction check failed')
        f = rip.detection_factors(m, core, g, a.t_cal, seds, qe=qe, qe_mode='noS0')
        o = g.copy()
        o['factor_cal'], o['factor_flat_sed_cal'] = f['factor'], f['factor_flat_sed']
        o['d_cal_nm'] = f['d_nm']
        out.append(o)
    o = pd.concat(out, ignore_index=True)
    truth = (o.factor / o.factor_cal).to_numpy()
    pipe = (o.factor_flat_sed / o.factor_flat_sed_cal).to_numpy()
    # dm = m_pipeline_corrected - m_truth_corrected = +2.5 log10(truth / pipeline)
    # (> 0: after the pipeline correction the star reads faint by dm)
    o['dm_mmag'] = 2.5e3 * np.log10(truth / pipe)
    o['dm_dcal0_mmag'] = 2.5e3 * np.log10(o.factor / o.factor_flat_sed)   # t_cal at d = 0
    os.makedirs(f'{a.out_dir}/parts', exist_ok=True)
    o.drop(columns=['factor_gray']).to_parquet(f'{a.out_dir}/parts/sca{a.sca:02d}.parquet',
                                               index=False)
    rip._log(f'SCA {a.sca}: {len(o)} detections, t_cal {a.t_cal}')


def colours():
    z = np.load(SEDS, allow_pickle=True)
    lam, lf = z['lam_um'], z['logfnu'].astype(float)
    ab = {f: -2.5 * np.array([np.interp(np.log(p), np.log(lam), r) for r in lf])
          for f, p in PIVOT_UM.items()}   # AB mag up to a constant (logfnu = log10 F_nu)
    c = pd.DataFrame({'roman_source_id': z['roman_source_id']})
    c['c_062_158'] = ab['F062'] - ab['F158']        # SED-based AB colours (0 = flat F_nu)
    c['c_087_213'] = ab['F087'] - ab['F213']
    return c


def rstd(x):
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(np.abs(x - np.median(x))) if x.size else np.nan


# v3 with the full SED, all passes, COG10 + stitching: SCA rms median, % (3-way scorecard,
# notes/car201_recipe_correction_2026-11-10.md). The bar an SED-blind correction must stay under.
V3_ERR_PCT = {'F062': 0.96, 'F087': 0.16, 'F106': 0.21, 'F129': 0.15, 'F146': 0.19,
              'F158': 0.18, 'F184': 0.17, 'F213': 0.34}
GROUPS = [('blue third', '#2a6fdb', '-'), ('middle third', '#6e6e6e', '--'),
          ('red third', '#c8402a', ':')]
DECON = pd.Timestamp('2026-10-20')   # between the 10-18 and 10-23 passes (d drops 240 -> 66 nm)


def _slope(c, x):
    ok = np.isfinite(c) & np.isfinite(x)
    return np.polyfit(c[ok], x[ok], 1)[0] if ok.sum() > 20 else np.nan


def summary(a):
    import glob
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    parts = sorted(glob.glob(f'{a.out_dir}/parts/sca*.parquet'))
    t = pd.concat([pd.read_parquet(p) for p in parts], ignore_index=True)
    t = t[t.reportable]          # v3 mask: drops superpixels with unphysical d (up to 29 um)
    rip._log(f'{len(parts)} SCA parts, {len(t)} reportable detections')
    t = t.merge(colours(), on='roman_source_id', how='left')
    t['filter'] = t['filter'].str.upper()
    t['day'] = t.t_mid.str[:10]
    t['dd_nm'] = t.d_nm - t.d_cal_nm
    # colour thirds over all stars (fixed per star, same for every filter)
    edges = np.nanpercentile(colours().c_062_158, [100 / 3, 200 / 3])
    t['cgroup'] = np.digitize(t.c_062_158, edges)
    filts = [f for f in PIVOT_UM if f in set(t['filter'])]

    # --- tables
    rows = []
    for (f, day), g in t.groupby(['filter', 'day']):
        x = g.dm_mmag.to_numpy()
        r = dict(filter=f, day=day, n=len(g), d_nm=g.d_nm.median(), dd_nm=g.dd_nm.median(),
                 bias_mmag=np.median(x), rstd_mmag=rstd(x), p16=np.percentile(x, 16),
                 p84=np.percentile(x, 84), p01=np.percentile(x, 1), p99=np.percentile(x, 99),
                 sca_rms_mmag=g.groupby('sca').dm_mmag.median().std(),
                 slope_mmag_per_mag=_slope(g.c_062_158.to_numpy(), x),
                 bias_dcal0_mmag=g.dm_dcal0_mmag.median(),
                 v3_err_mmag=2.5e3 * np.log10(1 + V3_ERR_PCT[f] / 100))
        for k, (name, _, _) in enumerate(GROUPS):
            r[f'median_{name.split()[0]}_mmag'] = g.dm_mmag[g.cgroup == k].median()
        rows.append(r)
    s = pd.DataFrame(rows)
    s.to_csv(f'{a.out_dir}/summary_filter_day.csv', index=False, float_format='%.3f')
    print(s.to_string(index=False, float_format=lambda v: f'{v:.2f}'))
    s.loc[s.groupby('filter').bias_mmag.apply(lambda v: v.abs().idxmax())].to_csv(
        f'{a.out_dir}/summary_worst_day.csv', index=False, float_format='%.3f')
    beta = (t.groupby(['filter', 'day', 'sca'])
            .apply(lambda g: pd.Series(dict(dd_nm=g.dd_nm.median(),
                                            beta=_slope(g.c_062_158.to_numpy(),
                                                        g.dm_mmag.to_numpy()))))
            .reset_index())
    beta.to_csv(f'{a.out_dir}/colour_term_filter_day_sca.csv', index=False, float_format='%.4f')

    def grid():
        fig, ax = plt.subplots(2, 4, figsize=(17, 7.5), constrained_layout=True)
        for axi in ax.flat:
            axi.grid(color='0.92', lw=0.6)
            axi.set_axisbelow(True)
            for sp in ('top', 'right'):
                axi.spines[sp].set_visible(False)
        return fig, ax

    # --- money plot: error vs time per colour third, v3 error band
    fig, ax = grid()
    for axi, f in zip(ax.flat, filts):
        v = s.loc[s['filter'] == f, 'v3_err_mmag'].iloc[0]
        axi.axhspan(-v, v, color='0.88', lw=0, label='± v3 error, full SED')
        axi.axhline(0, color='0.4', lw=0.6)
        axi.axvline(pd.Timestamp(a.t_cal), color='k', lw=1)
        axi.axvline(DECON, color='0.5', lw=1, ls='--')
        g = t[t['filter'] == f]
        for k, (name, col, ls) in enumerate(GROUPS):
            q = g[g.cgroup == k].groupby('day').dm_mmag
            d = pd.to_datetime(q.median().index)
            axi.fill_between(d, q.quantile(0.16), q.quantile(0.84), color=col, alpha=0.12, lw=0)
            axi.plot(d, q.median(), ls=ls, marker='o', ms=4, lw=2, color=col, label=name)
        axi.set_title(f, loc='left', fontweight='bold')
        axi.tick_params(axis='x', rotation=40, labelsize=8)
    for axi in ax[:, 0]:
        axi.set_ylabel('pipeline − truth [mmag]\n(> 0: reads faint)')
    ax[0, 0].text(pd.Timestamp(a.t_cal), ax[0, 0].get_ylim()[1], ' t_cal', va='top', fontsize=8)
    ax[0, 0].text(DECON, ax[0, 0].get_ylim()[1], 'decon ', va='top', ha='right', fontsize=8,
                  color='0.4')
    h, l = ax[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc='lower center', ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.05))
    fig.suptitle(f'Ice correction with no SED (flat F_nu), back to t_cal = {a.t_cal[:10]}: error per '
                 'star by SED colour (F062 − F158 thirds; lines = median, bands = 16-84 %)',
                 fontsize=11)
    fig.savefig(f'{a.out_dir}/money_dm_vs_time.png', dpi=120, bbox_inches='tight')

    # --- support 1: error vs ice change since t_cal. Dots (shuffled so no colour hides another)
    # + binned medians per colour third (the lines to read), 1-99 % y range.
    fig, ax = grid()
    bins = np.arange(-80, 151, 10)
    for axi, f in zip(ax.flat, filts):
        g = t[t['filter'] == f]
        g = g.sample(min(len(g), 30000), random_state=1)      # random order = shuffled draw
        axi.scatter(g.dd_nm, g.dm_mmag, s=2, alpha=0.2, lw=0,
                    color=[GROUPS[k][1] for k in g.cgroup], rasterized=True)
        full = t[t['filter'] == f]
        for k, (name, col, ls) in enumerate(GROUPS):
            q = full[full.cgroup == k]
            b = pd.cut(q.dd_nm, bins)
            m = q.groupby(b, observed=True).dm_mmag.median()
            xc = [iv.mid for iv in m.index]
            axi.plot(xc, m.values, ls=ls, lw=2.2, color=col, marker='o', ms=3.5, label=name)
        lo, hi = np.nanpercentile(full.dm_mmag, [0.5, 99.5])
        pad = 0.1 * (hi - lo)
        axi.set_ylim(lo - pad, hi + pad)
        axi.set_xlim(-85, 150)
        axi.axhline(0, color='0.4', lw=0.6)
        axi.axvline(0, color='0.4', lw=0.6)
        axi.set_title(f, loc='left', fontweight='bold')
        axi.set_xlabel('d − d_cal [nm]')
    for axi in ax[:, 0]:
        axi.set_ylabel('pipeline − truth [mmag]')
    h, l = ax[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc='lower center', ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.05))
    fig.suptitle('Error vs ice-thickness change since t_cal: dots = 30k random reportable detections, '
                 'lines = median per colour third in 10 nm bins (F062 − F158 thirds)', fontsize=11)
    fig.savefig(f'{a.out_dir}/dm_vs_dd.png', dpi=120, bbox_inches='tight')

    # --- support 2: colour-term coefficient vs ice change, per SCA x day
    fig, ax = grid()
    for axi, f in zip(ax.flat, filts):
        b = beta[beta['filter'] == f]
        axi.scatter(b.dd_nm, b.beta, s=10, color='#2a6fdb', alpha=0.6, lw=0)
        axi.axhline(0, color='0.4', lw=0.6)
        axi.axvline(0, color='0.4', lw=0.6)
        axi.set_title(f, loc='left', fontweight='bold')
        axi.set_xlabel('d − d_cal [nm] (SCA median)')
    for axi in ax[:, 0]:
        axi.set_ylabel('colour term β [mmag / mag of F062 − F158]')
    fig.suptitle('Colour term the pipeline would publish: slope of error vs SED colour, '
                 'one point per SCA x pass', fontsize=11)
    fig.savefig(f'{a.out_dir}/colour_term_vs_dd.png', dpi=120, bbox_inches='tight')


NEIGH = {'F062': ('F062', 'F087'), 'F087': ('F062', 'F106'), 'F106': ('F087', 'F129'),
         'F129': ('F106', 'F146'), 'F146': ('F129', 'F158'), 'F158': ('F146', 'F184'),
         'F184': ('F158', 'F213'), 'F213': ('F184', 'F213')}
CAT = 's3-nexus/01043/catalog_ice/01043_catalog.csv'
CAR201 = 'car201_modulation_fit_stars.csv'
DET = 's3-nexus/01043/catalog_ice/01043_detections.csv'


def _ab():
    z = np.load(SEDS, allow_pickle=True)
    lam, lf = z['lam_um'], z['logfnu'].astype(float)
    ab = pd.DataFrame({f: -2.5 * np.array([np.interp(np.log(p), np.log(lam), r) for r in lf])
                       for f, p in PIVOT_UM.items()})
    ab['roman_source_id'] = z['roman_source_id']
    return ab


def _design(c, order):
    return np.column_stack([np.ones_like(c)] + [c ** k for k in range(1, order + 1)])


def colourterm(a):
    """Tabulated colour correction: fit dm = a + b c (+ q c^2) per filter x pass x SCA on the
    non-CAR-201 stars, apply to the CAR-201 star x SCA pairs (held out)."""
    import glob
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    t = pd.concat([pd.read_parquet(p, columns=['roman_source_id', 'exp_label', 'filter', 'sca', 't_mid',
                                               'dm_mmag', 'reportable', 'd_nm', 'd_cal_nm'])
                   for p in sorted(glob.glob(f'{a.out_dir}/parts/sca*.parquet'))], ignore_index=True)
    t = t[t.reportable]
    t['filter'] = t['filter'].str.upper()
    t['day'] = t.t_mid.str[:10]
    if a.min_snr > 0:        # per-detection aper_dumo S/N (the flux the trends use)
        rows = []
        for ch in pd.read_csv(DET, usecols=['roman_source_id', 'exp_label', 'sca', 'flux_aper_dumo',
                                            'flux_aper_dumo_err'], chunksize=2_000_000):
            ch = ch[ch.flux_aper_dumo / ch.flux_aper_dumo_err >= a.min_snr]
            rows.append(ch[['roman_source_id', 'exp_label', 'sca']])
        ok = pd.concat(rows, ignore_index=True).drop_duplicates()
        n0 = len(t)
        t = t.merge(ok, on=['roman_source_id', 'exp_label', 'sca'], how='inner')
        rip._log(f'S/N >= {a.min_snr}: {len(t)} of {n0} detections kept')
    ab = _ab()
    cat = pd.read_csv(CAT, usecols=['roman_source_id', 'gaia_source_id', 'gaia_g_mag', 'gaia_rp_mag'])
    cat['g_rp'] = cat.gaia_g_mag - cat.gaia_rp_mag
    lst = pd.read_csv(CAR201, usecols=['detector', 'gaia_dr3_source_id'])
    lst['sca'] = lst.detector.str[3:].astype(int)
    c2 = cat.dropna(subset=['gaia_source_id']).astype({'gaia_source_id': 'int64'})
    pairs = lst.merge(c2, left_on='gaia_dr3_source_id', right_on='gaia_source_id')[
        ['roman_source_id', 'sca']].drop_duplicates()
    pairs['car201'] = True
    t = t.merge(pairs, on=['roman_source_id', 'sca'], how='left')
    t['car201'] = t.car201.fillna(False).astype(bool)
    car_ids = set(pairs.roman_source_id)
    # default: table fitted on stars never in the list, scored on the CAR-201 stars.
    # --reverse: fitted on the CAR-201 star x SCA pairs, scored on every other star.
    t['train'] = t.car201 if a.reverse else ~t.roman_source_id.isin(car_ids)
    t['score'] = ~t.roman_source_id.isin(car_ids) if a.reverse else t.car201
    t = t.merge(cat[['roman_source_id', 'g_rp']], on='roman_source_id', how='left')
    rip._log(f'{len(t)} detections; CAR-201: {t.car201.sum()} detections, '
             f'{pairs.shape[0]} star x SCA pairs; training {t.train.sum()}')
    variants = [('flat F_nu (no colour)', None, 0), ('+ neighbour colour, linear', 'neigh', 1),
                ('+ neighbour colour, quadratic', 'neigh', 2)]
    out, tables, nstars = [], [], {}
    for f in [f for f in PIVOT_UM if f in set(t['filter'])]:
        g = t[t['filter'] == f].copy()
        b1, b2 = NEIGH[f]
        g = g.merge(ab[['roman_source_id', b1, b2]], on='roman_source_id', how='left')
        g['c_neigh'] = g[b1] - g[b2]
        g['c_gaia'] = g.g_rp
        g = g.merge(colours()[['roman_source_id', 'c_062_158']].rename(
            columns={'c_062_158': 'c_wide'}), on='roman_source_id', how='left')
        vs = variants + [('+ F062 − F158 colour, quadratic', 'wide', 2)] + (
            [('+ Gaia G − RP, quadratic', 'gaia', 2)] if f == 'F062' else [])
        for name, col, order in vs:
            g[name] = g.dm_mmag
            if col is None:
                continue
            c = g[f'c_{col}'].to_numpy()
            ok = np.isfinite(c)
            g.loc[~ok, name] = np.nan            # no colour: not corrected, not scored
            for (day, sca), idx in g[ok].groupby(['day', 'sca']).groups.items():
                h = g.loc[idx]
                tr = h[h.train]
                if len(tr) < 30:
                    g.loc[idx, name] = np.nan
                    continue
                cref = np.median(tr[f'c_{col}'])
                X = _design(tr[f'c_{col}'].to_numpy() - cref, order)
                coef, *_ = np.linalg.lstsq(X, tr.dm_mmag.to_numpy(), rcond=None)
                pred = _design(h[f'c_{col}'].to_numpy() - cref, order) @ coef
                g.loc[idx, name] = h.dm_mmag.to_numpy() - pred
                tables.append(dict(filter=f, variant=name, day=day, sca=sca, c_ref=cref,
                                   **{f'p{k}': v for k, v in enumerate(coef)}, n_train=len(tr)))
        cg = g[g.score]
        per = cg.groupby('day').roman_source_id.nunique()
        nstars[f] = dict(total=cg.roman_source_id.nunique(), pmin=per.min(), pmax=per.max(),
                         det=len(cg))
        for name, *_ in vs:
            for day, h in cg.groupby('day'):
                x = h[name].to_numpy()
                x = x[np.isfinite(x)]
                out.append(dict(filter=f, variant=name, day=day, n=x.size,
                                dd_nm=(h.d_nm - h.d_cal_nm).median(), median_mmag=np.median(x),
                                rstd_mmag=rstd(x), p16=np.percentile(x, 16), p84=np.percentile(x, 84),
                                p01=np.percentile(x, 1), p99=np.percentile(x, 99),
                                sca_rms_mmag=h.groupby('sca')[name].median().std()))
    pd.DataFrame(nstars).T.rename_axis('filter').to_csv(f'{a.out_dir}/car201_colourterm_nstars{a.tag}.csv')
    print(pd.DataFrame(nstars).T.to_string())
    s = pd.DataFrame(out)
    s.to_csv(f'{a.out_dir}/car201_colourterm_summary{a.tag}.csv', index=False, float_format='%.3f')
    pd.DataFrame(tables).to_csv(f'{a.out_dir}/colourterm_table{a.tag}.csv', index=False,
                                float_format='%.5g')
    worst = (s.assign(absmed=s.median_mmag.abs())
             .groupby(['filter', 'variant'], sort=False)
             .agg(worst_abs_median=('absmed', 'max'), worst_rstd=('rstd_mmag', 'max'),
                  worst_p01=('p01', 'min'), worst_p99=('p99', 'max'), worst_sca_rms=('sca_rms_mmag', 'max'))
             .reset_index())
    worst.to_csv(f'{a.out_dir}/car201_colourterm_worst{a.tag}.csv', index=False, float_format='%.2f')
    print(worst.to_string(index=False, float_format=lambda v: f'{v:.2f}'))

    # money plot: CAR-201 stars, before vs after the tabulated colour correction
    sty = {'flat F_nu (no colour)': ('#c8402a', ':'), '+ neighbour colour, linear': ('#6e6e6e', '--'),
           '+ neighbour colour, quadratic': ('#2a6fdb', '-'), '+ F062 − F158 colour, quadratic': ('#e69f00', '-'),
           '+ Gaia G − RP, quadratic': ('#1a9e77', '-.')}
    fig, ax = plt.subplots(2, 4, figsize=(17, 7.5), constrained_layout=True)
    for axi, f in zip(ax.flat, [f for f in PIVOT_UM if f in set(s['filter'])]):
        v = 2.5e3 * np.log10(1 + V3_ERR_PCT[f] / 100)
        axi.axhspan(-v, v, color='0.9', lw=0, label='± v3 error, full SED')
        axi.axhline(0, color='0.4', lw=0.6)
        axi.axvline(pd.Timestamp(a.t_cal), color='k', lw=1)
        axi.axvline(DECON, color='0.5', lw=1, ls='--')
        for name, (col, ls) in sty.items():
            q = s[(s['filter'] == f) & (s.variant == name)].sort_values('day')
            if q.empty:
                continue
            d = pd.to_datetime(q.day)
            axi.fill_between(d, q.p16, q.p84, color=col, alpha=0.13, lw=0)
            axi.plot(d, q.median_mmag, ls=ls, marker='o', ms=4, lw=2, color=col, label=name)
        n = nstars[f]
        axi.set_title(f"{f}   {n['total']:,} stars (per pass {n['pmin']:,}-{n['pmax']:,})",
                      loc='left', fontweight='bold', fontsize=10)
        axi.grid(color='0.93', lw=0.6)
        axi.set_axisbelow(True)
        for sp in ('top', 'right'):
            axi.spines[sp].set_visible(False)
        axi.tick_params(axis='x', rotation=40, labelsize=8)
    for axi in ax[:, 0]:
        axi.set_ylabel('pipeline − truth [mmag]\n(> 0: reads faint)')
    hs, ls_ = {}, {}
    for axi in ax.flat:
        for h, l in zip(*axi.get_legend_handles_labels()):
            hs.setdefault(l, h)
    fig.legend(list(hs.values()), list(hs.keys()), loc='lower center', ncol=3, frameon=False,
               bbox_to_anchor=(0.5, -0.08))
    fig.suptitle(f'{a.score_label}: ice correction with no SED, back to t_cal = {a.t_cal[:10]}, before and '
                 f'after a tabulated colour correction ({a.fit_label}); lines = median, '
                 'bands = 16-84 %', fontsize=11)
    fig.savefig(f'{a.out_dir}/money_car201_colourterm{a.tag}.png', dpi=120, bbox_inches='tight')


# --------------------------------------------------------------------------- #
# Colour term computed from the v3 model alone (no star photometry, no fitted offset)
# --------------------------------------------------------------------------- #
LIBNPZ = 'model_colour_lib.npz'
MODEL_TABLE = 'model_colour_table.csv'


def _lib_ab(z):
    lam, lf = z['lam_um'], z['logfnu'].astype(float)
    return {f: -2.5 * np.array([np.interp(np.log(p), np.log(lam), r) for r in lf])
            for f, p in PIVOT_UM.items()}


def libmode(a):
    """Synthetic SED library: nearest MIST+BOSZ library point on a grid of Teff x logg x A_V
    (G23 reddening, logfnu = lfnu - 0.4 A_V a_lambda, as in make_car201_seds.py)."""
    L = np.load(f'{R}/model_seds/full/model_lib.npz', allow_pickle=True)
    teff, logg, feh = L['teff'], L['logg'], L['feh']
    pick, names, av = [], [], []
    for T in np.arange(3500, 8001, 500):
        for G in (4.5, 2.5):
            for A in (0.0, 0.5, 1.0, 2.0):
                d = ((np.log10(teff) - np.log10(T)) / 0.02) ** 2 + ((logg - G) / 0.3) ** 2 \
                    + ((feh + 0.3) / 0.3) ** 2
                pick.append(int(np.argmin(d)))
                names.append(f'lib_T{T}_g{G}_A{A}')
                av.append(A)
    pick, av = np.array(pick), np.array(av)
    lf = L['lfnu'][pick].astype(float) - 0.4 * av[:, None] * L['a_um'][None, :]
    np.savez(f'{a.out_dir}/{LIBNPZ}', roman_source_id=np.array(names, dtype=object),
             lam_um=L['lam_um'], logfnu=lf.astype('float32'), av=av, lib_teff=teff[pick],
             lib_logg=logg[pick])
    ab = _lib_ab(np.load(f'{a.out_dir}/{LIBNPZ}', allow_pickle=True))
    rip._log(f'library: {len(names)} SEDs; F062-F158 colour {np.min(ab["F062"] - ab["F158"]):.2f} '
             f'to {np.max(ab["F062"] - ab["F158"]):.2f}')


def _fit0(c, y, deg):
    """least squares through the origin: y = b1 c (+ b2 c^2)"""
    A = np.column_stack([c ** (k + 1) for k in range(deg)])
    return np.linalg.lstsq(A, y, rcond=None)[0]


def modelmode(a):
    """Per exposure of this SCA: error dm(position, library SED) = true v3 ratio vs the
    flat-F_nu ratio, back to t_cal, then dm = b1 c + b2 c^2 through the origin (flat F_nu has
    c = 0 and dm = 0 by construction). One fit per SCA and one per 1024 px cell."""
    part = pd.read_parquet(f'{a.out_dir}/parts/sca{a.sca:02d}.parquet',
                           columns=['filter', 'exp_label', 't_mid'])
    ex = part.drop_duplicates('exp_label').copy()
    ex['filter'] = ex['filter'].str.upper()
    m, core, _ = rip.load_release('v3')
    qe = rip.FlightQE(QE)
    seds = rip.SEDs(f'{a.out_dir}/{LIBNPZ}')
    z = np.load(f'{a.out_dir}/{LIBNPZ}', allow_pickle=True)
    ids, ab = z['roman_source_id'], _lib_ab(z)
    g = ((np.arange(16) + 0.5) * 256).astype(int)
    xd, yd = [v.ravel() for v in np.meshgrid(g, g)]
    cell = (yd // 1024) * 4 + xd // 1024
    s = np.full(xd.size, a.sca)
    out = []
    for filt, exf in ex.groupby('filter'):
        lam, w0 = rip.band_grid(filt, a.sca, m)
        W = w0[None, :] * qe.shape(a.sca, xd, yd, lam)               # noS0 band weight
        fnu, _ = seds.weights(ids, lam)                              # (K, L)

        def parts(t):
            P = m.response(s, xd, yd, [str(t)], lam, gray=False)[:, 0, :]
            return (W * P) @ fnu.T, (W * P).sum(1) / W.sum(1)
        num_c, flat_c = parts(a.t_cal)
        b1, b2 = NEIGH[filt]
        cn, cw = ab[b1] - ab[b2], ab['F062'] - ab['F158']
        for _, e in exf.iterrows():
            num_t, flat_t = parts(e.t_mid)
            dm = 2.5e3 * np.log10((num_t / num_c) / (flat_t / flat_c)[:, None])   # (npos, K)
            for ci in [-1] + list(range(16)):
                sel = np.ones(xd.size, bool) if ci < 0 else cell == ci
                y = dm[sel].ravel()
                tn, tw = np.tile(cn, sel.sum()), np.tile(cw, sel.sum())
                bl = _fit0(tn, y, 1)
                bn = _fit0(tn, y, 2)
                bw = _fit0(tw, y, 2)
                # same quadratic but with a free offset: a star with c = 0 is not a flat F_nu
                # source inside the band (H- bump near 1.6 um), so dm(c=0) != 0 (2026-11-11 note)
                bo = np.linalg.lstsq(np.column_stack([np.ones_like(tn), tn, tn ** 2]), y, rcond=None)[0]
                out.append(dict(sca=a.sca, filter=filt, exp_label=e.exp_label, t_mid=e.t_mid,
                                cell=ci, b1_lin=bl[0], b1_n=bn[0], b2_n=bn[1], b1_w=bw[0],
                                b2_w=bw[1], b0_o=bo[0], b1_o=bo[1], b2_o=bo[2], n=y.size,
                                rms_o=np.sqrt(np.mean((y - bo[0] - tn * bo[1] - tn ** 2 * bo[2]) ** 2)),
                                rms_lin=np.sqrt(np.mean((y - tn * bl[0]) ** 2)),
                                rms_n=np.sqrt(np.mean((y - tn * bn[0] - tn ** 2 * bn[1]) ** 2)),
                                rms_w=np.sqrt(np.mean((y - tw * bw[0] - tw ** 2 * bw[1]) ** 2)),
                                dm_rms=np.sqrt(np.mean(y ** 2)),
                                cmin_n=cn.min(), cmax_n=cn.max(), cmin_w=cw.min(), cmax_w=cw.max()))
    os.makedirs(f'{a.out_dir}/model_parts', exist_ok=True)
    pd.DataFrame(out).to_parquet(f'{a.out_dir}/model_parts/sca{a.sca:02d}.parquet', index=False)
    rip._log(f'SCA {a.sca}: {len(out)} table rows')


def modelapply(a):
    """Apply the model-derived colour term to the stars: dm - (b1 c + b2 c^2), c clipped to
    the library range. Scored on (1) the CAR-201 stars, (2) all stars with S/N >= 10."""
    import glob
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    tab = pd.concat([pd.read_parquet(p) for p in sorted(glob.glob(f'{a.out_dir}/model_parts/sca*.parquet'))],
                    ignore_index=True)
    tab.to_csv(f'{a.out_dir}/{MODEL_TABLE}', index=False, float_format='%.5g')
    rip._log(f'model table: {len(tab)} rows')
    t = pd.concat([pd.read_parquet(p, columns=['roman_source_id', 'exp_label', 'filter', 'sca', 'x', 'y',
                                               't_mid', 'dm_mmag', 'reportable', 'd_nm', 'd_cal_nm'])
                   for p in sorted(glob.glob(f'{a.out_dir}/parts/sca*.parquet'))], ignore_index=True)
    t = t[t.reportable]
    t['filter'] = t['filter'].str.upper()
    t['day'] = t.t_mid.str[:10]
    ok = []
    for ch in pd.read_csv(DET, usecols=['roman_source_id', 'exp_label', 'sca', 'flux_aper_dumo',
                                        'flux_aper_dumo_err'], chunksize=2_000_000):
        ch = ch[ch.flux_aper_dumo / ch.flux_aper_dumo_err >= 10]
        ok.append(ch[['roman_source_id', 'exp_label', 'sca']])
    ok = pd.concat(ok, ignore_index=True).drop_duplicates()
    ok['snr10'] = True
    t = t.merge(ok, on=['roman_source_id', 'exp_label', 'sca'], how='left')
    t['snr10'] = t.snr10.fillna(False).astype(bool)
    cat = pd.read_csv(CAT, usecols=['roman_source_id', 'gaia_source_id']).dropna(subset=['gaia_source_id'])
    cat['gaia_source_id'] = cat.gaia_source_id.astype('int64')
    lst = pd.read_csv(CAR201, usecols=['detector', 'gaia_dr3_source_id'])
    lst['sca'] = lst.detector.str[3:].astype(int)
    pairs = lst.merge(cat, left_on='gaia_dr3_source_id', right_on='gaia_source_id')[
        ['roman_source_id', 'sca']].drop_duplicates()
    pairs['car201'] = True
    t = t.merge(pairs, on=['roman_source_id', 'sca'], how='left')
    t['car201'] = t.car201.fillna(False).astype(bool)
    t['cell'] = (np.clip((t.y + rip.BORDER) // 1024, 0, 3) * 4 + np.clip((t.x + rip.BORDER) // 1024, 0, 3)).astype(int)
    ab, wide = _ab(), colours()[['roman_source_id', 'c_062_158']].rename(columns={'c_062_158': 'c_w'})
    names = ['flat F_nu (no colour)', '+ model colour term, linear (per SCA)',
             '+ model colour term, quadratic (per SCA)', '+ model colour term, quadratic (per 1024 px cell)',
             '+ model F062 − F158 term, quadratic (per SCA)',
             '+ model colour term, quadratic + offset (per SCA)']
    subsets = [('car201', 'CAR-201 stars', 'car201'), ('allsnr10', 'All stars, S/N ≥ 10', 'snr10')]
    res = {k: [] for k, _, _ in subsets}
    nst = {k: {} for k, _, _ in subsets}
    for f in [f for f in PIVOT_UM if f in set(t['filter'])]:
        g = t[t['filter'] == f].copy()
        b1f, b2f = NEIGH[f]
        g = g.merge(ab[['roman_source_id', b1f, b2f]] if b1f != b2f else ab[['roman_source_id', b1f]],
                    on='roman_source_id', how='left')
        g['c_n'] = g[b1f] - g[b2f]
        g = g.merge(wide, on='roman_source_id', how='left')
        sca_t = tab[(tab['filter'] == f) & (tab.cell == -1)].drop(columns=['filter', 't_mid', 'cell'])
        cel_t = tab[(tab['filter'] == f) & (tab.cell >= 0)].drop(columns=['filter', 't_mid'])
        n0 = len(g)
        g = g.merge(sca_t, on=['exp_label', 'sca'], how='left', suffixes=('', '_sca'))
        assert len(g) == n0, 'table join duplicated detections'
        c = g.c_n.clip(g.cmin_n, g.cmax_n).to_numpy()
        cw = g.c_w.clip(g.cmin_w, g.cmax_w).to_numpy()
        dm = g.dm_mmag.to_numpy()
        v = {names[0]: dm, names[1]: dm - g.b1_lin * c,
             names[2]: dm - (g.b1_n * c + g.b2_n * c ** 2),
             names[4]: dm - (g.b1_w * cw + g.b2_w * cw ** 2),
             names[5]: dm - (g.b0_o + g.b1_o * c + g.b2_o * c ** 2)}
        h = g[['exp_label', 'sca', 'cell']].merge(
            cel_t[['exp_label', 'sca', 'cell', 'b1_n', 'b2_n']], on=['exp_label', 'sca', 'cell'], how='left')
        v[names[3]] = dm - (h.b1_n.to_numpy() * c + h.b2_n.to_numpy() * c ** 2)
        for k, label, mask in subsets:
            m_ = g[mask].to_numpy()
            gg = g[m_]
            per = gg.groupby('day').roman_source_id.nunique()
            nst[k][f] = dict(total=gg.roman_source_id.nunique(), pmin=per.min(), pmax=per.max(), det=len(gg))
            for nm in names:
                x_all = pd.Series(np.asarray(v[nm])[m_], index=gg.index)
                for day, idx in gg.groupby('day').groups.items():
                    x = x_all.loc[idx].to_numpy()
                    x = x[np.isfinite(x)]
                    if x.size == 0:
                        continue
                    res[k].append(dict(filter=f, variant=nm, day=day, n=x.size, median_mmag=np.median(x),
                                       rstd_mmag=rstd(x), p16=np.percentile(x, 16), p84=np.percentile(x, 84),
                                       p01=np.percentile(x, 1), p99=np.percentile(x, 99),
                                       sca_rms_mmag=pd.Series(x).groupby(gg.sca.loc[idx].to_numpy()[np.isfinite(
                                           x_all.loc[idx].to_numpy())]).median().std()))
    sty = {names[0]: ('#c8402a', ':'), names[1]: ('#6e6e6e', '--'), names[2]: ('#2a6fdb', '-'),
           names[3]: ('#7b3294', '-'), names[4]: ('#e69f00', '-.'), names[5]: ('#1b9e77', '-')}
    for k, label, _ in subsets:
        s = pd.DataFrame(res[k])
        s.to_csv(f'{a.out_dir}/model_colour_summary_{k}.csv', index=False, float_format='%.3f')
        pd.DataFrame(nst[k]).T.rename_axis('filter').to_csv(f'{a.out_dir}/model_colour_nstars_{k}.csv')
        w = (s.assign(absmed=s.median_mmag.abs()).groupby(['filter', 'variant'], sort=False)
             .agg(worst_abs_median=('absmed', 'max'), worst_rstd=('rstd_mmag', 'max'), worst_p01=('p01', 'min'),
                  worst_p99=('p99', 'max'), worst_sca_rms=('sca_rms_mmag', 'max')).reset_index())
        w.to_csv(f'{a.out_dir}/model_colour_worst_{k}.csv', index=False, float_format='%.2f')
        print(label)
        print(w.to_string(index=False, float_format=lambda q: f'{q:.2f}'))
        _model_plot(a, k, label, s, pd.DataFrame(nst[k]).T)


# plain-language legend names for the variants (internal names are kept in the CSV files)
VARIANT_LABEL = {
    'flat F_nu (no colour)': 'No colour correction (ice map for a flat-spectrum source only)',
    '+ model colour term, linear (per SCA)': '+ colour term: straight line, one per detector',
    '+ model colour term, quadratic (per SCA)': '+ colour term: curved (quadratic), one per detector',
    '+ model colour term, quadratic (per 1024 px cell)':
        '+ colour term: curved, one per 1024 x 1024 px region of each detector',
    '+ model F062 − F158 term, quadratic (per SCA)':
        '+ colour term from the wide F062 − F158 colour: curved, one per detector',
    '+ model colour term, quadratic + offset (per SCA)':
        '+ colour term: curved with a free offset, one per detector',
}
VARIANT_STYLE = {'flat F_nu (no colour)': ('#c8402a', ':'),
                 '+ model colour term, linear (per SCA)': ('#6e6e6e', '--'),
                 '+ model colour term, quadratic (per SCA)': ('#2a6fdb', '-'),
                 '+ model colour term, quadratic (per 1024 px cell)': ('#7b3294', '-'),
                 '+ model F062 − F158 term, quadratic (per SCA)': ('#e69f00', '-.'),
                 '+ model colour term, quadratic + offset (per SCA)': ('#1b9e77', '-')}
HOW_TO_READ = (
    'How to read this.  A pipeline that corrects an exposure for the ice but does not know the star\'s spectrum '
    'must assume one (here: flat in F_nu).  Each curve shows the error that is left in a star\'s magnitude, in '
    'mmag (1 mmag = 0.1 %),\nrelative to the correction made with the star\'s true spectrum; above zero = the star '
    'reads too faint.  The error is zero on the zeropoint date by construction.  Lines = median over stars of one '
    'observing pass;\nshaded bands = the middle 68 % of the stars (16th-84th percentile).  The colour term is '
    'computed from the ice model alone (a library of 80 synthetic spectra), not fitted to the photometry.  Grey '
    'band = typical\nremaining error of the full-spectrum v3 correction on real photometry (SCA-to-SCA rms), for '
    'scale; it is a different statistic from the bands.  Each filter has its own y scale.')


def _model_plot(a, k, label, s, nst):
    """Money plot of the model-derived colour term. s: summary rows; nst: stars per filter."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import matplotlib.dates as mdates
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    fig, ax = plt.subplots(2, 4, figsize=(18, 9), constrained_layout=True)
    for axi, f in zip(ax.flat, [f for f in PIVOT_UM if f in set(s['filter'])]):
        e = 2.5e3 * np.log10(1 + V3_ERR_PCT[f] / 100)
        axi.axhspan(-e, e, color='0.9', lw=0)
        axi.axhline(0, color='0.4', lw=0.6)
        axi.axvline(pd.Timestamp(a.t_cal), color='k', lw=1.2)
        axi.axvline(DECON, color='0.45', lw=1.2, ls='--')
        for nm, (col, ls) in VARIANT_STYLE.items():
            q = s[(s['filter'] == f) & (s.variant == nm)].sort_values('day')
            if q.empty:
                continue
            d = pd.to_datetime(q.day)
            axi.fill_between(d, q.p16, q.p84, color=col, alpha=0.13, lw=0)
            axi.plot(d, q.median_mmag, ls=ls, marker='o', ms=4, lw=2, color=col)
        n = nst.loc[f]
        axi.set_title(f"{f} filter  -  {int(n['total']):,} stars\\n(between {int(n['pmin']):,} and "
                      f"{int(n['pmax']):,} per observing pass)".replace('\\n', '\n'),
                      loc='left', fontweight='bold', fontsize=10)
        axi.xaxis.set_major_locator(mdates.WeekdayLocator(interval=1, byweekday=mdates.MO))
        axi.xaxis.set_major_formatter(mdates.DateFormatter('%b %d'))
        axi.tick_params(axis='x', rotation=45, labelsize=8)
        axi.set_xlabel('date of the observing pass (2026)', fontsize=9)
        axi.grid(color='0.93', lw=0.6)
        axi.set_axisbelow(True)
        for sp in ('top', 'right'):
            axi.spines[sp].set_visible(False)
    for axi in ax[:, 0]:
        axi.set_ylabel('error left in the star\'s magnitude\n[mmag]  (> 0: star reads too faint)')
    handles = [Line2D([], [], color=c, ls=ls, marker='o', ms=4, lw=2, label=VARIANT_LABEL[nm])
               for nm, (c, ls) in VARIANT_STYLE.items()]
    handles += [Patch(color='0.9', label='Reference: typical error of the full-spectrum v3 correction (real photometry)'),
                Line2D([], [], color='k', lw=1.2, label='Zeropoint date, 2026-10-27 (error is zero by construction)'),
                Line2D([], [], color='0.45', ls='--', lw=1.2, label='Ice decontamination (between the 10-18 and 10-23 passes)')]
    fig.legend(handles=handles, loc='lower center', ncol=2, frameon=False, fontsize=9.5,
               bbox_to_anchor=(0.5, -0.135))
    fig.text(0.5, -0.215, HOW_TO_READ, ha='center', va='top', fontsize=9.5, color='0.2')
    fig.suptitle(f'Correcting WFI photometry for the ice without knowing each star\'s spectrum: '
                 f'how much error is left?\nSample: {label}   |   corrected back to the ice state of '
                 f'{a.t_cal[:10]}   |   program 1043, v3 ice model',
                 fontsize=12, fontweight='bold')
    fig.savefig(f'{a.out_dir}/money_modelcolour_{k}.png', dpi=120, bbox_inches='tight')
    plt.close(fig)


def modelplot(a):
    """Redraw the model-colour money plots from the saved summary tables (no rescoring)."""
    for k, label in (('car201', 'CAR-201 stars'), ('allsnr10', 'all stars with S/N >= 10')):
        s = pd.read_csv(f'{a.out_dir}/model_colour_summary_{k}.csv')
        nst = pd.read_csv(f'{a.out_dir}/model_colour_nstars_{k}.csv', index_col='filter')
        _model_plot(a, k, label, s, nst)



def main():
    p = argparse.ArgumentParser()
    p.add_argument('mode', choices=['run', 'summary', 'colourterm', 'lib', 'model', 'modelapply', 'modelplot'])
    p.add_argument('--sca', type=int)
    p.add_argument('--t-cal', default='2026-10-27T05:40:00')
    p.add_argument('--out-dir', required=True)
    p.add_argument('--reverse', action='store_true',
                   help='colourterm: fit on the CAR-201 stars, score on all the others')
    p.add_argument('--min-snr', type=float, default=0.0,
                   help='colourterm: keep detections with aper_dumo flux/err >= this')
    a = p.parse_args()
    a.t_cal_label = a.t_cal[:10]
    a.tag = ('_allstars' if a.reverse else '') + (f'_snr{a.min_snr:g}' if a.min_snr > 0 else '')
    snr = f', S/N >= {a.min_snr:g}' if a.min_snr > 0 else ''
    a.score_label = ('All other stars' if a.reverse else 'CAR-201 stars') + snr
    a.fit_label = 'fitted on the CAR-201 stars' if a.reverse else 'fitted on the other stars'
    {'run': run, 'summary': summary, 'colourterm': colourterm, 'lib': libmode, 'model': modelmode,
     'modelapply': modelapply, 'modelplot': modelplot}[a.mode](a)


if __name__ == '__main__':
    main()
