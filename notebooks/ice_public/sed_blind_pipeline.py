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
    rip._log(f'{len(parts)} SCA parts, {len(t)} detections')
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

    # --- support 1: error vs ice change since t_cal
    fig, ax = grid()
    for axi, f in zip(ax.flat, filts):
        g = t[t['filter'] == f]
        g = g.sample(min(len(g), 30000), random_state=1)
        for k, (name, col, _) in enumerate(GROUPS):
            gg = g[g.cgroup == k]
            axi.scatter(gg.dd_nm, gg.dm_mmag, s=2, alpha=0.25, color=col, lw=0, label=name)
        axi.axhline(0, color='0.4', lw=0.6)
        axi.axvline(0, color='0.4', lw=0.6)
        axi.set_title(f, loc='left', fontweight='bold')
        axi.set_xlabel('d − d_cal [nm]')
    for axi in ax[:, 0]:
        axi.set_ylabel('pipeline − truth [mmag]')
    h, l = ax[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc='lower center', ncol=3, frameon=False, markerscale=6,
               bbox_to_anchor=(0.5, -0.05))
    fig.suptitle('Error vs ice-thickness change since t_cal (30k random detections per filter)',
                 fontsize=11)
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
    t = pd.concat([pd.read_parquet(p, columns=['roman_source_id', 'filter', 'sca', 't_mid',
                                               'dm_mmag', 'reportable', 'd_nm', 'd_cal_nm'])
                   for p in sorted(glob.glob(f'{a.out_dir}/parts/sca*.parquet'))], ignore_index=True)
    t = t[t.reportable]
    t['filter'] = t['filter'].str.upper()
    t['day'] = t.t_mid.str[:10]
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
    t['train'] = ~t.roman_source_id.isin(car_ids)        # train on stars never in the list
    t = t.merge(cat[['roman_source_id', 'g_rp']], on='roman_source_id', how='left')
    rip._log(f'{len(t)} detections; CAR-201: {t.car201.sum()} detections, '
             f'{pairs.shape[0]} star x SCA pairs; training {t.train.sum()}')
    variants = [('flat F_nu (no colour)', None, 0), ('+ neighbour colour, linear', 'neigh', 1),
                ('+ neighbour colour, quadratic', 'neigh', 2)]
    out, tables = [], []
    for f in [f for f in PIVOT_UM if f in set(t['filter'])]:
        g = t[t['filter'] == f].copy()
        b1, b2 = NEIGH[f]
        g = g.merge(ab[['roman_source_id', b1, b2]], on='roman_source_id', how='left')
        g['c_neigh'] = g[b1] - g[b2]
        g['c_gaia'] = g.g_rp
        vs = variants + ([('+ Gaia G − RP, quadratic', 'gaia', 2)] if f == 'F062' else [])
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
        cg = g[g.car201]
        for name, *_ in vs:
            for day, h in cg.groupby('day'):
                x = h[name].to_numpy()
                x = x[np.isfinite(x)]
                out.append(dict(filter=f, variant=name, day=day, n=x.size,
                                dd_nm=(h.d_nm - h.d_cal_nm).median(), median_mmag=np.median(x),
                                rstd_mmag=rstd(x), p16=np.percentile(x, 16), p84=np.percentile(x, 84),
                                p01=np.percentile(x, 1), p99=np.percentile(x, 99),
                                sca_rms_mmag=h.groupby('sca')[name].median().std()))
    s = pd.DataFrame(out)
    s.to_csv(f'{a.out_dir}/car201_colourterm_summary.csv', index=False, float_format='%.3f')
    pd.DataFrame(tables).to_csv(f'{a.out_dir}/colourterm_table.csv', index=False,
                                float_format='%.5g')
    worst = (s.assign(absmed=s.median_mmag.abs())
             .groupby(['filter', 'variant'], sort=False)
             .agg(worst_abs_median=('absmed', 'max'), worst_rstd=('rstd_mmag', 'max'),
                  worst_p01=('p01', 'min'), worst_p99=('p99', 'max'), worst_sca_rms=('sca_rms_mmag', 'max'))
             .reset_index())
    worst.to_csv(f'{a.out_dir}/car201_colourterm_worst.csv', index=False, float_format='%.2f')
    print(worst.to_string(index=False, float_format=lambda v: f'{v:.2f}'))

    # money plot: CAR-201 stars, before vs after the tabulated colour correction
    sty = {'flat F_nu (no colour)': ('#c8402a', ':'), '+ neighbour colour, linear': ('#6e6e6e', '--'),
           '+ neighbour colour, quadratic': ('#2a6fdb', '-'), '+ Gaia G − RP, quadratic': ('#1a9e77', '-.')}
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
        axi.set_title(f, loc='left', fontweight='bold')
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
    fig.legend(list(hs.values()), list(hs.keys()), loc='lower center', ncol=5, frameon=False,
               bbox_to_anchor=(0.5, -0.05))
    fig.suptitle(f'CAR-201 stars: ice correction with no SED, back to t_cal = {a.t_cal[:10]}, before and '
                 'after a tabulated colour correction (fitted on the other stars); lines = median, '
                 'bands = 16-84 %', fontsize=11)
    fig.savefig(f'{a.out_dir}/money_car201_colourterm.png', dpi=120, bbox_inches='tight')


def main():
    p = argparse.ArgumentParser()
    p.add_argument('mode', choices=['run', 'summary', 'colourterm'])
    p.add_argument('--sca', type=int)
    p.add_argument('--t-cal', default='2026-10-27T05:40:00')
    p.add_argument('--out-dir', required=True)
    a = p.parse_args()
    a.t_cal_label = a.t_cal[:10]
    {'run': run, 'summary': summary, 'colourterm': colourterm}[a.mode](a)


if __name__ == '__main__':
    main()
