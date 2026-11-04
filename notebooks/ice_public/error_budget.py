"""Error budget of the v3-corrected 1043 trend (framework doc, "Why the result can be
trusted" 6). Each term = how much the per-SCA (and field) change moves when one input
is swapped, rms over SCA x epoch (reference epochs out), per filter; the quadrature sum
is compared with the observed per-SCA rms and its excess over the star errors.

    python -I error_budget.py TRENDS_DIR NULL_TRENDS_DIR OUT_DIR

Terms (trend pairs, aper_dumo, segments auto unless said):
  stars        median pct_err of the R1_v3 SCA rows (bootstrap of stars, roman-trend)
  sed          R1_v3 (pivot SEDs) vs R1_v3pickles (Pickles x CCM89 fits)
  sed_flat     R1_v3 vs flat F_nu (aper_dumo + EE runs: the only flat-SED trend)
  throughput   R1_v3 vs N_tput1 (WFI01 throughput for every SCA)
  model        R1_v2 vs R1_v3, segment 1 only (v2 doesn't model decon 3)
  psf          R1_v3 aper_dumo vs aper_dumo + EE correction
  resolution   R1_v3 vs N_bin64 (v3 at 64 px instead of 16 px)
With the curve-of-growth correction (roman-cog, roman-trend --cog-correct 10 px):
  observed_cog R1_v3_aper_dumo_cog10 (and its excess); psf_cog = what is left of the
  aperture term, cog10 vs cog15; quadrature_sum_cog = the sum with psf_cog for psf.
The rate_param_cov term is left out: its sigmas are 0.6-7e-5 on rate multipliers of
~1, i.e. < 1e-4 of the thickness, far below every term here.
"""
import glob
import os
import sys

import numpy as np
import pandas as pd


def load(d):
    f = sorted(glob.glob(os.path.join(d, '*_trend.csv')))
    if not f:
        return None
    t = pd.read_csv(f[0])
    t = t[t.cell_x < 0]
    if 'segment' in t:
        t = t[(t.epoch != t.ref_epoch) & ~((t.segment > 1) & (t.epoch == t.seg_ref_epoch))]
    return t[['filter', 'epoch', 'sca', 'pct', 'pct_err'] + (['segment'] if 'segment' in t else [])]


def diff(a, b, seg1=False):
    m = a.merge(b, on=['filter', 'epoch', 'sca'], suffixes=('_a', '_b'))
    if seg1 and 'segment_a' in m:
        m = m[m.segment_a == 1]
    m['d'] = m.pct_a - m.pct_b
    out = {}
    for f, g in m.groupby('filter'):
        s, fl = g[g.sca > 0], g[g.sca == 0]
        out[f] = dict(sca=float(np.sqrt(np.mean(s.d ** 2))) if len(s) else np.nan,
                      field=float(np.sqrt(np.mean(fl.d ** 2))) if len(fl) else np.nan)
    return out


def main():
    T, N, out = sys.argv[1:4]
    os.makedirs(out, exist_ok=True)
    tr = lambda n: load(os.path.join(T, n))
    nu = lambda n: load(os.path.join(N, n))
    v3 = tr('R1_v3_aper_dumo_auto')
    pairs = dict(
        sed=(v3, tr('R1_v3pickles_aper_dumo_auto'), False),
        sed_flat=(tr('R1_v3_aper_dumo_ee_auto'), tr('R1_v3_flatsed_aper_dumo_ee_auto'), False),
        throughput=(v3, nu('N_tput1_aper_dumo_auto'), False),
        model=(v3, tr('R1_v2_aper_dumo_auto'), True),
        psf=(v3, tr('R1_v3_aper_dumo_ee_auto'), False),
        psf_cog=(tr('R1_v3_aper_dumo_cog10_auto'), tr('R1_v3_aper_dumo_cog15_auto'), False),
        resolution=(v3, nu('N_bin64_aper_dumo_auto'), False))
    rows = []
    for f, g in v3.groupby('filter'):
        s, fl = g[g.sca > 0], g[g.sca == 0]
        rows.append(dict(filter=f, term='observed', sca=float(np.sqrt(np.mean(s.pct ** 2))),
                         field=float(np.sqrt(np.mean(fl.pct ** 2)))))
        rows.append(dict(filter=f, term='observed_excess',
                         sca=float(np.sqrt(max(s.pct.var() - np.median(s.pct_err) ** 2, 0))),
                         field=np.nan))
        rows.append(dict(filter=f, term='stars', sca=float(s.pct_err.median()),
                         field=float(fl.pct_err.median())))
    cog = tr('R1_v3_aper_dumo_cog10_auto')
    if cog is not None:
        for f, g in cog.groupby('filter'):
            s, fl = g[g.sca > 0], g[g.sca == 0]
            rows.append(dict(filter=f, term='observed_cog', sca=float(np.sqrt(np.mean(s.pct ** 2))),
                             field=float(np.sqrt(np.mean(fl.pct ** 2)))))
            rows.append(dict(filter=f, term='observed_cog_excess',
                             sca=float(np.sqrt(max(s.pct.var() - np.median(s.pct_err) ** 2, 0))),
                             field=np.nan))
    for name, (a, b, seg1) in pairs.items():
        if a is None or b is None:
            print(f'{name}: trend missing, skipped')
            continue
        for f, v in diff(a, b, seg1).items():
            rows.append(dict(filter=f, term=name, **v))
    # within-SCA structure at 1024 px (compare with the CAR-94 closure's cell_with_pct)
    f = sorted(glob.glob(os.path.join(T, 'R1_v3_aper_dumo_auto', '*_trend.csv')))[0]
    a = pd.read_csv(f)
    a = a[(a.epoch != a.ref_epoch) & ~((a.segment > 1) & (a.epoch == a.seg_ref_epoch))]
    sc = a[(a.sca > 0) & (a.cell_x < 0)][['filter', 'epoch', 'sca', 'pct']]
    ce = a[a.cell_x >= 0].merge(sc, on=['filter', 'epoch', 'sca'], suffixes=('', '_sca'))
    ce['d'] = ce.pct - ce.pct_sca
    w = ce.groupby(['filter', 'epoch', 'sca']).agg(sd=('d', 'std'), err=('pct_err', 'median'))
    for fl, g in w.groupby('filter'):
        rows.append(dict(filter=fl, term='cells_within_sca', sca=float(g.sd.median()), field=np.nan))
        ex = np.sqrt(np.clip(g.sd ** 2 - g.err ** 2, 0, None))
        rows.append(dict(filter=fl, term='cells_within_sca_excess', sca=float(ex.median()),
                         field=np.nan))
    t = pd.DataFrame(rows)
    terms = [x for x in t.term.unique() if not x.startswith(('observed', 'cells')) and x not in ('sed_flat', 'psf_cog')]
    tot = (t[t.term.isin(terms)].groupby('filter')[['sca', 'field']]
           .apply(lambda g: np.sqrt((g ** 2).sum())).reset_index().assign(term='quadrature_sum'))
    tc = [x for x in terms if x != 'psf'] + ['psf_cog']
    totc = (t[t.term.isin(tc)].groupby('filter')[['sca', 'field']]
            .apply(lambda g: np.sqrt((g ** 2).sum())).reset_index().assign(term='quadrature_sum_cog'))
    t = pd.concat([t, tot, totc], ignore_index=True)
    w = t.pivot_table(index='term', columns='filter', values='sca')
    wf = t.pivot_table(index='term', columns='filter', values='field')
    t.to_csv(os.path.join(out, 'error_budget.csv'), index=False)
    print('per-SCA rms (%), rms over SCA x epoch:')
    print(w.round(3).to_string())
    print('\nfield (%):')
    print(wf.round(3).to_string())


if __name__ == '__main__':
    main()
