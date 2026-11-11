"""Test T4 (framework review, 2026-11-02; run 2026-11-07): is v3's reflectance
between the RCS LEDs constrained?  Compares releases v1 and v3 where the stars
disagree with v3 (F062).

    python -I t4_v1_v3_gap.py R1_V1_TREND R1_V3_TREND OUT_DIR

(a) spectra: per SCA, the monochromatic change since the trend's reference epoch
    (roman_ice_public_plots.model_spectra, 8x8 superpixels) of v1 and v3 at every
    segment-1 epoch (v1 knows nothing of decon 3); rms over SCA x epoch of v1 - v3
    per wavelength window: blue 480-600, LED1 600-645, gap 645-794, LED2 794-871,
    red 900-2300 nm. If v1 and v3 agree at the LEDs but differ in the gap / blue,
    those ranges are set by interpolation, not data.
(b) bands: from the two corrected trends (same stars, SEDs, options), the band
    difference of the models d = pct_v3 - pct_v1 (corrected = raw / model, so
    d ~ model_v1 - model_v3 in %), per filter x SCA x epoch, segment 1, against the
    stars' v3 residual pct_v3: slope and correlation. Slope ~ 1, high r: the stars
    ask for what v1 has, i.e. the release-to-release spread covers the misfit.
Writes t4_spectra.csv, t4_windows.csv, t4_bands.csv, t4_bands_fit.csv, t4.png.
"""
import glob
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import roman_ice_public_plots as rpp     # noqa: E402

WINDOWS = {'blue 480-600': (480, 600), 'LED1 600-645': (600, 645), 'gap 645-794': (645, 794),
           'LED2 794-871': (794, 871), 'red 900-2300': (900, 2300)}


def trend(d):
    t = pd.read_csv(sorted(glob.glob(os.path.join(d, '*_trend.csv')))[0])
    t = t[t.cell_x < 0]
    mjd = t.dropna(subset=['mjd']).groupby('epoch').mjd.median()
    return t.assign(mjd=t.epoch.map(mjd))


def main():
    v1d, v3d, out = sys.argv[1:4]
    os.makedirs(out, exist_ok=True)
    t1, t3 = trend(v1d), trend(v3d)
    seg1 = t3[(t3.segment == 1)]
    ref = seg1.ref_epoch.iloc[0]
    ep = seg1.drop_duplicates('epoch').sort_values('mjd')
    t_ref = rpp._utc(float(ep.loc[ep.epoch == ref, 'mjd'].iloc[0]))
    lam = rpp.SPEC_LAM_NM

    # (a) spectra
    rows = []
    for _, e in ep[ep.epoch != ref].iterrows():
        t = rpp._utc(float(e.mjd))
        s1, s3 = rpp.model_spectra('v1', t_ref, t), rpp.model_spectra('v3', t_ref, t)
        for sca in range(0, 19):
            rows.append(pd.DataFrame(dict(epoch=e.epoch, sca=sca, lam_nm=lam,
                                          v1_pct=s1[sca], v3_pct=s3[sca])))
    sp = pd.concat(rows)
    sp['diff_pct'] = sp.v1_pct - sp.v3_pct
    sp.to_csv(os.path.join(out, 't4_spectra.csv'), index=False, float_format='%.4f')
    w = []
    s = sp[sp.sca > 0]
    for name, (a, b) in WINDOWS.items():
        q = s[(s.lam_nm >= a) & (s.lam_nm < b)]
        w.append(dict(window=name, rms_diff_pct=float(np.sqrt(np.mean(q.diff_pct ** 2))),
                      rms_v3_change_pct=float(np.sqrt(np.mean(q.v3_pct ** 2))),
                      max_abs_diff_pct=float(q.diff_pct.abs().max())))
    w = pd.DataFrame(w)
    w.to_csv(os.path.join(out, 't4_windows.csv'), index=False, float_format='%.4f')
    print(w.to_string(index=False))

    # (b) bands
    k = ['filter', 'sca', 'epoch']
    m = t3[k + ['pct', 'pct_err', 'segment']].merge(t1[k + ['pct']], on=k, suffixes=('_v3', '_v1'))
    m = m[(m.segment == 1) & (m.sca > 0) & (m.epoch != ref)]
    m['d'] = m.pct_v3 - m.pct_v1
    m.to_csv(os.path.join(out, 't4_bands.csv'), index=False, float_format='%.4f')
    fits = []
    for f, g in m.groupby('filter'):
        A = np.c_[g.d, np.ones(len(g))]
        (sl, off), *_ = np.linalg.lstsq(A, g.pct_v3, rcond=None)
        fits.append(dict(filter=f, n=len(g), slope=sl, offset_pct=off,
                         r=float(np.corrcoef(g.d, g.pct_v3)[0, 1]),
                         rms_resid_v3=float(np.sqrt(np.mean(g.pct_v3 ** 2))),
                         rms_resid_v1=float(np.sqrt(np.mean(g.pct_v1 ** 2))),
                         rms_d=float(np.sqrt(np.mean(g.d ** 2)))))
    fits = pd.DataFrame(fits)
    fits.to_csv(os.path.join(out, 't4_bands_fit.csv'), index=False, float_format='%.4f')
    print(fits.round(3).to_string(index=False))

    fig, ax = plt.subplots(1, 3, figsize=(17, 4.8))
    a = ax[0]
    for name, (lo, hi) in WINDOWS.items():
        a.axvspan(lo, hi, color='0.93' if 'LED' not in name else '#fde2c0', zorder=0)
    rms = s.groupby('lam_nm').diff_pct.apply(lambda v: np.sqrt(np.mean(v ** 2)))
    ch = s.groupby('lam_nm').v3_pct.apply(lambda v: np.sqrt(np.mean(v ** 2)))
    a.plot(rms.index, rms, 'k', label='rms(v1 - v3)')
    a.plot(ch.index, ch, color='tab:blue', lw=0.8, label='rms v3 change')
    a.set_xlim(480, 1300)
    a.set_xlabel('wavelength (nm)')
    a.set_ylabel('% (rms over SCA x epoch, segment 1)')
    a.set_title('monochromatic change since ' + ref + ' (orange = LED bands)')
    a.legend(fontsize=8)
    a = ax[1]
    g = m[m['filter'] == 'f062']
    a.scatter(g.d, g.pct_v3, s=10, c=g.sca, cmap='turbo')
    lim = np.nanmax(np.abs(np.r_[g.d, g.pct_v3])) * 1.05
    a.plot([-lim, lim], [-lim, lim], 'k:', lw=0.8)
    a.set_xlabel('v3 - v1 corrected (%) ~ model v1 - v3')
    a.set_ylabel('stars: v3 residual (%)')
    a.set_title('F062 per SCA x epoch (colour = SCA)')
    a = ax[2]
    a.bar(fits['filter'].str.upper(), fits.r, color='0.4')
    a.set_ylabel('correlation r (residual vs v1 - v3)')
    a2 = a.twinx()
    a2.plot(fits['filter'].str.upper(), fits.slope, 'o-', color='tab:orange')
    a2.set_ylabel('slope', color='tab:orange')
    a.set_title('per filter')
    fig.suptitle('Test T4: is the v3 misfit inside the v1-v3 spread?', fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 't4.png'), dpi=110)
    print(f'[t4] -> {out}')


if __name__ == '__main__':
    main()
