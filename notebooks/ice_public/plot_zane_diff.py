"""Per-star photometry difference Zane - ours (raw flux_aper_dumo pass-mean, clean cuts), per filter.
Top row: difference (mmag) vs magnitude, all passes/SCAs pooled (density) + running median.
Bottom row: histogram for mag < 20.5 (bright, err < 0.02) with median and robust rms.
"""
import sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D = sys.argv[1]
m = pd.read_csv(f'{D}/matched.csv', usecols=['filter', 'sca', 'pid', 'mag_obs', 'mag_err', 'raw_flux_aper_dumo']).dropna()
m['d'] = (m.mag_obs - m.raw_flux_aper_dumo) * 1000        # mmag; negative = Zane brighter
fl = sorted(m['filter'].unique())
fig, ax = plt.subplots(2, 8, figsize=(26, 7))
rows = []
for j, f in enumerate(fl):
    s = m[m['filter'] == f]
    a = ax[0, j]; a.hexbin(s.mag_obs, s.d, gridsize=(60, 60), extent=(17.5, 21.5, -100, 100), bins='log', cmap='viridis', mincnt=1)
    bins = np.arange(17.5, 21.51, .25); c = pd.cut(s.mag_obs, bins)
    g = s.groupby(c, observed=True).d.agg(['median', lambda x: x.quantile(.16), lambda x: x.quantile(.84), 'size'])
    g.columns = ['med', 'lo', 'hi', 'n']; g = g[g.n >= 100]; x = [i.mid for i in g.index]    # only bins with >= 100 stars
    a.plot(x, g.med, 'r-', lw=1.5); a.plot(x, g.lo, 'r--', lw=.8); a.plot(x, g.hi, 'r--', lw=.8)
    a.axhline(0, c='w', lw=.6); a.set_ylim(-100, 100); a.set_xlim(17.5, 21.5); a.set_title(f); a.set_xlabel('Zane mag')
    b = s[(s.mag_obs < 20.5) & (s.mag_err < .02)]
    med = b.d.median(); rms = 1.4826 * (b.d - med).abs().median()
    h = ax[1, j]; h.hist(b.d, bins=np.linspace(-60, 60, 121), color='C0'); h.axvline(0, c='k', lw=.6); h.axvline(med, c='r')
    h.set_xlabel('Zane - ours (mmag)'); h.set_title(f'mag<20.5: med {med:.1f}, rms {rms:.1f} mmag, N={len(b)}', fontsize=9)
    sc = b.groupby('sca').d.median()
    rows.append((f, len(b), med, rms, sc.std(), sc.min(), sc.max()))
ax[0, 0].set_ylabel('Zane - ours (mmag)'); ax[1, 0].set_ylabel('detections')
fig.suptitle('(unsaturated range only; brighter than ~17.5-18 mag Zane is 1-4 mag brighter) Zane - ours (aperture-dumo, EP3F062 exp1 dropped, COG 10 px), all passes pooled; red = median and 16/84 % per 0.25 mag bin (bins with >= 100 stars)')
fig.tight_layout(); fig.savefig(f'{D}/zane_minus_ours.png', dpi=100)
t = pd.DataFrame(rows, columns=['filter', 'n', 'median_mmag', 'robust_rms_mmag', 'sca_to_sca_std_of_median', 'sca_min', 'sca_max']).round(2)
t.to_csv(f'{D}/zane_minus_ours.csv', index=False); print(t.to_string())
