"""Score the v3 ice correction on Zane's photometry (uses compare/matched.csv).
Zane corrected mag = mag_obs + (v3 - raw) pass-mean mag of OUR flux_aper_dumo (= 2.5 log10 factor).
Segments: 301-401 (same pointing), 402-404 (new pointing; linked to seg 1 at 401 per filter x SCA).
Per filter x pass: SCA medians of the star flux change (%) vs the segment reference; field bias =
median over SCAs, SCA rms = std over SCAs. Targets 0.2 % / 0.5 %.
"""
import sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D = sys.argv[1]
m = pd.read_csv(f'{D}/matched.csv')
m = m[(m.mag_err < 0.02) & (m.mag_obs < 21)].dropna(subset=['raw_flux_aper_dumo', 'v3_flux_aper_dumo'])
m['zane_raw'] = m.mag_obs
m['zane_v3'] = m.mag_obs + (m.v3_flux_aper_dumo - m.raw_flux_aper_dumo)
m['ours_raw'] = m.raw_flux_aper_dumo; m['ours_v3'] = m.v3_flux_aper_dumo
K = ['gaia', 'filter', 'sca']
def pct(dm): return (10 ** (-0.4 * dm) - 1) * 100
out = []
for v in ('zane_raw', 'zane_v3', 'ours_raw', 'ours_v3'):
    p = m.pivot_table(index=K, columns='pid', values=v)
    ch = pd.DataFrame(index=p.index)
    for pid in (302, 303, 304, 305, 306, 401):
        ch[pid] = pct(p[pid] - p[301])
    for pid in (402, 403, 404):
        ch[pid] = pct(p[pid] - p[402])           # within segment 2
    ch = ch.reset_index().melt(K, var_name='pid', value_name='chg').dropna()
    s = ch.groupby(['filter', 'pid', 'sca']).chg.agg(['median', 'size', lambda x: 1.4826 * (x - x.median()).abs().median()]).reset_index()
    s.columns = ['filter', 'pid', 'sca', 'med', 'n', 'star_rms']
    # link: segment 2 shifted by seg-1 change at 401 per filter x SCA (back-to-back 401->402, same ice)
    link = s[s.pid == 401].set_index(['filter', 'sca']).med
    mask = s.pid >= 402
    s.loc[mask, 'med'] = s[mask].med.values + link.reindex(pd.MultiIndex.from_frame(s[mask][['filter', 'sca']])).values
    s['variant'] = v; out.append(s)
S = pd.concat(out); S.to_csv(f'{D}/ice_score_by_sca.csv', index=False)
F = S.groupby(['variant', 'filter', 'pid']).agg(bias=('med', 'median'), sca_rms=('med', 'std'), star_rms=('star_rms', 'median'), nsca=('sca', 'size')).reset_index()
F.to_csv(f'{D}/ice_score_by_filter_pass.csv', index=False)
T = F.groupby(['variant', 'filter']).agg(mean_abs_bias=('bias', lambda x: x.abs().mean()), max_abs_bias=('bias', lambda x: x.abs().max()),
     rms_sca=('sca_rms', lambda x: np.sqrt((x ** 2).mean())), star_rms=('star_rms', 'median')).round(3).reset_index()
T.to_csv(f'{D}/ice_score_summary.csv', index=False)
print(T.to_string())
fl = sorted(m['filter'].unique())
PIDS = [301, 302, 303, 304, 305, 306, 401, 402, 403, 404]
LAB = ['E3P1', 'E3P2', 'E3P3', 'E3P4', 'E3P5', 'E3P6', 'E4P1', 'E4P2', 'E4P3', 'E4P4']
fig, ax = plt.subplots(2, 4, figsize=(17, 7.5), sharex=True)
for a, f in zip(ax.flat, fl):
    for v, st, lab in (('zane_raw', 'k^--', 'Zane raw'), ('ours_raw', 'C0o-', 'ours raw'), ('zane_v3', 'C3s-', 'Zane + v3'), ('ours_v3', 'C2d:', 'ours + v3')):
        s_ = F[(F.variant == v) & (F['filter'] == f)].set_index('pid').reindex(PIDS)
        s_.loc[301, ['bias', 'sca_rms']] = 0                     # reference epoch
        a.errorbar(range(len(PIDS)), s_.bias, s_.sca_rms, fmt=st, capsize=2, ms=4, lw=1, label=lab)
    a.axhspan(-.2, .2, color='gray', alpha=.2); a.axhline(0, c='gray', lw=.5); a.axvline(6.5, c='gray', ls=':')
    a.set_title(f); a.set_xticks(range(len(PIDS))); a.set_xticklabels(LAB, rotation=60, fontsize=8)
ax[0, 0].legend(fontsize=8)
fig.supylabel('field median star change (%) (bars = rms over SCAs; grey = +-0.2 %)')
fig.suptitle('Star change vs EP3 P1; EP4 P2-4 linked to EP4 P1 (dotted line = pointing change)'); fig.tight_layout()
fig.savefig(f'{D}/ice_score.png', dpi=110)
