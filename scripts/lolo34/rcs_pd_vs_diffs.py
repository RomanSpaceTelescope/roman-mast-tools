"""RCS photodiodes (EDB, 1 Hz) vs the detector's lamp level and star flux, per consecutive difference.

usage: python scripts/lolo34/rcs_pd_vs_diffs.py TELEM.csv INVENTORY STARS_DIR OUT.png

TELEM.csv: roman-telem --output (wide: ObsTime + one column per mnemonic).
For every exposure: the photodiode voltage averaged over each difference interval
[start + t_mid[i], start + t_mid[i+1]], against
  sky  = median 8-12 px annulus of the stars (lamp + dark, DN/s), median over 18 SCAs;
  star = summed 3 px aperture rate of stars with F 100-1000 DN/s, median over SCAs;
each divided by its own mean over the ramp. Lamp-off PD = dark level: off-exposure PD is shown
as is, and the lamp-on PD is also given dark-subtracted (minus the lamp-off median).
"""
import sys, glob, json
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

tel, inv, sdir, out = sys.argv[1:5]
T = pd.read_csv(tel, parse_dates=['ObsTime'])
inv = pd.read_csv(inv)
inv = inv[inv.sca == 1].sort_values('start').reset_index(drop=True)
fs = sorted(glob.glob(f'{sdir}/sca_*.npz'))
Z = [np.load(f) for f in fs]
tmid_all = Z[0]['t_diff']                 # (nexp, 15) midpoints of the differences
labels = Z[0]['labels']
import asdf, os
PD = ['WFI_MCE_SRCS_PD1_V', 'WFI_MCE_SRCS_PD2_V']
t_s = (T.ObsTime - T.ObsTime.iloc[0]).dt.total_seconds().values
off_pd = {}
res = []
for k, r in inv.iterrows():
    st = pd.Timestamp(r['start'])
    t0 = (st - T.ObsTime.iloc[0]).total_seconds()
    td = tmid_all[k]
    half = np.diff(td).mean() / 2
    edges = np.r_[td - half, td[-1] + half]          # each difference covers [t_i, t_{i+1}]
    pd_b = {}
    for m in PD:
        v = T[m].values
        pd_b[m] = np.array([np.nanmean(v[(t_s >= t0 + a) & (t_s < t0 + b)]) for a, b in zip(edges[:-1], edges[1:])])
        allin = v[(t_s >= t0 + edges[0]) & (t_s < t0 + edges[-1])]
        if r['lamp'] == 'off':
            off_pd.setdefault(m, []).append(np.nanmedian(allin))
    stars, sky = [], []
    for z in Z:
        a = z['A'][k]; s = (z['F'] > 100) & (z['F'] <= 1000) & np.isfinite(a).all(1)
        p = a[s].sum(0); stars.append(p / p.mean()); sky.append(np.median(z['sky'][k], 0))
    res.append(dict(label=labels[k], counts=int(r['counts']), td=td, pd=pd_b,
                    star=np.median(stars, 0), sky=np.median(sky, 0)))
dark = {m: np.mean(off_pd[m]) for m in PD}

fig, axs = plt.subplots(2, 5, figsize=(21, 7.5), sharex=False)
summ = []
for k, R in enumerate(res):
    ax = axs[k % 2, k // 2]
    on = R['counts'] > 0
    row = {'exposure': str(R['label'])}
    for m, c in zip(PD, ['C0', 'C2']):
        v = R['pd'][m] - (dark[m] if on else 0)
        n = v / np.nanmean(v)
        ax.plot(R['td'], 100 * (n - 1), 'o-', ms=3, color=c, label=m.split('_')[3] + (' − dark' if on else ''))
        row[f'{m}_mean_V'] = float(np.nanmean(R['pd'][m]))
        row[f'{m}_p2p_pct'] = float(100 * np.ptp(n))
    sk = R['sky'] / R['sky'].mean()
    ax.plot(R['td'], 100 * (sk - 1), 's--', ms=3, color='C3', label='detector sky (annulus)')
    ax.plot(R['td'], 100 * (R['star'] - 1), 'k-', lw=2, label='star flux F 100–1000')
    row['sky_p2p_pct'] = float(100 * np.ptp(sk)); row['star_p2p_pct'] = float(100 * np.ptp(R['star']))
    if on:
        pdn = R['pd'][PD[0]] - dark[PD[0]]
        row['corr_PD1_sky'] = float(np.corrcoef(pdn, sk)[0, 1])
        row['corr_PD1_star'] = float(np.corrcoef(pdn, R['star'])[0, 1])
    summ.append(row)
    ax.set_title(f"{R['label']}" + (f"  (PD1 {row[PD[0] + '_mean_V']:.3f} V)"))
    ax.axhline(0, color='k', lw=.4); ax.grid(alpha=.3)
    if k % 2: ax.set_xlabel('time in the ramp (s)')
axs[0, 0].set_ylabel('% change from ramp mean'); axs[1, 0].set_ylabel('% change from ramp mean')
axs[0, 1].legend(fontsize=7)
fig.suptitle('Pass 27 F106: RCS photodiodes (EDB, 1 Hz, binned per difference) vs detector lamp level and star flux')
fig.tight_layout(); fig.savefig(out, dpi=100)
pd.DataFrame(summ).to_csv(out.replace('.png', '.csv'), index=False)
print(pd.DataFrame(summ).round(3).to_string())
print('dark PD (lamp-off median, V):', {m: round(v, 5) for m, v in dark.items()})
