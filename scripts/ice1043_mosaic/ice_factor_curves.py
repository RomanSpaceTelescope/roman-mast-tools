"""Ice factor P(t_ref)/P(t) that roman-mosaic --ice-correction applies, per SCA,
over the 1043 exposure dates, for v3 and v4 (notes/mosaic_1043_deep_ice_2026-11-28.md)."""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import roman_ice_public as rip
plt.rcParams['font.family'] = 'serif'
exp = pd.read_csv(sys.argv[1]); out = sys.argv[2]; TREF = '2026-11-10T00:00:00'
exp['t'] = pd.to_datetime(exp.start, format='ISO8601') + pd.to_timedelta(exp.exptime / 2, unit='s')
times = sorted(set(exp.t.dt.floor('h')))
rows = []
for v in ('v3', 'v4'):
    m, core, man = rip.load_release(v)
    for filt in ('F087', 'F158', 'F213'):
        for sca in range(1, 19):
            _, pr = rip.sca_map(m, core, sca, filt, TREF, 8)
            for t in times:
                _, p = rip.sca_map(m, core, sca, filt, t.strftime('%Y-%m-%dT%H:%M:%S'), 8)
                g = pr / p
                rows.append(dict(version=v, filter=filt, sca=sca, t=t, med=np.median(g),
                                 rng=g.max() - g.min(), last=man['last_epoch_utc']))
d = pd.DataFrame(rows); d.to_csv(f'{out}/ice_factor_curves.csv', index=False)
fig, ax = plt.subplots(2, 3, figsize=(15, 8), sharex=True)
for j, filt in enumerate(('F087', 'F158', 'F213')):
    for sca in range(1, 19):
        for v, ls in (('v3', '--'), ('v4', '-')):
            s = d[(d.version == v) & (d['filter'] == filt) & (d.sca == sca)]
            ax[0, j].plot(s.t, s.med, ls, color=plt.cm.viridis(sca / 18), lw=1)
        a = d[(d.version == 'v3') & (d['filter'] == filt) & (d.sca == sca)].med.values
        b = d[(d.version == 'v4') & (d['filter'] == filt) & (d.sca == sca)].med.values
        ax[1, j].plot(times, 1e3 * (b - a), color=plt.cm.viridis(sca / 18), lw=1)
    for k in (0, 1):
        ax[k, j].axvline(pd.Timestamp('2026-10-29T15:03'), color='r', lw=0.8)
        ax[k, j].axvline(pd.Timestamp(TREF), color='k', lw=0.8)
    ax[0, j].set_title(f'{filt}: P(t_ref)/P(t), SCA median (v3 dashed, v4 solid)')
    ax[1, j].set_ylabel('v4 - v3 [x1e-3]'); ax[0, j].set_ylabel('flux factor applied')
fig.text(0.5, 0.01, 'red: v3 last epoch; black: t_ref (1006); colour = SCA 1..18', ha='center')
fig.autofmt_xdate(); fig.tight_layout(); fig.savefig(f'{out}/ice_factor_v3_v4.png', dpi=110)
print(d.groupby(['version', 'filter']).med.describe())
