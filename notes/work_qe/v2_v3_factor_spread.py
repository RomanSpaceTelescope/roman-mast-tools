"""F062 band factor vs time, v2 vs v3, old weight (T x S(0)) vs fix (T): median and 16-84 %
over an 8 x 8 grid of positions per SCA (the centre alone is not typical: the factor varies
by +-2-3 % within 300 px). notes/ice_public_flight_qe_2026-11-03.md"""
import sys
sys.path.insert(0, '.')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import roman_ice_public as rip

SCAS = (1, 10, 18)
g = (np.arange(8) + 0.5) * 4096 / 8
X, Y = [a.ravel().astype(int) for a in np.meshgrid(g, g)]
models = {v: rip.load_release(v)[:2] for v in ('v2', 'v3')}
t0 = max(np.datetime64(models[v][0].t0_utc[:19]) for v in models)
t1 = min(np.datetime64(models[v][0].t_last_utc[:19]) for v in models)
times = np.arange(t0, t1, np.timedelta64(6, 'h'))
ts = [str(t) for t in times]
col = {'v2': 'C0', 'v3': 'C3'}
fig, axs = plt.subplots(2, 3, figsize=(15, 8), sharex=True)
for j, s in enumerate(SCAS):
    sa = np.full(X.size, s)
    for v, (m, core) in models.items():
        lg, w0 = rip.band_grid('F062', s, m)
        sp = m.superpixel(sa, X, Y)
        r = core.reflectance(m._amp[sp], m.wavelength_nm, m._mean, m._modes, lg)
        _, _, b = core.optics_at(m.wavelength_nm, m._n, m._kappa, m._b, lg)
        S0 = rip.no_ice_transmission(core, r, b[None, :])                 # (n, L)
        P = m.response(sa, X, Y, ts, lg, gray=False)                       # (n, T, L)
        old = 100 * (np.einsum('ntl,nl->nt', P, w0 * S0) / (w0 * S0).sum(1)[:, None] - 1)
        new = 100 * (P @ w0 / w0.sum() - 1)
        for k, (f, ls, lab) in enumerate(((old, '-', 'T x S(0) (old)'), (new, '--', 'T (fix)'))):
            q = np.nanpercentile(f, [16, 50, 84], axis=0)
            axs[0, j].plot(times, q[1], col[v], ls=ls, label=f'{v}, {lab}')
            axs[0, j].fill_between(times, q[0], q[2], color=col[v], alpha=0.12)
        d = new - old
        q = np.nanpercentile(d, [16, 50, 84], axis=0)
        axs[1, j].plot(times, q[1], col[v], label=f'{v}: fix − old')
        axs[1, j].fill_between(times, q[0], q[2], color=col[v], alpha=0.15)
    axs[0, j].set(title=f'SCA {s}: F062 factor, flat F_nu (median, 16-84 % of 64 positions)',
                  ylabel='% vs no ice')
    axs[1, j].set(title='effect of the fix', ylabel='fix − old (%)')
    axs[1, j].axhline(0, color='k', lw=0.5)
for a in axs[1]: a.tick_params(axis='x', labelrotation=30)
axs[0, 0].legend(fontsize=7); axs[1, 0].legend(fontsize=7)
fig.tight_layout(); fig.savefig('notes/work_qe/v2_v3_factor_spread.png', dpi=100)
