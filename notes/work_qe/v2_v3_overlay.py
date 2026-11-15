"""v2 vs v3 ice model over their overlap: thickness d(t), response S(d)/S(0) vs wavelength,
and the F062 band factor vs time (flat F_nu, stpsf T, with and without S(0) in the weight),
at the centre of SCAs 1, 10, 18. notes/ice_public_flight_qe_2026-11-03.md"""
import sys
sys.path.insert(0, '.')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import roman_ice_public as rip

SCAS, X, Y = (1, 10, 18), 2048, 2048
models = {v: rip.load_release(v)[:2] for v in ('v2', 'v3')}
t0 = max(np.datetime64(models[v][0].t0_utc[:19]) for v in models)
t1 = min(np.datetime64(models[v][0].t_last_utc[:19]) for v in models)
print('overlap', t0, t1)
times = np.arange(t0, t1, np.timedelta64(6, 'h'))
ts = [str(t) for t in times]
lam = np.arange(480.0, 2300.0, 2.0)
EPOCHS = {'EP3 P3': '2026-10-02T12:00', 'EP3 P5': '2026-10-10T00:00', 'EP4 P1': '2026-10-18T08:35'}
col = {'v2': 'C0', 'v3': 'C3'}
fig, axs = plt.subplots(3, 3, figsize=(15, 11))
for j, s in enumerate(SCAS):
    sa, xa, ya = np.array([s]), np.array([X]), np.array([Y])
    for v, (m, core) in models.items():
        axs[0, j].plot(times, m.thickness(sa, xa, ya, ts)[0], col[v], label=v)
        for k, (ep, t) in enumerate(EPOCHS.items()):
            P = m.response(sa, xa, ya, [t], lam, gray=False)[0, 0]
            axs[1, j].plot(lam, P, col[v], ls=['-', '--', ':'][k], lw=1,
                           label=f'{v} {ep}' if True else None)
        lg, w0 = rip.band_grid('F062', s, m)
        sp = m.superpixel(sa, xa, ya)
        r = core.reflectance(m._amp[sp], m.wavelength_nm, m._mean, m._modes, lg)
        _, _, b = core.optics_at(m.wavelength_nm, m._n, m._kappa, m._b, lg)
        S0 = rip.no_ice_transmission(core, r, b[None, :])[0]
        P = m.response(sa, xa, ya, ts, lg, gray=False)[0]            # (T, L)
        axs[2, j].plot(times, 100 * (np.sum(w0 * S0 * P, 1) / np.sum(w0 * S0) - 1), col[v],
                       label=f'{v}, weight T x S(0) (old)')
        axs[2, j].plot(times, 100 * (np.sum(w0 * P, 1) / np.sum(w0) - 1), col[v], ls='--',
                       label=f'{v}, weight T (S(0) fix)')
    axs[0, j].set(title=f'SCA {s} centre: ice thickness', ylabel='d (nm)')
    axs[1, j].axvspan(480, 760, color='0.9'); axs[1, j].set_xscale('log')
    axs[1, j].set(title='response S(d)/S(0) (F062 shaded)', xlabel='wavelength (nm)', ylim=(0.8, 1.15))
    axs[2, j].set(title='F062 band factor, flat F_nu', ylabel='% vs no ice')
for a in axs[0]: a.legend(fontsize=8)
axs[1, 0].legend(fontsize=7, ncol=2); axs[2, 0].legend(fontsize=7)
for a in list(axs[0]) + list(axs[2]): a.tick_params(axis='x', labelrotation=30)
fig.tight_layout(); fig.savefig('notes/work_qe/v2_v3_overlay.png', dpi=100)
