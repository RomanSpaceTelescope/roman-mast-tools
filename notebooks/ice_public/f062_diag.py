"""F062 diagnostics: which part of the F062 band drives the public model's predicted
change, v1 vs v3, against the stars (field median of the raw trend).

    python f062_diag.py RAW_TREND_DIR OUT_DIR
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
import roman_ice          # noqa: E402
import roman_ice_public as rip   # noqa: E402
import roman_ice_public_plots as rpp   # noqa: E402

PIECES = [(480, 560), (560, 640), (640, 770)]
SAMPLE = 8


def main():
    raw_dir, out = sys.argv[1], Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    raw = rpp._trend(raw_dir)
    mjd = rpp.epoch_mjd(raw_dir)
    eps = [e for e in sorted(mjd, key=mjd.get)]
    times = [rpp._utc(mjd[e]) for e in eps]
    field = raw[(raw.sca == 0) & (raw.cell_x < 0) & (raw['filter'] == 'f062')].set_index('epoch').pct
    lam_um, s = roman_ice.throughput('F062')
    g = ((np.arange(SAMPLE) + 0.5) * 4096 / SAMPLE).astype(int)
    gx, gy = [v.ravel() for v in np.meshgrid(g, g)]
    rows = []
    mono = {}
    for v in ('v1', 'v3'):
        m, core, _ = rip.load_release(v)
        lam = np.arange(max(480, m.wavelength_nm[0]), 770.1, 1.0)
        w = np.interp(lam, lam_um * 1e3, s) / lam
        per_sca = []
        for sca in range(1, 19):
            sx = np.full(gx.size, sca)
            P = m.response(sx, gx, gy, times, lam)                 # (n, T, L)
            sp = m.superpixel(sx, gx, gy)
            r = core.reflectance(m._amp[sp], m.wavelength_nm, m._mean, m._modes, lam)
            _, _, b = core.optics_at(m.wavelength_nm, m._n, m._kappa, m._b, lam)
            S0 = rip.no_ice_transmission(core, r, b[None, :])
            W = w[None, :] * S0
            res = {}
            for name, (a, b2) in [('full', (480, 770))] + [(f'{a}-{b2}', (a, b2)) for a, b2 in PIECES]:
                k = (lam >= a) & (lam < b2)
                B = np.einsum('ptl,pl->pt', P[:, :, k], W[:, k]) / W[:, k].sum(1)[:, None]
                res[name] = np.nanmedian(B, axis=0)
            res['weight_frac'] = {f'{a}-{b2}': float(np.nanmedian(W[:, (lam >= a) & (lam < b2)].sum(1) / W.sum(1)))
                                  for a, b2 in PIECES}
            per_sca.append(res)
            if sca == 1:
                mono[v] = (lam, np.nanmedian(P, axis=0))
        for name in ['full'] + [f'{a}-{b}' for a, b in PIECES]:
            B = np.nanmedian(np.array([r[name] for r in per_sca]), axis=0)
            for e, b in zip(eps, B):
                rows.append(dict(version=v, piece=name, epoch=e, mjd=mjd[e],
                                 change_pct=(b / B[0] - 1) * 100))
        print(v, 'F062 photon weight per piece (median):', per_sca[0]['weight_frac'], flush=True)
    t = pd.DataFrame(rows)
    t['data_pct'] = t.epoch.map(field)
    t.to_csv(out / 'f062_pieces.csv', index=False)
    print(t.pivot_table(index=['version', 'piece'], columns='epoch', values='change_pct').round(2).to_string())
    print('data:', field.round(2).to_dict())

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(18, 5))
    t0 = min(mjd.values())
    seg1 = [e for e in eps if e.startswith('EP3') or e == 'EP4 P1']
    for v, ls in (('v1', '--'), ('v3', '-')):
        for k, name in enumerate(['full'] + [f'{a}-{b}' for a, b in PIECES]):
            u = t[(t.version == v) & (t.piece == name) & t.epoch.isin(seg1)]
            ax[0].plot(u.mjd - t0, u.change_pct, ls, color=f'C{k}', label=f'{v} {name} nm')
    d = field.reindex(seg1)
    ax[0].plot([mjd[e] - t0 for e in seg1], d.values, 'ks', ms=7, label='stars (field)')
    ax[0].set(xlabel='days since EP3 P1', ylabel='F062 change since EP3 P1 (%)',
              title='F062 band and its pieces, segment 1 (model: SCA median)')
    ax[0].legend(fontsize=7, ncol=2)
    ax[0].axhline(0, color='k', lw=0.5)
    ax[0].grid(alpha=0.3)
    for v, ls in (('v1', '--'), ('v3', '-')):
        lam, P = mono[v]
        for k, e in enumerate(seg1[1:]):
            i = eps.index(e)
            ax[1].plot(lam, (P[i] / P[0] - 1) * 100, ls, color=plt.cm.viridis(k / len(seg1)),
                       label=e if v == 'v3' else None)
    ax[1].plot(lam_um * 1e3, s / s.max() * 10 - 15, color='0.5', lw=1)
    ax[1].axvline(622, color='C2')
    ax[1].text(625, 12, 'LED1', color='C2')
    ax[1].set(xlim=(475, 775), ylim=(-16, 16), xlabel='wavelength (nm)',
              ylabel='change since EP3 P1 (%)', title='WFI01 monochromatic: v3 solid, v1 dashed; grey = F062 throughput')
    ax[1].legend(fontsize=7)
    ax[1].grid(alpha=0.3)
    for v, ls in (('v1', '--'), ('v3', '-')):
        u = t[(t.version == v) & (t.piece == 'full') & t.epoch.isin(seg1)]
        ax[2].plot(u.mjd - t0, d.values - u.change_pct.values, ls + 'o', label=f'stars - {v}')
    ax[2].axhline(0, color='k', lw=0.5)
    ax[2].set(xlabel='days since EP3 P1', ylabel='stars - model (%)', title='F062 field residual (flat F_nu)')
    ax[2].legend()
    ax[2].grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out / 'f062_pieces.png', dpi=110)


if __name__ == '__main__':
    main()
