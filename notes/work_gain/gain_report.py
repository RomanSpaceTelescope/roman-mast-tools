"""Gain fit + report from gain_sca.py outputs (formalism note §2-6).

python -I notes/work_gain/gain_report.py OUT_DIR [--standards analysis/absflux/effarea_standards_sca_v8.csv]

Per SCA, region (channel x 1024-row band), flat pair, read k (t' = t_k - t_0):
  m(t') = s0 t' + a2 t'^2 + a3 t'^3 (regions' own mean ramp)  ->  h'_k = m'(t'_k)/s0, lin_k = s0 t'_k
  V_k = sum of C over |dy|,|dx| <= 2 (IPC/BFE-conserving) minus the dark pair's V_k
  g_sum_k   = h'_k^2 lin_k / V_k
  g_naive_k = h'_k^2 lin_k / (C00_k - C00_dark_k)     (no IPC correction)
  g = intercept of a straight line in lin_k over reads with lin < --max-lin DN (BFE leftovers)
Then median over pairs per region, SCA = median over regions; vs CRDS gain (region means).
Writes gain_regions.csv, gain_sca.csv, gain_vs_crds.png, gain_curves.png, gain_maps.png and, with the
standards table, gain_vs_standards.png.
"""
import argparse, csv, glob, os, sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
NB, NC = 4, 32


def crds_region_gain(sca):
    import roman_flat
    g, name = roman_flat.gain_map(sca, '2026-11-01T14:00:00')
    g = np.where(np.isfinite(g) & (g > 0), g, np.nan)
    r = np.arange(4, 4092) // 1024
    c = np.arange(4, 4092) // 128
    out = np.zeros(NB * NC)
    for b in range(NB):
        for ch in range(NC):
            out[b * NC + ch] = np.nanmedian(g[np.ix_(r == b, c == ch)])
    roman_flat._GAIN_CACHE.clear()
    return out, name


def fit_sca(path, max_lin):
    z = np.load(path)
    m, C, led, t = z['m'], z['C'], z['led'], z['t']
    tp = t[1:] - t[0]
    dark = led == 'off'
    Vd = (C[dark][..., 0] + 2 * C[dark][..., 1:].sum(-1)).mean(0)
    C00d = C[dark][..., 0].mean(0)
    flats = np.flatnonzero(~dark)
    npair, nk, nreg = len(flats), len(tp), m.shape[2]
    g_sum = np.full((npair, nreg), np.nan); g_nv = np.full((npair, nreg), np.nan)
    slope = np.full((npair, nreg), np.nan); alpha = np.full((npair, nreg, 2), np.nan)
    curves = np.full((npair, nreg, nk, 3), np.nan)
    X = np.vstack([tp, tp ** 2, tp ** 3]).T
    for i, p in enumerate(flats):
        for r in range(nreg):
            y = m[p, :, r]
            if not np.all(np.isfinite(y)) or y[-1] <= 0:
                continue
            s0, a2, a3 = np.linalg.lstsq(X, y, rcond=None)[0]
            hp = (s0 + 2 * a2 * tp + 3 * a3 * tp ** 2) / s0
            lin = s0 * tp
            c = C[p, :, r]
            V = c[:, 0] + 2 * c[:, 1:].sum(-1) - Vd[:, r]
            v0 = c[:, 0] - C00d[:, r]
            gs, gn = hp ** 2 * lin / V, hp ** 2 * lin / v0
            curves[i, r] = np.c_[lin, gs, gn]
            sel = (lin < max_lin) & (lin > 300)
            if sel.sum() >= 3:
                cs = np.polyfit(lin[sel], gs[sel], 1)
                g_sum[i, r], slope[i, r] = cs[1], cs[0]
                g_nv[i, r] = np.polyfit(lin[sel], gn[sel], 1)[1]
                # nearest-neighbour coupling: (0,1) = along the row (x), (1,0) = along the column (y)
                alpha[i, r] = [np.median((c[sel, 1] - (C[dark][..., 1].mean(0))[sel, r]) / v0[sel]) / 2,
                               np.median((c[sel, 5] - (C[dark][..., 5].mean(0))[sel, r]) / v0[sel]) / 2]
    return dict(g_sum=g_sum, g_naive=g_nv, slope=slope, alpha=alpha, curves=curves, led=led[flats],
                s_last=m[flats, -1])


def wcsv(path, rows):
    with open(path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print('wrote', path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out')
    ap.add_argument('--standards')
    ap.add_argument('--max-lin', type=float, default=6000.)
    a = ap.parse_args()
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    reg_rows, sca_rows, res = [], [], {}
    for path in sorted(glob.glob(os.path.join(a.out, 'sca_*', 'stats.npz'))):
        sca = int(path.split('sca_')[-1][:2])
        f = fit_sca(path, a.max_lin)
        crds, cname = crds_region_gain(sca)
        gs, gn = np.nanmedian(f['g_sum'], 0), np.nanmedian(f['g_naive'], 0)
        gs_err = 1.2533 * np.nanstd(f['g_sum'], 0) / np.sqrt(np.sum(np.isfinite(f['g_sum']), 0))
        al = np.nanmedian(f['alpha'], 0)
        res[sca] = dict(f, gs=gs, gn=gn, crds=crds)
        for r in range(NB * NC):
            reg_rows.append(dict(sca=sca, band=r // NC, channel=r % NC, gain=round(gs[r], 4),
                                 gain_err=round(gs_err[r], 4), gain_naive=round(gn[r], 4),
                                 gain_crds=round(crds[r], 4), ratio=round(gs[r] / crds[r], 4),
                                 alpha_x=round(al[r, 0], 5), alpha_y=round(al[r, 1], 5),
                                 bfe_slope_per_kdn=round(1e3 * np.nanmedian(f['slope'], 0)[r], 5)))
        # per-LED SCA medians: does the gain depend on the illumination level/colour?
        per_led = {}
        for led in sorted(set(f['led'])):
            per_led[led] = np.nanmedian(f['g_sum'][f['led'] == led])
        g, gc = np.nanmedian(gs), np.nanmedian(crds)
        sca_rows.append(dict(sca=sca, gain=round(g, 4),
                             gain_err=round(1.2533 * np.nanstd(gs) / np.sqrt(np.isfinite(gs).sum()), 4),
                             gain_naive=round(np.nanmedian(gn), 4), gain_crds=round(gc, 4), crds_file=cname,
                             ratio=round(g / gc, 4), dzp=round(2.5 * np.log10(gc / g), 4),
                             ipc_factor=round(np.nanmedian(gs / gn), 4),
                             alpha_x=round(np.nanmedian(al[:, 0]), 5), alpha_y=round(np.nanmedian(al[:, 1]), 5),
                             channel_rstd=round(1.4826 * np.nanmedian(np.abs(gs / crds - np.nanmedian(gs / crds))), 4),
                             led_spread=round(max(per_led.values()) - min(per_led.values()), 4),
                             s_last_dn=round(float(np.nanmedian(f['s_last'])), 0),
                             **{f'gain_led{k}': round(v, 4) for k, v in per_led.items()}))
        print(sca_rows[-1], flush=True)
    wcsv(os.path.join(a.out, 'gain_regions.csv'), reg_rows)
    wcsv(os.path.join(a.out, 'gain_sca.csv'), sca_rows)

    scas = [r['sca'] for r in sca_rows]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    ax[0].errorbar([r['gain_crds'] for r in sca_rows], [r['gain'] for r in sca_rows],
                   [r['gain_err'] for r in sca_rows], fmt='o', label='covariance sum (IPC/BFE)')
    ax[0].plot([r['gain_crds'] for r in sca_rows], [r['gain_naive'] for r in sca_rows], 's', mfc='none', label='naive (C00)')
    for r in sca_rows:
        ax[0].annotate(str(r['sca']), (r['gain_crds'], r['gain']), fontsize=7, xytext=(3, 3), textcoords='offset points')
    lim = [1.4, 2.4]
    ax[0].plot(lim, lim, 'k:', lw=0.8, label='1:1')
    ax[0].plot(lim, [0.909 * v for v in lim], 'k--', lw=0.8, label='0.909 (photom)')
    ax[0].set(xlabel='CRDS gain (e/DN, SCA median)', ylabel='measured gain (e/DN)', title='1027 pass 18')
    ax[0].legend(fontsize=8)
    ax[1].bar(scas, [r['ratio'] for r in sca_rows], color='C0')
    ax[1].axhline(0.909, color='k', ls='--', lw=0.8)
    ax[1].set(xlabel='SCA', ylabel='measured / CRDS', ylim=(0.8, 1.05), xticks=scas)
    fig.tight_layout(); fig.savefig(os.path.join(a.out, 'gain_vs_crds.png'), dpi=130); plt.close(fig)

    fig, axs = plt.subplots(3, 6, figsize=(16, 8), sharex=True, sharey=True)
    for ax, sca in zip(axs.flat, sorted(res)):
        cv = res[sca]['curves']
        lin = np.nanmedian(cv[..., 0], (0, 1))
        for j, (lab, col) in enumerate((('sum', 'C0'), ('naive', 'C1')), start=1):
            ax.plot(lin, np.nanmedian(cv[..., j], (0, 1)), '-o', ms=2, color=col, label=lab)
        ax.axhline(np.nanmedian(res[sca]['crds']), color='k', ls=':', lw=0.8)
        ax.axvline(a.max_lin, color='0.6', lw=0.6)
        ax.set_title(f'SCA {sca}', fontsize=9)
    axs[0, 0].legend(fontsize=7); axs[-1, 0].set_xlabel('linearised signal (DN)'); axs[-1, 0].set_ylabel('g_k (e/DN)')
    axs[0, 0].set_ylim(1.3, 2.6)
    fig.tight_layout(); fig.savefig(os.path.join(a.out, 'gain_curves.png'), dpi=110); plt.close(fig)

    fig, axs = plt.subplots(3, 6, figsize=(16, 6))
    for ax, sca in zip(axs.flat, sorted(res)):
        im = ax.imshow((res[sca]['gs'] / res[sca]['crds']).reshape(NB, NC), origin='lower', aspect='auto',
                       vmin=0.85, vmax=1.0, cmap='viridis')
        ax.set_title(f'SCA {sca}', fontsize=9); ax.set_xticks([]); ax.set_yticks([])
    fig.colorbar(im, ax=axs, label='measured / CRDS gain (channel x 1024-row band)')
    fig.savefig(os.path.join(a.out, 'gain_maps.png'), dpi=110); plt.close(fig)

    if a.standards and os.path.exists(a.standards):
        st = list(csv.DictReader(open(a.standards)))
        filt = sorted({r['filter'] for r in st})
        fmed = {f: np.median([float(r['dmag_old_median']) for r in st if r['filter'] == f]) for f in filt}
        resid = {s: np.mean([float(r['dmag_old_median']) - fmed[r['filter']] for r in st if int(r['sca']) == s])
                 for s in scas}
        dz = {r['sca']: r['dzp'] for r in sca_rows}
        dc = {r['sca']: 2.5 * np.log10(r['gain_crds']) for r in sca_rows}
        x = np.array([-(dz[s] - np.mean(list(dz.values()))) for s in scas])
        y = np.array([resid[s] for s in scas])
        xc = np.array([-(dc[s] - np.mean(list(dc.values()))) for s in scas])
        fig, ax = plt.subplots(figsize=(5.5, 4.5))
        ax.plot(xc, y, 's', mfc='none', color='0.5', label=f'-2.5 log CRDS gain (r = {np.corrcoef(xc, y)[0, 1]:.2f})')
        ax.plot(x, y, 'o', label=f'-Δzp, measured gain (r = {np.corrcoef(x, y)[0, 1]:.2f})')
        for s, xx, yy in zip(scas, x, y):
            ax.annotate(str(s), (xx, yy), fontsize=7, xytext=(3, 3), textcoords='offset points')
        ax.plot([-0.2, 0.2], [-0.2, 0.2], 'k:', lw=0.8)
        ax.set(xlabel='predicted per-SCA offset (mag, mean removed)',
               ylabel='standards: measured − CALSPEC (mag, filter median removed)')
        ax.legend(fontsize=8); fig.tight_layout()
        fig.savefig(os.path.join(a.out, 'gain_vs_standards.png'), dpi=130); plt.close(fig)
        rows = [dict(sca=s, standards_resid=round(resid[s], 4), pred_measured_gain=round(xx, 4),
                     pred_crds_gain=round(xc_, 4), resid_after_fix=round(resid[s] - xx, 4))
                for s, xx, xc_ in zip(scas, x, xc)]
        wcsv(os.path.join(a.out, 'gain_vs_standards.csv'), rows)
        print(f'standards per-SCA rms {np.std(y):.4f}; after the measured-gain dzp {np.std(y - x):.4f}; '
              f'corr measured {np.corrcoef(x, y)[0, 1]:+.2f}, CRDS {np.corrcoef(xc, y)[0, 1]:+.2f}')


if __name__ == '__main__':
    main()
