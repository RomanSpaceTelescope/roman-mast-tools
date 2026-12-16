"""Our light curves of the MSOS v2 SCA02 candidate list (external, notes/figures/m13_export/msos_v2_sca02_candidates_radec.csv).

    python -I scripts/m13_export/plot_msos.py LIST OUTDIR [PER_PAGE]
Matching: v1 by detector x/y (x_ref, y_ref) < 1 px (v1 master has no RA/Dec; check vs gsfc_star_id), v2 (EP1 A, B)
by RA/Dec < 0.1", EP2 v3-B by RA/Dec < 0.1". Light curves from each run's lightcurves.npz (all master rows, so stars
outside the clean export are plotted too). MSOS events shaded: t0 +- dur/2 (+ k * period if periodic).
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree

plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
W = Path('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work')
LIST, OUT = Path(sys.argv[1]), Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
PER = int(sys.argv[3]) if len(sys.argv) > 3 else 8
RUNS = {  # key: (lc dir, master, label, colour)
    'v1': (W / 'sca02/dia/lc', W / 'sca02/master_sca02.csv', 'EP1 v1', '#8172B3'),
    'v2A': (W / 'sca02_v2/dia/dia_A_var/lc', W / 'sca02_v2/dia/master_sca02_v2.csv', 'EP1 v2-A', '#4C72B0'),
    'v2B': (W / 'sca02_v2/dia/dia_B_var/lc', W / 'sca02_v2/dia/master_sca02_v2.csv', 'EP1 v2-B', '#DD8452'),
    'ep2': (W / 'sca14_ep2/dia/dia_B_var/lc', W / 'sca14_ep2/dia/master_sca14_ep2.csv', 'EP2 v3-B', '#55A868'),
}
q = pd.read_csv(LIST)


def xyz(ra, dec):
    r, d = np.deg2rad(ra), np.deg2rad(dec)
    return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]


def arcsec(chord):
    return np.rad2deg(2 * np.arcsin(chord / 2)) * 3600


match, LC, CAND = {}, {}, {}
for k, (lc, mfile, _, _) in RUNS.items():
    if k == 'v1':
        m = pd.read_csv(mfile, usecols=['id', 'x_nat', 'y_nat', 'flux_nat'])
        ok = np.flatnonzero(np.isfinite(m.x_nat) & np.isfinite(m.y_nat))
        d, j = cKDTree(m[['x_nat', 'y_nat']].values[ok]).query(q[['x_ref', 'y_ref']].values)
        j = ok[j]; sep = d; tol = 1.0
    else:
        m = pd.read_csv(mfile, usecols=['id', 'ra', 'dec', 'flux_nat'])
        ok = np.flatnonzero(np.isfinite(m.ra) & np.isfinite(m.dec))
        d, j = cKDTree(xyz(m.ra.values[ok], m.dec.values[ok])).query(xyz(q.ra.values, q.dec.values))
        j = ok[j]; sep = arcsec(d); tol = 0.1
    ids = np.where(sep < tol, m.id.values[j], -1)
    match[k] = (ids, sep, np.where(sep < tol, m.flux_nat.values[j], np.nan))
    z = np.load(lc / 'lightcurves.npz')
    rows = [i for i in ids if i >= 0]
    F = z['F'][rows].astype(float) if rows else np.zeros((0, len(z['mjd'])))
    LC[k] = dict(t=(z['mjd'] - z['mjd'][0]) * 24, F={i: F[n] for n, i in enumerate(rows)})
    c = pd.read_csv(lc / 'candidates_clean.csv')
    s = pd.read_csv(lc / 'transit_search_clean.csv', usecols=['id', 'snr', 'depth', 't0_h'])
    CAND[k] = ({int(i): r + 1 for r, i in enumerate(c.id)}, s.set_index('id'))
    print(k, 'matched', (ids >= 0).sum(), '/', len(q), flush=True)

# check v1 match against MSOS gsfc_star_id
g = q.gsfc_star_id
chk = g.notna()
print('v1 id == gsfc_star_id:', int((match['v1'][0][chk] == g[chk].astype(int)).sum()), '/', int(chk.sum()))


def shade(a, r, tmax):
    t0, dur, per = r.t0_h, r.dur_h, r.period_h
    ts = [t0] if not np.isfinite(per) else np.arange(t0 % per, tmax, per)
    for t in ts:
        a.axvspan(t - dur / 2, t + dur / 2, color='0.85', zorder=0)


def draw(a, k, sid, nb=6):
    lab, col = RUNS[k][2], RUNS[k][3]
    f = LC[k]['F'].get(sid)
    if f is None:
        return None
    f = f / np.nanmedian(f); t = LC[k]['t']
    a.plot(t, f, '.', ms=1.2, color=col, alpha=.3)
    n = len(t) // nb * nb
    rank = CAND[k][0].get(int(sid), 0)
    s = CAND[k][1]
    snr = f'SNR {s.snr[sid]:.0f}' if sid in s.index else 'not searched'
    a.plot(t[:n].reshape(-1, nb).mean(1), np.nanmean(f[:n].reshape(-1, nb), 1), '-', color=col, lw=1.1,
           label=f'{lab} #{sid} ({"cand " + str(rank) if rank else "not cand"}, {snr})')
    return f


log = []
pages = [list(range(i, min(i + PER, len(q)))) for i in range(0, len(q), PER)]
for p, chunk in enumerate(pages, 1):
    fig, axs = plt.subplots(len(chunk), 2, figsize=(11, 2.15 * len(chunk) + 0.6), squeeze=False)
    for r, n in enumerate(chunk):
        o = q.iloc[n]
        fl = []
        for k in ('v1', 'v2A', 'v2B'):
            f = draw(axs[r, 0], k, int(match[k][0][n])) if match[k][0][n] >= 0 else None
            if f is not None:
                fl.append(f)
        shade(axs[r, 0], o, 17.6)
        e2 = int(match['ep2'][0][n])
        f2 = draw(axs[r, 1], 'ep2', e2) if e2 >= 0 else None
        if f2 is None:
            axs[r, 1].text(.5, .5, 'no EP2 star < 0.1″', transform=axs[r, 1].transAxes, ha='center', color='0.4')
        else:
            fl.append(f2)
        if fl:
            allf = np.concatenate(fl); lo, hi = np.nanpercentile(allf, .3), np.nanpercentile(allf, 99.7)
            pad = .15 * (hi - lo)
            for c in (0, 1):
                axs[r, c].set_ylim(lo - pad, hi + pad)
        for c in (0, 1):
            axs[r, c].grid(alpha=.3); axs[r, c].set_ylabel('F / median')
            if axs[r, c].get_legend_handles_labels()[0]:
                axs[r, c].legend(loc='lower left', fontsize=6.5, framealpha=.8)
        per = f', P {o.period_h:.2f} h' if np.isfinite(o.period_h) else ''
        axs[r, 0].set_title(f'MSOS {o.object_id} [{o.label}] F146 {o.f146_mag:.1f}: {o.kind}, depth {o.depth_pct:.2f} %, '
                            f't0 {o.t0_h:.2f} h, dur {o.dur_h:g} h{per}, SNR {o.snr:.0f}', fontsize=7.5, loc='left')
        axs[r, 1].set_title('EP2 (WFI14), same sky position', fontsize=7.5, loc='left')
        row = dict(object_id=o.object_id, label=o.label)
        for k in RUNS:
            sid = int(match[k][0][n]); s = CAND[k][1]
            row.update({f'{k}_id': sid, f'{k}_sep': round(float(match[k][1][n]), 3),
                        f'{k}_cand_rank': CAND[k][0].get(sid, 0),
                        f'{k}_snr': round(float(s.snr[sid]), 1) if sid in s.index else np.nan,
                        f'{k}_depth_pct': round(100 * float(s.depth[sid]), 2) if sid in s.index else np.nan,
                        f'{k}_t0_h': round(float(s.t0_h[sid]), 2) if sid in s.index else np.nan})
        log.append(row)
    for c in (0, 1):
        axs[-1, c].set_xlabel('hours since first exposure of the epoch')
    fig.suptitle(f'MSOS v2 SCA02 list: our light curves (grey = MSOS event windows), page {p}/{len(pages)}', y=.997)
    fig.tight_layout(); fig.savefig(OUT / f'msos_p{p:02d}.png', dpi=140); plt.close(fig)
pd.DataFrame(log).to_csv(OUT / 'msos_match.csv', index=False)
print('wrote', len(pages), 'pages ->', OUT)
