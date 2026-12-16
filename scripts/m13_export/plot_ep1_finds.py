"""All vetted EP1 candidates (EP1 v1 DIA, v2-A or v2-B) with their EP2 v3-B counterpart.
v2 / EP2 from the exports; v1 from sca02/dia/lc (not exported here): v1 -> v2 by detector position < 1 px (same WFI02
frame, v1 master has no RA/Dec), v2 -> EP2 by sky position < 0.05" on the EP2 export.

    python -I scripts/m13_export/plot_ep1_finds.py OUTDIR [PER_PAGE]
Left: EP1 A + B light curves; right: EP2 v3-B star matched < 0.05" (xmatch). Writes ep1_finds_pNN.png + ep1_finds.csv.
"""
import sys
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.table import Table

plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
D = Path('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/export_lc')
OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
PER = int(sys.argv[2]) if len(sys.argv) > 2 else 8
COL = {'ep1_v1': ('EP1 v1', '#8172B3'), 'ep1_v2A': ('EP1 v2-A', '#4C72B0'), 'ep1_v2B': ('EP1 v2-B', '#DD8452'), 'ep2_v3B': ('EP2 v3-B', '#55A868')}
import pandas as pd
from scipy.spatial import cKDTree
W = Path('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work')
H = {k: fits.open(D / f'm13_{k}_f146_lightcurves.fits', memmap=True) for k in COL if k != 'ep1_v1'}
S = {k: Table(H[k]['STARS'].data) for k in H}
T = {k: np.asarray(H[k]['TIMES'].data['t_hours']) for k in H}
X = Table.read(D / 'm13_xmatch_ep1_ep2.fits')
x12 = dict(zip(X['ep1_star_id'], X['ep2_star_id']))
row = {k: {int(i): n for n, i in enumerate(S[k]['star_id'])} for k in H}

# ---- v1: candidates, light curves, v1 -> v2 id (detector x/y), v2 -> EP2 (sky)
c1 = pd.read_csv(W / 'sca02/dia/lc/candidates_clean.csv')
L1 = np.load(W / 'sca02/dia/lc/lightcurves.npz')
F1 = L1['F'][c1.id.values].astype(float); t1 = (L1['mjd'] - L1['mjd'][0]) * 24
m2 = pd.read_csv(W / 'sca02_v2/dia/master_sca02_v2.csv', usecols=['id', 'ra', 'dec', 'x_nat', 'y_nat'])
okxy = np.flatnonzero(np.isfinite(m2.x_nat.values) & np.isfinite(m2.y_nat.values))
dxy, j = cKDTree(m2[['x_nat', 'y_nat']].values[okxy]).query(c1[['x_nat', 'y_nat']].values); j = okxy[j]
v1 = {}                                                  # key (v2 id or 'v1:<id>') -> v1 info
for k, (i1, d, jj) in enumerate(zip(c1.id, dxy, j)):
    key = int(m2.id.values[jj]) if d < 1.0 else f'v1:{i1}'
    v1[key] = dict(v1_id=int(i1), rank=k + 1, snr=float(c1.snr[k]), depth=float(c1.depth[k]), t0=float(c1.t0_h[k]),
                   flux=float(c1.flux[k]), F=F1[k] / np.nanmedian(F1[k]), dxy=float(d))
def xyz(ra, dec):
    r, d = np.deg2rad(ra), np.deg2rad(dec); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
t2 = cKDTree(xyz(S['ep2_v3B']['ra'], S['ep2_v3B']['dec']))
def ep2_of(e1):
    if not isinstance(e1, int):
        return None
    dd, jj = t2.query(xyz(m2.ra.values[e1], m2.dec.values[e1]))
    return int(S['ep2_v3B']['star_id'][jj[0]]) if np.rad2deg(2 * np.arcsin(dd[0] / 2)) * 3600 < 0.05 else None

# EP1 finds: union of A and B vetted candidates, ordered by best rank
best = {}
for k in ('ep1_v2A', 'ep1_v2B'):
    s = S[k]
    for i, r in zip(s['star_id'][s['cand_rank'] > 0], s['cand_rank'][s['cand_rank'] > 0]):
        best[int(i)] = min(best.get(int(i), 999), int(r))
for key, d in v1.items():
    best[key] = min(best.get(key, 999), d['rank'])
ids = sorted(best, key=lambda i: (best[i], str(i)))


def info(k, sid):
    n = row[k].get(sid)
    if n is None:
        return None
    s = S[k][n]
    return dict(n=n, rank=int(s['cand_rank']), snr=float(s['search_snr']), depth=float(s['search_depth']),
                t0=float(s['search_t0_h']), flux=float(s['flux_ref']), rms=float(s['rms_robust']))


def draw(a, k, sid, nb=6):
    lab, col = COL[k]
    if k == 'ep1_v1':
        d = v1.get(sid)
        if d is None:
            return None
        f, t = d['F'], t1; sid = d['v1_id']; lab = 'EP1 v1 (own id)'
    else:
        d = info(k, sid) if isinstance(sid, int) else None
        if d is None:
            return None
        f = H[k]['FLUX'].section[d['n'], :] / S[k]['flux_median'][d['n']]; t = T[k]
    a.plot(t, f, '.', ms=1.3, color=col, alpha=.3)
    n = len(t) // nb * nb
    rk = f'rank {d["rank"]}' if d['rank'] else 'not a cand.'
    a.plot(t[:n].reshape(-1, nb).mean(1), np.nanmean(f[:n].reshape(-1, nb), 1), '-', color=col, lw=1.1,
           label=f'{lab} #{sid} ({rk}, SNR {d["snr"]:.0f})')
    return f


log = []
pages = [ids[i:i + PER] for i in range(0, len(ids), PER)]
for p, chunk in enumerate(pages, 1):
    fig, axs = plt.subplots(len(chunk), 2, figsize=(11, 2.1 * len(chunk) + 0.6), squeeze=False)
    for r, e1 in enumerate(chunk):
        e2 = ep2_of(e1)
        fl = []
        for k in ('ep1_v1', 'ep1_v2A', 'ep1_v2B'):
            f = draw(axs[r, 0], k, e1)
            if f is not None:
                fl.append(f)
        f2 = draw(axs[r, 1], 'ep2_v3B', int(e2)) if e2 is not None else None
        if f2 is None:
            axs[r, 1].text(.5, .5, 'no EP2 clean-set match (< 0.05″)' if e2 is None else f'EP2 #{e2}: not in export',
                           transform=axs[r, 1].transAxes, ha='center', va='center', color='0.4')
        else:
            fl.append(f2)
        allf = np.concatenate(fl)
        lo, hi = np.nanpercentile(allf, 0.3), np.nanpercentile(allf, 99.7)
        pad = 0.15 * (hi - lo)
        a1 = (info('ep1_v2A', e1) or info('ep1_v2B', e1)) if isinstance(e1, int) else None
        a1 = a1 or v1[e1]
        for c in (0, 1):
            axs[r, c].set_ylim(lo - pad, hi + pad); axs[r, c].grid(alpha=.3)
            axs[r, c].legend(loc='lower left', fontsize=7, framealpha=.8)
            axs[r, c].set_ylabel('F / median')
        axs[r, 0].set_title(f'EP1 {"v2 #" + str(e1) if isinstance(e1, int) else "v1-only #" + e1[3:]}  flux {a1["flux"]:.0f} DN/s, depth {100 * a1["depth"]:.1f} %, t0 {a1["t0"]:.1f} h',
                            fontsize=8.5, loc='left')
        axs[r, 1].set_title('EP2 (WFI14), same star on the sky' if e2 is not None else 'EP2', fontsize=8.5, loc='left')
        b = info('ep2_v3B', int(e2)) if e2 is not None else None
        g = lambda k: ((info(k, e1) or {}).get('rank', -1) if isinstance(e1, int) else -1)
        log.append(dict(ep1_id=e1 if isinstance(e1, int) else -1, v1_id=v1[e1]['v1_id'] if e1 in v1 else -1,
                        best_rank=best[e1], rank_v1=v1[e1]['rank'] if e1 in v1 else 0, rank_A=g('ep1_v2A'), rank_B=g('ep1_v2B'), flux=a1['flux'], depth_ep1=a1['depth'],
                        t0_ep1=a1['t0'], ep2_id=-1 if e2 is None else int(e2),
                        ep2_rank=-1 if b is None else b['rank'], ep2_snr=np.nan if b is None else b['snr'],
                        ep2_depth=np.nan if b is None else b['depth']))
    for c in (0, 1):
        axs[-1, c].set_xlabel('hours since first exposure of the epoch')
    fig.suptitle(f'M13 F146: EP1 vetted candidates (v1, A or B) and EP2 counterparts, page {p}/{len(pages)}', y=0.995)
    fig.tight_layout()
    fig.savefig(OUT / f'ep1_finds_p{p:02d}.png', dpi=140); plt.close(fig)
Table(rows=[list(d.values()) for d in log], names=list(log[0])).write(OUT / 'ep1_finds.csv', overwrite=True)
print(f'{len(ids)} EP1 finds, {sum(d["ep2_id"] >= 0 for d in log)} with an EP2 match, '
      f'{sum(d["ep2_rank"] > 0 for d in log)} also EP2 candidates; {len(pages)} pages -> {OUT}')
