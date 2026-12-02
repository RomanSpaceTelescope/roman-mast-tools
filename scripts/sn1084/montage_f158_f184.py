"""F158 + F184 epoch-mosaic montage for a few candidates (note §11), all epochs, plus the L2 light curve.
Cut-outs come from the per-plan epoch mosaics, which share the p01084 sky grid in both filters, so every stamp is aligned
on the sky (unlike averaged L2 stamps, which have the roll of each exposure). Two rows per candidate: F158, F184.
Title of each stamp = S/N of the per-plan change from single L2 exposures (r = 2 px, baseline plans 02-06).
  python scripts/sn1084/montage_f158_f184.py --cids 25190,3131,31660,31594 [--half 20]"""
import argparse, os, sys, numpy as np, pandas as pd
from astropy.io import fits
sys.path.insert(0, os.path.dirname(__file__)); from events import epoch_tile_paths
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 8})
R158 = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/transients'; R184 = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/transients_F184'
ap = argparse.ArgumentParser(); ap.add_argument('--cids', default='25190,3131,31660,31594'); ap.add_argument('--half', type=int, default=20)
ap.add_argument('--out', default='/home/mrizzo/roman-mast-tools/notes/figures/sn1084/real/money_f158_f184.png')
a = ap.parse_args(); H = a.half; cids = [int(c) for c in a.cids.split(',')]
TO_UJY = 1e12 * (0.11 / 206264.806) ** 2; BASE = ['02', '03', '04', '05', '06']; COL = {'F158': '#1f5fa8', 'F184': '#c0392b'}
cd = pd.read_csv(f'{R158}/events/candidates.csv').set_index('cid')
paths = {'F158': epoch_tile_paths(R158), 'F184': epoch_tile_paths(R184)}

# ---- single-L2 light curves (same estimator as l2_points.py --merge)
V = pd.read_csv(f'{R158}/events/vet_l2_exposures.csv', dtype={'plan': str})
V['mjd'] = pd.to_datetime(V.start.str[:23]).map(lambda t: t.to_julian_date() - 2400000.5)
E = {'F158': V, 'F184': pd.read_csv(f'{R184.replace("transients_F184", "transients")}/events/l2_points_F184/exposures.csv', dtype={'plan': str})}
for b in E: E[b]['plan'] = E[b].plan.astype(str).str.zfill(2)
mjd = pd.concat([E[b].groupby('plan').mjd.mean() for b in E], axis=1).mean(axis=1)
T0 = 61314.47; plans = sorted(set(paths['F158']) | set(paths['F184']), key=lambda p: mjd[p])
def per_plan(g):
    base = g[g.plan.isin(BASE)].ap_flux.median()
    g = g.assign(dF=(g.ap_flux - base) * TO_UJY, eF=np.hypot(g.ap_err, 0.03 * abs(base)) * TO_UJY); rows = []
    for p, q in g.groupby('plan'):
        w = 1 / q.eF ** 2; m = (q.dF * w).sum() / w.sum(); e = 1 / np.sqrt(w.sum())
        rows.append(dict(plan=p, mjd=q.mjd.mean(), dF=m, err=max(e, q.dF.std() / np.sqrt(len(q)) if len(q) > 2 else e)))
    return pd.DataFrame(rows).set_index('plan'), g

def cut(band, c, p):
    f = paths[band].get(p, {}).get(c.tile)
    if f is None: return None
    X0, Y0 = int(c.tile[1:3]) * 4096, int(c.tile[4:6]) * 4096; ix, iy = int(round(c.x - X0)), int(round(c.y - Y0))
    with fits.open(f, memmap=True) as h:
        sl = (slice(iy - H, iy + H + 1), slice(ix - H, ix + H + 1)); s = np.array(h[0].data[sl], float); n = np.array(h['NEXP'].data[sl])
    if s.shape != (2 * H + 1,) * 2: return None
    s[n == 0] = np.nan
    return None if not np.isfinite(s).any() else s - np.nanmedian(s)

nP = len(plans); fig = plt.figure(figsize=(1.15 * nP + 6.2, 2.45 * len(cids)))
gs = fig.add_gridspec(2 * len(cids), nP + 2, width_ratios=[1] * nP + [0.35, 5.0], hspace=0.12, wspace=0.05)
for r, cid in enumerate(cids):
    c = cd.loc[cid]; LC = {b: per_plan(E[b][E[b].cid == cid]) for b in E}
    for k, band in enumerate(['F158', 'F184']):
        cuts = {p: cut(band, c, p) for p in plans}; ok = [v for v in cuts.values() if v is not None]
        noise = np.nanmedian([1.4826 * np.nanmedian(np.abs(v - np.nanmedian(v))) for v in ok])
        pk = max(np.nanmax(v[H - 2:H + 3, H - 2:H + 3]) for v in ok)
        for j, p in enumerate(plans):
            A = fig.add_subplot(gs[2 * r + k, j]); A.set_xticks([]); A.set_yticks([])
            for s in A.spines.values(): s.set_color(COL[band])
            if cuts[p] is None:
                A.set_facecolor('#eeeeee'); A.text(.5, .5, f'no {band}\nthis plan', ha='center', va='center', fontsize=6.5, color='#777777', transform=A.transAxes)
            else:
                A.imshow(cuts[p], origin='lower', cmap='gray_r', vmin=-2 * noise, vmax=max(pk, 5 * noise), interpolation='nearest')
                A.add_patch(plt.Circle((H, H), 3.5, fill=False, color=COL[band], lw=.8))
            P = LC[band][0]
            if p in P.index:
                s = P.loc[p].dF / P.loc[p].err
                A.text(.04, .96, f'{s:.0f}σ', transform=A.transAxes, va='top', fontsize=7, color='w',
                       bbox=dict(fc=COL[band] if s >= 3 else '#555555', ec='none', pad=1, alpha=.85))
            if r == 0 and k == 0: A.set_title(f'plan {p}\nday {abs(mjd[p] - T0):.0f}', fontsize=7.5)
            if j == 0: A.set_ylabel(f'#{cid}\n{band}' if k == 0 else band, fontsize=8, color=COL[band])
    A = fig.add_subplot(gs[2 * r:2 * r + 2, nP + 1])
    for band in ['F158', 'F184']:
        P, g = LC[band]
        A.plot(g.mjd - T0, g.dF, '.', color=COL[band], alpha=.2, ms=3)
        A.errorbar(P.mjd - T0, P.dF, P.err, fmt='o-', color=COL[band], ms=5, lw=1.3, capsize=2, label=band)
    A.axhline(0, color='k', lw=.5); A.set_ylabel('ΔF, r = 2 px (μJy)'); A.yaxis.set_label_position('right'); A.yaxis.tick_right()
    A.legend(fontsize=7.5, loc='upper left'); A.text(.98, .04, f'#{cid}  RA {c.ra:.5f} Dec {c.dec:+.5f}', transform=A.transAxes, ha='right', fontsize=7.5)
    if r == len(cids) - 1: A.set_xlabel('days since 2026-10-01')
    else: A.set_xticklabels([])
fig.suptitle('PID 1084: the 4 promising transients in F158 (blue) and F184 (red), epoch-mosaic cut-outs 4.4″ on the same sky grid\n'
             'box = S/N of the per-plan change from single L2 exposures; right: L2 light curves (dots = single exposures)', fontsize=10, y=0.985)
fig.savefig(a.out, dpi=120, bbox_inches='tight'); print(a.out)
