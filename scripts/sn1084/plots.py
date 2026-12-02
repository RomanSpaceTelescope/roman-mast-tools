#!/usr/bin/env python
"""Stage D of the 1084 transient search: figures (login node, seconds; or SLURM for many tiles).

  snr_hist.png       positive vs negative SNR tail, before/after the artefact cuts (the false-alarm test)
  completeness.png   injected-source recovery vs AB mag, per epoch, with the 5-sigma limits
  epochs.png         epoch timeline: MJD, exposures, 5-sigma depth
  skymap.png         candidates on the deep F158 mosaic
  gallery_<k>.png    per candidate: epoch | reference | difference stamps + light curve

  python scripts/sn1084/plots.py [--root ROOT] [--out notes/figures/sn1084] [--ngal 24]
"""
import argparse, glob, json, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
import sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from events import clean_mask
from shape import shape

plt.rcParams.update({'font.family': 'serif', 'font.size': 10, 'mathtext.fontset': 'dejavuserif'})
ROOT = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/transients'
DEEP = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/mosaics_selfcal/filter_F158_n185/F158_figure_bin24.npz'
SIZE_PSF = 1.68   # px; overwritten from events/summary.json when present
CLS_COL = {'transient': '#d62728', 'variable_point': '#1f77b4', 'single_epoch': '#7f7f7f'}


def snr_hist(root, out):
    det = sorted(glob.glob(f'{root}/diff/detect/x??y??.npz'))
    s_all = np.concatenate([np.load(f)['snr'] for f in det if len(np.load(f)['snr'])])
    dc = pd.read_csv(f'{root}/events/detections_clean.csv')
    s_cl = dc.snr[dc.clean == 1].values
    bins = np.linspace(4.5, 30, 60)
    fig, ax = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
    for a, s, t in [(ax[0], s_all, 'all local extrema'), (ax[1], s_cl, 'after artefact cuts (SNR ≥ 5)')]:
        a.hist(s[s > 0], bins, histtype='step', lw=1.8, color='#d62728', label='positive (brightened)')
        a.hist(-s[s < 0], bins, histtype='step', lw=1.8, color='#1f77b4', label='negative (faded), mirrored')
        a.set_yscale('log'); a.set_xlabel('|SNR| in difference image'); a.set_title(t)
        a.axvline(6, color='k', ls=':', lw=1)
    ax[0].set_ylabel('detections'); ax[0].legend(frameon=False)
    fig.suptitle('1084 F158: pure noise gives equal positive and negative tails; transients make the red excess')
    fig.tight_layout(); fig.savefig(f'{out}/snr_hist.png', dpi=150); plt.close(fig)


def completeness(root, out):
    global SIZE_PSF
    if os.path.exists(f'{root}/events/summary.json'):
        SIZE_PSF = json.load(open(f'{root}/events/summary.json'))['size_psf']
    inj = sorted(glob.glob(f'{root}/diff/inject/x??y??.npz'))
    if not inj:
        return
    rows = []
    for f in inj:
        z = np.load(f); z = {k: z[k] for k in z.files}
        if not len(z['truth']):
            continue
        si = np.full(len(z['snr']), -1); si[z['has_stamp']] = np.arange(z['has_stamp'].sum())
        el, sh = np.full(len(si), np.nan), np.full(len(si), np.nan)
        for i in np.nonzero((si >= 0) & (z['snr'] >= 5))[0]:
            el[i], sh[i] = shape(z['stamps'][si[i]][2].astype(float))
        z['elong'], z['sharp'] = el, sh
        for p in np.unique(z['truth_plan']):
            t = z['truth'][z['truth_plan'] == p]
            sel = (np.array([str(q).zfill(2) for q in z['plan']]) == str(p).zfill(2)) & (z['snr'] >= 5) \
                if len(z['snr']) else np.zeros(0, bool)
            if sel.sum():
                d, _ = cKDTree(np.c_[z['x'][sel], z['y'][sel]]).query(t[:, :2])
                j = np.nonzero(sel)[0][_]
                cl = clean_mask({k: z[k][j] for k in ('nexp', 'mask_frac', 'dipole', 'size', 'ref_over_diff', 'elong', 'sharp')}, SIZE_PSF)
            else:
                d = np.full(len(t), np.inf); cl = np.zeros(len(t), bool)
            rows += [(str(p).zfill(2), m, dd < 1.5, (dd < 1.5) & c) for m, dd, c in zip(t[:, 2], d, cl)]
    df = pd.DataFrame(rows, columns=['plan', 'mag', 'rec', 'rec_clean'])
    df.to_csv(f'{root}/events/completeness.csv', index=False)
    bins = np.arange(23, 29.6, 0.25); mc = 0.5 * (bins[1:] + bins[:-1])
    fig, ax = plt.subplots(figsize=(7, 4.5))
    cmap = plt.get_cmap('viridis')
    plans = sorted(df.plan.unique())
    m50 = {}
    for i, p in enumerate(plans):
        d = df[df.plan == p]
        h = d.groupby(pd.cut(d.mag, bins), observed=False).rec.mean().values
        hc = d.groupby(pd.cut(d.mag, bins), observed=False).rec_clean.mean().values
        col = cmap(i / max(len(plans) - 1, 1))
        ax.plot(mc, h, color=col, lw=1.0, ls='--')
        ax.plot(mc, hc, color=col, lw=1.8, label=f'plan {p}')
        h = hc
        ok = np.nonzero(h < 0.5)[0]
        m50[p] = float(mc[ok[0]]) if len(ok) else np.nan
    ax.axhline(0.5, color='k', ls=':', lw=1)
    ax.set_xlabel('injected AB magnitude (F158)'); ax.set_ylabel('recovered at SNR ≥ 5 (r < 1.5 px)')
    ax.set_title('Injected point sources recovered\n(solid: after artefact cuts, dashed: before cuts)')
    ax.legend(frameon=False, ncol=2, fontsize=8); fig.tight_layout()
    fig.savefig(f'{out}/completeness.png', dpi=150); plt.close(fig)
    json.dump(m50, open(f'{root}/events/m50.json', 'w'), indent=1)


def epochs(root, out):
    metas = [json.load(open(f)) for f in glob.glob(f'{root}/diff/detect/x??y??.json')]
    rec = {}
    for m in metas:
        for p, e in m.get('epochs', {}).items():
            rec.setdefault(p, {'mjd': e['mjd'], 'lim': [], 'npix': 0})
            rec[p]['lim'].append(e['lim5_mag']); rec[p]['npix'] += e['npix']
    if not rec:
        return
    fig, ax = plt.subplots(figsize=(7, 3.6))
    t0 = min(r['mjd'] for r in rec.values())
    for p, r in sorted(rec.items()):
        lim = np.median(r['lim'])
        area = r['npix'] * (0.110 / 60) ** 2
        ax.scatter(r['mjd'] - t0, lim, s=20 + area / 5, color='#2c7fb8', zorder=3)
        ax.annotate(f'plan {p}\n{area:.0f} arcmin²', (r['mjd'] - t0, lim), xytext=(4, 6),
                    textcoords='offset points', fontsize=7)
    ax.invert_yaxis(); ax.set_xlabel('days since 2026-10-01 (first F158 epoch)')
    ax.set_ylabel('median 5σ point-source depth\nin the difference (AB)')
    ax.set_title('1084 F158 epochs used for the transient search')
    fig.tight_layout(); fig.savefig(f'{out}/epochs.png', dpi=150); plt.close(fig)


def skymap(root, out):
    cd = pd.read_csv(f'{root}/events/candidates.csv')
    z = np.load(DEEP, allow_pickle=True)
    img = z[[k for k in z.files if z[k].ndim == 2][0]]
    blk = int(z['block']) if 'block' in z.files else 24
    fig, ax = plt.subplots(figsize=(10, 7.6))
    v = np.nanpercentile(img, [5, 99.5])
    ax.imshow(np.arcsinh((img - v[0]) / (0.02 * (v[1] - v[0]))), origin='lower', cmap='gray_r')
    for k, col in CLS_COL.items():
        s = cd[cd['class'] == k]
        ax.scatter(s.x / blk, s.y / blk, s=18 if k == 'single_epoch' else 40, facecolor='none',
                   edgecolor=col, lw=1.2, label=f'{k} ({len(s)})')
    ax.legend(loc='upper right', frameon=True, fontsize=9)
    ax.set_xlabel('mosaic x (24-px bins)'); ax.set_ylabel('mosaic y (24-px bins)')
    ax.set_title('1084 F158 transient candidates on the 185-exposure mosaic')
    fig.tight_layout(); fig.savefig(f'{out}/skymap.png', dpi=150); plt.close(fig)


def gallery(root, out, n):
    cd = pd.read_csv(f'{root}/events/candidates.csv')
    lc = pd.read_csv(f'{root}/events/lightcurves.csv')
    st = np.load(f'{root}/events/stamps.npz')
    sidx = {c: i for i, c in enumerate(st['cid'])}
    order = pd.concat([cd[cd['class'] == 'transient'], cd[cd['class'] == 'variable_point'],
                       cd[cd['class'] == 'single_epoch']]).head(n)
    per = 6
    t0 = lc.mjd.min() if len(lc) else 0
    for g in range(0, len(order), per):
        sub = order.iloc[g:g + per]
        fig, axes = plt.subplots(len(sub), 4, figsize=(11, 2.3 * len(sub)),
                                 gridspec_kw={'width_ratios': [1, 1, 1, 2.2]}, squeeze=False)
        for r, (_, c) in enumerate(sub.iterrows()):
            s = st['stamps'][sidx[c.cid]].astype(float) if c.stamp_idx >= 0 else np.zeros((3, 21, 21))
            lim = np.nanpercentile(np.abs(s[2]), 99.5) or 1
            ref_lo, ref_hi = np.nanpercentile(s[1], [5, 99.7])
            for j, (im, t) in enumerate([(s[0], f'plan {c.peak_plan:02d}' if isinstance(c.peak_plan, (int, np.integer)) else f'plan {c.peak_plan}'),
                                         (s[1], 'reference'), (s[2], 'difference')]):
                a = axes[r, j]
                if j < 2:
                    a.imshow(im, origin='lower', cmap='gray_r', vmin=ref_lo, vmax=ref_hi)
                else:
                    a.imshow(im, origin='lower', cmap='RdBu_r', vmin=-lim, vmax=lim)
                a.set_xticks([]); a.set_yticks([]); a.set_title(t, fontsize=8)
            axes[r, 0].set_ylabel(f'#{c.cid} {c["class"]}\nSNR {c.peak_snr:.1f}', fontsize=8,
                                  color=CLS_COL.get(c['class'], 'k'))
            a = axes[r, 3]; l = lc[lc.cid == c.cid].sort_values('mjd')
            a.errorbar(l.mjd - t0, l.dflux / l.dflux.abs().max() if len(l) else [], yerr=l.dflux_err / l.dflux.abs().max() if len(l) else [],
                       fmt='o-', ms=4, color=CLS_COL.get(c['class'], 'k'), lw=1)
            a.axhline(0, color='k', lw=0.6)
            a.set_title(f'RA {c.ra:.5f}  Dec {c.dec:+.5f}   peak {c.peak_mag:.1f} AB', fontsize=8)
            a.set_ylabel('ΔF / max', fontsize=8)
            if r == len(sub) - 1:
                a.set_xlabel('days since first epoch')
        fig.tight_layout(); fig.savefig(f'{out}/gallery_{g // per:02d}.png', dpi=130); plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--root', default=ROOT)
    ap.add_argument('--out', default='notes/figures/sn1084')
    ap.add_argument('--ngal', type=int, default=24)
    ap.add_argument('--only', nargs='*')
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    for name, fn in [('epochs', lambda: epochs(a.root, a.out)), ('completeness', lambda: completeness(a.root, a.out)),
                     ('snr_hist', lambda: snr_hist(a.root, a.out)), ('skymap', lambda: skymap(a.root, a.out)),
                     ('gallery', lambda: gallery(a.root, a.out, a.ngal))]:
        if a.only and name not in a.only:
            continue
        try:
            fn(); print('wrote', name)
        except Exception as ex:   # keep going: some stages may not have run yet
            print(f'{name}: skipped ({ex!r})')


if __name__ == '__main__':
    main()
