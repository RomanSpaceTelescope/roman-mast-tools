"""Bottom-row profiles (detector y 0-400) of SCA 2 and 3 in every F158 input:
median over x of source-masked data, in % of that SCA's sky. Is the dark band
in every exposure (static) or only some (time-variable)? Also the selfcal pattern."""
import sys, csv, os
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from astropy.io import fits
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
inputs_csv, l2dir, patdir, out = sys.argv[1:5]
BAD = 1 | 8 | 512 | 1024 | 2048 | 4096
rows = [r for r in csv.DictReader(open(inputs_csv)) if int(r['in_sca']) in (2, 3)]


def one(r):
    import roman_datamodels as rdm
    v, e, s = r['visit_id'], int(r['exposure']), int(r['in_sca'])
    f = f"{l2dir}/r{v}_{e:04d}_wfi{s:02d}_f158_cal.asdf"
    with rdm.open(f) as dm:
        d = np.asarray(dm.data[:400], dtype=np.float32); q = np.asarray(dm.dq[:400])
        mid = np.asarray(dm.data[1500:2500:4, ::4], dtype=np.float32)
        t = str(dm.meta.exposure.start_time)
    sky = float(np.nanmedian(mid))
    d[(q & BAD) != 0] = np.nan
    d[np.abs(d - sky) > 0.3 * sky] = np.nan          # sources out
    prof = np.nanmedian(d[:, 100:3988], axis=1)
    return dict(visit=v, exp=e, sca=s, t=t, sky=sky), (prof - sky) / sky * 100


with ProcessPoolExecutor(int(os.environ.get('SLURM_CPUS_PER_TASK', 8))) as ex:
    res = list(ex.map(one, rows, chunksize=4))
np.savez(f'{out}/sca23_bottom_rows.npz', meta=[m for m, _ in res], prof=np.array([p for _, p in res]))
fig, ax = plt.subplots(2, 2, figsize=(13, 8), constrained_layout=True)
for j, (s, band) in enumerate([(2, (75, 100)), (3, (255, 285))]):
    P = np.array([p for m, p in res if m['sca'] == s]); M = [m for m, p in res if m['sca'] == s]
    depth = np.nanmedian(P[:, band[0]:band[1]], 1) - np.nanmedian(np.c_[P[:, band[0]-40:band[0]-15], P[:, band[1]+15:band[1]+40]], 1)
    o = np.argsort(depth)
    im = ax[0, j].imshow(P[o], aspect='auto', cmap='RdBu_r', vmin=-5, vmax=5, origin='lower')
    ax[0, j].axvspan(*band, color='k', alpha=0.08)
    ax[0, j].set_title(f'WFI{s:02d}: bottom-row profile per input (sorted by band depth), % of sky')
    ax[0, j].set_xlabel('detector y (px)'); ax[0, j].set_ylabel('input (sorted)')
    pf = f'{patdir}/pattern_sca{s:02d}.fits'
    if os.path.exists(pf):
        pat = fits.getdata(pf)[:400, 100:3988]
        ax[1, j].plot(np.nanmedian(pat, 1) / np.median([m['sky'] for m in M]) * 100, 'k', lw=1.2, label='selfcal pattern (strong)')
    ax[1, j].plot(np.nanmedian(P, 0), 'C0', label='median input')
    ax[1, j].plot(np.nanmedian(P[o[:max(3, len(o)//20)]], 0), 'C3', label='darkest 5 % of inputs')
    ax[1, j].set_ylim(-8, 3); ax[1, j].set_xlabel('detector y (px)'); ax[1, j].set_ylabel('% of sky'); ax[1, j].legend()
    print(f'SCA {s}: {len(P)} inputs; band depth % of sky: median {np.median(depth):.2f}, '
          f'p5 {np.percentile(depth,5):.2f}, p95 {np.percentile(depth,95):.2f}; n < -2 %: {(depth < -2).sum()}')
    with open(f'{out}/sca{s:02d}_band_depth.csv', 'w') as fh:
        w = csv.writer(fh); w.writerow(['visit', 'exp', 'start', 'sky', 'depth_pct'])
        for i in o:
            w.writerow([M[i]['visit'], M[i]['exp'], M[i]['t'], f"{M[i]['sky']:.4f}", f'{depth[i]:.2f}'])
fig.colorbar(im, ax=ax[0, :], shrink=0.8, label='% of sky')
fig.savefig(f'{out}/sca23_bottom_rows.png', dpi=100)
