"""Merge the per-tile forced photometry of the 1084 deep mosaics into one 5-band catalogue + summary plots.
Usage: python scripts/phot1084/merge_forced.py FORCED_DIR OUTDIR_FIGS"""
import sys, glob, json, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif'})
D, fig_dir = sys.argv[1:3]
c = pd.concat([pd.read_parquet(p).assign(tile=p.split('_')[-1][:-8]) for p in sorted(glob.glob(f'{D}/forced_x*.parquet'))],
              ignore_index=True)
c.insert(0, 'id', np.arange(1, len(c) + 1))
B = ['f087', 'f106', 'f129', 'f158', 'f184']
c['n_bands_cov'] = sum((c[f'nexp_{b}'] > 0).astype(int) for b in B)
c['n_bands_det'] = sum((c[f'snr_{b}_r5'] > 3).astype(int) for b in B)
c.to_parquet(f'{D}/deep1deg2_forced_5band.parquet', index=False)
st = dict(n=len(c), n_point=int((c.det_class == 'point').sum()), n_ext=int((c.det_class == 'extended').sum()),
          all5_covered=int((c.n_bands_cov == 5).sum()), all5_det3sig=int((c.n_bands_det == 5).sum()))
for b in B:
    st[f'det3_{b}_frac_of_covered'] = float(((c[f'snr_{b}_r5'] > 3) & (c[f'nexp_{b}'] > 0)).sum() / max(1, (c[f'nexp_{b}'] > 0).sum()))
print(json.dumps(st, indent=1)); json.dump(st, open(f'{D}/deep1deg2_forced_5band_summary.json', 'w'), indent=1)

good = c.bs_flag.isna() & (c.n_bands_cov == 5)
pt = good & (c.det_class == 'point'); ex = good & (c.det_class == 'extended')
fig, ax = plt.subplots(1, 3, figsize=(18, 5.5))
# (a) CMD of point sources, total mags
s = pt & (c.snr_f106_r5 > 10) & (c.snr_f158_r5 > 10)
ax[0].hexbin(c.mag_f106_tot[s] - c.mag_f158_tot[s], c.mag_f158_tot[s], gridsize=120, bins='log', cmap='Greys',
             extent=(-0.8, 1.5, 17, 27.5))
ax[0].set(xlabel='F106 − F158 (total, STPSF apcorr)', ylabel='F158 (total)', title=f'point sources, 5 bands covered (N={s.sum()})')
ax[0].invert_yaxis()
# (b) colour-colour from 0.55" apertures (colours need no apcorr when PSFs are similar; galaxies OK)
def col(b1, b2): return -2.5 * np.log10(c[f'flux_{b1}_r5'] / c[f'flux_{b2}_r5'])
for sel, cl, lab in ((ex & (c.snr_f087_r5 > 10) & (c.snr_f184_r5 > 10), 'C0', 'extended'),
                     (pt & (c.snr_f087_r5 > 10) & (c.snr_f184_r5 > 10), 'C3', 'point')):
    ax[1].scatter(col('f129', 'f184')[sel], col('f087', 'f106')[sel], s=1, alpha=0.25, c=cl, label=f'{lab} (N={sel.sum()})', rasterized=True)
ax[1].set(xlabel='F129 − F184 (r = 0.55″)', ylabel='F087 − F106 (r = 0.55″)', xlim=(-0.8, 1.2), ylim=(-0.8, 1.5),
          title='colour–colour, SNR > 10 in F087 and F184'); ax[1].legend(markerscale=8)
# (c) counts per band vs r5 magnitude, all sources covered in that band, area-normalised is §depth work
mb = np.arange(18, 30.01, 0.25)
for b, cl in zip(B, ['C4', 'C0', 'C2', 'C1', 'C3']):
    m = c[f'mag_{b}_r5'][(c[f'nexp_{b}'] > 0) & (c[f'snr_{b}_r5'] > 5)]
    h, _ = np.histogram(m, mb); ax[2].step(mb[:-1], h, where='post', c=cl, label=b.upper())
ax[2].set(yscale='log', xlabel='r = 0.55″ aperture mag (AB), SNR > 5', ylabel='sources / 0.25 mag',
          title='forced detections per band (F158-selected)'); ax[2].legend()
fig.tight_layout(); fig.savefig(f'{fig_dir}/forced_5band_summary.png', dpi=140)
