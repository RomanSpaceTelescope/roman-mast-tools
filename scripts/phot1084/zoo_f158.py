"""F158 extended-source counts with pictures (roman-zoo) for the 1084 deep mosaic.

roman-phot --mosaic-dir writes no zoo (the image mosaic is off in that mode). This script rebuilds roman-phot's per-tile
result dicts (full_image = the tile's SCI as a memmap, tables from the finished CSVs in tile pixels) and calls the existing
zoo code (roman_zoo_label.zoo_tiles / write_zoo_html, roman_phot.extended_zoo_stamps / make_extended_zoo_png).
Outputs in OUT:
  zoo/F158_deep_zoo.html        labelling page (brightest --html-max extended sources + screened + borderline points)
  zoo/F158_deep_extended_zoo_pNN.png   PNG pages (brightest --png-max)
  counts_f158_extended.csv      counts per 0.5 mag per deg² (all area, and NEXP >= --deep-nexp)
  money_f158_extended_counts.png  counts + example stamps per 1-mag bin
Usage: python scripts/phot1084/zoo_f158.py MOSAIC_DIR PHOT_DIR OUT [--html-max 5000] [--png-max 2000] [--deep-nexp 100]"""
import sys, os, argparse, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.table import Table
import roman_phot as rp, roman_zoo_label as rz
plt.rcParams.update({'font.family': 'serif'})
ap = argparse.ArgumentParser(); ap.add_argument('mosaic'); ap.add_argument('phot'); ap.add_argument('out')
ap.add_argument('--html-max', type=int, default=5000); ap.add_argument('--png-max', type=int, default=2000)
ap.add_argument('--deep-nexp', type=int, default=100); ap.add_argument('--label', default='filter_F158_n213')
a = ap.parse_args(); os.makedirs(f'{a.out}/zoo', exist_ok=True)
P = f'{a.phot}/{a.label}_'
ext = pd.read_csv(P + 'extended_sources.csv'); art = pd.read_csv(P + 'artifacts.csv')
pts = pd.read_csv(P + 'point_sources.csv')
tiles = rp.mosaic_tiles(a.mosaic)
results = []; area_all = area_deep = 0.0
hidden = ('edge', 'multi', 'fragment', 'on_spike')
for k, (name, path, hdr) in enumerate(tiles):
    h = fits.open(path, memmap=True)
    img = h[0].data; nexp = h['NEXP'].data
    pix_sr = rp._mosaic_pixel_area(hdr); pix_deg2 = pix_sr * (180 / np.pi) ** 2
    ne = np.asarray(nexp)
    area_all += (ne > 0).sum() * pix_deg2; area_deep += (ne >= a.deep_nexp).sum() * pix_deg2
    x0, y0 = int(hdr['MOSX0']), int(hdr['MOSY0'])
    def tab(df, xc, yc):
        d = df[df.tile == name].copy()
        if xc in d: d[xc] = d.x_mosaic - x0; d[yc] = d.y_mosaic - y0
        d = d.drop(columns=[c for c in d.columns if d[c].dtype == object and c not in ('ext_flag', 'psf_flag', 'bs_flag', 'class', 'detected_in', 'tile', 'filter', 'detector')])
        for c in ('ext_flag', 'psf_flag', 'bs_flag'):
            if c in d: d[c] = d[c].fillna('').astype(str)
        return Table.from_pandas(d)
    results.append(dict(sca=k + 1, full_image=img, ext_table=tab(ext, 'x_centroid', 'y_centroid'),
                        artifact_table=tab(art, 'x_centroid', 'y_centroid'), point_table=tab(pts, 'x', 'y')))
print(f'area: all {area_all:.3f} deg², NEXP >= {a.deep_nexp}: {area_deep:.3f} deg²', flush=True)

# --- counts ----------------------------------------------------------------
e = ext.copy(); e['ext_flag'] = e.ext_flag.fillna('').astype(str)
clean = ~e.ext_flag.isin(hidden) & e.bs_flag.isna() & np.isfinite(e.mag_ab)
mb = np.arange(17, 29.01, 0.5); mc = 0.5 * (mb[1:] + mb[:-1])
n_all, _ = np.histogram(e.mag_ab[clean], mb)
n_deep, _ = np.histogram(e.mag_ab[clean & (e.nexp >= a.deep_nexp)], mb)
cnt = pd.DataFrame(dict(mag_lo=mb[:-1], mag_hi=mb[1:], n_all=n_all, n_deep=n_deep,
                        per_deg2_per_mag_all=n_all / area_all / 0.5, per_deg2_per_mag_deep=n_deep / max(area_deep, 1e-9) / 0.5,
                        err_all=np.sqrt(n_all) / area_all / 0.5, err_deep=np.sqrt(n_deep) / max(area_deep, 1e-9) / 0.5))
cnt.to_csv(f'{a.out}/counts_f158_extended.csv', index=False); print(cnt.to_string(index=False), flush=True)
print('clean extended:', int(clean.sum()), 'of', len(e), flush=True)

# --- zoo (existing code) ---------------------------------------------------
tabs = rz.zoo_tiles(results, max_extended=a.html_max)
rz.write_zoo_html(tabs, f'{a.out}/zoo/F158_deep_zoo.html', exp_label='01084_deep1deg2_F158',
                  title=f'PID 1084 deep 1 deg², F158 (213 exp), brightest {a.html_max} extended')
zoo = rp.extended_zoo_stamps(results)
print('zoo stamps (clean):', len(zoo), flush=True)
per = 400; top = zoo[:a.png_max]; npg = int(np.ceil(len(top) / per))
for k in range(npg):
    rp.make_extended_zoo_png(top[k * per:(k + 1) * per], f'{a.out}/zoo/F158_deep_extended_zoo_p{k + 1:02d}.png',
                             title='PID 1084 deep F158', page=k + 1, n_pages=npg, n_total=len(zoo))

# --- money plot: counts + example stamps per 1-mag bin ---------------------
rng = np.random.default_rng(1084)
bins = [(19, 20), (20, 21), (21, 22), (22, 23), (23, 24), (24, 25), (25, 26), (26, 27)]
ncol = 10
fig = plt.figure(figsize=(17, 11))
gs = fig.add_gridspec(len(bins), ncol + 7, wspace=0.05, hspace=0.12)
ax = fig.add_subplot(gs[:, :6])
ok = cnt.n_all > 0
ax.errorbar(mc[ok], cnt.per_deg2_per_mag_all[ok], cnt.err_all[ok], fmt='o-', c='k', ms=4, label=f'all ({area_all:.2f} deg²)')
okd = cnt.n_deep > 0
ax.errorbar(mc[okd], cnt.per_deg2_per_mag_deep[okd], cnt.err_deep[okd], fmt='s--', c='C3', ms=4,
            label=f'NEXP ≥ {a.deep_nexp} ({area_deep:.2f} deg²)')
ax.set(yscale='log', xlabel='F158 Kron magnitude (AB)', ylabel='extended sources deg⁻² mag⁻¹', xlim=(18, 28.5),
       title='PID 1084 deep F158: extended-source counts\n(roman-phot extended class, zoo-hidden flags and bright-star rows removed;\nnot completeness-corrected)')
ax.legend(loc='lower right'); ax.grid(alpha=0.3, which='both')
mags = np.array([z['mag'] for z in zoo])
for i, (lo, hi) in enumerate(bins):
    idx = np.flatnonzero((mags >= lo) & (mags < hi))
    pick = rng.choice(idx, min(ncol, len(idx)), replace=False) if len(idx) else []
    for j in range(ncol):
        s = fig.add_subplot(gs[i, 7 + j]); s.set_xticks([]); s.set_yticks([])
        if j < len(pick):
            z = zoo[pick[j]]; s.imshow(rp.zoo_stretch(z['img'], z.get('peak', np.nan)), origin='lower', cmap='magma')
        if j == 0: s.set_ylabel(f'{lo}–{hi}\nN={len(idx)}', fontsize=9, rotation=0, ha='right', va='center')
fig.savefig(f'{a.out}/money_f158_extended_counts.png', dpi=140, bbox_inches='tight')
print('done', flush=True)
