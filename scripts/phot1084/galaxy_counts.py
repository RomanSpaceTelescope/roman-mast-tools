"""F158 galaxy number counts of the 1084 deep mosaic, from point + extended detections, stars removed by colour.

Why not the extended class alone: roman-phot's point/extended split depends on depth (shallow tiles call ~90 % of 22-24 mag
sources extended, deep tiles ~30 %), so faint galaxies sit in the point list (notes/phot1084_deep_2026-12-11.md §7c).
Inputs: the merged forced catalogue (F158-selected, 5 bands, 0.55" aperture fluxes) and the F158 mosaic tiles (NEXP for area).
  magnitude : extended: Kron; point: 1.1" aperture × STPSF correction (one galaxy magnitude for both classes)
  star      : det_class == point, SNR(1.1") > 20, r10/r3 flux ratio < CONC_MAX × STPSF's, and F129 − F184 < STAR_COL where measured
  regions   : F158 NEXP 5–20, 20–60, >= 60 (area from the NEXP planes, exact); a shallower region dropping below a deeper one
              marks its incompleteness
Writes counts CSV + money plot (counts, star counts, galaxy stamps per 1-mag bin).
Usage: python scripts/phot1084/galaxy_counts.py FORCED_PARQUET F158_MOSAIC_DIR OUTDIR"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
import roman_phot as rp
plt.rcParams.update({'font.family': 'serif'})
cat_path, mosdir, out = sys.argv[1:4]; os.makedirs(out, exist_ok=True)
STAR_COL = 0.25
CONC_MAX = 1.10          # star: r10/r3 flux ratio within 10 % of STPSF's (stars 1.00, compact galaxies 1.3-2.3)
REG = [(5, 20), (20, 60), (60, 10000)]
c = pd.read_parquet(cat_path)
col = -2.5 * np.log10(c.flux_f129_r5 / c.flux_f184_r5)
good_col = (c.snr_f129_r5 > 10) & (c.snr_f184_r5 > 10)
# Concentration: flux(1.1")/flux(0.33") is 1.14 for stars (STPSF 1.106/1.256 inverse) and 1.5-2.6 for compact galaxies
conc = c.flux_f158_r10 / c.flux_f158_r3
conc_star = c.apcorr_f158_r3 / c.apcorr_f158_r10        # the STPSF value for a point source
snr10 = c.flux_f158_r10 / c.flux_f158_r10_err
c['conc_ratio'] = conc / conc_star
c['is_star'] = ((c.det_class == 'point') & (snr10 > 20) & (c.conc_ratio < CONC_MAX)
                & (~good_col | (col < STAR_COL)))
# One magnitude for every galaxy: Kron for extended rows; 1.1" aperture × its (small) STPSF correction for compact rows
# (the point-source total from 0.33" is too faint for a resolved galaxy, and 55-60 % of deep-region galaxies are 'point')
with np.errstate(divide='ignore', invalid='ignore'):
    m10 = -2.5 * np.log10(c.flux_f158_r10 * c.apcorr_f158_r10) + 23.9
c['mag'] = np.where(c.det_class == 'extended', c.mag_f158_det, m10)
# exact area per NEXP region from the tile NEXP planes
tiles = rp.mosaic_tiles(mosdir); area = np.zeros(len(REG)); cache = {}
for name, path, hdr in tiles:
    with fits.open(path, memmap=True) as h:
        ne = np.asarray(h['NEXP'].data)
        pix_deg2 = rp._mosaic_pixel_area(hdr) * (180 / np.pi) ** 2
        for i, (lo, hi) in enumerate(REG):
            area[i] += ((ne >= lo) & (ne < hi)).sum() * pix_deg2
        cache[name] = path
print('areas (deg²):', dict(zip([f'{lo}-{hi}' for lo, hi in REG], area.round(4))), flush=True)
mb = np.arange(16, 29.51, 0.5); mc = 0.5 * (mb[1:] + mb[:-1])
rows = []
for i, (lo, hi) in enumerate(REG):
    r = c[(c.nexp_f158 >= lo) & (c.nexp_f158 < hi)]
    ng, _ = np.histogram(r.mag[~r.is_star], mb); ns, _ = np.histogram(r.mag[r.is_star], mb)
    ngp, _ = np.histogram(r.mag[~r.is_star & (r.det_class == 'point')], mb)
    for k in range(len(mc)):
        rows.append(dict(region=f'{lo}-{hi}', area_deg2=area[i], mag_lo=mb[k], mag_hi=mb[k + 1], n_gal=ng[k], n_gal_pointclass=ngp[k],
                         n_star=ns[k], gal_per_deg2_mag=ng[k] / area[i] / 0.5, gal_err=np.sqrt(ng[k]) / area[i] / 0.5,
                         star_per_deg2_mag=ns[k] / area[i] / 0.5, star_err=np.sqrt(ns[k]) / area[i] / 0.5))
T = pd.DataFrame(rows); T.to_csv(f'{out}/galaxy_counts_f158.csv', index=False)
print(T.pivot(index='mag_lo', columns='region', values='gal_per_deg2_mag').round(0).to_string(), flush=True)
print('point-class fraction of galaxies (deepest region):', flush=True)
d = T[T.region == REG[-1] and True or T.region == f'{REG[-1][0]}-{REG[-1][1]}'] if False else T[T.region == f'{REG[-1][0]}-{REG[-1][1]}']
print((d.set_index('mag_lo').n_gal_pointclass / d.set_index('mag_lo').n_gal.replace(0, np.nan)).round(2).to_string(), flush=True)

# ---- money plot ----
fig = plt.figure(figsize=(18, 11)); ncol = 9
bins = [(19, 20), (20, 21), (21, 22), (22, 23), (23, 24), (24, 25), (25, 26), (26, 27), (27, 28)]
gs = fig.add_gridspec(len(bins), ncol + 7, wspace=0.05, hspace=0.1)
ax = fig.add_subplot(gs[:, :6])
sty = {'5-20': ('C0', 'o'), '20-60': ('C2', 's'), '60-10000': ('k', 'D')}
for reg, g in T.groupby('region', sort=False):
    cl, mk = sty[reg]; ok = g.n_gal > 0; lab = f'NEXP {reg.replace("-10000", "+")}: {g.area_deg2.iloc[0]:.2f} deg²'
    ax.errorbar(0.5 * (g.mag_lo + g.mag_hi)[ok], g.gal_per_deg2_mag[ok], g.gal_err[ok], fmt=mk + '-', c=cl, ms=4, label=f'galaxies, {lab}')
    oks = g.n_star > 0
    ax.errorbar(0.5 * (g.mag_lo + g.mag_hi)[oks], g.star_per_deg2_mag[oks], g.star_err[oks], fmt=mk + ':', c=cl, ms=3, alpha=0.6, mfc='none',
                label=f'stars (colour), {reg.replace("-10000", "+")}')
ax.set(yscale='log', xlim=(17, 29), ylim=(10, 3e5), xlabel='F158 (AB; Kron for extended, 1.1\" aperture + STPSF for compact)',
       ylabel='N deg⁻² (0.5 mag)⁻¹',
       title='PID 1084 deep F158: galaxy number counts\n(point + extended detections, stars removed by concentration + F129 − F184;\nnot completeness-corrected)')
ax.grid(alpha=0.3, which='both'); ax.legend(fontsize=7.5, loc='upper left')
# stamps: random galaxies (any roman-phot class) in the deepest region, per bin
rng = np.random.default_rng(1084)
deep = c[(c.nexp_f158 >= REG[-1][0]) & ~c.is_star & c.bs_flag.isna()]
opened = {}
for i, (lo, hi) in enumerate(bins):
    q = deep[(deep.mag >= lo) & (deep.mag < hi)]
    pick = q.iloc[rng.choice(len(q), min(ncol, len(q)), replace=False)] if len(q) else q
    for j in range(ncol):
        s = fig.add_subplot(gs[i, 7 + j]); s.set_xticks([]); s.set_yticks([])
        if j < len(pick):
            r = pick.iloc[j]
            if r.tile not in opened: opened[r.tile] = fits.open(cache[r.tile], memmap=True)
            h = opened[r.tile]; x = r.x_mosaic - h[0].header['MOSX0']; y = r.y_mosaic - h[0].header['MOSY0']
            a = float(r.semimajor_axis) if np.isfinite(r.get('semimajor_axis', np.nan)) else 2.0
            cut = rp.zoo_cut(h[0].data, x, y, a)
            if cut is not None:
                s.imshow(rp.zoo_stretch(cut[0], cut[2]), origin='lower', cmap='magma')
            for sp in s.spines.values(): sp.set_color('C1' if r.det_class == 'point' else '0.3'); sp.set_linewidth(1.5)
        if j == 0: s.set_ylabel(f'{lo}–{hi}\nN={len(q)}', fontsize=9, rotation=0, ha='right', va='center')
fig.text(0.62, 0.075, 'random galaxies, NEXP ≥ 60; orange frame = roman-phot called it a point source', fontsize=9)
fig.savefig(f'{out}/money_f158_galaxy_counts.png', dpi=140, bbox_inches='tight'); print('done', flush=True)
