"""Roman-only (F087 F106 F129 F158 F184) photometric redshifts of the 1084 deep-field galaxies with eazy-py.

Sample = the galaxies of galaxy_counts.py (point + extended, stars removed by concentration + colour), covered in all
5 bands, F158 SNR(r5) > MIN_SNR. Fluxes = the 0.55" (r = 5 px) forced apertures × each band's STPSF r5 correction
(evens out the PSF differences between bands for compact galaxies), rescaled to the galaxy's total F158 (Kron or 1.1"
aperture, as in the counts). Errors = forced errors (ERR × correlated-noise ratio) ⊕ the band's ap_corr systematic,
plus eazy's sys_err = 0.05 (the epoch-to-epoch jumps, notes §7e). Filters = STPSF system throughput averaged over the
18 SCAs (a mosaic mixes them). Templates fsps_QSF_12_v3, F160W TAO magnitude prior on F158, z = 0.01–8.
Writes photoz_roman.parquet (id, mag, z_phot = z_ml, z_160/z_840 [16/84 %], odds-like width, chi2) + figures.
Usage: python scripts/phot1084/photoz_roman.py FORCED_PARQUET WORKDIR OUT [--min-snr 10] [--nexp-min 60] [--threads N]"""
import sys, os, argparse, numpy as np, pandas as pd
ap = argparse.ArgumentParser(); ap.add_argument('cat'); ap.add_argument('work'); ap.add_argument('out')
ap.add_argument('--min-snr', type=float, default=10); ap.add_argument('--nexp-min', type=int, default=60)
ap.add_argument('--threads', type=int, default=8)
a = ap.parse_args(); os.makedirs(a.work, exist_ok=True); os.makedirs(a.out, exist_ok=True)
from astropy.io import fits
STPSF = os.environ['STPSF_PATH']
B = ['F087', 'F106', 'F129', 'F158', 'F184']

# --- filters: mean over the 18 SCAs, one FILTER.RES with the 5 bands (numbers 1-5) ---
res = []
for b in B:
    lam = None; acc = []
    for s in range(1, 19):
        d = fits.getdata(f'{STPSF}/WFI/filters/WFI{s:02d}/{b}_throughput.fits')
        if lam is None: lam = np.asarray(d['WAVELENGTH'], float)
        acc.append(np.interp(lam, np.asarray(d['WAVELENGTH'], float), np.asarray(d['THROUGHPUT'], float)))
    t = np.mean(acc, axis=0); on = np.flatnonzero(t > 1e-4); sl = slice(max(on[0] - 2, 0), on[-1] + 3)
    res.append((b, lam[sl], t[sl]))
with open(f'{a.work}/FILTER.RES.roman', 'w') as f:
    for b, l, t in res:
        f.write(f'{len(l)} Roman WFI {b} (STPSF system throughput, mean of 18 SCAs) lambda_c={np.sum(l*t)/np.sum(t):.0f}\n')
        for i, (x, y) in enumerate(zip(l, t)): f.write(f'{i + 1:6d} {x:12.3f} {y:12.6e}\n')

# --- catalogue (same galaxy selection as galaxy_counts.py) ---
c = pd.read_parquet(a.cat)
col = -2.5 * np.log10(c.flux_f129_r5 / c.flux_f184_r5); good_col = (c.snr_f129_r5 > 10) & (c.snr_f184_r5 > 10)
conc = (c.flux_f158_r10 / c.flux_f158_r3) / (c.apcorr_f158_r3 / c.apcorr_f158_r10); snr10 = c.flux_f158_r10 / c.flux_f158_r10_err
star = (c.det_class == 'point') & (snr10 > 20) & (conc < 1.10) & (~good_col | (col < 0.25))
with np.errstate(divide='ignore', invalid='ignore'):
    m10 = -2.5 * np.log10(c.flux_f158_r10 * c.apcorr_f158_r10) + 23.9
c['mag'] = np.where(c.det_class == 'extended', c.mag_f158_det, m10)
sel = (~star & (c.n_bands_cov == 5) & (c.nexp_f158 >= a.nexp_min) & (c.snr_f158_r5 > a.min_snr) & np.isfinite(c.mag)
       & c.bs_flag.isna())
g = c[sel].reset_index(drop=True)
print(f'galaxies in the sample: {len(g)} (of {len(c)}; NEXP_F158 >= {a.nexp_min}, SNR_F158(r5) > {a.min_snr})', flush=True)
scale = 10 ** (-0.4 * (g.mag - 23.9)) / (g.flux_f158_r5 * g.apcorr_f158_r5)   # r5 → total F158
cat = pd.DataFrame({'id': g.id.values, 'z_spec': -1.0})
for k, b in enumerate(B):
    bl = b.lower()
    f = g[f'flux_{bl}_r5'] * g[f'apcorr_{bl}_r5'] * scale
    e = g[f'flux_{bl}_r5_err'] * g[f'apcorr_{bl}_r5'] * scale
    e = np.hypot(e, np.abs(f) * (10 ** (0.4 * g[f'sys_{bl}'].fillna(0)) - 1))
    cat[f'f_{b}'] = f.values; cat[f'e_{b}'] = np.where(np.isfinite(e) & (e > 0), e, -99)
    cat.loc[~np.isfinite(cat[f'f_{b}']), [f'f_{b}', f'e_{b}']] = -99
cat.to_csv(f'{a.work}/roman_cat.csv', index=False)
with open(f'{a.work}/roman.translate', 'w') as f:
    for k, b in enumerate(B): f.write(f'f_{b} F{k + 1}\ne_{b} E{k + 1}\n')

# --- eazy ---
os.chdir(a.work)
import eazy, eazy.photoz
if not os.path.exists('templates'): eazy.symlink_eazy_inputs()
params = dict(CATALOG_FILE='roman_cat.csv', CATALOG_FORMAT='csv', FILTERS_RES='FILTER.RES.roman',
              TEMPLATES_FILE='templates/fsps_full/fsps_QSF_12_v3.param', MAIN_OUTPUT_FILE='roman_photoz',
              Z_MIN=0.01, Z_MAX=8.0, Z_STEP=0.01, Z_STEP_TYPE=1, PRIOR_FILE='templates/prior_F160W_TAO.dat',
              PRIOR_FILTER=4, PRIOR_ABZP=23.9, APPLY_PRIOR='y', SYS_ERR=0.05, FIX_ZSPEC='n', N_MIN_COLORS=4,
              CAT_HAS_EXTCORR='n', MW_EBV=0.04)
pz = eazy.photoz.PhotoZ(param_file=None, translate_file='roman.translate', zeropoint_file=None, params=params,
                        load_prior=True, load_products=False, n_proc=a.threads)
pz.fit_catalog(n_proc=a.threads, prior=True, beta_prior=False)
# Redshifts straight from the fit (standard_output wants rest-frame UBVJ filters that the 5-band FILTER.RES lacks)
pz.evaluate_zml(prior=True, beta_prior=False)
zp = pz.pz_percentiles(percentiles=[16, 50, 84], oversample=5)
zml = pz.zml if getattr(pz, 'zml', None) is not None else pz.zbest
o = pd.DataFrame(dict(id=g.id.values, ra=g.ra.values, dec=g.dec.values, mag_f158=g.mag.values, det_class=g.det_class.values,
                      z_phot=np.asarray(zml), z_best=np.asarray(pz.zbest), z_16=zp[:, 0], z_50=zp[:, 1], z_84=zp[:, 2],
                      chi2=np.asarray(pz.chi2_best), nusefilt=np.asarray(pz.nusefilt)))
o['dz_width'] = (o.z_84 - o.z_16) / 2 / (1 + o.z_50)
o.to_parquet(f'{a.out}/photoz_roman.parquet', index=False)
print(o.describe(percentiles=[.16, .5, .84]).round(3).to_string(), flush=True)

# --- figures ---
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif'})
fig, ax = plt.subplots(1, 3, figsize=(18, 5.2))
zb = np.arange(0, 6.01, 0.1)
for (lo, hi), cl in zip([(18, 22), (22, 24), (24, 25.5), (25.5, 27)], ['C0', 'C2', 'C1', 'C3']):
    q = o[(o.mag_f158 >= lo) & (o.mag_f158 < hi)]
    ax[0].hist(q.z_phot, zb, histtype='step', lw=1.6, color=cl, label=f'F158 {lo}–{hi} (N={len(q)})', density=True)
ax[0].axvspan(1.2, 3.6, color='0.9', zorder=0, label='4000 Å break inside F087–F184')
ax[0].set(xlabel='photometric redshift (Roman only, eazy-py, z_ml)', ylabel='normalised N(z)', title='PID 1084 deep field: N(z) by F158 magnitude')
ax[0].legend(fontsize=8)
good = o.dz_width < 0.15
ax[1].hist(o.z_phot, zb, histtype='stepfilled', color='0.75', label=f'all (N={len(o)})')
ax[1].hist(o.z_phot[good], zb, histtype='step', color='k', lw=1.6, label=f'(z84−z16)/2/(1+z) < 0.15 (N={good.sum()})')
ax[1].set(xlabel='photometric redshift', ylabel='galaxies per Δz = 0.1', title='all galaxies, and the well-constrained ones'); ax[1].legend(fontsize=8)
ax[2].hexbin(o.mag_f158, o.z_phot, gridsize=80, bins='log', cmap='Greys', extent=(18, 27.5, 0, 6))
ax[2].set(xlabel='F158 (AB)', ylabel='photometric redshift', title='z_phot vs magnitude')
fig.tight_layout(); fig.savefig(f'{a.out}/photoz_roman_nz.png', dpi=140)
print('done', flush=True)
