"""Zero point of the deep-1084 mosaic catalogues (roman-phot --mosaic-dir, measured apcorr) against the
per-exposure roman-phot catalogues of 1084 made from romancal 1.2.0 L2 (crds_context set in the summary).
Match on the sky (0.1"), Δ = mag_mosaic − mag_exposure, for clean unsaturated point sources.
Usage: python scripts/phot1084/zp_vs_exposures.py ROOT_01084 OUTDIR"""
import sys, glob, json, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.coordinates import SkyCoord; import astropy.units as u
plt.rcParams.update({'font.family': 'serif'})
R, out = sys.argv[1:3]
F = {'f087': 'F087_n12', 'f106': 'F106_n24', 'f129': 'F129_n48', 'f158': 'F158_n213', 'f184': 'F184_n108'}
COLS = ['ra', 'dec', 'mag_psf', 'mag_aper', 'snr', 'bs_flag', 'psf_fit_flag']
def clean(p):
    ok = p.bs_flag.isna() & p.mag_psf.notna() & p.mag_aper.notna()
    if 'psf_fit_flag' in p: ok &= (p.psf_fit_flag.isna() | (p.psf_fit_flag.astype(str).isin(['0', '0.0', '', 'nan'])))
    return p[ok]
res = {}; fig, ax = plt.subplots(2, 5, figsize=(20, 8), gridspec_kw=dict(hspace=0.35, wspace=0.3))
for k, (fl, lab) in enumerate(F.items()):
    md = f'{R}/mosaic_phot/filter_{lab}/filter_{lab}_'
    s = pd.read_csv(md + 'summary.csv')
    s['deep'] = (s.ap_corr_used / s.ap_corr_stpsf) > 1.05
    m = pd.read_csv(md + 'point_sources.csv', usecols=COLS + ['sca', 'tile', 'nexp'])
    m = clean(m).merge(s[['sca', 'deep', 'ap_corr_used', 'ap_corr_stpsf']], on='sca')
    cm = SkyCoord(m.ra.values * u.deg, m.dec.values * u.deg)
    rows = []; exps = []
    for sp in sorted(glob.glob(f'{R}/exposures/*_{fl}/*_summary.csv')):
        es = pd.read_csv(sp)
        if 'crds_context' not in es or es.crds_context.isna().all(): continue   # pre-1.2.0 reductions
        e = pd.read_csv(sp.replace('_summary.csv', '_point_sources.csv'), usecols=lambda c: c in COLS + ['sca'])
        e = clean(e); e = e[(e.snr > 50)]
        i, sep, _ = SkyCoord(e.ra.values * u.deg, e.dec.values * u.deg).match_to_catalog_sky(cm)
        ok = sep < 0.1 * u.arcsec
        mm = m.iloc[i[ok]].reset_index(drop=True); ee = e[ok].reset_index(drop=True)
        rows.append(pd.DataFrame(dict(exp=sp.split('/')[-2], crds=es.crds_context.iloc[0], sca_e=ee.sca,
             mag_e=ee.mag_psf, mag_e_ap=ee.mag_aper, mag_m=mm.mag_psf, mag_m_ap=mm.mag_aper, deep=mm.deep, nexp=mm.nexp,
             dold=2.5 * np.log10(mm.ap_corr_used / mm.ap_corr_stpsf))))
        exps.append(sp.split('/')[-2])
    d = pd.concat(rows); d['dm'] = d.mag_m - d.mag_e; d['dm_ap'] = d.mag_m_ap - d.mag_e_ap
    b = d[(d.mag_e > 18) & (d.mag_e < 22.5)]
    r = dict(n_exp=len(exps), crds=sorted(d.crds.unique().tolist()), n_pairs=int(len(b)),
             dm_psf_all=float(b.dm.median()), dm_ap_all=float(b.dm_ap.median()),
             dm_psf_deep=float(b.dm[b.deep].median()) if b.deep.any() else None,
             dm_psf_shallow=float(b.dm[~b.deep].median()),
             dm_psf_deep_if_stpsf=float((b.dm + b.dold)[b.deep].median()) if b.deep.any() else None,
             sca_spread_mmag=float(1e3 * b.groupby('sca_e').dm.median().std()),
             exp_spread_mmag=float(1e3 * b.groupby('exp').dm.median().std()))
    res[fl] = r; print(fl, json.dumps(r))
    a = ax[0, k]
    a.hexbin(d.mag_e, d.dm, gridsize=70, bins='log', extent=(17, 25, -0.5, 0.5), cmap='Greys')
    mb = np.arange(17.25, 25, 0.5)
    for sel, c, l in ((d.deep, 'C3', 'deep tiles'), (~d.deep, 'C0', 'shallow tiles')):
        q = d[sel]; med = [q.dm[(q.mag_e > x - .25) & (q.mag_e < x + .25)].median() for x in mb]
        a.plot(mb, med, '-o', c=c, ms=3, label=l)
    if d.deep.any():
        q = d[d.deep]; a.plot(mb, [(q.dm + q.dold)[(q.mag_e > x - .25) & (q.mag_e < x + .25)].median() for x in mb],
                              '--', c='C3', label='deep, if STPSF apcorr (old)')
    a.axhline(0, c='k', lw=0.8); a.set(xlabel=f'{fl.upper()} single exposure mag_psf (AB)', ylabel='mosaic − exposure (PSF mag)',
        title=f'{fl.upper()}: {len(exps)} exp, Δ(18–22.5) = {r["dm_psf_all"]:+.3f}'); a.legend(fontsize=7)
    g = b.groupby('sca_e').dm.median()
    ax[1, k].bar(g.index, 1e3 * g.values, color='0.4'); ax[1, k].axhline(0, c='k', lw=0.8)
    ax[1, k].set(xlabel='SCA of the single exposure', ylabel='median Δ [mmag]', title=f'per-SCA spread σ = {r["sca_spread_mmag"]:.0f} mmag')
fig.savefig(f'{out}/zp_mosaic_vs_exposures.png', dpi=130, bbox_inches='tight')
json.dump(res, open(f'{out}/zp_mosaic_vs_exposures.json', 'w'), indent=1)
