"""Compare 1043 ice-field photometry before (pass 003, 11-15, romancal 1.0.3/roman_0077)
and after (pass 005, 11-30, romancal 1.2.0/roman_0102) the CRDS change.
Also: photom PHOTMJSR per filter x SCA under the two contexts, and pass 004 - 003 baseline.
Usage: python compare_1043_conv.py OUTDIR"""
import sys, os, glob, numpy as np, pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from astropy.table import Table
OUT = sys.argv[1]; os.makedirs(OUT, exist_ok=True)
EXP = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01043/exposures'
FILTERS = ['F062','F087','F106','F129','F158','F184','F146','F213']

# ---- A. CRDS photom PHOTMJSR per context -------------------------------------------
import crds, roman_datamodels as rdm
rows = []
for ctx, t in [('roman_0077.pmap', '2026-11-15T12:00:00'), ('roman_0102.pmap', '2026-11-30T12:00:00'),
               ('roman_0104.pmap', '2026-11-30T12:00:00')]:
    for sca in range(1, 19):
        hdr = {'ROMAN.META.INSTRUMENT.DETECTOR': f'WFI{sca:02d}', 'ROMAN.META.INSTRUMENT.NAME': 'WFI',
               'ROMAN.META.EXPOSURE.START_TIME': t, 'ROMAN.META.INSTRUMENT.OPTICAL_ELEMENT': 'F158'}
        try:
            ref = crds.getreferences(hdr, observatory='roman', reftypes=['photom'], context=ctx)
        except Exception as e:
            print('CRDS fail', ctx, sca, e); continue
        with rdm.open(ref['photom']) as m:
            for f in FILTERS:
                try:
                    v = m.phot_table[f]['photmjsr']; v = float(getattr(v, 'value', v))
                except Exception:
                    v = np.nan
                rows.append(dict(context=ctx, sca=sca, filter=f, photom=os.path.basename(ref['photom']), photmjsr=v))
ph = pd.DataFrame(rows); ph.to_csv(f'{OUT}/photmjsr_by_context.csv', index=False)
p = ph.pivot_table(index=['filter','sca'], columns='context', values='photmjsr')
for c in ['roman_0102.pmap','roman_0104.pmap']:
    p['ratio_'+c[:10]] = p[c] / p['roman_0077.pmap']
p.to_csv(f'{OUT}/photmjsr_ratio.csv'); print(p.groupby('filter').median())

# ---- B. matched stars ----------------------------------------------------------------
zp = Table.read('calib/wfi_zp_correction_2026-11-06.ecsv', format='ascii.ecsv').to_pandas()
zpd = {(r.filter, int(r.sca)): r.dmag for r in zp.itertuples()}

def cat(label):
    f = f'{EXP}/{label}/{label}_point_sources.csv'
    if not os.path.exists(f): return None
    d = pd.read_csv(f, low_memory=False, usecols=lambda c: c in ['ra','dec','sca','mag_psf','mag_psf_err','mag_aper','snr','class','bs_flag','psf_fit_flag','filter'])
    d = d[(d['class'] == 'point') & (d.snr > 50) & (d.mag_psf_err < 0.02)]
    if 'bs_flag' in d: d = d[d.bs_flag.isna()]
    return d

def pair(pa, pb, tag):
    out = []
    for la in sorted(os.listdir(EXP)):
        if not la.startswith(f'01043050{pa:02d}') or not os.path.isdir(f'{EXP}/{la}'): continue
        lb = la.replace(f'01043050{pa:02d}', f'01043050{pb:02d}', 1)
        A, B = cat(la), cat(lb)
        if A is None or B is None or not len(A) or not len(B): continue
        filt = la.split('_')[-1].upper()
        ca, cb = SkyCoord(A.ra.values*u.deg, A.dec.values*u.deg), SkyCoord(B.ra.values*u.deg, B.dec.values*u.deg)
        i, sep, _ = ca.match_to_catalog_sky(cb); ok = sep < 0.1*u.arcsec
        a, b = A[ok].reset_index(drop=True), B.iloc[i[ok]].reset_index(drop=True)
        same = a.sca.values == b.sca.values   # same SCA only: isolates per-SCA calibration
        for k in ['psf', 'aper']:
            dm = (b[f'mag_{k}'] - a[f'mag_{k}']).values
            for s in np.unique(a.sca[same]):
                m = same & (a.sca.values == s) & np.isfinite(dm)
                if m.sum() < 5: continue
                out.append(dict(tag=tag, exp_a=la, exp_b=lb, filter=filt, sca=int(s), kind=k, n=int(m.sum()),
                                dmag_med=np.median(dm[m]),
                                dmag_mad=1.4826*np.median(np.abs(dm[m]-np.median(dm[m]))),
                                zpcorr_a=zpd.get((filt, int(s)), 0.0),
                                zpcorr_b=zpd.get((filt, int(s)), 0.0) if pb != 5 else 0.0))
    return pd.DataFrame(out)

res = pd.concat([pair(3, 5, 'new-old (005-003)'), pair(3, 4, 'old-old (004-003)')])
# raw = what the L2 pixels say, without our WFI zp correction
res['dmag_raw'] = res.dmag_med - (res.zpcorr_b - res.zpcorr_a)
res.to_csv(f'{OUT}/matched_dmag_per_exp_sca.csv', index=False)
g = res[res.kind == 'psf'].groupby(['tag','filter','sca']).agg(dmag=('dmag_med','median'), dmag_raw=('dmag_raw','median'),
        n=('n','sum'), zpcorr_old=('zpcorr_a','first')).reset_index()
g.to_csv(f'{OUT}/matched_dmag_filter_sca.csv', index=False)
print(g.groupby(['tag','filter'])[['dmag','dmag_raw']].median())

# ---- C. plots -------------------------------------------------------------------------
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
fig, ax = plt.subplots(1, 2, figsize=(13, 4.8), sharey=True)
pr = pd.read_csv(f'{OUT}/photmjsr_ratio.csv')
for j, f in enumerate(FILTERS):
    q = pr[pr['filter'] == f]
    ax[0].plot(q.sca + (j-3.5)*0.08, -2.5*np.log10(q['ratio_roman_0102']), 'o', ms=4, label=f)
    q = g[(g.tag.str.startswith('new')) & (g['filter'] == f)]
    ax[1].plot(q.sca + (j-3.5)*0.08, q.dmag_raw, 'o', ms=4, label=f)
q = g[g.tag.str.startswith('old')]
ax[1].plot(q.sca, q.dmag_raw, 'kx', ms=4, label='control 004-003')
ax[0].set_title('CRDS PHOTMJSR: -2.5 log(0102 / 0077)')
ax[1].set_title('1043 stars: mag(11-30, 1.2.0) - mag(11-15, 1.0.3), raw')
for a in ax: a.set_xlabel('SCA'); a.axhline(0, c='gray', lw=.5); a.set_xticks(range(1, 19))
ax[0].set_ylabel('Δmag (positive = fainter in new)'); ax[1].legend(ncol=3, fontsize=7)
fig.tight_layout(); fig.savefig(f'{OUT}/money_photmjsr_vs_stars.png', dpi=140)
# predicted vs measured
m = g[g.tag.str.startswith('new')].merge(pr.rename(columns={'filter':'filter'}), on=['filter','sca'])
m['pred'] = -2.5*np.log10(m['ratio_roman_0102'])
fig, a = plt.subplots(figsize=(5.5, 5.2))
for f in FILTERS:
    q = m[m['filter'] == f]; a.plot(q.pred, q.dmag_raw, 'o', ms=4, label=f)
lim = [m[['pred','dmag_raw']].min().min()-.02, m[['pred','dmag_raw']].max().max()+.02]
a.plot(lim, lim, 'k-', lw=.6); a.set_xlabel('predicted from PHOTMJSR ratio [mag]'); a.set_ylabel('measured star Δmag (raw) [mag]')
a.legend(fontsize=7); fig.tight_layout(); fig.savefig(f'{OUT}/pred_vs_meas.png', dpi=140)
m['resid'] = m.dmag_raw - m.pred; m.to_csv(f'{OUT}/pred_vs_meas.csv', index=False)
print(m.groupby('filter')[['pred','dmag_raw','resid']].median()); print('resid rms', m.resid.std())
