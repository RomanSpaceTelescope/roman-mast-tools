"""Personal per-filter x SCA correction from the DA white dwarfs only (WD-to-WD work, 2026-11-04).
ratio = Roman/CALSPEC (10^-0.4 dmag_model_dumo), median per WD x filter x SCA, then median over WDs.
k = 1/ratio (multiply fluxes), dmag = 2.5 log10(ratio) (add to mag_AB). WDFS0458-56 dropped in F213 (faint, -53/-66 mmag)."""
import sys, numpy as np, pandas as pd
from astropy.table import Table
src, out = sys.argv[1], sys.argv[2]
col = 'dmag_model_dumo'
WDS = ['WD1657+343', 'WDFS1557+55', 'WD1057+719', 'WDFS0458-56']
d = pd.read_csv(src)
d = d[(d.table != 'none') & (d.exp_start >= '2026-10-01') & d.standard.isin(WDS)].dropna(subset=[col])
d = d[d[col].abs() < 0.6]
d = d[~((d.standard == 'WDFS0458-56') & (d['filter'] == 'F213'))]
d['ratio'] = 10 ** (-0.4 * d[col])
g = d.groupby(['filter', 'sca', 'standard']).ratio
per = pd.DataFrame({'med': g.median(), 'err': g.std() / np.sqrt(g.size()), 'n': g.size()}).reset_index()
rows = []
for (f, s), x in per.groupby(['filter', 'sca']):
    r = np.median(x.med)
    e = np.sqrt(np.sum(x.err.fillna(0) ** 2)) / len(x) * 1.25 if len(x) > 1 else x.err.iloc[0]
    spread = x.med.max() / x.med.min() - 1 if len(x) > 1 else np.nan
    rows.append(dict(filter=f, sca=int(s), ratio=r, ratio_err=e, k=1 / r, dmag=2.5 * np.log10(r),
                     n_wd=len(x), n_det=int(x.n.sum()), wd_spread=spread, wds=','.join(x.standard)))
t = pd.DataFrame(rows)
fm = t.groupby('filter').ratio.transform('median')
t['k_rel'] = fm / t.ratio            # per-SCA part only (filter median = 1)
t['dmag_rel'] = 2.5 * np.log10(t.ratio / fm)
tab = Table.from_pandas(t)
for c in ['ratio', 'ratio_err', 'k', 'dmag', 'wd_spread', 'k_rel', 'dmag_rel']:
    tab[c].info.format = '.5f'
tab.meta['comments'] = [
    'PERSONAL / not validated for release. Per filter x SCA correction from DA white dwarfs only (2026-11-04).',
    'Input: standards_detections.csv (roman-phot PSF mags, data+dumo, vs CALSPEC synthetic), exposures >= 2026-10-01.',
    'WDs: WD1657+343 (all filters, 18 SCAs), WDFS1557+55 (F062-F146), WD1057+719 (F106-F213), WDFS0458-56 (5 SCAs, not F213).',
    'Uncorrected data (CRDS flat + photom as in the L2). corrected_flux = flux * k ; corrected_mag = mag_AB + dmag.',
    'k includes the absolute level; k_rel / dmag_rel = per-SCA part only (filter median over SCAs = 1 / 0).',
    'WDs at SCA centres only: no within-SCA structure, no time/ice dependence. WD-to-WD same-SCA agreement <= 9 mmag.',
    'Script: notes/work_absflux/make_wd_sca_table.py']
tab.write(out, format='ascii.ecsv', overwrite=True)
print(t.groupby('filter').agg(med_k=('k', 'median'), rms_rel=('dmag_rel', lambda v: 1.4826 * np.median(np.abs(v))),
                             n_sca=('sca', 'size'), n_wd=('n_wd', 'max')).to_string())
