"""Release per-SCA x filter flux-scale correction table measured on the CALSPEC DA white dwarfs (2026-11-06).

Replaces the model table (k = flat_median / bol_over_v8, calib/wfi_zp_correction_2026-11-04.ecsv) with
    k = 1 / median_WDs( median_detections( Roman / CALSPEC ) )     per filter x SCA
(roman-phot PSF mags on data+dumo, dmag_model_dumo; same recipe as make_wd_sca_table.py). The non-WD standards
(NGC2506-G31, SNAP-2) are not used for k and serve as the held-out check (check_before / check_after).
python -I notes/work_absflux/make_std_zp_table.py STANDARDS_DETECTIONS.csv MODEL_TABLE.ecsv OUT.ecsv"""
import sys
import numpy as np, pandas as pd
from astropy.table import Table
src, model, out = sys.argv[1:4]
col = 'dmag_model_dumo'
WDS = ['WD1657+343', 'WDFS1557+55', 'WD1057+719', 'WDFS0458-56']
d = pd.read_csv(src)
d = d[(d.table != 'none') & (d.exp_start >= '2026-10-01')].dropna(subset=[col])
d = d[d[col].abs() < 0.6]
d['ratio'] = 10 ** (-0.4 * d[col])
wd = d[d.standard.isin(WDS) & ~((d.standard == 'WDFS0458-56') & (d['filter'] == 'F213'))]
chk = d[~d.standard.isin(WDS)]
m = Table.read(model).to_pandas().set_index(['filter', 'sca'])
g = wd.groupby(['filter', 'sca', 'standard']).ratio
per = pd.DataFrame({'med': g.median(), 'err': g.std() / np.sqrt(g.size()), 'n': g.size()}).reset_index()
rows = []
for f in sorted(m.index.get_level_values(0).unique()):
    for s in range(1, 19):
        x = per[(per['filter'] == f) & (per.sca == s)]
        mm = m.loc[(f, s)]
        if len(x) == 0:          # no WD on this SCA: fall back to the model k (flagged)
            r, e, src_k = 1 / mm.k, np.nan, 'model'
        else:
            r = float(np.median(x.med))
            e = np.sqrt(np.sum(x.err.fillna(0) ** 2)) / len(x) * 1.25 if len(x) > 1 else float(x.err.iloc[0])
            src_k = 'wd'
        k = 1 / r
        c = chk[(chk['filter'] == f) & (chk.sca == s)].ratio
        cb = float(c.median()) if len(c) else np.nan
        rows.append(dict(filter=f, sca=s, k=round(k, 5), dmag=round(2.5 * np.log10(r), 5),
                         k_err=round(e / r ** 2, 5) if np.isfinite(e) else np.nan, k_source=src_k,
                         n_wd=len(x), n_det=int(x.n.sum()), wds=','.join(x.standard) or '-',
                         k_model=round(float(mm.k), 5),
                         n_check=len(c), check_before=round(cb, 4), check_after=round(cb * k, 4) if len(c) else np.nan,
                         flat_file=mm.flat_file, photom_file=mm.photom_file))
p = pd.DataFrame(rows)
t = Table.from_pandas(p)
desc = dict(
    filter='WFI filter', sca='WFI detector (SCA) number, 1-18',
    k='flux factor = CALSPEC / Roman measured on the DA white dwarfs. Multiply fluxes and MJy/sr images by it',
    dmag='magnitude correction = -2.5 log10(k). Add it to AB magnitudes',
    k_err='error of k (WD detection scatter / sqrt(n), combined over WDs)',
    k_source="'wd' = measured; 'model' = no WD on this SCA, k_model used",
    n_wd='number of white dwarfs on this SCA in this filter', n_det='number of their detections',
    wds='white dwarfs used',
    k_model='previous model k = flat_median / bol_over_v8 (calib/wfi_zp_correction_2026-11-04.ecsv), for comparison',
    n_check='detections of the non-WD standards (NGC2506-G31, SNAP-2), not used for k',
    check_before='median Roman / CALSPEC of those, uncorrected', check_after='the same after k',
    flat_file='CRDS flat this row was derived for', photom_file='CRDS photom this row was derived for')
for c, txt in desc.items():
    t[c].description = txt
t['dmag'].unit = 'mag'
r = p.dropna(subset=['check_after'])
cs = r.groupby('filter').check_after.median()
mad = p.groupby('filter').dmag.apply(lambda v: 1.4826 * np.median(np.abs(v - v.median())) * 1000)
HELP = [
    'Roman WFI flux-scale correction per filter and SCA, measured on CALSPEC standards (2026-11-06)',
    '',
    'HOW TO USE',
    '  Pick the row with your filter and SCA (detector), then either:',
    '    corrected_flux = flux * k          (fluxes, count rates, MJy/sr L2 images or mosaics built from them)',
    '    corrected_mag  = mag_AB + dmag     (AB magnitudes, e.g. roman-phot or MAST L4 catalogs)',
    '  Apply it once, to data calibrated with the CRDS flat and photom named in flat_file / photom_file.',
    '',
    'WHAT IT IS',
    '  k = CALSPEC / Roman flux of the DA white dwarfs WD1657+343 (all filters, 18 SCAs), WDFS1557+55 (F062-F146),',
    '  WD1057+719 (F106-F213), WDFS0458-56 (5 SCAs, not F213): roman-phot PSF photometry (data + dumo), exposures',
    '  2026-10-01 to 2026-10-31 (programs 1009, 1093), median per WD x filter x SCA, then median over WDs.',
    '  It holds both the per-SCA level (CRDS flats not normalised per SCA) and the absolute level per filter.',
    '  Supersedes the model table of 2026-11-04 (k_model = flat_median / bol_over_v8, kept for comparison).',
    '',
    'ACCURACY AND LIMITS',
    '  WD-to-WD agreement on the same SCA <= 9 mmag; per-SCA statistical error in k_err.',
    '  Held-out check, non-WD standards NGC2506-G31 + SNAP-2 after k (median over SCAs): '
    + ', '.join(f'{f} {v:.3f}' for f, v in cs.items()) + '.',
    '  Standards are at the SCA centres: structure within an SCA (e.g. F184/F213 centre-to-edge) is not corrected.',
    '  No ice or time dependence; valid only for the flat/photom files listed. Superseded once CRDS photom is fixed.',
    '',
    'Details: roman-mast-tools notes/absflux_standards_plan_2026-11-03.md, script notes/work_absflux/make_std_zp_table.py',
]
t.write(out, format='ascii.ecsv', overwrite=True)
lines = open(out).read().split('\n')
i = lines.index('# ---') + 1
bar = '# # ' + '=' * 110
lines[i:i] = [bar] + [('# # ' + h).rstrip() for h in HELP] + [bar]
open(out, 'w').write('\n'.join(lines))
print(p.groupby('filter').agg(k_med=('k', 'median'), k_model_med=('k_model', 'median'),
                              n_model=('k_source', lambda v: (v == 'model').sum())).round(4).to_string())
print('per-SCA dmag robust rms (mmag):', mad.round(0).to_dict())
print('check before:', r.groupby('filter').check_before.median().round(3).to_dict())
print('check after :', cs.round(3).to_dict())
print('dmag - dmag_model (mmag) median/rms:', (p.dmag + 2.5 * np.log10(p.k_model)).groupby(p['filter'])
      .agg(['median', 'std']).mul(1000).round(0).to_dict())
print('wrote', out)
