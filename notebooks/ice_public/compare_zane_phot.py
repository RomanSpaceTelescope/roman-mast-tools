"""Compare Zane's 1043 photometry (parquet per pass: gaia_id, filter, sca, mjd, mag_obs)
with ours (roman-catalog detections, raw and v3-ice-corrected).

Per Zane row (star, filter, SCA, pass) we take our exposures of the same pass/filter/SCA
(label[:10] = pass id), match by Gaia id -> roman_source_id, and compare:
  1. absolute: Zane mag - our mag (inverse-variance mean over the pass's exposures)
  2. changes:  mag(pass) - mag(EP3 P1) per star, Zane vs ours raw vs ours v3-corrected
Writes CSVs + PNGs to OUT.
"""
import sys, glob, os
import numpy as np, pandas as pd, pyarrow.csv as pc, pyarrow.parquet as pq
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

ROOT = 's3-nexus/01043'
ZDIR = f'{ROOT}/analysis/zane_photometry'
OUT = sys.argv[1]; os.makedirs(OUT, exist_ok=True)
CLEAN = len(sys.argv) > 2 and sys.argv[2] == 'clean'   # star list + drop EP3 F062 exp 1 + roman-cog 10 px, as the v3 trends
if CLEAN:
    TR = f'{ROOT}/analysis/ice_public/trends/R1_v3boszqe_noS0_p7_aper_dumo_cog10_auto'
    STARS = set(pd.read_csv(f'{ROOT}/analysis/ice_public/snapshot/stars.csv').roman_source_id)
    COG = pd.read_csv(glob.glob(f'{TR}/*_cog_corr.csv')[0])[['exp_label', 'sca', 'factor']].rename(columns={'factor': 'cog'})
COLS = ['roman_source_id', 'exp_label', 'filter', 'sca', 'kind', 'flux_aper_dumo', 'flux_aper_dumo_err',
        'flux_psf_dumo', 'flux_psf_dumo_err', 'flux_aper', 'flux_psf', 'flux', 'flux_err', 'mag_ab']

# ---- Zane
z = []
for f in sorted(glob.glob(f'{ZDIR}/*.parquet')):
    b = os.path.basename(f); d = pd.read_parquet(f)
    d['ep'] = int(b[2]); d['pas'] = int(b[b.index('pass') + 4]); z.append(d)
z = pd.concat(z, ignore_index=True)
z['gaia'] = z.gaia_id.str.extract(r'(\d+)$')[0].astype('int64')
z['sca'] = z.sca.str[3:].astype(int)
z['pid'] = z.ep * 100 + z.pas
good = (z.dq_flag == 0) | (z.dq_flag == 4)   # 4 = what most rows carry; report below
print('Zane dq_flag counts', z.dq_flag.value_counts().head(8).to_dict(), flush=True)

# ---- ours
cat = pd.read_csv(f'{ROOT}/catalog_ice/01043_catalog.csv', usecols=['roman_source_id', 'gaia_source_id', 'class'])
cat = cat.dropna(subset=['gaia_source_id']); cat['gaia'] = cat.gaia_source_id.astype('int64')
def load(path):
    if path.endswith('.parquet'):
        t = pq.read_table(path, columns=[c for c in COLS if c != 'mag_ab']).to_pandas()
    else:
        t = pc.read_csv(path, convert_options=pc.ConvertOptions(include_columns=[c for c in COLS if c != 'mag_ab'])).to_pandas()
    t = t[t.kind == 'point'] if 'kind' in t else t
    t['pid'] = t.exp_label.str[5:7].astype(int) * 100 + t.exp_label.str[7:10].astype(int)
    t['sca'] = t.sca.astype(str).str.extract(r'(\d+)$')[0].astype(int)
    t['filter'] = t['filter'].str.upper()
    if CLEAN:
        t = t[t.roman_source_id.isin(STARS)]
        lab = t.exp_label.str
        t = t[~((t['filter'] == 'F062') & (lab[5:7] == '03') & (lab[20:24] == '0001'))]   # EP3 F062 exposure 1
        t = t.merge(COG, on=['exp_label', 'sca'], how='left'); t['cog'] = t.cog.fillna(1.0)
        for c in [c for c in t if c.startswith('flux')]: t[c] = t[c] * t.cog
    return t.merge(cat[['roman_source_id', 'gaia']], on='roman_source_id')
raw = load(f'{ROOT}/catalog_ice/01043_detections.csv')
cor = load(f'{ROOT}/icecorr_v3boszqe_noS0_p7_factor/01043_detections.parquet')
print('ours', len(raw), len(cor), flush=True)

def passmean(t, col):
    t = t.dropna(subset=[col]).copy(); t = t[t[col] > 0]
    ecol = col + '_err' if col + '_err' in t else None
    w = 1 / (t[ecol] / t[col]) ** 2 if ecol else 1.0
    t['w'] = w; t['lw'] = np.log(t[col]) * t.w
    g = t.groupby(['gaia', 'filter', 'sca', 'pid'])
    s = g[['w', 'lw']].sum(); s['n'] = g.size()
    s['mag'] = 23.9 - 2.5 * (s.lw / s.w) / np.log(10)
    return s[['mag', 'n']]
res = z.set_index(['gaia', 'filter', 'sca', 'pid'])[['mag_obs', 'mag_err', 'mjd', 'x_pixel', 'y_pixel', 'nn_dist_arcsec', 'dq_flag']]
res = res[~res.index.duplicated()]
for name, t in (('raw', raw), ('v3', cor)):
    for col in ('flux_aper_dumo', 'flux_psf_dumo', 'flux'):
        if name == 'raw' and col == 'flux': col = 'flux_aper'
        m = passmean(t, col)
        res = res.join(m.rename(columns={'mag': f'{name}_{col}', 'n': f'n_{name}_{col}'}))
res = res.reset_index()
res.to_csv(f'{OUT}/matched.csv', index=False)
print(res.shape, flush=True)

# ---- 1. absolute offsets
cols = [c for c in res if c.startswith(('raw_', 'v3_')) and not c.startswith('n_')]
rows = []
for c in cols:
    d = res.dropna(subset=[c]); d = d[(d.mag_obs < 21) & (d.mag_err < 0.02)]
    off = d.mag_obs - d[c]
    rows.append((c, len(d), off.median(), 1.4826 * (off - off.median()).abs().median()))
pd.DataFrame(rows, columns=['ours', 'n', 'median_dmag', 'mad_rms']).to_csv(f'{OUT}/abs_offsets.csv', index=False)
print(pd.DataFrame(rows, columns=['ours', 'n', 'median', 'rms']).to_string(), flush=True)

# ---- 2. changes vs EP3 P1 (per star x filter x SCA)
def changes(col):
    d = res.dropna(subset=[col, 'mag_obs']).copy(); d = d[(d.mag_err < 0.02) & (d.mag_obs < 21)]
    ref = d[d.pid == 301].set_index(['gaia', 'filter', 'sca'])[['mag_obs', col]]
    d = d.join(ref, on=['gaia', 'filter', 'sca'], rsuffix='_ref').dropna(subset=['mag_obs_ref'])
    d['dz'] = d.mag_obs - d.mag_obs_ref          # Zane change (mag)
    d['do'] = d[col] - d[col + '_ref']           # ours
    return d[d.pid != 301]
chg = {c: changes(c) for c in ('raw_flux_aper_dumo', 'raw_flux_psf_dumo', 'v3_flux_aper_dumo')}
q = []
for c, d in chg.items():
    d['diff_pct'] = (d.dz - d['do']) * 100 / 1.0857  # mag -> % flux (1.0857 mag per unit ln)
    g = d.groupby(['filter', 'pid', 'sca']).agg(n=('dz', 'size'), zane_med_pct=('dz', lambda x: -x.median() * 92.1034 / 2.5 * 1 if False else (10 ** (-0.4 * x.median()) - 1) * 100),
        ours_med_pct=('do', lambda x: (10 ** (-0.4 * x.median()) - 1) * 100), diff_med_pct=('diff_pct', 'median'),
        diff_rms_pct=('diff_pct', lambda x: 1.4826 * (x - x.median()).abs().median())).reset_index()
    g.insert(0, 'ours', c); q.append(g)
q = pd.concat(q); q.to_csv(f'{OUT}/change_compare_by_sca.csv', index=False)
f = q.groupby(['ours', 'filter', 'pid']).agg(zane=('zane_med_pct', 'median'), ours_med=('ours_med_pct', 'median'),
        diff=('diff_med_pct', 'median'), sca_scatter=('diff_med_pct', 'std'), star_scatter=('diff_rms_pct', 'median')).reset_index()
f.to_csv(f'{OUT}/change_compare_by_filter_pass.csv', index=False)
print(f[f.ours != 'raw_flux_psf_dumo'].round(3).to_string(), flush=True)

# plots: field-median change per filter vs pass, Zane vs ours raw vs v3
fig, ax = plt.subplots(2, 4, figsize=(16, 7), sharex=True)
for a, fl in zip(ax.flat, sorted(z['filter'].unique())):
    for c, st in (('raw_flux_aper_dumo', 'C0o-'), ('v3_flux_aper_dumo', 'C2s-')):
        s = f[(f.ours == c) & (f['filter'] == fl)]; a.plot(s.pid, s.ours_med, st, label='ours ' + c.split('_')[0])
    s = f[(f.ours == 'raw_flux_aper_dumo') & (f['filter'] == fl)]; a.plot(s.pid, s.zane, 'k^--', label='Zane')
    a.set_title(fl); a.axhline(0, c='gray', lw=.5); a.set_xticks(sorted(z.pid.unique())); a.tick_params(axis='x', rotation=60)
ax[0, 0].legend(); fig.supylabel('median star change vs EP3 P1 (%)'); fig.tight_layout(); fig.savefig(f'{OUT}/change_vs_pass.png', dpi=110)
fig, ax = plt.subplots(2, 4, figsize=(16, 7), sharex=True, sharey=True)
d = chg['raw_flux_aper_dumo']
for a, fl in zip(ax.flat, sorted(z['filter'].unique())):
    s = d[(d['filter'] == fl)].groupby(['pid', 'sca']).diff_pct.median().unstack()
    for sca in s: a.plot(range(len(s)), s[sca], lw=.8)
    a.set_title(fl + ' (Zane - ours, per SCA)'); a.set_ylim(-1.5, 1.5)
fig.tight_layout(); fig.savefig(f'{OUT}/zane_minus_ours_by_sca.png', dpi=110)
print('done')
