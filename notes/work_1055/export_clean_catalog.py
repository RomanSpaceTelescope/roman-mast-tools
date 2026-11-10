"""Clean export catalog for M13 (1055) SCA 2: clean stars (catalog mags) + targets (forced CrowdPhot mags).
Rows: every clean star of clean_catalog.py (class star, all four filters pass, F146 nobs >= 2) and every target of
forced_targets.py (22 F146 DIA candidates + 65 SIMBAD variables). A target that is a clean star replaces that row.
Optional: GAIA.csv (gaia_field.py: gaia_source in the field) -> gaia_* columns, Gaia DR3 propagated to the Roman epoch
with its own proper motion (cluster mean where it has none), nearest within GAIA_R, one-to-one;
LC.fits (m13_sca02_f146_dia.fits, the 720-exposure F146 light-curve list) -> lc_* columns, nearest within LC_R
after removing the median Roman - LC offset, one-to-one.
python -I export_clean_catalog.py CLEAN_FLAGS.csv.gz FORCED_DIR OUT_DIR [GAIA.csv] [LC.fits]
"""
import os
import sys
import numpy as np
import pandas as pd

flags, fdir, out = sys.argv[1:4]
GAIA = sys.argv[4] if len(sys.argv) > 4 else None
LC = sys.argv[5] if len(sys.argv) > 5 else None
GAIA_R, LC_R = 0.15, 0.10                 # arcsec
EPOCH, PM = 2026.76, (-3.149, -2.574)      # Roman epoch 1; M13 mean proper motion, mas/yr
FILTERS = ('f087', 'f146', 'f158', 'f213')
PER = ('mag', 'mag_err', 'nobs', 'chi2nu')
os.makedirs(out, exist_ok=True)
base = ['roman_source_id', 'ra', 'dec', 'class', 'clean']
d = pd.read_csv(flags, usecols=lambda c: c in base or any(c == f'{f}_{p}' for f in FILTERS for p in PER))
d = d[base + [f'{f}_{p}' for f in FILTERS for p in PER]]
t = pd.read_csv(f'{fdir}/targets.csv')
cuts = pd.read_csv(f'{fdir}/forced_cuts_long.csv')
fc = pd.read_csv(f'{fdir}/forced_cuts.csv').set_index('target').forced_clean
tid = t.cat_id.where(t.cat_sep_arcsec < 0.15)

# target rows: catalog row (position, class, Gaia) when matched, forced photometry in every filter
rows = d.set_index('roman_source_id').reindex(tid.fillna('__none__')).reset_index()
rows['roman_source_id'] = tid.values
rows['ra'] = np.where(tid.notna(), rows.ra, t.ra)
rows['dec'] = np.where(tid.notna(), rows.dec, t.dec)
rows['clean'] = rows['clean'].fillna(False).astype(bool)
w = cuts.pivot(index='target', columns='filter', values=['mag', 'mag_err', 'nobs', 'chi2nu']).reindex(t.target)
for f in FILTERS:
    for p in PER:
        rows[f'{f}_{p}'] = w[p][f].values if f in w[p] else np.nan
    rows[f'{f}_mag_source'] = np.where(np.isfinite(rows[f'{f}_mag']), 'forced', '')
rows['target_id'] = t.target.values
rows['target_kind'] = t.kind.values
rows['target_label'] = t.label.values
rows['simbad_name'] = t['name'].fillna('').values
rows['forced_clean'] = fc.reindex(t.target).fillna(False).astype(bool).values

c = d[d.clean & ~d.roman_source_id.isin(tid.dropna())].copy()
for f in FILTERS:
    c[f'{f}_mag_source'] = 'catalog'
for k, v in (('target_id', ''), ('target_kind', ''), ('target_label', ''), ('simbad_name', ''), ('forced_clean', False)):
    c[k] = v
cols = (['roman_source_id', 'ra', 'dec', 'class'] +
        [f'{f}_{p}' for f in FILTERS for p in PER + ('mag_source',)] +
        ['clean', 'target_id', 'target_kind', 'target_label', 'simbad_name', 'forced_clean'])
e = pd.concat([c[cols], rows[cols]], ignore_index=True).sort_values('ra', kind='stable')
for f in FILTERS:
    e[f'{f}_nobs'] = e[f'{f}_nobs'].astype('Int64')
name = f'{out}/01055_sca02_clean_export.csv'


def match(ra1, dec1, ra2, dec2, r):
    """One-to-one nearest: index into 2 for each 1 (-1 = none) and separation (arcsec)."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    c1, c2 = SkyCoord(ra1 * u.deg, dec1 * u.deg), SkyCoord(ra2 * u.deg, dec2 * u.deg)
    i, sep, _ = c1.match_to_catalog_sky(c2)
    sep = sep.arcsec
    ok = sep < r
    # one-to-one: a 2-row claimed twice goes to the closer 1-row
    order = np.argsort(sep)
    seen = set()
    for k in order:
        if not ok[k]:
            break
        if i[k] in seen:
            ok[k] = False
        seen.add(i[k])
    return np.where(ok, i, -1), sep


def SkyCoordSep(ra1, dec1, ra2, dec2):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    return SkyCoord(ra1 * u.deg, dec1 * u.deg).separation(SkyCoord(ra2 * u.deg, dec2 * u.deg)).arcsec


def offset(ra1, dec1, ra2, dec2, j):
    m = j >= 0
    dra = (ra1[m] - ra2[j[m]]) * np.cos(np.radians(dec1[m])) * 3.6e6
    ddec = (dec1[m] - dec2[j[m]]) * 3.6e6
    return np.median(dra), np.median(ddec), m.sum()


e = e.reset_index(drop=True)
ok = np.isfinite(e.ra.values)
if GAIA:
    g = pd.read_csv(GAIA)
    dt = EPOCH - 2016.0
    pmra = g.pmra.fillna(PM[0]).values
    pmdec = g.pmdec.fillna(PM[1]).values
    gra = g.ra.values + pmra * dt / 3.6e6 / np.cos(np.radians(g.dec.values))
    gdec = g.dec.values + pmdec * dt / 3.6e6
    j, sep = match(e.ra.values, e.dec.values, gra, gdec, GAIA_R)
    dra, ddec, n = offset(e.ra.values, e.dec.values, gra, gdec, j)
    print(f'Gaia: {len(g)} sources, {n} matched within {GAIA_R}\" (Roman - Gaia median {dra:.1f}, {ddec:.1f} mas)')
    m = j >= 0
    e['gaia_source_id'] = pd.array(np.where(m, g.source_id.values[np.maximum(j, 0)], 0), dtype='Int64')
    e.loc[~m, 'gaia_source_id'] = pd.NA
    e['gaia_sep_arcsec'] = np.where(m, sep, np.nan).round(4)
    for src, dst in (('phot_g_mean_mag', 'gaia_g'), ('phot_bp_mean_mag', 'gaia_bp'), ('phot_rp_mean_mag', 'gaia_rp'),
                     ('parallax', 'gaia_parallax'), ('parallax_error', 'gaia_parallax_error'), ('pmra', 'gaia_pmra'),
                     ('pmdec', 'gaia_pmdec'), ('ruwe', 'gaia_ruwe')):
        e[dst] = np.where(m, g[src].values[np.maximum(j, 0)], np.nan)
    e['gaia_variable'] = np.where(m, g.phot_variable_flag.values[np.maximum(j, 0)] == 'VARIABLE', False)
    # targets named 'Gaia DR3 N' in SIMBAD: that source, whatever the match gave (field stars move unlike the cluster)
    gpos = {int(v): k for k, v in enumerate(g.source_id.values)}
    n_fix = 0
    for r in np.nonzero(e.simbad_name.fillna('').astype(str).str.startswith('Gaia DR3').values)[0]:
        k = gpos.get(int(e.at[r, 'simbad_name'].split()[-1]))
        cur = e.at[r, 'gaia_source_id']
        if k is None or (pd.notna(cur) and int(cur) == int(g.source_id.values[k])):
            continue
        n_fix += 1
        e.at[r, 'gaia_source_id'] = int(g.source_id.values[k])
        e.at[r, 'gaia_sep_arcsec'] = round(float(SkyCoordSep(e.at[r, 'ra'], e.at[r, 'dec'], gra[k], gdec[k])), 4)
        for src, dst in (('phot_g_mean_mag', 'gaia_g'), ('phot_bp_mean_mag', 'gaia_bp'), ('phot_rp_mean_mag', 'gaia_rp'),
                         ('parallax', 'gaia_parallax'), ('parallax_error', 'gaia_parallax_error'), ('pmra', 'gaia_pmra'),
                         ('pmdec', 'gaia_pmdec'), ('ruwe', 'gaia_ruwe')):
            e.at[r, dst] = g[src].values[k]
        e.at[r, 'gaia_variable'] = g.phot_variable_flag.values[k] == 'VARIABLE'
    print(f'Gaia id taken from the SIMBAD name for {n_fix} targets')
if LC:
    from astropy.io import fits
    L = fits.getdata(LC, 'STARS')
    lra, ldec = np.asarray(L['ra'], float), np.asarray(L['dec'], float)
    j0, _ = match(e.ra.values, e.dec.values, lra, ldec, 0.3)
    dra, ddec, n0 = offset(e.ra.values, e.dec.values, lra, ldec, j0)
    lra2 = lra + dra / 3.6e6 / np.cos(np.radians(ldec))
    ldec2 = ldec + ddec / 3.6e6
    j, sep = match(e.ra.values, e.dec.values, lra2, ldec2, LC_R)
    m = j >= 0
    print(f'LC list: {len(L)} stars; Roman - LC median offset {dra:.1f}, {ddec:.1f} mas (from {n0} within 0.3"); '
          f'{m.sum()} matched within {LC_R}\" after removing it')
    jj = np.maximum(j, 0)
    e['lc_star_id'] = pd.array(np.where(m, np.asarray(L['star_id'])[jj], 0), dtype='Int64')
    e.loc[~m, 'lc_star_id'] = pd.NA
    e['lc_sep_arcsec'] = np.where(m, sep, np.nan).round(4)
    e['lc_f146_mag'] = np.where(m, np.asarray(L['mag_ab'], float)[jj], np.nan).round(4)
    e['lc_rms_rel'] = np.where(m, np.asarray(L['rms_rel'], float)[jj], np.nan)
    e['lc_candidate_type'] = np.where(m, np.char.strip(np.asarray(L['candidate_type']).astype(str))[jj], '')
    e['lc_catalogue_name'] = np.where(m, np.char.strip(np.asarray(L['catalogue_name']).astype(str))[jj], '')
    e['lc_bright_unreliable'] = np.where(m, np.asarray(L['bright_unreliable'])[jj], False)
    # the LC list has near-duplicates (split stars, 0.03-0.05" apart): count LC stars within LC_R of each row
    from scipy.spatial import cKDTree
    xyz = lambda ra, dec: np.column_stack([np.cos(np.radians(dec)) * np.cos(np.radians(ra)),
                                           np.cos(np.radians(dec)) * np.sin(np.radians(ra)), np.sin(np.radians(dec))])
    tr = cKDTree(xyz(lra2, ldec2))
    e['lc_n_within'] = [len(v) for v in tr.query_ball_point(xyz(e.ra.values, e.dec.values), np.radians(LC_R / 3600))]
    # candidates: their own star_id is the light-curve id (the candidate list says so), even if a duplicate is nearer
    pos = {int(v): k for k, v in enumerate(np.asarray(L['star_id']))}
    for r in np.nonzero(e.target_id.fillna('').astype(str).str.startswith('cand_').values)[0]:
        k = pos.get(int(e.at[r, 'target_id'][5:]))
        if k is None:
            continue
        e.at[r, 'lc_star_id'] = int(L['star_id'][k])
        e.at[r, 'lc_sep_arcsec'] = round(float(SkyCoordSep(e.at[r, 'ra'], e.at[r, 'dec'], lra2[k], ldec2[k])), 4)
        e.at[r, 'lc_f146_mag'] = round(float(L['mag_ab'][k]), 4)
        e.at[r, 'lc_rms_rel'] = float(L['rms_rel'][k])
        e.at[r, 'lc_candidate_type'] = str(L['candidate_type'][k]).strip()
        e.at[r, 'lc_catalogue_name'] = str(L['catalogue_name'][k]).strip()
        e.at[r, 'lc_bright_unreliable'] = bool(L['bright_unreliable'][k])
    # candidates: does the light-curve id match the candidate's own star_id?
    ic = e.target_id.astype(str).str.startswith('cand_')
    same = e.loc[ic, 'target_id'].str[5:].astype(int).values == e.loc[ic, 'lc_star_id'].fillna(-1).astype(int).values
    print(f'candidates: {int(same.sum())}/{int(ic.sum())} have lc_star_id == their star_id')
    lab = e.lc_candidate_type != ''
    print('LC-labelled stars in the export:', int(lab.sum()), e.loc[lab, 'lc_candidate_type'].value_counts().to_dict())
    print('of those, not among the 87 targets:', int((lab & (e.target_id.fillna('') == '')).sum()))
e[['ra', 'dec']] = e[['ra', 'dec']].round(7)          # 1e-7 deg = 0.4 mas
for f in FILTERS:
    e[[f'{f}_mag', f'{f}_mag_err']] = e[[f'{f}_mag', f'{f}_mag_err']].round(5)
    e[f'{f}_chi2nu'] = e[f'{f}_chi2nu'].round(4)
e.to_csv(name, index=False)
print(f'{len(e)} rows: {int((e.target_id.fillna("") == "").sum())} clean stars, {len(rows)} targets ({int(rows.clean.sum())} also catalog-clean, '
      f'{int(rows.forced_clean.sum())} forced-clean)  -> {name}')
print('targets without any forced magnitude:', list(rows.target_id[rows[[f'{f}_mag' for f in FILTERS]].isna().all(axis=1)]))
print('duplicate source ids:', int(e.roman_source_id.dropna().duplicated().sum()))
