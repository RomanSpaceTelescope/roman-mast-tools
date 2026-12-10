"""Direct (non-VizieR) coverage checks at the same 9 points: PS1 + GALEX via MAST catalogs, Legacy Surveys DR10 via its cutout service, SDSS via SkyServer."""
import numpy as np, pandas as pd, requests, warnings; warnings.filterwarnings('ignore')
from astroquery.mast import Catalogs
D = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/analysis/overlap/'
c = pd.read_csv(D + 'filter_coverage_cells.csv'); c = c[c.n >= 2]
pts = c.iloc[np.random.default_rng(1).choice(len(c), 9, replace=False)][['ra', 'dec']].values
out = []
for ra, dec in pts:
    r = {'ra': round(ra, 3), 'dec': round(dec, 3)}
    for cat in ['Panstarrs', 'Galex']:
        try: r[cat] = len(Catalogs.query_region(f'{ra} {dec}', radius=0.03, catalog=cat))
        except Exception as e: r[cat] = type(e).__name__
    for lyr in ['ls-dr10', 'ls-dr9-north']:
        try:
            q = requests.get(f'https://www.legacysurvey.org/viewer/fits-cutout?ra={ra}&dec={dec}&layer={lyr}&pixscale=1&size=60&bands=r', timeout=60)
            from astropy.io import fits; import io
            d = fits.getdata(io.BytesIO(q.content)); r[lyr] = f'{np.mean(d != 0):.2f}'
        except Exception as e: r[lyr] = type(e).__name__
    try:
        q = requests.get('https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch',
                         params={'cmd': f'select count(*) as n from dbo.fGetNearbyObjEq({ra},{dec},2)', 'format': 'json'}, timeout=60)
        r['SDSS_dr18'] = q.json()[0]['Rows'][0]['n']
    except Exception as e: r['SDSS_dr18'] = type(e).__name__
    print(r, flush=True); out.append(r)
pd.DataFrame(out).to_csv(D + 'direct_checks.csv', index=False)
