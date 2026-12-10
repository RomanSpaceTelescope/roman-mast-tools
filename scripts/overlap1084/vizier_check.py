"""Count catalog rows within 0.3 deg of the 1084 centre: is the survey there?"""
from astroquery.vizier import Vizier
from astropy.coordinates import SkyCoord
import astropy.units as u
c = SkyCoord(264.125, 73.13, unit='deg')
cats = {'SDSS DR16': 'V/154/sdss16', 'GALEX GR6/7 AIS': 'II/335/galex_ais', 'LoTSS DR2': 'J/A+A/659/A1/catalog',
        'PS1 DR1': 'II/349/ps1', 'unWISE': 'II/363/unwise', 'CatWISE2020': 'II/365/catwise', '2MASS': 'II/246/out',
        'LAMOST DR5': 'V/164/dr5', 'NVSS': 'VIII/65/nvss', 'VLASS QL': 'J/ApJS/255/30/comp', 'ROSAT 2RXS': 'IX/58/2rxs',
        'XMM 4XMM-DR13': 'IX/69/xmm4d13s', 'Chandra CSC2': 'IX/57/csc2master', 'Swift 2SXPS': 'IX/58/2sxps',
        'Legacy DR10 (VII/?)': 'VII/292/north', 'UNIONS?': 'J/AJ/165/23', 'eRASS1': 'J/A+A/682/A34/erass1-m',
        'Gaia DR3': 'I/355/gaiadr3', 'DESI DR1 zcat': 'V/161', 'Planck PCCS2 857': 'J/A+A/594/A26/pccs857'}
v = Vizier(row_limit=5000, timeout=60)
for name, cat in cats.items():
    try:
        r = v.query_region(c, radius=0.3*u.deg, catalog=cat)
        print(f'{name:22s} {cat:28s} ' + (', '.join(f'{t.meta.get("name","?")}:{len(t)}' for t in r) or 'no rows / no table'), flush=True)
    except Exception as e:
        print(f'{name:22s} {cat:28s} ERROR {type(e).__name__}', flush=True)
