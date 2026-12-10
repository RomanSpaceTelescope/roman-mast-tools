"""IRSA + HEASARC pointed-observation checks at the 1084 multi-filter centre (264.175, 73.106), r = 0.9 deg."""
import warnings; warnings.filterwarnings('ignore')
from astropy.coordinates import SkyCoord; import astropy.units as u
from astroquery.heasarc import Heasarc
from astroquery.ipac.irsa import Irsa
c = SkyCoord(264.175, 73.106, unit='deg'); R = 0.9*u.deg
for tab in ['chanmaster', 'xmmmaster', 'swiftmastr', 'nustarmaster', 'suzamaster', 'rosmaster', 'ascamaster', 'xrismmastr', 'nicermastr', 'ixpemaster', 'einstein', 'exomaster']:
    try:
        t = Heasarc.query_region(c, catalog=tab, radius=R)
        cols = [x for x in ('obsid', 'name', 'ra', 'dec', 'exposure', 'time') if x in t.colnames]
        print(f'HEASARC {tab}: {len(t)}'); print(t[cols][:15]) if len(t) else None
    except Exception as e: print(f'HEASARC {tab}: ERROR {type(e).__name__} {str(e)[:80]}')
for tab in ['spitzer.sha_aor', 'allwise_p3as_psd', 'ztf.ztf_current_meta_sci', 'spherex.obscore', 'akari_irc', 'herschel.observations', 'iraspsc', 'planck_c030']:
    try:
        t = Irsa.query_region(c, catalog=tab, spatial='Cone', radius=R)
        print(f'IRSA {tab}: {len(t)} rows')
    except Exception as e: print(f'IRSA {tab}: ERROR {type(e).__name__} {str(e)[:80]}')
try:
    print('IRSA tables with spherex/euclid:', [n for n in Irsa.list_catalogs() if any(k in n.lower() for k in ('spherex', 'euclid', 'herschel', 'sha'))][:30])
except Exception as e: print('list_catalogs', e)
