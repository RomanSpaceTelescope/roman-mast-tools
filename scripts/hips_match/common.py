"""Read matching HiPS tiles: pro RGB PNG and our float FITS per filter."""
import os, glob, numpy as np
from astropy.io import fits
from PIL import Image
import json as _json
# HM_CFG = json file {pro, ours: {filter: hips dir}, ra0, dec0, name}; default = 1060 NGC 1316
_cfg = os.environ.get('HM_CFG')
if _cfg:
    CFG = _json.load(open(_cfg)); PRO = CFG['pro']; OURS = dict(CFG['ours']); RA0, DE0 = CFG['ra0'], CFG['dec0']
else:
    M = '/home/mrizzo/roman-mast-tools/s3-nexus/scratch2/mosaics'
    PRO = f'{M}/ngc1316_hips/ngc1316_composite'
    OURS = {f: f'{M}/sky-anchor-plane/filter_{f}_n{n}/filter_{f}_n{n}_hips'
            for f, n in [('F062', 36), ('F146', 18), ('F158', 18)]}
    OURS['F213'] = f'{M}/filter_F213_n18/filter_F213_n18_hips'
    RA0, DE0 = 50.6817, -37.2472
def tp(root, o, n, ext):
    return f'{root}/Norder{o}/Dir{(n//10000)*10000}/Npix{n}.{ext}'
def pro_tiles(o):
    return sorted(int(os.path.basename(p)[4:-4]) for p in glob.glob(f'{PRO}/Norder{o}/Dir*/Npix*.png'))
def read_pro(o, n):
    p = tp(PRO, o, n, 'png')
    if not os.path.exists(p): return None
    im = np.asarray(Image.open(p).convert('RGBA')).astype(float)
    return im[::-1]  # HiPS PNG is top-down; FITS tiles bottom-up
def read_ours(f, o, n):
    p = tp(OURS[f], o, n, 'fits')
    if not os.path.exists(p): return None
    return fits.getdata(p).astype(float)

import sys
sys.path.insert(0, '/home/mrizzo/roman-mast-tools')
from roman_hips import sub_index, _healpix
_inv = {}
def _invsub(w=512):
    if w not in _inv:
        s = sub_index(w); jj, ii = np.mgrid[0:w, 0:w]
        J = np.empty(w*w, int); I = np.empty(w*w, int)
        J[s.ravel()] = jj.ravel(); I[s.ravel()] = ii.ravel(); _inv[w] = (J, I)
    return _inv[w]
def sample(ra, dec, o, readers, w=512):
    """Sample HiPS at (ra,dec) deg arrays, order o. readers: dict name->fn(o,n)->array (w,w[,c]) in FITS orientation."""
    from astropy import units as u
    hp = _healpix(o + 9)
    p = hp.lonlat_to_healpix(ra.ravel()*u.deg, dec.ravel()*u.deg)
    t = p >> 18; m = p & ((1 << 18) - 1); J, I = _invsub(w)
    j, i = J[m], I[m]
    out = {}
    for name, fn in readers.items():
        res = None
        for n in np.unique(t):
            a = fn(o, int(n))
            if a is None: continue
            if res is None: res = np.full((p.size,) + a.shape[2:], np.nan)
            s = t == n; res[s] = a[j[s], i[s]]
        out[name] = None if res is None else res.reshape(ra.shape + res.shape[1:])
    return out
def tan_grid(ra0, dec0, fov_deg, npx):
    from astropy.wcs import WCS
    w = WCS(naxis=2); w.wcs.ctype = ['RA---TAN', 'DEC--TAN']; w.wcs.crval = [ra0, dec0]
    w.wcs.crpix = [npx/2+.5]*2; s = fov_deg/npx; w.wcs.cdelt = [-s, s]
    y, x = np.mgrid[0:npx, 0:npx]; r, d = w.wcs_pix2world(x, y, 0); return r, d, w
