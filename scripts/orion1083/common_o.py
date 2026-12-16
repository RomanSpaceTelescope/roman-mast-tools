"""Shared paths/helpers: GigaViewer Orion HiPS (pro) vs our 1083 bin8 mosaics."""
import sys, glob, os, numpy as np
sys.path.insert(0, '/home/mrizzo/roman-mast-tools')
from astropy.io import fits
from astropy.wcs import WCS
from PIL import Image
M = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01083/mosaics_clean'
PRO = f'{M}/orion_hips_pro/orion_hips/orion_composite'
FILTERS = ['F062', 'F106', 'F146', 'F158', 'F213']
def bin8_path(f): return f'{M}/filter_{f}_n24/filter_{f}_n24_bin8.fits'
def load_bin8():
    """dict filter -> (data float32, WCS). All five share one grid (checked)."""
    out = {}
    for f in FILTERS:
        with fits.open(bin8_path(f), memmap=False) as h:
            out[f] = (h[0].data.astype(np.float32), WCS(h[0].header))
    return out
def pro_tiles(o):
    return sorted(int(os.path.basename(p)[4:-4]) for p in glob.glob(f'{PRO}/Norder{o}/Dir*/Npix*.png'))
def read_pro(o, n):
    p = f'{PRO}/Norder{o}/Dir{(n//10000)*10000}/Npix{n}.png'
    if not os.path.exists(p): return None
    return np.asarray(Image.open(p).convert('RGBA')).astype(np.float32)[::-1]   # PNG top-down -> FITS order
def nearest(data, wcs, ra, dec):
    x, y = wcs.all_world2pix(ra, dec, 0); i = np.rint(x).astype(int); j = np.rint(y).astype(int)
    ok = (i >= 0) & (j >= 0) & (i < data.shape[1]) & (j < data.shape[0])
    v = np.full(ra.shape, np.nan, np.float32); v[ok] = data[j[ok], i[ok]]; return v
def render_json(path, pix):
    """Render a Pixel Clarity JSON on dict filter -> array."""
    from roman_pixclarity import ColorScheme as PixClarity
    pc = PixClarity.load(path)
    return pc.render([[pix[ch.filter]] * len(ch.inputs) for ch in pc.channels])[0]
def pro_on_grid(wcs, shape, x0=0, y0=0, st=1):
    """Pro RGBA (order 9, nearest cell) on the bin8 grid rows y0::st, cols x0::st."""
    from roman_hips import _healpix, sub_index
    from astropy import units as u
    yy, xx = np.mgrid[y0:shape[0]:st, x0:shape[1]:st]
    ra, de = wcs.all_pix2world(xx, yy, 0)
    p = _healpix(18).lonlat_to_healpix(ra.ravel()*u.deg, de.ravel()*u.deg)
    t = p >> 18; m = p & ((1 << 18) - 1); s = sub_index(512)
    J = np.empty(512*512, int); I = np.empty(512*512, int); jj, ii = np.mgrid[0:512, 0:512]
    J[s.ravel()] = jj.ravel(); I[s.ravel()] = ii.ravel()
    out = np.zeros((p.size, 4), np.float32)
    for n in np.unique(t):
        a = read_pro(9, int(n))
        if a is not None: k = t == n; out[k] = a[J[m[k]], I[m[k]]]
    return out.reshape(yy.shape + (4,))
