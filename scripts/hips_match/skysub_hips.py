"""Display-only sky removal on a FITS HiPS: subtract smooth_sky.py's polynomial minus its
value at the field centre (so the level there, and fitted colour limits, are unchanged).
Writes a new HiPS folder with the same name (FITS tiles + properties + Moc).
usage: skysub_hips.py IN_HIPS SKY.json OUT_HIPS [--workers N]"""
import sys, os, glob, json, shutil, argparse, numpy as np
from concurrent.futures import ProcessPoolExecutor
from astropy.io import fits
sys.path.insert(0, '/home/mrizzo/roman-mast-tools'); from roman_hips import tile_lonlat
ap = argparse.ArgumentParser(); ap.add_argument('inp'); ap.add_argument('sky'); ap.add_argument('out')
ap.add_argument('--workers', type=int, default=8); A = ap.parse_args()
S = json.load(open(A.sky)); T = [tuple(t) for t in S['terms']]; C = np.array(S['coef'])
def sky(ra, de):
    u = (ra - S['ra0']) * np.cos(np.radians(S['dec0'])) / S['scale_deg']; v = (de - S['dec0']) / S['scale_deg']
    u = (u + 180 / S['scale_deg']) % (360 / S['scale_deg']) - 180 / S['scale_deg']   # RA wrap
    return sum(c * u**i * v**k for c, (i, k) in zip(C, T)) - C[T.index((0, 0))]
def one(p):
    o = int(p.split('Norder')[1].split('/')[0]); n = int(os.path.basename(p)[4:-5])
    h = fits.open(p); d = h[0].data.astype(np.float32); w = d.shape[0]
    ra, de = tile_lonlat(o, n, w); d = d - sky(np.asarray(ra), np.asarray(de)).reshape(d.shape).astype(np.float32)
    q = p.replace(A.inp, A.out); os.makedirs(os.path.dirname(q), exist_ok=True)
    fits.writeto(q, d, h[0].header, overwrite=True); return 1
tiles = sorted(glob.glob(f'{A.inp}/Norder*/Dir*/Npix*.fits'))
os.makedirs(A.out, exist_ok=True)
for f in ('properties', 'Moc.fits'):
    if os.path.exists(f'{A.inp}/{f}'): shutil.copy(f'{A.inp}/{f}', A.out)
with ProcessPoolExecutor(A.workers) as ex: k = sum(ex.map(one, tiles, chunksize=32))
print(A.inp, '->', A.out, k, 'tiles; centre level kept', round(C[T.index((0, 0))], 4))
