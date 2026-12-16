"""Pair pro (GigaViewer) order-9 HiPS pixels with our bin8 mosaic pixels (nearest).
usage: pair_bin8.py OUT.npz [stride] [baseline.json]"""
import sys; sys.path.insert(0, '/home/mrizzo/roman-mast-tools/scripts/orion1083')
from common_o import *
from roman_hips import tile_lonlat
out = sys.argv[1]; st = int(sys.argv[2]) if len(sys.argv) > 2 else 2
B = load_bin8(); P, RA, DE, X = [], [], [], {f: [] for f in FILTERS}
for n in pro_tiles(9):
    p = read_pro(9, n)[::st, ::st]; ra, de = tile_lonlat(9, n); ra = ra[::st, ::st]; de = de[::st, ::st]
    ok = p[..., 3] == 255
    v = {f: nearest(*B[f], ra[ok], de[ok]) for f in FILTERS}
    g = np.all([np.isfinite(a) for a in v.values()], 0)
    P.append(p[ok][g, :3]); RA.append(ra[ok][g]); DE.append(de[ok][g]); [X[f].append(v[f][g]) for f in FILTERS]
P = np.concatenate(P); X = {f: np.concatenate(v) for f, v in X.items()}
np.savez_compressed(out, pro=P, ra=np.concatenate(RA), dec=np.concatenate(DE), **X)
print('paired pixels', len(P))
for f in FILTERS: print(f, 'percentiles 1/50/99/99.9', np.percentile(X[f], [1, 50, 99, 99.9]).round(3))
for js in sys.argv[3:]:
    rgb = render_json(js, X).astype(float); r = rgb - P
    print('baseline', os.path.basename(js), 'median|r| RGB', np.median(np.abs(r), 0).round(2), 'mean r', r.mean(0).round(2))
