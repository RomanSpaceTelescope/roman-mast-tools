"""Money plot on the bin8 grid: pro | ours (baseline JSON) | ours (fit) | fit - pro.
usage: render_bin8.py FIT.json(fit2 or pixclarity) BASE.json OUT.png [x0 x1 y0 y1 (bin8 px)] [step]"""
import sys; sys.path.insert(0, '/home/mrizzo/roman-mast-tools/scripts/orion1083')
sys.path.insert(0, '/home/mrizzo/roman-mast-tools/scripts/hips_match')
from common_o import *
import json, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from roman_hips import _healpix, sub_index
from astropy import units as u
fitj, basej, out = sys.argv[1:4]
B = load_bin8(); ny, nx = B['F158'][0].shape
x0, x1, y0, y1 = map(int, sys.argv[4:8]) if len(sys.argv) > 7 else (0, nx, 0, ny)
st = int(sys.argv[8]) if len(sys.argv) > 8 else max(1, (x1 - x0) // 1500)
pix = {f: B[f][0][y0:y1:st, x0:x1:st] for f in FILTERS}
yy, xx = np.mgrid[y0:y1:st, x0:x1:st]; ra, de = B['F158'][1].all_pix2world(xx, yy, 0)
# pro sampled at order 9 (nearest HEALPix cell)
hp = _healpix(18); p = hp.lonlat_to_healpix(ra.ravel()*u.deg, de.ravel()*u.deg)
t = p >> 18; m = p & ((1 << 18) - 1); s = sub_index(512); J = np.empty(512*512, int); I = np.empty(512*512, int)
jj, ii = np.mgrid[0:512, 0:512]; J[s.ravel()] = jj.ravel(); I[s.ravel()] = ii.ravel()
pro = np.zeros((p.size, 4), np.float32)
for n in np.unique(t):
    a = read_pro(9, int(n))
    if a is None: continue
    k = t == n; pro[k] = a[J[m[k]], I[m[k]]]
pro = pro.reshape(ra.shape + (4,)); have = pro[..., 3] == 255
def fit_rgb(js):
    f = json.load(open(js))
    if f.get('format') == 'pixel-clarity-color': return render_json(js, pix).astype(float)
    acc = 0
    for k, flt in enumerate(f['filters']):
        x = np.clip((pix[flt] - f['lo'][k]) / (f['hi'][k] - f['lo'][k]), 0, 1); a = f['a'][k]
        y = np.log10(a * x + 1) / np.log10(a); acc = acc + y[..., None] * np.array([m[k] for m in f['M']])
    c = np.clip(acc, 0, 1).reshape(-1, 3)
    if f.get('sat', 1) != 1:
        from roman_pixclarity import apply_look
        return apply_look(np.floor(255*c + .5), f['sat'], f['floor']).reshape(acc.shape)
    return (255 * c).reshape(acc.shape)
ours = fit_rgb(fitj); base = fit_rgb(basej)
ok = have & np.all(np.isfinite(ours), -1)
d = ours - pro[..., :3]; db = base - pro[..., :3]
print('fit  median|r| RGB', np.median(np.abs(d[ok]), 0).round(2), ' baseline', np.median(np.abs(db[ok]), 0).round(2))
plt.rcParams['font.family'] = 'serif'
fig, ax = plt.subplots(1, 4, figsize=(24, 6.6 * (y1 - y0) / (x1 - x0) + 0.8))
show = lambda a, im, ti: (a.imshow(np.clip(im, 0, 255).astype(np.uint8), origin='lower'), a.set_title(ti), a.set_xticks([]), a.set_yticks([]))
blank = lambda im: np.where(ok[..., None], im, 0)
show(ax[0], blank(pro[..., :3]), 'GigaViewer composite (order 9)')
show(ax[1], blank(base), f'ours, {os.path.basename(basej)}\nmedian |Δ| RGB {np.median(np.abs(db[ok]), 0).round(1)}')
show(ax[2], blank(ours), f'ours, fitted transform\nmedian |Δ| RGB {np.median(np.abs(d[ok]), 0).round(1)}')
show(ax[3], blank(np.clip(128 + 2 * d, 0, 255)), 'fit − pro (128 + 2Δ, per channel)')
fig.tight_layout(); fig.savefig(out, dpi=90); print('wrote', out)
