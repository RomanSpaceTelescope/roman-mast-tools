"""Full-resolution colour for the 1083 snapshot: render at the native 0.11" scale, then bin.
Pixels come from each filter's HiPS order-12 FITS tiles (0.101"/px; the bin1 mosaics were not kept),
sampled (nearest HEALPix cell) onto the native mosaic grid (= bin8 grid x 8).
Per native pixel: core fill -> Pixel Clarity colour (the JSON) -> block-average BIN x BIN (float RGB).
  band:  native_rgb.py band --task I --ntasks N --bin 4 --json J --out-dir D
  merge: native_rgb.py merge --ntasks N --bin 4 --json J --out-dir D --unsharp 22 1.0 --cache OUT.npz [--fig-bin 12]
  check: native_rgb.py check --out-dir D --bin 4      (8x8 means of native F158 vs the bin8 FITS, on a crop)"""
import sys, os, argparse, time, numpy as np
sys.path.insert(0, '/home/mrizzo/roman-mast-tools'); sys.path.insert(0, '/home/mrizzo/roman-mast-tools/scripts/fig1083')
from astropy.io import fits
from astropy.wcs import WCS
from astropy import units as u
from roman_hips import _healpix, sub_index
from roman_pixclarity import ColorScheme
D = '/home/mrizzo/roman-mast-tools/s3-nexus/01083/mosaics_clean'
HIPS = lambda f: f'{D}/filter_{f}_n24/filter_{f}_n24_hips'
B8 = lambda f: f'{D}/filter_{f}_n24/filter_{f}_n24_bin8.fits'
s = sub_index(512); JI = np.empty((512*512, 2), np.int64); jj, ii = np.mgrid[0:512, 0:512]
JI[s.ravel(), 0] = jj.ravel(); JI[s.ravel(), 1] = ii.ravel()
HP = _healpix(21)

def grid_wcs(b):
    """WCS + shape of the mosaic grid binned by b (b = 1: native)."""
    h = fits.getheader(B8('F158')); w = WCS(h); ny, nx = h['MOSNY'], h['MOSNX']
    f = 8 / b; w.wcs.crpix = (np.array(w.wcs.crpix) - 0.5) * f + 0.5; w.wcs.pc = w.wcs.pc / f
    return w, (int(np.ceil(ny / b)), int(np.ceil(nx / b)))

class Tiles:
    """Order-12 FITS tiles of one filter, cached per chunk."""
    def __init__(self, f): self.root = HIPS(f); self.c = {}
    def get(self, n):
        if n not in self.c:
            p = f'{self.root}/Norder12/Dir{(n//10000)*10000}/Npix{n}.fits'
            self.c[n] = fits.getdata(p).astype(np.float32) if os.path.exists(p) else None
        return self.c[n]
    def keep(self, ns): self.c = {k: v for k, v in self.c.items() if k in ns}

def sample(tiles, t, m):
    out = np.full(t.shape, np.nan, np.float32)
    for n in np.unique(t):
        a = tiles.get(int(n))
        if a is None: continue
        k = t == n; out[k] = a[JI[m[k], 0], JI[m[k], 1]]
    tiles.keep(set(np.unique(t).tolist())); return out

def fill_cores(v):
    from skimage.morphology import reconstruction
    w = np.isfinite(v); x = np.where(w, v, np.nanmedian(v) if w.any() else 0).astype(np.float32)
    seed = x.copy(); seed[1:-1, 1:-1] = x.max(); f = reconstruction(seed, x, method='erosion')
    m = (f > 500) & (f > 2 * x); x[m] = f[m]; x[~w & ~m] = np.nan; return x, int(m.sum())

def band(a):
    t0 = time.time(); sch = ColorScheme.load(a.json); fs = [ch.filter for ch in sch.channels]
    w1, (ny, nx) = grid_wcs(1); b = a.bin; nyo = int(np.ceil(ny / b)); nxo = int(np.ceil(nx / b))
    edges = np.linspace(0, nyo, a.ntasks + 1).astype(int); r0, r1 = edges[a.task], edges[a.task + 1]
    acc = np.zeros((r1 - r0, nxo, 3), np.float32); wt = np.zeros((r1 - r0, nxo), np.float32)
    T = {f: Tiles(f) for f in fs}; CH = 64 // b * b or b    # output rows per chunk ... in native rows:
    step = 256; M = 48                                      # native rows per chunk, margin for core fill
    xs = np.arange(nx); nfill = 0
    for y0 in range(r0 * b, min(r1 * b, ny), step):
        y1 = min(y0 + step, r1 * b, ny); ya, yb = max(0, y0 - M), min(ny, y1 + M)
        yy, xx = np.mgrid[ya:yb, 0:nx]
        ra, de = w1.all_pix2world(xx.ravel(), yy.ravel(), 0); del xx, yy
        p = HP.lonlat_to_healpix(ra * u.deg, de * u.deg); del ra, de
        t = (p >> 18).astype(np.int64); m = (p & ((1 << 18) - 1)).astype(np.int64); del p
        pix = []
        for f in fs:
            v = sample(T[f], t, m).reshape(yb - ya, nx)
            if a.core_fill: v, n = fill_cores(v); nfill += n
            pix.append([v[y0 - ya:y1 - ya]] * len(sch.channels[fs.index(f)].inputs))
        rgb, ok = sch.render(pix)
        # block-average into output rows
        n = y1 - y0; ro = (y0 // b) - r0
        pad = (-n) % b; padx = (-nx) % b
        c = np.pad(rgb.astype(np.float32) * ok[..., None], ((0, pad), (0, padx), (0, 0)))
        o = np.pad(ok.astype(np.float32), ((0, pad), (0, padx)))
        c = c.reshape(-1, b, c.shape[1] // b, b, 3).sum((1, 3)); o = o.reshape(-1, b, o.shape[1] // b, b).sum((1, 3))
        acc[ro:ro + c.shape[0]] += c[:acc.shape[0] - ro]; wt[ro:ro + o.shape[0]] += o[:wt.shape[0] - ro]
        print(f'rows {y0}-{y1} of {r0*b}-{min(r1*b, ny)}  {time.time()-t0:.0f} s', flush=True)
    np.savez(f'{a.out_dir}/band_{a.task:02d}.npz', acc=acc, wt=wt, r0=r0, r1=r1, nfill=nfill)
    print('core-filled px', nfill, 'done', round(time.time() - t0), 's')

def unsharp(c, ok, amount, sigma):
    from scipy.ndimage import gaussian_filter
    L = c @ np.float32([0.2126, 0.7152, 0.0722]); w = ok.astype(np.float32)
    G = gaussian_filter(L * w, sigma, mode='nearest') / np.maximum(gaussian_filter(w, sigma, mode='nearest'), 1e-6)
    return np.clip(c + (amount * (L - G))[..., None], 0, 255)

def merge(a):
    wb, shp = grid_wcs(a.bin); acc = np.zeros(shp + (3,), np.float32); wt = np.zeros(shp, np.float32)
    for i in range(a.ntasks):
        z = np.load(f'{a.out_dir}/band_{i:02d}.npz'); acc[z['r0']:z['r1']] = z['acc']; wt[z['r0']:z['r1']] = z['wt']
    ok = wt > 0.5 * a.bin**2; c = acc / np.maximum(wt, 1)[..., None]; del acc
    fb = a.fig_bin // a.bin                    # further binning for the figure cache
    if fb > 1:
        ny, nx = (np.array(shp) // fb) * fb; c = c[:ny, :nx].reshape(ny//fb, fb, nx//fb, fb, 3).mean((1, 3))
        ok = ok[:ny, :nx].reshape(ny//fb, fb, nx//fb, fb).mean((1, 3)) > 0.5; wb, _ = grid_wcs(a.fig_bin)
    pix = 0.11 * a.fig_bin if fb > 1 else 0.11 * a.bin
    pix = np.sqrt(abs(np.linalg.det(wb.pixel_scale_matrix))) * 3600
    if a.unsharp: c = unsharp(c, ok, a.unsharp[1], a.unsharp[0] / pix); print(f'unsharp sigma {a.unsharp[0]/pix:.1f} px ({pix:.3f}"/px)')
    rgb = np.floor(np.clip(c, 0, 255) + 0.5).astype(np.uint8); rgb[~ok] = 0
    # cache key as in snapshot_figure.py (--native defaults, --core-fill)
    key = np.array([83.79, -5.195, 60.5, 44.8, 0, 0.0, 1.0, os.path.getmtime(a.json), 1.0])
    np.savez_compressed(a.cache, rgb=rgb, ok=ok, key=key, hdr=wb.to_header().tostring())
    print('wrote', a.cache, rgb.shape)

def g4(a):
    """Blurred display luminance G (sigma = unsharp sigma) on the bin-a.bin grid, from the band files."""
    from scipy.ndimage import gaussian_filter
    wb, shp = grid_wcs(a.bin); acc = np.zeros(shp + (3,), np.float32); wt = np.zeros(shp, np.float32)
    for i in range(a.ntasks):
        z = np.load(f'{a.out_dir}/band_{i:02d}.npz'); acc[z['r0']:z['r1']] = z['acc']; wt[z['r0']:z['r1']] = z['wt']
    ok = (wt > 0.5 * a.bin**2).astype(np.float32); L = (acc / np.maximum(wt, 1)[..., None]) @ np.float32([0.2126, 0.7152, 0.0722]); del acc
    pix = np.sqrt(abs(np.linalg.det(wb.pixel_scale_matrix))) * 3600; s = a.unsharp[0] / pix
    G = gaussian_filter(L * ok, s, mode='nearest') / np.maximum(gaussian_filter(ok, s, mode='nearest'), 1e-6)
    np.save(f'{a.out_dir}/G_bin{a.bin}.npy', G.astype(np.float32)); print('G', G.shape, f'sigma {s:.1f} px')

def mosaics(fs):
    """MosaicProducts per filter (full-res FITS tiles in <folder>/tiles/); all on one grid."""
    from roman_mosaic import MosaicProducts
    from roman_zoom import _same_grid
    MP = {f: MosaicProducts(f'{D}/filter_{f}_n24') for f in fs}
    ref = MP[fs[0]].grid
    for f in fs: assert MP[f].tiles and _same_grid(MP[f].grid, ref), f
    return MP

def native_chunk(a, sch, fs, T, w1, nx, ny, y0, y1, x0=0, x1=None, G=None):
    """Native RGB (float) of grid rows y0:y1, cols x0:x1, + ok mask; core fill; unsharp from G (bin a.bin)."""
    x1 = nx if x1 is None else x1; M = 48; ya, yb = max(0, y0 - M), min(ny, y1 + M); xa, xb = max(0, x0 - M), min(nx, x1 + M)
    if not isinstance(T, dict) or not isinstance(next(iter(T.values())), Tiles):      # real mosaic tiles
        sample_f = lambda f: T[f].load(1, (xa, xb, ya, yb), quiet=True)[0]
    else:                                                                              # HiPS order-12 tiles
        yy, xx = np.mgrid[ya:yb, xa:xb]; ra, de = w1.all_pix2world(xx.ravel(), yy.ravel(), 0); del xx, yy
        p = HP.lonlat_to_healpix(ra * u.deg, de * u.deg); del ra, de
        t = (p >> 18).astype(np.int64); m = (p & ((1 << 18) - 1)).astype(np.int64); del p
        sample_f = lambda f: sample(T[f], t, m).reshape(yb - ya, xb - xa)
    pix = []; nf = 0
    for f in fs:
        v = sample_f(f)
        if a.core_fill: v, n = fill_cores(v); nf += n
        pix.append([v[y0 - ya:y1 - ya, x0 - xa:x1 - xa]] * len(sch.channels[fs.index(f)].inputs))
    rgb, ok = sch.render(pix); c = rgb.astype(np.float32)
    if G is not None and a.unsharp:
        from scipy.ndimage import map_coordinates
        b = a.bin; yy = (np.arange(y0, y1) + 0.5) / b - 0.5; xx = (np.arange(x0, x1) + 0.5) / b - 0.5
        g0 = max(0, int(yy[0]) - 2); g1 = min(G.shape[0], int(yy[-1]) + 3); Gs = np.asarray(G[g0:g1], np.float32)
        Y, X = np.meshgrid(yy - g0, xx, indexing='ij'); Gu = map_coordinates(Gs, [Y.ravel(), X.ravel()], order=1, mode='nearest').reshape(Y.shape)
        L = c @ np.float32([0.2126, 0.7152, 0.0722])
        if a.detail_smooth > 0:
            from scipy.ndimage import gaussian_filter
            L = gaussian_filter(L, a.detail_smooth)
        c = np.clip(c + (a.unsharp[1] * (L - Gu))[..., None], 0, 255)
    out = np.floor(c + 0.5).astype(np.uint8); out[~ok] = 0
    return out, ok, nf

def fullband(a):
    """Native-resolution RGB of band a.task, rows written top-down (picture order) as raw uint8."""
    t0 = time.time(); sch = ColorScheme.load(a.json); fs = [ch.filter for ch in sch.channels]
    w1, (ny, nx) = grid_wcs(1); G = np.load(f'{a.out_dir}/G_bin{a.bin}.npy', mmap_mode='r')
    edges = np.linspace(0, ny, a.ntasks + 1).astype(int); r0, r1 = edges[a.task], edges[a.task + 1]
    T = mosaics(fs); out = np.zeros((r1 - r0, nx, 3), np.uint8)   # in RAM: S3 mounts take no random writes
    nf = 0
    for y0 in range(r0, r1, 256):
        y1 = min(y0 + 256, r1); c, ok, n = native_chunk(a, sch, fs, T, w1, nx, ny, y0, y1, G=G); nf += n
        out[r1 - y1:r1 - y0] = c[::-1]          # band file is top-down: its row 0 = grid row r1-1
        print(f'rows {y0}-{y1} of {r0}-{r1}  {time.time()-t0:.0f} s', flush=True)
    np.save(f'{a.out_dir}/full_{a.task:02d}.npy', out); print('core-filled px', nf, 'done', round(time.time() - t0), 's')

def test(a):
    """Trapezium crop at native: no unsharp / unsharp on L / unsharp on L smoothed by 1 px."""
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    sch = ColorScheme.load(a.json); fs = [ch.filter for ch in sch.channels]; w1, (ny, nx) = grid_wcs(1)
    G = np.load(f'{a.out_dir}/G_bin{a.bin}.npy', mmap_mode='r'); T = {f: Tiles(f) for f in fs}
    x, y = w1.all_world2pix(83.8186, -5.3897, 0); x, y = int(x), int(y); h = 700
    ims = []
    for us, ds, lab in [(None, 0, 'no unsharp'), (a.unsharp, 0, 'unsharp on native L'), (a.unsharp, 1.0, 'unsharp, detail L smoothed 1 px')]:
        a.unsharp, a.detail_smooth = us, ds
        c, ok, _ = native_chunk(a, sch, fs, T, w1, nx, ny, y - h, y + h, x - h, x + h, G=G); ims.append((lab, c))
    plt.rcParams['font.family'] = 'serif'; fig, ax = plt.subplots(2, 3, figsize=(18, 12))
    for j, (lab, c) in enumerate(ims):
        ax[0, j].imshow(c, origin='lower'); ax[0, j].set_title(f'{lab}  (1400² native px, 0.11″)')
        ax[1, j].imshow(c[h - 150:h + 150, h - 150:h + 150], origin='lower', interpolation='nearest'); ax[1, j].set_title('centre 300² px')
        [q.set_xticks([]) or q.set_yticks([]) for q in ax[:, j]]
    fig.tight_layout(); fig.savefig(a.cache, dpi=80); print('wrote', a.cache)

def check(a):
    """8x8 means of native-sampled F158 vs the bin8 FITS on a 400x400 bin8 crop near the Trapezium."""
    w1, (ny, nx) = grid_wcs(1); y0, x0, n = 3440, 3440, 400
    yy, xx = np.mgrid[y0*8:(y0+n)*8, x0*8:(x0+n)*8]; ra, de = w1.all_pix2world(xx.ravel(), yy.ravel(), 0)
    p = HP.lonlat_to_healpix(ra*u.deg, de*u.deg); v = sample(Tiles('F158'), p >> 18, p & ((1 << 18) - 1)).reshape(n*8, n*8)
    m8 = np.nanmean(v.reshape(n, 8, n, 8), (1, 3)); b8 = fits.getdata(B8('F158'))[y0:y0+n, x0:x0+n]
    r = m8 / b8; print('native(8x8 mean)/bin8: median', np.nanmedian(r).round(4), ' 16-84%', np.nanpercentile(r, [16, 84]).round(4),
                         ' corr', np.corrcoef(np.log(np.clip(m8, .01, None)).ravel(), np.log(np.clip(b8, .01, None)).ravel())[0, 1].round(4))

ap = argparse.ArgumentParser(); ap.add_argument('mode', choices=['band', 'merge', 'check', 'g4', 'fullband', 'test'])
ap.add_argument('--task', type=int, default=int(os.environ.get('SLURM_ARRAY_TASK_ID', 0)))
ap.add_argument('--ntasks', type=int, default=16); ap.add_argument('--bin', type=int, default=4)
ap.add_argument('--json', default='/home/mrizzo/roman-mast-tools/notes/figures/orion1083/orion1083_match_gigaviewer.json')
ap.add_argument('--out-dir', default=f'{D}/native_rgb'); ap.add_argument('--no-core-fill', dest='core_fill', action='store_false')
ap.add_argument('--unsharp', nargs=2, type=float, default=None); ap.add_argument('--cache', default=f'{D}/snapshot_rgb_cache_native_full.npz')
ap.add_argument('--fig-bin', type=int, default=4); ap.add_argument('--detail-smooth', type=float, default=0.0)
a = ap.parse_args(); os.makedirs(a.out_dir, exist_ok=True); {'band': band, 'merge': merge, 'check': check, 'g4': g4, 'fullband': fullband, 'test': test}[a.mode](a)
