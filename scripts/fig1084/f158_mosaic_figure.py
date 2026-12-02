"""Rebuild 1084 F158 mosaic figure (Pixel Clarity look) + WFI SCA footprint.

Stage 1 (SLURM, reads the 14 GB mosaic once):
    python scripts/fig1084/f158_mosaic_figure.py bin  --block 24
Stage 2 (login node, seconds; tweak freely):
    python scripts/fig1084/f158_mosaic_figure.py plot --vmin 0.1 --vmax 3 --stretch asinh
"""
import argparse, json, numpy as np
from pathlib import Path

D = Path('s3-nexus/01084/mosaics_selfcal/filter_F158_n185')
MOS = D / 'filter_F158_n185_bin1.fits'


def do_bin(a):
    from astropy.io import fits
    b = a.block
    with fits.open(MOS, memmap=True) as h:
        data, hdr = h[0].data, h[0].header
        ny, nx = data.shape
        out = np.full((ny // b, nx // b), np.nan, np.float32)
        for j in range(ny // b):                 # one strip of rows at a time
            s = np.asarray(data[j * b:(j + 1) * b, :(nx // b) * b], np.float32)
            s = s.reshape(b, nx // b, b).transpose(1, 0, 2).reshape(nx // b, -1)
            with np.errstate(all='ignore'):
                out[j] = (np.nanmedian(s, 1) if a.stat == 'median' else np.nanmean(s, 1))
            if j % 100 == 0: print(j, ny // b, flush=True)
    np.savez_compressed(a.cache, img=out, block=b, header=hdr.tostring())
    print('wrote', a.cache)


def compass(ax, w, shape, L=0.07, gap=0.05):
    """N/E arrows (black-outlined white FancyArrows, as in fig1047), top-left."""
    from matplotlib.patches import FancyArrow
    import matplotlib.patheffects as pe
    ny, nx = shape
    x0, y0 = gap * nx + L * nx, ny - gap * ny - L * nx
    ra, dec = w.wcs_pix2world(x0, y0, 0)
    vecs = []
    for dra, ddec, t in [(0, 1, 'N'), (1 / np.cos(np.radians(dec)), 0, 'E')]:
        x1, y1 = w.wcs_world2pix(ra + dra / 60, dec + ddec / 60, 0)
        v = np.array([x1 - x0, y1 - y0]); vecs.append((L * nx * v / np.hypot(*v), t))
    s = nx / 1000
    for fc, ec, lw, z in [('k', 'k', 2.0, 5), ('w', 'none', 0, 6)]:
        for v, t in vecs:
            ax.add_patch(FancyArrow(x0, y0, *v, width=3 * s, head_width=12 * s,
                         head_length=15 * s, length_includes_head=True, fc=fc, ec=ec,
                         lw=lw, alpha=0.85 if fc == 'k' else 1, zorder=z))
    for v, t in vecs:
        ax.text(x0 + 1.25 * v[0], y0 + 1.25 * v[1], t, color='w', fontsize=11, ha='center',
                va='center', zorder=7, path_effects=[pe.withStroke(linewidth=2, foreground='k')])


def scalebar(ax, w, shape, arcmin):
    import matplotlib.patheffects as pe
    ny, nx = shape
    pscale = np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))) * 60   # arcmin/px
    Lb = arcmin / pscale
    x0, y0 = 0.03 * nx, 0.04 * ny
    ax.plot([x0, x0 + Lb], [y0, y0], 'w-', lw=2, zorder=7,
            path_effects=[pe.withStroke(linewidth=4, foreground='k')])
    ax.text(x0 + Lb / 2, y0 + 0.012 * ny, f"{arcmin:g}′", color='w', fontsize=11,
            ha='center', va='bottom', zorder=7,
            path_effects=[pe.withStroke(linewidth=2, foreground='k')])


def do_plot(a):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt, pandas as pd
    from matplotlib.colors import LogNorm, Normalize
    from astropy.visualization import ImageNormalize, AsinhStretch, LogStretch, LinearStretch
    from astropy.io import fits
    from astropy.wcs import WCS
    plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
    z = np.load(a.cache)
    img, b = z['img'], int(z['block'])
    hdr = fits.Header.fromstring(str(z['header']))
    w = WCS(hdr).slice((slice(None, None, b), slice(None, None, b)))  # binned WCS
    if a.north_up:   # resample onto a north-up / east-left TAN grid (as Pixel Clarity)
        from reproject import reproject_interp
        from reproject.mosaicking import find_optimal_celestial_wcs
        wn, shp = find_optimal_celestial_wcs([(img, w)], projection='TAN')
        img, _ = reproject_interp((img, w), wn, shape_out=shp, order='bilinear')
        w = wn
    if a.ra_range and a.dec_range:   # crop to an RA (hours) × Dec (deg) box
        xs, ys = w.wcs_world2pix([15 * a.ra_range[0], 15 * a.ra_range[1]] * 2,
                                 [a.dec_range[0]] * 2 + [a.dec_range[1]] * 2, 0)
        x0, x1 = int(max(xs.min(), 0)), int(min(xs.max(), img.shape[1]))
        y0, y1 = int(max(ys.min(), 0)), int(min(ys.max(), img.shape[0]))
        img, w = img[y0:y1, x0:x1], w[y0:y1, x0:x1]
    st = {'asinh': AsinhStretch(a.asinh_a), 'log': LogStretch(), 'linear': LinearStretch()}[a.stretch]
    norm = ImageNormalize(vmin=a.vmin, vmax=a.vmax, stretch=st, clip=False)

    fig = plt.figure(figsize=(a.width, a.width * img.shape[0] / img.shape[1] * 0.92),
                     facecolor=a.bg)
    ax = fig.add_subplot(projection=w, facecolor=a.bg)
    im = ax.imshow(img, origin='lower', cmap=a.cmap, norm=norm, interpolation='nearest')
    fg = a.fg
    for c, lab in zip(ax.coords, ['Right Ascension (ICRS)', 'Declination (ICRS)']):
        c.set_axislabel(lab, color=fg); c.set_ticklabel(color=fg, size=8)
        c.set_ticks(color=fg); c.frame.set_color(fg)
    ax.coords[0].set_major_formatter('hh:mm'); ax.coords[1].set_major_formatter('dd:mm')

    if a.footprint:   # SCA outlines (mosaic px, 8 points per SCA), shifted by --member offset
        f = pd.read_csv(D / 'mosaic_footprint.csv')
        dx = dy = 0.0
        if a.member is not None:     # members' MAST pointing offsets, arcsec → mosaic px
            m = pd.read_csv(D / 'mosaic_members.csv').iloc[a.member]
            ps = np.sqrt(abs(np.linalg.det(WCS(hdr).pixel_scale_matrix))) * 3600
            dx, dy = m.dx_arcsec / ps, m.dy_arcsec / ps
        w0 = WCS(hdr)
        for sca, g in f.groupby('sca'):
            r, d = w0.wcs_pix2world(np.r_[g.x, g.x.iloc[0]] + dx, np.r_[g.y, g.y.iloc[0]] + dy, 0)
            x, y = w.wcs_world2pix(r, d, 0)
            ax.plot(x, y, a.fp_ls, color=a.fp_color, lw=a.fp_lw, alpha=a.fp_alpha, zorder=4)
            if a.fp_labels:
                ax.text(x[:-1].mean(), y[:-1].mean(), f'{sca:02d}',
                        color=a.fp_color, fontsize=a.fp_fontsize, ha='center', va='center',
                        alpha=a.fp_alpha, zorder=4)
    if a.boxes:
        import matplotlib.patheffects as pe
        for k, (r0, r1, d0, d1) in enumerate(a.box, 1):
            t = np.linspace(0, 1, 50)   # edges sampled densely: RA/Dec lines curve slightly
            r = 15 * np.r_[r0 + (r1 - r0) * t, np.full(50, r1), r1 - (r1 - r0) * t, np.full(50, r0)]
            d = np.r_[np.full(50, d0), d0 + (d1 - d0) * t, np.full(50, d1), d1 - (d1 - d0) * t]
            x, y = w.wcs_world2pix(r, d, 0)
            ax.plot(x, y, '-', color=a.box_color, lw=a.box_lw, zorder=8,
                    path_effects=[pe.withStroke(linewidth=a.box_lw + 1.5, foreground='k')])
            ax.text(x.mean(), y.max() + 0.012 * img.shape[0], f'Cutout {k}', color=a.box_color,
                    fontsize=10, ha='center', va='bottom', zorder=8,
                    path_effects=[pe.withStroke(linewidth=2, foreground='k')])
    ax.set_xlim(-0.5, img.shape[1] - 0.5); ax.set_ylim(-0.5, img.shape[0] - 0.5)
    compass(ax, w, img.shape)
    scalebar(ax, w, img.shape, a.bar)
    cb = fig.colorbar(im, ax=ax, pad=0.01, fraction=0.03, extend='both')
    cb.set_label('MJy/sr', color=fg); cb.ax.tick_params(colors=fg, labelsize=8)
    cb.outline.set_edgecolor(fg)
    if a.ticks: cb.set_ticks(a.ticks); cb.set_ticklabels([f'{t:g}' for t in a.ticks])
    fig.savefig(a.out, dpi=a.dpi, bbox_inches='tight', facecolor=a.bg)
    fig.savefig(str(a.out).replace('.pdf', '.png'), dpi=150, bbox_inches='tight', facecolor=a.bg)
    print('wrote', a.out)


p = argparse.ArgumentParser()
p.add_argument('stage', choices=['bin', 'plot'])
p.add_argument('--cache', default=str(D / 'F158_figure_bin24.npz'))
p.add_argument('--block', type=int, default=24, help='bin factor (px)')
p.add_argument('--stat', default='mean', choices=['mean', 'median'])
p.add_argument('--out', default=str(D / 'F158_figure_footprint.pdf'))
p.add_argument('--vmin', type=float, default=0.125, help='sky ≈ 0.128 MJy/sr'); p.add_argument('--vmax', type=float, default=3.0)
p.add_argument('--stretch', default='log', choices=['asinh', 'log', 'linear'])
p.add_argument('--asinh-a', type=float, default=0.05)
p.add_argument('--ticks', type=float, nargs='*', default=[0.2, 0.5, 1, 2, 3])
p.add_argument('--cmap', default='gray'); p.add_argument('--bg', default='white')
p.add_argument('--fg', default='black'); p.add_argument('--bar', type=float, default=10, help="arcmin")
p.add_argument('--width', type=float, default=10.4); p.add_argument('--dpi', type=int, default=600)
p.add_argument('--ra-range', type=float, nargs=2, default=[17.494, 17.738], help='hours; as F158_figure.pdf')
p.add_argument('--dec-range', type=float, nargs=2, default=[72.815, 73.485], help='deg')
p.add_argument('--no-crop', dest='ra_range', action='store_const', const=None)
p.add_argument('--native', dest='north_up', action='store_false', help='keep mosaic grid orientation')
p.add_argument('--no-footprint', dest='footprint', action='store_false')
p.add_argument('--member', type=int, default=None,
               help='shift footprint to this mosaic_members.csv row (default: first exposure)')
p.add_argument('--fp-color', default='#4fc3f7'); p.add_argument('--fp-lw', type=float, default=0.8)
p.add_argument('--fp-alpha', type=float, default=0.45); p.add_argument('--fp-ls', default='--')
p.add_argument('--fp-labels', action='store_true', help='write SCA numbers')
# cutout boxes: RA0 RA1 (h) Dec0 Dec1 (deg), read off patch1/2_figure.pdf ticks (±2")
CUT = [(17 + 40/60 + 0.1/3600, 17 + 40/60 + 46.2/3600, 73 + 5/60 + 7/3600, 73 + 8/60 + 15/3600),
       (17 + 33/60 + 15.8/3600, 17 + 34/60 + 18.6/3600, 72 + 57/60 + 8/3600, 73 + 0/60 + 30/3600)]
p.add_argument('--box', type=float, nargs=4, action='append', default=None,
               metavar=('RA0h', 'RA1h', 'DEC0', 'DEC1'), help='cutout box (repeat); default = patch1, patch2')
p.add_argument('--box-color', default='#ffd54f'); p.add_argument('--box-lw', type=float, default=1.2)
p.add_argument('--no-boxes', dest='boxes', action='store_false')
p.add_argument('--fp-fontsize', type=float, default=7)
a = p.parse_args()
if a.box is None: a.box = CUT
do_bin(a) if a.stage == 'bin' else do_plot(a)
