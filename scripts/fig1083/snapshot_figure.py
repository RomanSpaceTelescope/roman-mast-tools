"""1083 Orion snapshot figure: 5-filter Pixel Clarity colour of the bin8 mosaics.

Rebuilds s3-nexus/01083/mosaics_clean/snapshot_figure.pdf from the
filter_*_bin8.fits mosaics and the Pixel Clarity colour file
snapshot_mosaic_color.json (limits, log stretch, mix, saturation "look").

Steps
  1. read each channel's input mosaic (all share one 6912x7228 TAN grid),
  2. reproject onto a frame with Dec along +x (N right) and RA along +y
     (E up), at the native pixel scale, over --center / --size,
  3. colour with roman_pixclarity.ColorScheme.render (the file's pipeline),
  4. draw with WCSAxes: sexagesimal axes, N/E compass, scale bar, serif text.

    python scripts/fig1083/snapshot_figure.py                       # default crop
    python scripts/fig1083/snapshot_figure.py --center 83.82 -5.39 --size 30 22
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from roman_pixclarity import ColorScheme  # noqa: E402

D = 's3-nexus/01083/mosaics_clean'


def frame_wcs(ra, dec, w_arcmin, h_arcmin, scale_arcsec, rot=0.0):
    """TAN frame: +x = +Dec (north right), +y = +RA (east up), no mirror;
    then the picture turned `rot` degrees clockwise (E points up-right)."""
    from astropy.wcs import WCS
    nx = int(round(w_arcmin * 60 / scale_arcsec))
    ny = int(round(h_arcmin * 60 / scale_arcsec))
    s = scale_arcsec / 3600.0
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w.wcs.crval = [ra, dec]
    w.wcs.crpix = [(nx + 1) / 2, (ny + 1) / 2]
    w.wcs.cdelt = [1.0, 1.0]
    t = np.radians(rot)
    # sky (E, N) -> pixel: E = (sin t, cos t), N = (cos t, -sin t); this matrix is its own inverse
    w.wcs.pc = s * np.array([[np.sin(t), np.cos(t)], [np.cos(t), -np.sin(t)]])
    return w, (ny, nx)


def _sky_polys_siaf(inst, apers, ra, dec):
    """Detector outlines of a JWST/HST instrument on the sky (pysiaf, PA_V3 = 0)
    around (ra, dec); the true shape and parity, the angle is set later."""
    import pysiaf
    from pysiaf.utils import rotations
    siaf = pysiaf.Siaf(inst)
    v2s, v3s = zip(*[siaf[n].corners('tel') for n in apers])
    v2r, v3r = np.mean(np.concatenate(v2s)), np.mean(np.concatenate(v3s))
    att = rotations.attitude(v2r, v3r, ra, dec, 0.0)
    out = []
    for v2, v3 in zip(v2s, v3s):
        r, d = rotations.pointing(att, v2, v3)
        out.append(np.c_[r, d])
    return out


# (label, how to get the outlines); WFI from roman-mosaic's footprint table
OTHER = (('HST ACS/WFC', 'HST', ['JWFC1FIX', 'JWFC2FIX']),
         ('JWST NIRCam', 'NIRCam', [f'NRC{m}{k}_FULL' for m in 'AB' for k in '1234']))


def _align(polys):
    """Rotate pixel polygons about their centre so the first detector's
    first edge is horizontal (footprint square with the picture)."""
    p0 = polys[0]
    ang = np.arctan2(*(p0[1] - p0[0])[::-1])
    ang = (ang + np.pi / 4) % (np.pi / 2) - np.pi / 4   # smallest turn to an axis
    c, s = np.cos(-ang), np.sin(-ang)
    R = np.array([[c, -s], [s, c]])
    c0 = np.vstack(polys).mean(0)
    return [(p - c0) @ R.T + c0 for p in polys]


def _place(polys, x, y, anchor):
    """Shift so the bounding box corner `anchor` ('br', 'tr', ...) sits at (x, y)."""
    a = np.vstack(polys)
    bx = a[:, 0].max() if anchor[1] == 'r' else a[:, 0].min()
    by = a[:, 1].min() if anchor[0] == 'b' else a[:, 1].max()
    return [p + [x - bx, y - by] for p in polys]


def draw_footprint(ax, w, shape, a):
    """True-size outlines of the Roman WFI (18 SCAs, one 1083 exposure),
    HST ACS/WFC and JWST NIRCam, squared with the picture, over the dark
    sky at the bottom right. Empty, low-opacity outlines."""
    import pandas as pd
    from matplotlib.patches import Polygon
    ny, nx = shape
    ra0, de0 = w.wcs.crval
    topix = lambda rd: np.column_stack(w.wcs_world2pix(rd[:, 0], rd[:, 1], 0))
    f = pd.read_csv(a.fp_csv)
    if a.fp_scas:
        f = f[f.sca.isin(a.fp_scas)]
    wfi = [topix(g[['ra', 'dec']].values) for _, g in f.groupby('sca')]
    m = a.fp_margin
    wfi = _align(wfi)
    if a.fp_layout == 'horizontal':      # long axis along x, centred on the picture
        al = np.vstack(wfi); c0 = al.mean(0)
        if np.ptp(al[:, 1]) > np.ptp(al[:, 0]):
            wfi = [(p - c0) @ np.array([[0, 1], [-1, 0]]) + c0 for p in wfi]   # 90 deg turn
        al = np.vstack(wfi)
        cx, cy = (al.min(0) + al.max(0)) / 2
        dy = a.fp_dy * 60 / (np.hypot(*w.wcs.pc[:, 0]) * 3600)      # arcmin -> px
        fx, fy = a.fp_at if a.fp_at else (0.5, 0.5)
        wfi = [p + [fx * (nx - 1) - cx, fy * (ny - 1) - cy + dy] for p in wfi]
        if a.fp_corner:
            wfi = _place(wfi, (1 - m) * nx if a.fp_corner[1] == 'r' else m * nx,
                         m * ny if a.fp_corner[0] == 'b' else (1 - m) * ny, a.fp_corner)
    else:
        wfi = _place(wfi, (1 - m) * nx, m * ny, 'br')
    sets = [('Roman WFI' if len(wfi) == 18 else
             'Roman WFI\n1 detector' if len(wfi) == 1 else
             f'Roman WFI ({len(wfi)} detectors)', wfi)]
    if a.fp_layout == 'horizontal':
        # the small ones: a row in the bottom-right corner, below the WFI
        xr = (1 - m) * nx
        top = a.small_corner == 'tr'
        for lab, inst, apers in OTHER:
            p = [topix(q) for q in _sky_polys_siaf(inst, apers, ra0, de0)]
            p = (_place(_align(p), xr, (1 - m) * ny, 'tr') if top
                 else _place(_align(p), xr, m * ny, 'br'))
            sets.append((lab, p))
            xr = np.vstack(p)[:, 0].min() - 0.09 * nx
    else:
        # the small ones: left of the WFI's bottom row, stacked upward
        wl = np.vstack(wfi)[:, 0].min() - 0.025 * nx
        ybot = m * ny
        for lab, inst, apers in OTHER:
            p = [topix(q) for q in _sky_polys_siaf(inst, apers, ra0, de0)]
            p = _place(_align(p), wl, ybot, 'br')
            sets.append((lab, p))
            ybot = np.vstack(p)[:, 1].max() + 0.06 * ny
    st = dict(facecolor='none', edgecolor='white', lw=0.8, alpha=a.fp_alpha, zorder=4)
    for lab, polys in sets:
        for p in polys:
            ax.add_patch(Polygon(p, closed=True, clip_path=ax.patch, **st))
        al = np.vstack(polys)
        if lab.startswith('Roman WFI'):      # label just above the bottom-left SCA
            lo = min(polys, key=lambda q: q[:, 0].min() + q[:, 1].min())
            tx, ty, ha, va = lo[:, 0].mean(), lo[:, 1].max() + 0.008 * ny, 'center', 'bottom'
            if a.fp_layout == 'horizontal' and (a.fp_corner or 't')[0] == 'b':
                mid = [q for q in polys if abs(q[:, 0].mean() - al[:, 0].mean()) < 0.1 * nx]
                tx, ty, va = al[:, 0].mean(), np.vstack(mid)[:, 1].max() + 0.008 * ny, 'bottom'
            elif a.fp_layout == 'horizontal':   # centred below the bottom row
                tx, ty, va = al[:, 0].mean(), al[:, 1].min() - 0.008 * ny, 'top'
            elif len(polys) == 1:     # one SCA in the corner: keep the label inside the frame
                tx, ty, va = lo[:, 0].mean(), lo[:, 1].max() - 0.012 * ny, 'top'
        else:                       # label above the small footprints
            tx, ty, ha, va = al[:, 0].mean(), al[:, 1].max() + 0.008 * ny, 'center', 'bottom'
            if a.fp_layout == 'horizontal':   # corner row: keep labels inside the frame
                tx, ha = al[:, 0].max(), 'right'
                if a.small_corner == 'tr':      # top row: label below
                    ty, va = al[:, 1].min() - 0.008 * ny, 'top'
        ax.text(tx, ty, lab, color='white', alpha=min(1, 1.6 * a.fp_alpha),
                fontsize=9, ha=ha, va=va, zorder=4)


def find_input(name):
    stem = name.replace('_bin8.fits', '')
    for p in (os.path.join(D, stem, name), os.path.join(D, name)):
        if os.path.exists(p):
            return p
    raise FileNotFoundError(name)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--color-json', default=os.path.join(D, 'snapshot_mosaic_color.json'))
    ap.add_argument('--center', nargs=2, type=float, default=[83.79, -5.195],
                    metavar=('RA', 'DEC'), help='frame centre, deg')
    ap.add_argument('--size', nargs=2, type=float, default=[60.5, 44.8],
                    metavar=('W', 'H'), help="frame size in arcmin (W along Dec, H along RA)")
    ap.add_argument('--scale', type=float, default=None,
                    help='output pixel, arcsec (default: the mosaic pixel)')
    ap.add_argument('--bar', type=float, default=10, help='scale bar, arcmin')
    ap.add_argument('--out', default=os.path.join(D, 'snapshot_figure_script.pdf'))
    ap.add_argument('--png', action='store_true', help='also write a PNG next to --out')
    ap.add_argument('--no-footprint', dest='footprint', action='store_false',
                    help='no WFI / ACS / NIRCam footprints')
    ap.add_argument('--fp-csv', default=os.path.join(D, 'filter_F062_n24', 'mosaic_footprint.csv'),
                    help='roman-mosaic footprint (sca, ra, dec corners of one exposure)')
    ap.add_argument('--fp-scas', type=int, nargs='+', default=None,
                    help='draw only these WFI SCAs (default: all 18)')
    ap.add_argument('--fp-layout', choices=['corner', 'horizontal'], default='corner',
                    help='corner: WFI in the bottom-right corner; horizontal: WFI long '
                         'axis along x, centred on the picture')
    ap.add_argument('--fp-dy', type=float, default=0.0,
                    help='horizontal layout: move the WFI up (+) / down (-), arcmin')
    ap.add_argument('--fp-at', type=float, nargs=2, default=None, metavar=('FX', 'FY'),
                    help='horizontal layout: WFI centre at these frame fractions (default 0.5 0.5)')
    ap.add_argument('--rot', type=float, default=0.0,
                    help='turn the picture this many degrees clockwise (E up-right)')
    ap.add_argument('--fp-corner', choices=['bl', 'br', 'tl', 'tr'], default=None,
                    help='horizontal layout: put the WFI in this corner (overrides --fp-at)')
    ap.add_argument('--small-corner', choices=['br', 'tr'], default='br',
                    help='horizontal layout: corner for the ACS / NIRCam row')
    ap.add_argument('--bar-corner', choices=['bl', 'br'], default='bl', help='scale bar corner')
    ap.add_argument('--ra-tick', type=float, default=None, help='RA tick spacing, minutes of time')
    ap.add_argument('--dec-tick', type=float, default=None, help='Dec tick spacing, arcmin')
    ap.add_argument('--fp-alpha', type=float, default=0.45, help='footprint outline opacity')
    ap.add_argument('--fp-margin', type=float, default=0.03, help='gap to the corner, frame fraction')
    ap.add_argument('--rgb-cache', default=os.path.join(D, 'snapshot_rgb_cache.npz'),
                    help='colour image cache: replotting from it takes seconds ("" = none)')
    ap.add_argument('--redo', action='store_true', help='ignore the cache')
    ap.add_argument('--dpi', type=int, default=300)
    a = ap.parse_args()

    from astropy.io import fits
    from astropy.wcs import WCS
    from astropy.wcs.utils import proj_plane_pixel_scales
    from reproject import reproject_interp

    scheme = ColorScheme.load(a.color_json)
    print(scheme.describe(), flush=True)

    key = np.array([*a.center, *a.size, a.scale or 0, a.rot, os.path.getmtime(a.color_json)])
    cache = a.rgb_cache
    if cache and os.path.exists(cache) and not a.redo and np.allclose(np.load(cache)['key'], key):
        z = np.load(cache)
        rgb, ok = z['rgb'], z['ok']
        wout = WCS(fits.Header.fromstring(str(z['hdr'])))
        shape = rgb.shape[:2]
        print('RGB from cache', cache, flush=True)
    else:
        # 1-2. read + reproject every input onto the figure frame
        pixels, wout, shape = [], None, None
        for ch in scheme.channels:
            per = []
            for inp in ch.inputs:
                path = find_input(inp['file'])
                with fits.open(path, memmap=True) as h:
                    win = WCS(h[0].header)
                    if wout is None:
                        sc = a.scale or proj_plane_pixel_scales(win).mean() * 3600
                        wout, shape = frame_wcs(*a.center, *a.size, sc, a.rot)
                        print(f'frame {shape[1]}x{shape[0]} px at {sc:.3f}"/px', flush=True)
                    arr, _ = reproject_interp((np.asarray(h[0].data, np.float32), win),
                                              wout, shape_out=shape, order='bilinear')
                print(f'  {ch.filter}: {path}', flush=True)
                per.append(arr)
            pixels.append(per)

        # 3. colour, exactly the file's pipeline
        rgb, ok = scheme.render(pixels)

        if cache:
            np.savez_compressed(cache, rgb=rgb, ok=ok, key=key,
                                hdr=wout.to_header().tostring())
            print('wrote cache', cache, flush=True)

    # 4. figure
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import matplotlib.patheffects as pe
    plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
    fg, bg, on = 'black', 'white', 'white'   # text / page / marks drawn on the image
    ny, nx = shape
    figw = 9.25
    fig = plt.figure(figsize=(figw, figw * ny / nx * 0.86 / 0.80 * 0.93), facecolor=bg)
    ax = fig.add_axes([0.11, 0.11, 0.86, 0.86], projection=wout)
    ax.set_facecolor(bg)
    ax.imshow(rgb, origin='lower', interpolation='nearest')
    ra_c, dec_c = ax.coords[0], ax.coords[1]
    ra_c.set_ticks_position('l'); ra_c.set_ticklabel_position('l'); ra_c.set_axislabel_position('l')
    dec_c.set_ticks_position('b'); dec_c.set_ticklabel_position('b'); dec_c.set_axislabel_position('b')
    ra_c.set_major_formatter('hh:mm:ss'); dec_c.set_major_formatter('dd:mm')
    import astropy.units as u
    if a.ra_tick:
        ra_c.set_ticks(spacing=a.ra_tick * u.hourangle / 60)
    if a.dec_tick:
        dec_c.set_ticks(spacing=a.dec_tick * u.arcmin)
    ra_c.set_axislabel('Right Ascension (ICRS)', color=fg, fontsize=12)
    dec_c.set_axislabel('Declination (ICRS)', color=fg, fontsize=12)
    for c in (ra_c, dec_c):
        c.set_ticklabel(color=fg, fontsize=10)
        c.set_ticks(color=on)
        c.display_minor_ticks(True)
    ax.coords.frame.set_color(fg)

    # compass (top-left): arrows along local N and E
    st = [pe.withStroke(linewidth=2.5, foreground='black')]
    x0, y0, L = 0.045 * nx, 0.80 * ny, 0.085 * nx
    ra0, de0 = wout.wcs_pix2world(x0, y0, 0)
    d = 0.01
    for dra, dde, t in ((0, d, 'N'), (d / np.cos(np.radians(de0)), 0, 'E')):
        x1, y1 = wout.wcs_world2pix(ra0 + dra, de0 + dde, 0)
        v = np.array([x1 - x0, y1 - y0]); v *= L / np.hypot(*v)
        ax.annotate('', xy=(x0 + v[0], y0 + v[1]), xytext=(x0, y0),
                    arrowprops=dict(arrowstyle='-|>', color=on, lw=1.3,
                                    path_effects=st))
        ax.text(x0 + 1.22 * v[0], y0 + 1.22 * v[1], t, color=on, fontsize=11,
                ha='center', va='center', path_effects=st)

    # scale bar (bottom-left)
    sc = np.hypot(*wout.wcs.pc[:, 0]) * 3600
    blen = a.bar * 60 / sc
    bx, by = 0.035 * nx, 0.055 * ny
    if a.bar_corner == 'br':
        bx = (1 - 0.035) * nx - blen
    ax.plot([bx, bx + blen], [by, by], color=on, lw=2, path_effects=st)
    ax.text(bx + blen / 2, by + 0.015 * ny, f"{a.bar:g}$'$", color=on, fontsize=11,
            ha='center', va='bottom', path_effects=st)
    if a.footprint:
        draw_footprint(ax, wout, shape, a)
    ax.set_xlim(-0.5, nx - 0.5); ax.set_ylim(-0.5, ny - 0.5)

    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    fig.savefig(a.out, dpi=a.dpi, facecolor=bg, bbox_inches='tight', pad_inches=0.05)
    print('wrote', a.out)
    if a.png:
        p = os.path.splitext(a.out)[0] + '.png'
        fig.savefig(p, dpi=150, facecolor=bg, bbox_inches='tight', pad_inches=0.05)
        print('wrote', p)
    print(f'{ok.mean() * 100:.1f}% of the frame has colour')


if __name__ == '__main__':
    main()
