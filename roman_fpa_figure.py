"""Standard paper layout for Roman 18-detector (WFI focal plane) images.

One look for every 18-SCA figure: serif text at true point size, WFInn labels,
RA/Dec axes (astropy WCSAxes, ticks on the frame + faint grid), a scale bar
and a N/E compass. Used by scripts/fpa_figure/fpa_dark_figure.py (one L2
exposure on the fixed focal-plane canvas) and scripts/gc1054_rgb/gc_rgb_figure.py
(sky mosaic). The image must be shown with origin='lower'.

Typical use::

    fig, ax = fpa_axes(wcs, W, H, width_pt=504, fontsize=6.5, label_margin_px=mg)
    ax.imshow(img, origin='lower', interpolation='none')
    style_radec(ax, fontsize=6.5)
    add_scale_bar(ax, wcs, (x, y), arcmin=5, fontsize=6.5)
    add_compass(ax, wcs, (x, y), length_px=..., fontsize=6.5)

For a focal-plane canvas (not a sky projection) get the WCS from
`fit_canvas_wcs`: a TAN WCS fitted to points pushed through each SCA's own
WCS. Its rms residual (a few arcsec, from field distortion) is printed; it is
far below a tick spacing, so the axes are right to the eye.
"""
import numpy as np
import matplotlib.pyplot as plt

TEXT_W_PT = 504.0          # two-column (7 in) text width
COL_W_PT = 242.28          # one column


def margins_pt(fontsize):
    """Left, right, bottom, top margins (pt) for RA/Dec tick labels + titles."""
    return 7.0 * fontsize, 1.0 * fontsize, 3.6 * fontsize, 0.6 * fontsize


def fpa_axes(wcs, W, H, *, width_pt=TEXT_W_PT, fontsize=6.5, label_margin_px=0.0,
             bg='white', radec=True):
    """Figure sized so the image (W x H px, plus label margins top/bottom)
    fills the text width. Returns (fig, ax, px_per_pt)."""
    plt.rcParams.update({'font.family': 'serif', 'font.size': fontsize})
    L, R, B, T = margins_pt(fontsize) if radec else (0, 0, 0, 0)
    ax_w = width_pt - L - R
    mpp = W / ax_w
    ax_h = ax_w * (H + 2 * label_margin_px) / W
    fw, fh = width_pt, ax_h + B + T
    fig = plt.figure(figsize=(fw / 72, fh / 72), facecolor=bg)
    kw = {'projection': wcs} if radec else {}
    ax = fig.add_axes([L / fw, B / fh, ax_w / fw, ax_h / fh], **kw)
    ax.set_facecolor(bg)
    ax.set_xlim(-0.5, W - 0.5); ax.set_ylim(-0.5 - label_margin_px, H - 0.5 + label_margin_px)
    if not radec:
        ax.set_axis_off()
    return fig, ax, mpp


def text_color(bg):
    return 'black' if bg == 'white' else 'white'


def style_radec(ax, *, fontsize=6.5, bg='white', ra_step_arcmin=10, dec_step_arcmin=10,
                grid=True):
    """RA ticks along the bottom, Dec on the left, optional faint grid."""
    import astropy.units as u
    tc = text_color(bg)
    ra, de = ax.coords[0], ax.coords[1]
    ra.set_major_formatter('hh:mm:ss'); de.set_major_formatter('dd:mm')
    ra.set_ticks(spacing=ra_step_arcmin * u.arcmin); de.set_ticks(spacing=dec_step_arcmin * u.arcmin)
    for c, pos, lab in ((ra, 'b', 'RA (ICRS)'), (de, 'l', 'Dec (ICRS)')):
        c.set_ticks_position(pos); c.set_ticklabel_position(pos); c.set_axislabel_position(pos)
        c.set_ticklabel(size=fontsize, color=tc); c.tick_params(color=tc, length=2.5, width=0.4)
        c.display_minor_ticks(False)
        c.set_axislabel(lab, size=fontsize, color=tc, minpad=0.3)
    ax.coords.frame.set_color(tc); ax.coords.frame.set_linewidth(0.4)
    if grid:
        ax.coords.grid(color='0.6' if bg == 'white' else '0.75', ls=':', lw=0.3, alpha=0.6)


def pixel_scale_arcsec(wcs):
    return float(np.sqrt(abs(np.linalg.det(wcs.pixel_scale_matrix))) * 3600)


def add_scale_bar(ax, wcs, xy, *, arcmin=5, fontsize=6.5, bg='white', px_per_pt=1.0):
    """Horizontal bar starting at pixel xy (left end), label above."""
    tc = text_color(bg)
    L = arcmin * 60 / pixel_scale_arcsec(wcs)
    x, y = xy
    ax.plot([x, x + L], [y, y], color=tc, lw=1.0, solid_capstyle='butt', transform=ax.transData)
    ax.text(x + L / 2, y + 0.3 * fontsize * px_per_pt, f"{arcmin:g}′", ha='center', va='bottom',
            color=tc, fontsize=fontsize, transform=ax.transData)
    return L


def add_compass(ax, wcs, xy, *, length_px, fontsize=6.5, bg='white'):
    """N and E arrows from pixel xy, directions from the WCS."""
    tc = text_color(bg)
    x0, y0 = xy
    ra, dec = wcs.all_pix2world([[x0, y0]], 0)[0]
    for dra, ddec, lab in ((0, 1 / 60, 'N'), (1 / 60 / np.cos(np.radians(dec)), 0, 'E')):
        v = wcs.all_world2pix([[ra + dra, dec + ddec]], 0)[0] - [x0, y0]
        v = v / np.hypot(*v) * length_px
        ax.annotate('', xy=(x0 + v[0], y0 + v[1]), xytext=(x0, y0), xycoords='data',
                    arrowprops=dict(arrowstyle='-|>', color=tc, lw=0.6, mutation_scale=5))
        ax.text(x0 + 1.3 * v[0], y0 + 1.3 * v[1], lab, ha='center', va='center',
                color=tc, fontsize=fontsize, transform=ax.transData)


def add_sca_labels(ax, centres, *, fontsize=6.5, bg='white', px_per_pt=1.0):
    """centres = {sca: (x, y, height_px)} in display pixels (origin lower,
    WFI01 above WFI03). Rows 1-2 labelled above, bottom row (3, 6, ...) below."""
    tc = text_color(bg); off = 0.3 * fontsize * px_per_pt
    for sca, (x, y, h) in centres.items():
        up = sca % 3 != 0
        ax.text(x, y + (h / 2 + off) * (1 if up else -1), f'WFI{sca:02d}', ha='center',
                va='bottom' if up else 'top', color=tc, fontsize=fontsize, transform=ax.transData)


def fit_canvas_wcs(pix_xy, sky_radec):
    """TAN WCS fitted to (canvas x, y) <-> (ra, dec) points (degrees).
    Returns (wcs, rms_arcsec)."""
    from astropy.coordinates import SkyCoord
    from astropy.wcs.utils import fit_wcs_from_points
    import astropy.units as u
    pix_xy = np.asarray(pix_xy, float); sky_radec = np.asarray(sky_radec, float)
    sc = SkyCoord(sky_radec[:, 0] * u.deg, sky_radec[:, 1] * u.deg)
    w = fit_wcs_from_points((pix_xy[:, 0], pix_xy[:, 1]), sc, projection='TAN')
    back = w.pixel_to_world(pix_xy[:, 0], pix_xy[:, 1])
    rms = float(np.sqrt(np.mean(back.separation(sc).arcsec ** 2)))
    return w, rms
