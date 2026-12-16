#!/usr/bin/env python
"""roman-gdps: spectral traces of WFI grism sources from the SSC GDPS optical model.

Thin layer over ``roman_gdps_optical_model`` (https://github.com/RomanSpaceTelescope/GDPS_optical_model,
cloned next to this repo and installed with ``pip install -e``). The model answers one question:
for a source at (RA, Dec) in an exposure pointed at WFI_CEN (RA, Dec, PA), where does each
spectral order fall on the detector, and at which wavelength?

What this module adds:

* ``pointing_from_l2``  : WFI_CEN pointing of an exposure straight from an L2 ``*_cal.asdf``
  (V1 keywords + velocity-aberration scale -> ``wfi_cen_pointing``), checked against the file's
  own ``target_ra/dec/pa_aperture``.
* ``trace_sources``     : many sources x orders -> one long astropy Table (x, y, wavelength).
* ``roman-gdps trace``  : the same from the command line, with an overlay plot on the L2 image.

Usage::

    # traces of the Gaia stars of an L2 grism exposure (orders 0,1,2), table + overlay on SCA 2
    roman-gdps trace --l2 r0104701001001001001_0002_wfi02_grism_cal.asdf \\
        --catalog <exp>_sca02_gaia_dr3.ecsv --mag-col phot_g_mean_mag --max-mag 17 \\
        --out traces.ecsv --plot overlay.png

    # one source, explicit pointing (PA 0 = North up), no file needed
    roman-gdps trace --ptg-ra 80.49 --ptg-dec -69.49 --ptg-pa 95.3 --va-scale 1 --ra 80.3 --dec -69.5

Pixel convention: ``x_sca``, ``y_sca`` are the model's SCA pixels (chip-specific distortion
included). Whether they are 0- or 1-based is checked against data in
``notes/gdps_optical_model_setup_2026-12-16.md``; ``--plot`` draws them on the L2 so you can see.
"""
import argparse
import warnings
from importlib.resources import files

import numpy as np
from astropy.table import Table

import roman_cmdlog

DEFAULT_CONFIG = 'config/roman_wfi_grism_optmodel_20261214.yaml'
SCA_SIZE = 4088  # science pixels per side


def default_config():
    """Path of the grism optical-model YAML shipped with the package."""
    return str(files('roman_gdps_optical_model') / DEFAULT_CONFIG)


def load_model(config=None, wl_range=None, n_wl=None):
    """RomanOpticalModel for ``config`` (default: the shipped grism model).

    wl_range = (lo, hi) in um and n_wl replace the model's default 20-point wavelength grid
    (the model's range is 0.9-2.0 um for the grism).
    """
    from roman_gdps_optical_model import RomanOpticalModel
    model = RomanOpticalModel(config_file=config or default_config())
    if wl_range is not None or n_wl is not None:
        lo, hi = wl_range or (model.wl_grid[0], model.wl_grid[-1])
        model.wl_grid = np.linspace(lo, hi, n_wl or len(model.wl_grid))
    return model


def pointing_from_l2(path):
    """WFI_CEN pointing of an exposure from one of its L2 files.

    Returns dict(ptg_ra, ptg_dec, ptg_pa, va_scale, sca, check) where ``check`` is the largest
    difference [arcsec, arcsec, deg] to the file's own target_ra/target_dec/pa_aperture. Informational
    only: on 1047 and 1088 they differ by ~100 arcsec and ~60 deg (the file's pa_aperture is not the
    PA of WFI_CEN's +Y_idl, whose V3IdlYAngle is -60.14 deg), and the traces come out identical for
    both pointings on 1088, so no conclusion is drawn from it.
    """
    import asdf
    from roman_gdps_optical_model import wfi_cen_pointing
    with asdf.open(path) as f:
        meta = f['roman']['meta']
        p, va = meta['pointing'], meta['velocity_aberration']
        det = str(meta['instrument'].get('detector', ''))
        w = wfi_cen_pointing(p['ra_v1'], p['dec_v1'], p['pa_v3'], va['scale_factor'])
        own = (p.get('target_ra'), p.get('target_dec'), p.get('pa_aperture'))
        gmode = str(meta.get('guide_star', {}).get('guide_mode', ''))
    if gmode.upper() == 'NONE':
        print(f'warning: {path.split("/")[-1]} was not guided (guide_mode NONE): its pointing keywords can be '
              '~1" (~10 px) off, differently per exposure; measure and pass --shift')
    chk = None
    if None not in own:
        dra = (w['target_ra'] - own[0]) * np.cos(np.radians(own[1])) * 3600
        chk = (dra, (w['target_dec'] - own[1]) * 3600, (w['pa_aperture'] - own[2] + 180) % 360 - 180)
    sca = int(det[-2:]) if det[-2:].isdigit() else None
    return dict(ptg_ra=w['target_ra'], ptg_dec=w['target_dec'], ptg_pa=w['pa_aperture'],
                va_scale=float(va['scale_factor']), sca=sca, check=chk)


def trace_sources(model, ra, dec, ptg, orders=('1',), ids=None, width=1, sca=None):
    """Spectral traces of sources, one row per (source, order, wavelength sample).

    ptg: dict with ptg_ra, ptg_dec, ptg_pa, va_scale (as from ``pointing_from_l2``).
    Columns: id, order, sca, wavelength [um], x_sca, y_sca [px], ref_x, ref_y (source position on
    its SCA), on_chip (the source itself is inside the 4088 px chip; others fall in gaps or off the
    focal plane and are kept but flagged, since a trace of an off-chip source can enter the chip).
    ``sca`` keeps only that detector.
    """
    ra, dec = np.atleast_1d(ra).astype(float), np.atleast_1d(dec).astype(float)
    ids = np.arange(len(ra)) if ids is None else np.asarray(ids)
    fx, fy = model.coords.calculate_fpa_pos(
        ra=ra, dec=dec, pointing_ra=ptg['ptg_ra'], pointing_dec=ptg['ptg_dec'],
        pointing_pa=ptg['ptg_pa'], va_scale_factor=ptg['va_scale'])
    fx, fy = np.atleast_1d(fx), np.atleast_1d(fy)
    wl = np.asarray(model.wl_grid)
    rows = []
    for order in orders:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')  # "No matching SCA; returning closest one"
            tr = model.get_beam_trace(xref_fpa=fx, yref_fpa=fy, order=str(order), width=width)
        for i, t in enumerate(tr):
            if sca is not None and int(t['sca']) != sca:
                continue
            rx, ry = (float(np.ravel(v)[0]) for v in t['ref_pos_sca'])
            on = bool(0 <= rx < SCA_SIZE and 0 <= ry < SCA_SIZE)
            rows.append(Table(dict(
                id=np.full(len(wl), ids[i]), order=np.full(len(wl), str(order)),
                sca=np.full(len(wl), int(t['sca'])), wavelength=wl,
                x_sca=np.asarray(t['trace_sca_x'])[width // 2],
                y_sca=np.asarray(t['trace_sca_y'])[width // 2],
                ref_x=np.full(len(wl), rx), ref_y=np.full(len(wl), ry),
                on_chip=np.full(len(wl), on))))
    if not rows:
        return Table(names=['id', 'order', 'sca', 'wavelength', 'x_sca', 'y_sca', 'ref_x', 'ref_y', 'on_chip'])
    from astropy.table import vstack
    return vstack(rows)


def plot_overlay(l2_path, tab, path, sca, title=None):
    """Traces drawn on the L2 image of ``sca`` (log-ish stretch)."""
    import asdf
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    with asdf.open(l2_path) as f:
        img = np.array(f['roman']['data'], dtype=float)
    lo, hi = np.nanpercentile(img, [5, 99.5])
    fig, ax = plt.subplots(figsize=(8, 8))
    ax.imshow(img, origin='lower', cmap='gray_r', vmin=lo, vmax=hi, interpolation='nearest')
    colors = {'0': 'tab:blue', '1': 'tab:red', '2': 'tab:green'}
    t = tab[tab['sca'] == sca]
    for order in np.unique(t['order']):
        for sid in np.unique(t['id'][t['order'] == order]):
            s = t[(t['order'] == order) & (t['id'] == sid)]
            ax.plot(s['x_sca'], s['y_sca'], '-', lw=0.8, color=colors.get(str(order), 'tab:purple'),
                    label=f'order {order}' if sid == np.unique(t['id'][t['order'] == order])[0] else None)
    ax.set_xlim(0, img.shape[1]); ax.set_ylim(0, img.shape[0])
    ax.set_xlabel('x [px]'); ax.set_ylabel('y [px]')
    ax.set_title(title or f'GDPS optical model traces, SCA {sca}')
    ax.legend(loc='upper right')
    fig.tight_layout(); fig.savefig(path, dpi=130); plt.close(fig)


def _pointing(args):
    if args.l2:
        p = pointing_from_l2(args.l2)
        if p['check']:
            print('pointing check vs file target (dRA", dDec", dPA deg): '
                  + ', '.join(f'{v:+.3f}' for v in p['check']))
        return p
    need = (args.ptg_ra, args.ptg_dec, args.ptg_pa)
    if None in need:
        raise SystemExit('give --l2 or all of --ptg-ra --ptg-dec --ptg-pa')
    return dict(ptg_ra=args.ptg_ra, ptg_dec=args.ptg_dec, ptg_pa=args.ptg_pa,
                va_scale=args.va_scale, sca=None, check=None)


def cmd_trace(args):
    ptg = _pointing(args)
    model = load_model(args.config, wl_range=(args.wl_min, args.wl_max) if args.wl_min else None,
                       n_wl=args.n_wl)
    if args.catalog:
        cat = Table.read(args.catalog)
        if args.mag_col and args.max_mag is not None:
            cat = cat[cat[args.mag_col] < args.max_mag]
        if args.mag_col:
            cat.sort(args.mag_col)
        if args.n:
            cat = cat[:args.n]
        ra, dec, ids = cat[args.ra_col], cat[args.dec_col], cat[args.id_col] if args.id_col in cat.colnames else None
    elif args.ra is not None and args.dec is not None:
        ra, dec, ids = [args.ra], [args.dec], None
    else:
        raise SystemExit('give --catalog or --ra/--dec')
    sca = args.sca or ptg['sca']
    orders = [o.strip() for o in args.orders.split(',')]
    tab = trace_sources(model, ra, dec, ptg, orders=orders, ids=ids, width=args.width, sca=sca)
    if args.shift:
        # Per-exposure pointing correction measured on the data (e.g. order-0 stack, scripts/gdps/offset_2d.py).
        # Grism visits can be unguided (guide_mode NONE), so the V1 keywords can be ~1" off.
        dx, dy = (float(v) for v in args.shift.split(','))
        for c in ('x_sca', 'ref_x'):
            tab[c] += dx
        for c in ('y_sca', 'ref_y'):
            tab[c] += dy
        print(f'applied shift dx={dx:+.2f} dy={dy:+.2f} px')
    n_src = len(np.unique(tab['id'])) if len(tab) else 0
    print(f'{len(tab)} trace points, {n_src} sources, orders {orders}, SCA {sca or "all"}, '
          f'{int(np.sum(tab["on_chip"])) // max(len(model.wl_grid), 1)} (source,order) with the source on chip')
    if args.out:
        tab.write(args.out, overwrite=True)
        print('wrote', args.out)
    if args.plot:
        if not args.l2 or not sca:
            raise SystemExit('--plot needs --l2 (the image) and a single SCA')
        plot_overlay(args.l2, tab, args.plot, sca)
        print('wrote', args.plot)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = ap.add_subparsers(dest='cmd', required=True)
    t = sub.add_parser('trace', help='spectral traces of sources')
    t.add_argument('--config', help='optical-model YAML (default: shipped grism model)')
    t.add_argument('--l2', help='an L2 *_cal.asdf of the exposure: pointing, and image for --plot')
    t.add_argument('--ptg-ra', type=float); t.add_argument('--ptg-dec', type=float)
    t.add_argument('--ptg-pa', type=float, help='PA of WFI_CEN +Y (deg E of N)')
    t.add_argument('--va-scale', type=float, default=1.0, help='velocity-aberration scale factor')
    t.add_argument('--ra', type=float); t.add_argument('--dec', type=float)
    t.add_argument('--catalog', help='table with RA/Dec (ecsv, csv, fits)')
    t.add_argument('--ra-col', default='ra'); t.add_argument('--dec-col', default='dec')
    t.add_argument('--id-col', default='source_id'); t.add_argument('--mag-col')
    t.add_argument('--max-mag', type=float, help='keep sources brighter than this (needs --mag-col)')
    t.add_argument('--n', type=int, help='at most this many (brightest first with --mag-col)')
    t.add_argument('--orders', default='1', help='comma list from 0,1,2 (default 1)')
    t.add_argument('--width', type=int, default=1, help='source width in px (default 1)')
    t.add_argument('--sca', type=int, help='keep this SCA (default: the L2 file\'s)')
    t.add_argument('--n-wl', type=int, help='wavelength samples (model default 20)')
    t.add_argument('--wl-min', type=float); t.add_argument('--wl-max', type=float)
    t.add_argument('--shift', help='DX,DY detector px added to every trace (measured per exposure; '
                   'unguided grism visits have ~1" pointing errors)')
    t.add_argument('--out', help='write the trace table (.ecsv/.csv/.fits)')
    t.add_argument('--plot', help='overlay PNG on the L2 image')
    t.set_defaults(func=cmd_trace)
    args = ap.parse_args(argv)
    if args.cmd == 'trace' and (args.wl_min is None) != (args.wl_max is None):
        ap.error('--wl-min and --wl-max go together')
    args.func(args)


main = roman_cmdlog.logged('roman-gdps')(main)

if __name__ == '__main__':
    main()
