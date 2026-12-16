#!/usr/bin/env python3
"""MAST L3 _thumb.png vs a minimally streamed coadd, for one program / plan / pass / filter.

    python scripts/lowres1091/thumb_vs_coadd.py fetch --pid 1091 --plan 1 --pass 4 --filter F106 --out DIR
    python scripts/lowres1091/thumb_vs_coadd.py plot  --out DIR --figdir notes/figures/lowres1091

fetch: for every L3 file set of the pass and filter, (a) download <fileset>_thumb.png (anonymous), (b) stream
       the coadd with HTTP range requests: YAML tree + the lz4 `data` block only (64 kB fsspec blocks), and
       block-average it to ~1"/px. Bytes read and wall time are recorded per skycell. Writes DIR/cells/*.npz,
       DIR/stats.csv.
plot:  mosaics both onto one north-up grid and makes the comparison figures.
"""
import argparse
import csv
import io
import sys
import time
import warnings
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
import make_lowres_images as L  # noqa: E402

RETRIEVE = "https://mast.stsci.edu/search/roman/api/v0.1/retrieve_product?product_name="


def thumb_wcs(w_native, nx_native, n_thumb):
    """WCS of a thumbnail that shows the whole nx_native skycell in n_thumb pixels (FITS orientation)."""
    from astropy.wcs import WCS
    f = nx_native / n_thumb
    n = WCS(naxis=2)
    n.wcs.ctype = [c.replace("-SIP", "") for c in w_native.wcs.ctype]
    n.wcs.crval = w_native.wcs.crval
    n.wcs.crpix = (np.asarray(w_native.wcs.crpix) - 0.5) / f + 0.5
    n.wcs.cd = w_native.pixel_scale_matrix * f
    n.wcs.set()
    return n


def retry429(fn, *a, tries=8, **k):
    """Retry MAST 429 (rate limit) answers with backoff 5, 10, 20 ... s."""
    import requests
    for i in range(tries):
        try:
            r = L.retry(fn, *a, **k)
            if getattr(r, "status_code", 200) != 429:
                return r
        except requests.exceptions.HTTPError as e:
            if e.response is None or e.response.status_code != 429 or i == tries - 1:
                raise
        time.sleep(5 * 2 ** i)
    raise RuntimeError("429 after retries")


def one(m, fs, name, outdir):
    import asdf
    import requests
    from PIL import Image
    out = outdir / "cells" / f"{name}.npz"
    if out.exists():
        return None
    # (a) thumbnail
    t0 = time.time()
    r = retry429(requests.get, RETRIEVE + f"{name}_thumb.png", timeout=60)
    r.raise_for_status()
    th = np.asarray(Image.open(io.BytesIO(r.content)).convert("RGBA"))
    t_th, b_th = time.time() - t0, len(r.content)
    # (b) minimal coadd stream: tree + data block
    t0 = time.time()
    url = retry429(L._presigned_url, m, f"{name}/{name}_coadd.asdf")
    with fs.open(url, block_size=64 * 1024, cache_type="bytes") as f:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            af = asdf.open(f, lazy_load=True, memmap=False)
            with af:
                nat = af.tree["roman"]["data"].shape
                g = af.tree["roman"]["meta"]["wcs"]
                if g.bounding_box is None:
                    g.bounding_box = ((-0.5, nat[1] - 0.5), (-0.5, nat[0] - 0.5))
                from astropy.wcs import WCS
                wn = WCS(g.to_fits_sip(degree=None, max_pix_error=0.05))
                img, w = L.lowres(af, 1.0)          # closes af
        b_co = f.cache.total_requested_bytes
        size = f.size
    t_co = time.time() - t0
    wt = thumb_wcs(wn, nat[1], th.shape[1])
    np.savez_compressed(out, thumb=th, coadd=img, wcs_coadd=w.to_header_string(), wcs_thumb=wt.to_header_string())
    return dict(fileset=name, thumb_bytes=b_th, thumb_s=round(t_th, 2), coadd_bytes_read=b_co,
                coadd_file_bytes=size, coadd_s=round(t_co, 2), native_nx=nat[1], lowres_nx=img.shape[1])


def fetch(a):
    import fsspec
    L._QUIET_LOGIN = True
    m = L.mast()
    fs = fsspec.filesystem("https")
    prefix = f"r{a.pid:05d}_p_v{a.plan:02d}{a.pass_:03d}"
    rows = [r for r in L.unique_filesets(L.l3_rows(m, a.pid))
            if r["fileSetName"].startswith(prefix) and r["optical_element"].upper() == a.filter.upper()]
    names = sorted({r["fileSetName"] for r in rows})
    if a.limit:
        names = names[: a.limit]
    print(f"{len(names)} file sets {prefix}*_{a.filter.lower()}", flush=True)
    out = Path(a.out)
    (out / "cells").mkdir(parents=True, exist_ok=True)
    stats_f = out / "stats.csv"
    new = not stats_f.exists()
    t0 = time.time()
    with open(stats_f, "a", newline="") as fh, ThreadPoolExecutor(a.threads) as ex:
        wr = None
        futs = {ex.submit(one, m, fs, n, out): n for n in names}
        for k, fu in enumerate(as_completed(futs), 1):
            try:
                s = fu.result()
            except Exception as e:
                print(f"FAIL {futs[fu]}: {type(e).__name__}: {e}", flush=True)
                continue
            if s:
                if wr is None:
                    wr = csv.DictWriter(fh, list(s))
                    if new:
                        wr.writeheader()
                wr.writerow(s)
                fh.flush()
            if k % 25 == 0:
                print(f"{k}/{len(names)} in {time.time() - t0:.0f} s", flush=True)
    print(f"done in {time.time() - t0:.0f} s", flush=True)


def gray(th):
    """Thumbnail -> float grey level 0..1, NaN where MAST leaves off-data white touching the edge."""
    from roman_mast_watch import clear_outside
    c = clear_outside(th)
    g = c[..., :3].astype(float).mean(-1) / 255
    g[c[..., 3] == 0] = np.nan
    return g[::-1]          # PNG row 0 is the top; FITS row 0 is the bottom (checked below by correlation)


def plot(a):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from astropy import units as u
    from astropy.io import fits
    from astropy.wcs import WCS
    from reproject import reproject_interp
    from reproject.mosaicking import find_optimal_celestial_wcs, reproject_and_coadd
    plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "dejavuserif"})
    out, fig = Path(a.out), Path(a.figdir)
    fig.mkdir(parents=True, exist_ok=True)
    cells = sorted((out / "cells").glob("*.npz"))
    co_in, th_in, corr = [], [], []
    for p in cells:
        z = np.load(p)
        wc = WCS(fits.Header.fromstring(str(z["wcs_coadd"])))
        wt = WCS(fits.Header.fromstring(str(z["wcs_thumb"])))
        th_rgba = z["thumb"]
        g = gray(th_rgba)
        c = z["coadd"]
        co_in.append((c, wc))
        th_in.append((g, wt))
        # orientation / content check: correlate thumb grey with coadd resampled onto the thumb grid
        cr, _ = reproject_interp((c, wc), wt, shape_out=g.shape)
        gf = gray(th_rgba)[::-1]                   # the un-flipped alternative
        def rho(x, y):
            ok = np.isfinite(x) & np.isfinite(y)
            return np.corrcoef(np.arcsinh(x[ok] / 0.05), y[ok])[0, 1] if ok.sum() > 100 else np.nan
        corr.append((p.stem, rho(cr, g), rho(cr, gf), cr, g))
    rf = np.array([c[1] for c in corr]); ru = np.array([c[2] for c in corr])
    print(f"{len(cells)} cells; median corr flipped {np.nanmedian(rf):.3f}, unflipped {np.nanmedian(ru):.3f}")

    scale = 1.1
    wcs, shape = find_optimal_celestial_wcs(co_in, resolution=scale * u.arcsec)
    mc, cc = reproject_and_coadd(co_in, wcs, shape_out=shape, reproject_function=reproject_interp,
                                 combine_function="mean", match_background=False)
    mt, ct = reproject_and_coadd(th_in, wcs, shape_out=shape, reproject_function=reproject_interp,
                                 combine_function="mean", match_background=False)
    mc[cc == 0] = np.nan; mt[ct == 0] = np.nan
    fits.writeto(out / "coadd_lowres_mosaic.fits", mc.astype(np.float32), wcs.to_header(), overwrite=True)
    fits.writeto(out / "thumb_mosaic.fits", mt.astype(np.float32), wcs.to_header(), overwrite=True)

    def stretch(x):
        s = np.nanpercentile(x, [1, 99.7]); y = np.arcsinh((x - s[0]) / (0.05 * (s[1] - s[0])))
        return y / np.nanmax(y)
    # Figure 1: the two mosaics side by side
    f1, ax = plt.subplots(1, 2, figsize=(14, 7), subplot_kw=dict(projection=wcs))
    for a_, img, t in [(ax[0], mt, "MAST _thumb.png (9.6 kB each)"),
                       (ax[1], stretch(mc), "streamed coadd data block, 1\" block mean")]:
        a_.imshow(img, origin="lower", cmap="gray_r", vmin=0, vmax=1)
        a_.set_title(t); a_.coords[0].set_axislabel("RA"); a_.coords[1].set_axislabel("Dec")
    f1.suptitle(f"PID 1091 plan 1 pass 4 {a.filter}: {len(cells)} skycells, {scale}\"/px")
    f1.savefig(fig / "mosaics_side_by_side.png", dpi=130, bbox_inches="tight")

    # Figure 2: one skycell zoom (most-correlated with stars) + pixel mapping
    k = int(np.nanargmax([np.nanstd(c[4]) for c in corr]))
    name, _, _, cr, g = corr[k]
    f2, ax = plt.subplots(1, 3, figsize=(15, 5))
    ax[0].imshow(g, origin="lower", cmap="gray_r"); ax[0].set_title("thumb (grey level)")
    ax[1].imshow(stretch(cr), origin="lower", cmap="gray_r"); ax[1].set_title("coadd, same grid, asinh")
    ok = np.isfinite(cr) & np.isfinite(g)
    ax[2].hexbin(cr[ok], g[ok], gridsize=80, bins="log", xscale="log", cmap="viridis",
                 extent=None) if (cr[ok] > 0).all() else ax[2].plot(cr[ok], g[ok], ",", alpha=.3)
    ax[2].set_xlabel("coadd value (MJy/sr)"); ax[2].set_ylabel("thumb grey level")
    ax[2].set_title("thumb = monotone stretch of the coadd?")
    f2.suptitle(name); f2.savefig(fig / "one_skycell.png", dpi=130, bbox_inches="tight")

    # Figure 3: data volume and time
    rows = list(csv.DictReader(open(out / "stats.csv")))
    tb = np.array([float(r["thumb_bytes"]) for r in rows]); cb = np.array([float(r["coadd_bytes_read"]) for r in rows])
    fb = np.array([float(r["coadd_file_bytes"]) for r in rows])
    ts = np.array([float(r["thumb_s"]) for r in rows]); cs = np.array([float(r["coadd_s"]) for r in rows])
    f3, ax = plt.subplots(1, 3, figsize=(15, 4.5))
    bins = np.logspace(3, 9, 60)
    for v, lab in [(tb, "thumb.png"), (cb, "coadd: tree + data block read"), (fb, "whole coadd file"),
                   (np.full_like(fb, 1e8), "data array uncompressed")]:
        ax[0].hist(v, bins, histtype="step", lw=1.5, label=f"{lab} (total {v.sum() / 1e9:.2f} GB)")
    ax[0].set_xscale("log"); ax[0].set_xlabel("bytes per skycell"); ax[0].legend(fontsize=8)
    ax[1].hist(ts, 40, histtype="step", label=f"thumb, median {np.median(ts):.2f} s")
    ax[1].hist(cs, 40, histtype="step", label=f"coadd stream, median {np.median(cs):.1f} s")
    ax[1].set_xlabel("wall time per skycell (s, threads in parallel)"); ax[1].legend(fontsize=8)
    ax[2].hist(rf[np.isfinite(rf)], 40, histtype="step", label="PNG flipped (FITS up)")
    ax[2].hist(ru[np.isfinite(ru)], 40, histtype="step", label="PNG as stored")
    ax[2].set_xlabel("corr(thumb grey, asinh coadd)"); ax[2].legend(fontsize=8)
    f3.savefig(fig / "volume_time_corr.png", dpi=130, bbox_inches="tight")
    print(f"bytes: thumb {tb.sum() / 1e6:.1f} MB, coadd read {cb.sum() / 1e9:.2f} GB, "
          f"files {fb.sum() / 1e9:.2f} GB; median s thumb {np.median(ts):.2f} coadd {np.median(cs):.1f}")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("stage", choices=["fetch", "plot"])
    p.add_argument("--pid", type=int, default=1091)
    p.add_argument("--plan", type=int, default=1)
    p.add_argument("--pass", dest="pass_", type=int, default=4)
    p.add_argument("--filter", default="F106")
    p.add_argument("--out", required=True)
    p.add_argument("--figdir", default=str(REPO / "notes/figures/lowres1091"))
    p.add_argument("--threads", type=int, default=16)
    p.add_argument("--limit", type=int, default=0)
    a = p.parse_args()
    fetch(a) if a.stage == "fetch" else plot(a)
