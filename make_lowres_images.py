#!/usr/bin/env python3
"""Low-resolution, single-filter images of the commissioning data-guide datasets, from MAST L3 skycell coadds.

Written to run on the Roman Research Nexus (it also runs anywhere with network access to MAST).

    python make_lowres_images.py --datasets B C F           # selected datasets
    python make_lowres_images.py --all                      # every dataset with imaging
    python make_lowres_images.py --datasets E --dry-run     # list what would be downloaded, and its size
    python make_lowres_images.py --all --workers 32         # parallel (default: one process per CPU)
    python make_lowres_images.py --reletter GHIJKLMNOPQ:HIJKLMNOPQR   # rename existing images after a relettering

Inputs: dataset_visits.csv (columns dataset, visit_id), written by the data-guide build (dataguide/rrn/).
For each dataset the script
  1. queries MAST for the L3 skycell products of the dataset's programs and keeps those made from its visits
     (L3 file sets are per visit: r<PID>_p_v<rest of visit id>_<skycell>_<filter>);
  2. picks one filter: the one whose coadds cover the most skycells (ties -> F158, F146, F106, ...), unless --filter;
  3. fetches the *_coadd.asdf files one at a time (from MAST's AWS copy on the Nexus), shrinks each and deletes it,
     so disk use stays at one file (--keep to keep them);
  4. block-averages each coadd to the output pixel scale and reprojects all of them onto one north-up TAN grid,
     averaging where visits overlap;
  5. writes <out>/<ID>_<filter>.png (asinh stretch), <ID>_<filter>.fits (the low-resolution mosaic with its WCS)
     and <ID>_<filter>.json (what went in, with a fingerprint of the dataset's visit list).
A dataset that already has an image is skipped unless its visit list has changed since (then the old files go to
<out>/superseded/ and it is redone) or --overwrite is given. --reletter renames existing images to new dataset
letters and retitles them, without MAST access.

Requirements: astroquery (with Roman support), roman_datamodels, asdf, gwcs, astropy, reproject, matplotlib, numpy.
A MAST token is needed while the data are exclusive-access: set MAST_API_TOKEN or pass --token-file.
"""
import argparse
import hashlib
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")          # one thread per process: parallelism comes from the worker processes
import json
import math
import re
import sys
import warnings
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
FILTER_PREFERENCE = ["F158", "F146", "F106", "F129", "F184", "F087", "F213", "F062"]
FILESET = re.compile(r"^r(\d{5})_p_v(\d{14})_([^_]+)_(f\d{3})", re.I)


# ------------------------------------------------------------------ MAST
DEFAULT_TOKEN_FILE = Path("~/mast_api_token.txt").expanduser()
NO_TOKEN = """The commissioning data are exclusive-access, so a token with scope mast:exclusive_access is needed
(make one at https://auth.mast.stsci.edu/token). Give it in one of these ways:
  - in a notebook:  %env MAST_API_TOKEN=<token>      (a '!export' line does not carry over to the next '!' line)
  - in a terminal:  export MAST_API_TOKEN=<token>
  - or save it in ~/mast_api_token.txt, or pass --token-file <file>."""


TIMEOUT = (30, 300)          # seconds: connect, read (astroquery sends MAST requests with no read timeout)
HEARTBEAT_S = 60


def add_timeout(session, timeout=TIMEOUT):
    """Give every request of a requests.Session a default timeout, so a stalled MAST reply is retried."""
    import functools
    orig = session.request

    @functools.wraps(orig)
    def request(method, url, **kw):
        kw.setdefault("timeout", timeout)
        return orig(method, url, **kw)
    session.request = request
    return session


class waiting:
    """Context manager: prints 'still waiting for MAST: <label> (n min)' every HEARTBEAT_S seconds while it is open."""
    def __init__(self, label):
        self.label = label

    def __enter__(self):
        import threading
        import time
        self._stop, self._t0 = threading.Event(), time.time()

        def beat():
            while not self._stop.wait(HEARTBEAT_S):
                print(f"  still waiting for MAST: {self.label} ({(time.time() - self._t0) / 60:.1f} min)", flush=True)
        self._th = threading.Thread(target=beat, daemon=True)
        self._th.start()
        return self

    def __exit__(self, *exc):
        self._stop.set()
        self._th.join()
        return False


def find_token(token_file=None):
    """--token-file if given, else MAST_API_TOKEN, else ~/mast_api_token.txt."""
    if token_file:
        f = Path(token_file).expanduser()
        return f.read_text().strip() if f.exists() else None
    if os.environ.get("MAST_API_TOKEN"):
        return os.environ["MAST_API_TOKEN"].strip()
    return DEFAULT_TOKEN_FILE.read_text().strip() if DEFAULT_TOKEN_FILE.exists() else None


def mast(token_file=None):
    from astroquery.mast import MastMissions
    warnings.filterwarnings("ignore")
    m = MastMissions(mission="roman")
    token = find_token(token_file)
    if token:
        if _QUIET_LOGIN:
            from astroquery import log
            log.setLevel("WARNING")
        m.login(token=token)
    if getattr(m, "_session", None) is not None:
        add_timeout(m._session)
    try:                                  # on AWS (the Nexus) read from MAST's cloud copy
        m.enable_cloud_dataset(verbose=False)
    except Exception:
        pass
    return m


RETRY_TRIES, RETRY_WAIT = 4, 15        # seconds before the first retry; doubles each time


def retry(fn, *args, tries=None, **kw):
    """Call fn, retrying network errors (timeouts, dropped connections) with backoff; re-raises the last one."""
    import time
    import requests
    transient = (requests.exceptions.ConnectionError, requests.exceptions.Timeout, TimeoutError, ConnectionError)
    tries = tries or RETRY_TRIES
    for k in range(tries):
        try:
            return fn(*args, **kw)
        except transient as e:
            if k == tries - 1:
                raise
            wait = RETRY_WAIT * 2 ** k
            print(f"  network error ({type(e).__name__}); retrying in {wait} s", flush=True)
            time.sleep(wait)


L3_COLS = ["fileSetName", "optical_element", "exposure_time", "ra", "dec"]


def l3_rows(m, pid, page=2000):
    """Every L3 skycell record of one program (paged, only the columns used)."""
    out, off, k = [], 0, 1
    while True:
        label = f"L3 list for PID {int(pid)}, page {k}"
        print(f"  querying MAST: {label}", flush=True)
        with waiting(label):
            r = retry(m.query_criteria, program=str(int(pid)), productLevel="3", limit=page, offset=off,
                      select_cols=L3_COLS)
        out += [dict(zip(r.colnames, map(str, row))) for row in r]
        if len(r) < page:
            print(f"  PID {int(pid)}: {len(out):,} L3 records", flush=True)
            return out
        off, k = off + page, k + 1


def parse_fileset(name):
    """'r01059_p_v01001001005001_160m57x32y42_f158' -> (visit_id, skycell, filter)."""
    mt = FILESET.match(name)
    if not mt:
        return None
    pid, rest, cell, filt = mt.groups()
    return pid + rest, cell, filt.upper()


def choose_filter(rows, wanted=None):
    cells = defaultdict(set)
    for r in rows:
        cells[r["filter"]].add(r["skycell"])
    if wanted:
        return wanted.upper(), cells
    rank = {f: i for i, f in enumerate(FILTER_PREFERENCE)}
    best = max(cells, key=lambda f: (len(cells[f]), -rank.get(f, 99)))
    return best, cells


def unique_filesets(rows):
    """MAST returns one L3 row per contributing exposure; keep one row per coadd file set (the longest exposure)."""
    best = {}
    for r in rows:
        k = r["fileSetName"]
        try:
            t = float(r.get("exposure_time", 0))
        except ValueError:
            t = 0.0
        if k not in best or t > best[k][0]:
            best[k] = (t, r)
    return [r for _, r in best.values()]


def thin_visits(pointings, n, tol_deg=0.02, tol_pa=2.0):
    """Visits to use: at most n per pointing. Time series revisit one pointing many times, which adds nothing at low
    resolution; mosaic visits each have their own pointing and are all kept, so coverage is unchanged.
    pointings: {visit_id: (ra, dec, pa) or None}; visits without a pointing are always kept."""
    if not n:
        return set(pointings)
    groups, keep = defaultdict(list), set()
    for v, p in sorted(pointings.items()):
        if p is None:
            keep.add(v)
            continue
        ra, dec, pa = p
        key = (round(ra * math.cos(math.radians(dec)) / tol_deg), round(dec / tol_deg), round(pa / tol_pa))
        groups[key].append(v)
    for vs in groups.values():
        keep.update(vs[:n])
    return keep


FIELD_LINK_DEG = 1.5


def split_fields(rows, link_deg=FIELD_LINK_DEG):
    """Group coadd rows into fields (single-linkage clustering of the skycell centres), largest first, so that
    widely separated targets (the First Look fields, the standard stars) each get their own image."""
    from scipy.cluster.hierarchy import fcluster, linkage
    if len(rows) < 2:
        return [rows]
    ra = np.radians([float(r["ra"]) for r in rows])
    de = np.radians([float(r["dec"]) for r in rows])
    xyz = np.c_[np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)]
    lab = fcluster(linkage(xyz, "single"), 2 * np.sin(np.radians(link_deg) / 2), "distance")
    groups = defaultdict(list)
    for r, k in zip(rows, lab):
        groups[k].append(r)
    return sorted(groups.values(), key=len, reverse=True)


def coadd_products(m, gid, rows):
    """(filename, uri) of the *_coadd.asdf of every file set, and an estimated total size in GB. One product list
    (of the first file set) gives the URI pattern and file size; the rest follow by name, so there is one MAST
    request per dataset rather than one per file set. If the pattern cannot be read, the filename is used as the
    URI (download_file accepts either)."""
    first = rows[0]["fileSetName"]
    with waiting("product list"):
        prods = retry(m.get_product_list, first)
    co = [k for k, f in enumerate(prods["filename"]) if str(f).endswith("_coadd.asdf")]
    uri0 = str(prods["uri"][co[0]]) if co and "uri" in prods.colnames else ""
    sizes = [float(prods["size"][co[0]])] if co and "size" in prods.colnames else []
    for r in rows[1:: max(1, len(rows) // 5)][:4]:                     # sizes vary a lot: sample a few more
        try:
            p = retry(m.get_product_list, r["fileSetName"])
            sizes += [float(s) for f, s in zip(p["filename"], p["size"]) if str(f).endswith("_coadd.asdf")]
        except Exception:
            pass
    size0 = float(np.median(sizes)) if sizes else 3.5e8
    out = []
    for r in rows:
        name = f"{r['fileSetName']}_coadd.asdf"
        uri = uri0.replace(first, r["fileSetName"]) if first in uri0 else name
        out.append((name, uri))
    return out, size0 * len(out) / 1e9


# ------------------------------------------------------------------ images
def reduce_wcs(w, f):
    """WCS of an image block-averaged by f x f: pixel i of the result covers old pixels [i*f, (i+1)*f). Written out
    explicitly because astropy's w[::f, ::f] does not rescale a CD matrix. SIP terms (skycells are tangent-plane
    grids, so they are tiny) are dropped."""
    from astropy.wcs import WCS
    n = WCS(naxis=2)
    n.wcs.ctype = [c.replace("-SIP", "") for c in w.wcs.ctype]
    n.wcs.crval = w.wcs.crval
    n.wcs.cunit = w.wcs.cunit
    n.wcs.crpix = (np.asarray(w.wcs.crpix) - 0.5) / f + 0.5          # FITS 1-based: block k spans [k*f+0.5, ...)
    if w.wcs.has_cd():
        n.wcs.cd = np.asarray(w.wcs.cd) * f
    else:
        n.wcs.pc = w.wcs.get_pc()
        n.wcs.cdelt = np.asarray(w.wcs.cdelt) * f
    n.wcs.lonpole, n.wcs.latpole = w.wcs.lonpole, w.wcs.latpole
    n.wcs.set()
    return n


def lowres(path, scale_arcsec):
    """Open one coadd (a path, or an open AsdfFile when streaming), block-average it to ~scale_arcsec and return
    (array, astropy WCS). Works in float32 and in place where it can, so a worker's memory is about twice one
    coadd's data array."""
    import roman_datamodels as rdm
    from astropy.wcs import WCS
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=".*was created with extension URI.*")
        dm = rdm.open(path)
    with dm:
        data = np.asarray(dm.data, dtype=np.float32)
        if not data.flags.writeable:
            data = data.copy()
        g = dm.meta.wcs
        ny, nx = data.shape
        if g.bounding_box is None:
            g.bounding_box = ((-0.5, nx - 0.5), (-0.5, ny - 0.5))
        hdr = g.to_fits_sip(degree=None, max_pix_error=0.05)   # skycells are plain tangent-plane grids
    data[data == 0] = np.nan
    w = WCS(hdr)
    native = abs(w.proj_plane_pixel_scales()[0].to_value("arcsec"))
    f = max(1, int(round(scale_arcsec / native)))
    if f > 1:
        ny2, nx2 = (ny // f) * f, (nx // f) * f
        blocks = data[:ny2, :nx2].reshape(ny2 // f, f, nx2 // f, f)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            small = np.nanmean(blocks, axis=(1, 3), dtype=np.float32)
        del data, blocks
        data = small
        w = reduce_wcs(w, f)
    return data, w


def mosaic(inputs, scale_arcsec):
    from astropy import units as u
    from reproject import reproject_interp
    from reproject.mosaicking import find_optimal_celestial_wcs, reproject_and_coadd
    wcs, shape = find_optimal_celestial_wcs(inputs, resolution=scale_arcsec * u.arcsec)
    img, cov = reproject_and_coadd(inputs, wcs, shape_out=shape, reproject_function=reproject_interp,
                                   combine_function="mean", match_background=False)
    img[cov == 0] = np.nan
    return img, wcs


def save(img, wcs, out, stem, title, dark=False, write_fits=True):
    """PNG of the mosaic: black sources on a white sky by default (for reports), white on black with dark=True.
    Areas without coverage are left as the background colour."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from astropy.io import fits
    from astropy.visualization import AsinhStretch, ImageNormalize, PercentileInterval
    if write_fits:
        hdr = wcs.to_header()
        hdr["TITLE"] = title[:68]
        fits.PrimaryHDU(img.astype(np.float32), header=hdr).writeto(out / f"{stem}.fits", overwrite=True)
    norm = ImageNormalize(img, interval=PercentileInterval(99.7), stretch=AsinhStretch(0.02))
    bg, ink = ("black", "white") if dark else ("white", "black")
    cmap = matplotlib.colormaps["gray" if dark else "gray_r"].with_extremes(bad=bg)
    h, w = img.shape
    fig = plt.figure(figsize=(8, 8 * h / w))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.imshow(img, origin="lower", cmap=cmap, norm=norm, interpolation="nearest")
    ax.set_facecolor(bg)
    ax.set_axis_off()
    ax.text(0.01, 0.99, title, transform=ax.transAxes, va="top", ha="left", color=ink, fontsize=9)
    fig.savefig(out / f"{stem}.png", dpi=max(100, int(w / 8)), facecolor=bg)
    plt.close(fig)


# ------------------------------------------------------------------ workers
# Downloads (I/O) run in threads of the main process and need little memory; shrinking (CPU, ~2x one coadd in memory)
# runs in worker processes. The number of coadds shrunk at once is set from the memory the first few actually used.
import threading
_TLS = threading.local()                    # one MAST connection per download thread
_TOKEN_FILE = None
PROBE = 4                                   # shrink tasks run before the memory per task is known
MEMORY_MARGIN = 1.25


def memory_limit(peak_mb, budget_gb, workers):
    """How many coadds to shrink at once so that the worker processes stay under budget_gb."""
    return max(1, min(workers, int(budget_gb * 1024 / (peak_mb * MEMORY_MARGIN))))


def _download(name, uri, cache):
    """Fetch one coadd into cache (thread). Returns (path, None, seconds) or (None, error text, seconds)."""
    import time
    t0 = time.time()
    m = getattr(_TLS, "m", None) or _M
    if m is None:
        m = _TLS.m = mast(_TOKEN_FILE)
    path = Path(cache) / name
    try:
        if not path.exists():
            status, msg, _ = retry(m.download_file, uri, local_path=str(path), cache=True, verbose=False)
            if status != "COMPLETE" and not path.exists():
                return None, f"{name}: download {status} {msg}", time.time() - t0
        return path, None, time.time() - t0
    except Exception as e:
        return None, f"{name}: download {e}", time.time() - t0


def _shrink(path, scale, keep):
    """Shrink one downloaded coadd (worker process). Returns ((array, wcs) or None, error or None, stats)."""
    import resource
    import time
    t0 = time.time()
    try:
        res = lowres(path, scale)
        err = None
    except Exception as e:
        res, err = None, f"{Path(path).name}: {e}"
    finally:
        if not keep and Path(path).exists():
            Path(path).unlink()
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 if sys.platform != "darwin" else 1024 ** 2)
    return res, err, dict(t_shrink=time.time() - t0, rss_mb=rss)       # t_shrink: read + shrink


_M = None                                   # MAST connection of a streaming worker process


_QUIET_LOGIN = False


def _init_worker(token_file):
    global _M, _QUIET_LOGIN
    _QUIET_LOGIN = True                         # no "token accepted" line from every worker
    _M = mast(token_file)


MAST_SEARCH_URL = "https://mast.stsci.edu/search/"   # astroquery's MISSIONS_DOWNLOAD_URL (absent in some versions)


def _presigned_url(m, uri):
    """MAST answers a product request with a redirect to a signed S3 URL (same AWS region as the Nexus)."""
    from urllib.parse import quote
    root = getattr(getattr(m, "_service_api_connection", None), "MISSIONS_DOWNLOAD_URL", None) or MAST_SEARCH_URL
    base = f"{root}roman/api/v0.1/retrieve_product"
    r = m._session.get(f"{base}?product_name={quote(uri, safe='')}", headers={"Range": "bytes=0-0"}, timeout=120)
    r.raise_for_status()
    r.close()
    return r.url


STREAM_SCRATCH = "l3_cache/downloads"      # where a coadd goes if streaming it fails and it is downloaded instead


def _stream_shrink(name, uri, scale):
    """Read only the YAML tree and the data array of one coadd with HTTP range requests (about a quarter of the
    file), shrink it; nothing is written to disk. Returns (result or None, error or None, stats)."""
    import resource
    import time
    import asdf
    import fsspec
    t0 = time.time()
    try:
        url = retry(_presigned_url, _M, uri)
        with fsspec.filesystem("https").open(url, block_size=4 * 2**20, cache_type="bytes") as f:
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", message=".*was created with extension URI.*")
                af = asdf.open(f, lazy_load=True, memmap=False)
            with af:
                res, err = lowres(af, scale), None
    except Exception as e:                                   # fall back to fetching the whole file
        stream_error = f"{type(e).__name__}: {e}"
        path, derr, _ = _download(name, uri, STREAM_SCRATCH)
        if path is None:
            res, err = None, f"{name}: stream {stream_error}; then {derr}"
        else:
            try:
                res, err = lowres(path, scale), None
            except Exception as e2:
                res, err = None, f"{name}: stream {stream_error}; then read {type(e2).__name__}: {e2}"
            finally:
                Path(path).unlink(missing_ok=True)
    else:
        stream_error = None
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 if sys.platform != "darwin" else 1024 ** 2)
    return res, err, dict(t_shrink=time.time() - t0, rss_mb=rss, stream_error=stream_error)


def _stream_task(name, uri, scale):
    return _stream_shrink(name, uri, scale)       # looked up in the worker, so it can be replaced in tests


def _shrink_task(path, scale, keep):
    return _shrink(path, scale, keep)             # looked up in the worker, so it can be replaced in tests


def process_files(products, cache, scale, args, gid):
    """Fetch and shrink every coadd. Returns (inputs, failed, stats)."""
    import multiprocessing as mp
    import time
    from collections import deque
    from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, ThreadPoolExecutor, wait
    global _TOKEN_FILE
    _TOKEN_FILE = args.token_file
    dl_dir = Path(cache) / "downloads"
    dl_dir.mkdir(parents=True, exist_ok=True)
    # forkserver: workers start from a clean process, not a fork of this one while download threads are running
    method = getattr(args, "start_method", None) or \
        ("forkserver" if "forkserver" in mp.get_all_start_methods() else None)
    ctx = mp.get_context(method) if method else None
    todo, ready = deque(products), deque()
    inputs, failed, per = [], [], []
    limit = min(args.workers, PROBE)
    max_ready = max(2 * args.workers, args.download_threads + args.workers)   # in flight or waiting (disk bound)
    t_start, t_dl, mb_dl, n = time.time(), [], [], len(products)
    if getattr(args, "stream", False):
        return _process_streaming(products, scale, args, gid, ctx)
    with ThreadPoolExecutor(args.download_threads) as dl, \
            ProcessPoolExecutor(args.workers, mp_context=ctx) as pp:
        dls, shr = {}, set()
        while todo or dls or ready or shr:
            while todo and len(dls) + len(ready) < max_ready:
                name, uri = todo.popleft()
                dls[dl.submit(_download, name, uri, str(dl_dir))] = name
            while ready and len(shr) < limit:
                shr.add(pp.submit(_shrink_task, str(ready.popleft()), scale, args.keep))
            done, _ = wait(set(dls) | shr, return_when=FIRST_COMPLETED)
            for f in done:
                if f in dls:
                    dls.pop(f)
                    path, err, secs = f.result()
                    t_dl.append(secs)
                    if path is not None:
                        mb_dl.append(Path(path).stat().st_size / 1e6)
                    (ready.append(path) if path is not None else failed.append(err))
                else:
                    shr.discard(f)
                    res, err, st = f.result()
                    per.append(st)
                    (inputs.append(res) if res is not None else failed.append(err))
                    if len(per) == PROBE or (len(per) < PROBE and not todo and not dls and not ready and not shr):
                        peak = max(s["rss_mb"] for s in per)
                        limit = memory_limit(peak, args.max_memory_gb, args.workers)
                        print(f"{gid}: peak memory per worker {peak:.0f} MB -> shrinking {limit} coadds at once "
                              f"(budget {args.max_memory_gb} GB)", flush=True)
                    k = len(per) + len([x for x in failed if "download" in x])
                    if k % 25 == 0 or k == n:
                        print(f"{gid}: {k}/{n} coadds done", flush=True)
    wall = time.time() - t_start
    sh = [s["t_shrink"] for s in per]
    stats = dict(mode="download", n=len(per), wall_s=round(wall, 1), shrink_workers=limit,
                 download_threads=args.download_threads,
                 download_mb_per_s=round(sum(mb_dl) / wall, 1) if wall else None,
                 file_mb_median=round(float(np.median(mb_dl)), 1) if mb_dl else None,
                 download_s_median=round(float(np.median(t_dl)), 2) if t_dl else None,
                 shrink_s_median=round(float(np.median(sh)), 2) if sh else None,
                 peak_rss_mb=round(max((s["rss_mb"] for s in per), default=0), 0),
                 shrink_parallelism=round(sum(sh) / wall, 1) if wall else None)
    print(f"{gid}: {stats['n']} coadds in {wall / 60:.1f} min; downloads {stats['download_mb_per_s']} MB/s in total "
          f"with {args.download_threads} threads (median {stats['download_s_median']} s per "
          f"{stats['file_mb_median']} MB file); median shrink {stats['shrink_s_median']} s, {stats['shrink_parallelism']} "
          f"at a time on average (limit {limit}); peak memory per worker {stats['peak_rss_mb']:.0f} MB", flush=True)
    return inputs, failed, stats


def _process_streaming(products, scale, args, gid, ctx):
    """Stream mode: each worker process reads (range requests) and shrinks one coadd at a time; the number running
    at once is capped by memory as in download mode."""
    import time
    from collections import deque
    from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
    todo, inputs, failed, per = deque(products), [], [], []
    limit, n, t_start = min(args.workers, PROBE), len(products), time.time()
    global STREAM_SCRATCH
    STREAM_SCRATCH = str(Path(args.cache) / "downloads")
    Path(STREAM_SCRATCH).mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(args.workers, mp_context=ctx, initializer=_init_worker,
                             initargs=(args.token_file,)) as pp:
        running = set()
        while todo or running:
            while todo and len(running) < limit:
                name, uri = todo.popleft()
                running.add(pp.submit(_stream_task, name, uri, scale))
            done, running = wait(running, return_when=FIRST_COMPLETED)
            for f in done:
                res, err, st = f.result()
                per.append(st)
                (inputs.append(res) if res is not None else failed.append(err))
                if len(per) == PROBE or (len(per) < PROBE and not todo and not running):
                    peak = max(s["rss_mb"] for s in per)
                    limit = memory_limit(peak, args.max_memory_gb, args.workers)
                    print(f"{gid}: peak memory per worker {peak:.0f} MB -> reading {limit} coadds at once "
                          f"(budget {args.max_memory_gb} GB)", flush=True)
                if len(per) % 25 == 0 or len(per) == n:
                    print(f"{gid}: {len(per)}/{n} coadds done", flush=True)
    wall = time.time() - t_start
    serr = [s["stream_error"] for s in per if s.get("stream_error")]
    if serr:
        print(f"{gid}: streaming failed for {len(serr)} coadds, which were downloaded instead; first error: "
              f"{serr[0]}", flush=True)
    sh = [s["t_shrink"] for s in per]
    stats = dict(mode="stream", streamed=len(per) - len(serr), downloaded_instead=len(serr), n=len(per), wall_s=round(wall, 1), workers=limit,
                 per_coadd_s_median=round(float(np.median(sh)), 2) if sh else None,
                 parallelism=round(sum(sh) / wall, 1) if wall else None,
                 peak_rss_mb=round(max((s["rss_mb"] for s in per), default=0), 0))
    print(f"{gid}: {len(per)} coadds in {wall / 60:.1f} min (streamed); median {stats['per_coadd_s_median']} s per "
          f"coadd, {stats['parallelism']} at a time on average (limit {limit}); peak memory per worker "
          f"{stats['peak_rss_mb']:.0f} MB", flush=True)
    return inputs, failed, stats


# ------------------------------------------------------------------ one dataset
def run(m, gid, visits, args):
    out, cache = Path(args.out), Path(args.cache)
    out.mkdir(parents=True, exist_ok=True)
    cache.mkdir(parents=True, exist_ok=True)
    pids = sorted({v[:5] for v in visits})
    rows = []
    for pid in pids:
        for r in l3_rows(m, pid):
            p = parse_fileset(r["fileSetName"])
            if p and p[0] in visits and p[2].startswith("F"):
                rows.append({**r, "visit_id": p[0], "skycell": p[1], "filter": p[2]})
    if not rows:
        print(f"{gid}: no L3 imaging products for its visits (spectroscopy only, or not yet processed)")
        return None
    rows = unique_filesets(rows)
    filt, cells = choose_filter(rows, args.filter)
    rows = [r for r in rows if r["filter"] == filt]
    print(f"{gid}: {len(rows)} L3 coadds in {filt} over {len(cells[filt])} skycells "
          f"(by filter: {', '.join(f'{f} {len(c)}' for f, c in sorted(cells.items()))})", flush=True)
    pointings = args.pointings.get(gid, {})
    if args.per_pointing and any(p is not None for p in pointings.values()):
        use = thin_visits({v: pointings.get(v) for v in {r["visit_id"] for r in rows}}, args.per_pointing)
        rows = [r for r in rows if r["visit_id"] in use]
        print(f"{gid}: at most {args.per_pointing} visit(s) per pointing -> {len(use)} visits, {len(rows)} coadds",
              flush=True)

    fields = split_fields(rows)
    if len(fields) > 1:
        print(f"{gid}: {len(fields)} separate fields -> one image each "
              f"({', '.join(str(len(f)) for f in fields)} coadds)", flush=True)
    written = []
    for k, frows in enumerate(fields, 1):
        tag = f"{gid}" if len(fields) == 1 else f"{gid} field {k}"
        stem = f"{gid}_{filt}" if len(fields) == 1 else f"{gid}_{filt}_{k}"
        png = _one_field(m, gid, tag, stem, frows, filt, cells, args, out, cache)
        if png:
            written.append(png)
    return written[0] if len(written) == 1 else (written or None)


def _one_field(m, gid, tag, stem, rows, filt, cells, args, out, cache):
    # pixel scale: requested, or coarser so that the image stays under --max-pixels on a side
    ra = np.array([float(r["ra"]) for r in rows])
    dec = np.array([float(r["dec"]) for r in rows])
    d0 = np.radians(np.median(dec))
    dra = ((ra - np.median(ra) + 180) % 360 - 180) * math.cos(d0)
    extent = (max(np.ptp(dra), np.ptp(dec)) + 0.3) * 3600           # arcsec; +0.3 deg for the skycell size
    scale = max(args.scale, extent / args.max_pixels)

    products, size = coadd_products(m, gid, rows)
    print(f"{tag}: {len(products)} coadd files, about {size:.2f} GB in full; output scale {scale:.2f} arcsec/pixel",
          flush=True)
    if args.dry_run:
        return None
    if args.max_files and len(products) > args.max_files:
        print(f"{tag}: more than --max-files {args.max_files}; skipped")
        return None

    inputs, failed, stats = process_files(products, cache, scale, args, tag)
    if failed:
        print(f"{tag}: {len(failed)} coadds failed; first errors:", flush=True)
        for e in failed[:3]:
            print(f"    {e}", flush=True)
    if not inputs:
        print(f"{tag}: no coadd could be read")
        return None
    img, wcs = mosaic(inputs, scale)
    title = f"{gid}: {args.titles.get(gid, '')}.  Filter: {filt}"
    if tag != gid:
        title += f"  (RA {np.median(ra):.1f}, Dec {np.median(dec):+.1f})"
    save(img, wcs, out, stem, title, dark=args.dark)
    (out / f"{stem}.json").write_text(json.dumps(dict(
        dataset=gid, filter=filt, scale_arcsec=scale, n_coadds=len(inputs),
        skycells=sorted({r["skycell"] for r in rows}), visits=sorted({r["visit_id"] for r in rows}),
        dataset_visits_sha1=getattr(args, "dataset_sha1", None), n_dataset_visits=getattr(args, "n_dataset_visits", None),
        failed=failed, shape=list(img.shape), timing=stats), indent=1))
    print(f"{tag}: wrote {out / stem}.png ({img.shape[1]} x {img.shape[0]} px)" +
          (f"; {len(failed)} coadds failed (see json)" if failed else ""))
    return out / f"{stem}.png"


def visits_sha1(visits):
    """Fingerprint of a dataset's visit list (order and zero-padding do not matter)."""
    return hashlib.sha1("\n".join(sorted(str(v).zfill(19) for v in visits)).encode()).hexdigest()


def _outputs(out, gid):
    """Existing output files of one dataset: <gid>_<filter>[_<n>].png/.fits/.json."""
    return sorted(f for f in Path(out).glob(f"{gid}_*") if f.is_file() and f.suffix in (".png", ".fits", ".json"))


def _done_state(out, gid, sha):
    """'none' (no image), 'same' (image of the same visits, or made before fingerprints), or 'changed'."""
    pngs = [f for f in _outputs(out, gid) if f.suffix == ".png"]
    if not pngs:
        return "none", None
    shas = []
    for f in pngs:
        js = f.with_suffix(".json")
        shas.append(json.loads(js.read_text()).get("dataset_visits_sha1") if js.exists() else None)
    if any(x and x != sha for x in shas):
        return "changed", pngs[0]
    return ("same" if any(shas) else "old"), pngs[0]


def _supersede(out, gid):
    """Move a dataset's existing outputs to <out>/superseded/ before it is redone."""
    old = Path(out) / "superseded"
    old.mkdir(exist_ok=True)
    for f in _outputs(out, gid):
        f.replace(old / f.name)


_TITLE = re.compile(r"^([A-Z]): (.*?)(?:\.  Filter: (\S+)(.*))?$")


def reletter(out, mapping, titles, dark=False):
    """Rename existing outputs old letter -> new letter (one step, no chaining) and retitle them. Refuses (returns 2,
    nothing changed) if a file's title does not match the new letter's dataset title in the visits file (e.g. the
    mapping was already applied) or if a target name is taken by a file that is not being renamed."""
    from astropy.io import fits
    from astropy.wcs import WCS
    out = Path(out)
    files = [f for f in out.iterdir() if f.is_file() and f.suffix in (".png", ".fits", ".json")
             and re.match(r"^[A-Z]_", f.name) and f.name[0] in mapping]
    stems = sorted({f.stem for f in files})
    problems, plan = [], []
    for stem in stems:
        old, new = stem[0], mapping[stem[0]]
        fit = out / f"{stem}.fits"
        if not fit.exists():
            problems.append(f"{stem}: no .fits, cannot check its title")
            continue
        title = fits.getheader(fit).get("TITLE", "")
        m = _TITLE.match(title)
        text, want = (m.group(2) if m else ""), titles.get(new, "")
        if not (m and m.group(1) == old and text and want.startswith(text)):
            problems.append(f"{stem}: title {title!r} does not fit dataset {new} ({want!r})")
            continue
        new_stem = new + stem[1:]
        for f in out.glob(f"{new_stem}.*"):
            if f.name[0] not in mapping:
                problems.append(f"{stem}: {f.name} already exists")
        filt = m.group(3) or json.loads((out / f"{stem}.json").read_text()).get("filter", "")
        rest = m.group(4) or ""
        if "(RA" in rest:                       # field label, maybe cut by the 68-character FITS limit: recompute
            h = fits.getheader(fit)
            c = WCS(h).pixel_to_world_values((h["NAXIS1"] - 1) / 2, (h["NAXIS2"] - 1) / 2)
            rest = f"  (RA {round(float(c[0]) % 360, 1) % 360:.1f}, Dec {float(c[1]):+.1f})"
        plan.append((stem, new_stem, f"{new}: {want}.  Filter: {filt}{rest}"))
    if problems:
        print("reletter refused, nothing changed:\n  " + "\n  ".join(problems), file=sys.stderr)
        return 2
    tmp = out / ".reletter_tmp"
    tmp.mkdir(exist_ok=True)
    for stem, _, _ in plan:                                     # two steps, so G->H and H->I do not collide
        for f in out.glob(f"{stem}.*"):
            f.replace(tmp / f.name)
    for stem, new_stem, title in plan:
        for f in tmp.glob(f"{stem}.*"):
            f.replace(out / f"{new_stem}{f.suffix}")
        js = out / f"{new_stem}.json"
        if js.exists():
            j = json.loads(js.read_text())
            j["dataset"] = new_stem[0]
            js.write_text(json.dumps(j, indent=1))
        with fits.open(out / f"{new_stem}.fits", mode="update") as h:
            h[0].header["TITLE"] = title[:68]
            img, hdr = h[0].data.astype(float), h[0].header.copy()
        if (out / f"{new_stem}.png").exists():
            save(img, WCS(hdr), out, new_stem, title, dark=dark, write_fits=False)
        print(f"{stem} -> {new_stem}: {title}")
    tmp.rmdir()
    return 0


def redraw(out, ids=None, dark=False, titles=None):
    """Redraw PNGs from the low-resolution .fits mosaics (e.g. to change black-on-white / white-on-black)."""
    from astropy.io import fits
    from astropy.wcs import WCS
    files = sorted(out.glob("*.fits"))
    if ids:
        files = [f for f in files if f.name.split("_")[0] in ids]
    for f in files:
        with fits.open(f) as h:
            img, hdr = h[0].data.astype(float), h[0].header
        title = hdr.get("TITLE")
        js = f.with_suffix(".json")
        if not title and js.exists():                                # mosaics written before titles were stored
            j = json.loads(js.read_text())
            title = f"{j['dataset']}: {(titles or {}).get(j['dataset'], '')}.  Filter: {j['filter']}"
        save(img, WCS(hdr), out, f.stem, title or f.stem, dark=dark, write_fits=False)
        print(f"redrew {out / f.stem}.png")
    if not files:
        print(f"no .fits mosaics in {out}")
    return 0


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--datasets", nargs="*", default=[], help="dataset letters, e.g. B C F")
    p.add_argument("--all", action="store_true", help="every dataset in the visits file")
    p.add_argument("--visits", default=str(HERE / "dataset_visits.csv"))
    p.add_argument("--filter", help="force one filter for all datasets (default: best coverage per dataset)")
    p.add_argument("--scale", type=float, default=1.0, help="output pixel scale, arcsec (default 1.0)")
    p.add_argument("--max-pixels", type=int, default=3000, help="cap on the image size per side (default 3000)")
    p.add_argument("--max-files", type=int, default=0, help="skip datasets needing more coadds than this (0 = no cap)")
    p.add_argument("--out", default="lowres")
    p.add_argument("--cache", default="l3_cache", help="where each coadd is fetched (deleted after use unless --keep)")
    p.add_argument("--keep", action="store_true", help="keep the full-resolution coadds in --cache")
    p.add_argument("--token-file")
    p.add_argument("--workers", type=int, default=os.cpu_count() or 1,
                   help="most coadds shrunk at once, in separate processes (default: all CPUs)")
    p.add_argument("--max-memory-gb", type=float, default=48,
                   help="memory budget for the shrinking processes; fewer run at once if needed (default 48)")
    p.add_argument("--download", dest="stream", action="store_false",
                   help="download whole coadds instead of streaming only their image array (the default)")
    p.add_argument("--download-threads", type=int, default=32,
                   help="parallel downloads (default 32); downloads are usually the slow part")
    p.add_argument("--start-method", choices=["forkserver", "spawn", "fork"],
                   help="how worker processes start (default forkserver where available)")
    p.add_argument("--per-pointing", type=int, default=2,
                   help="use at most this many visits per pointing, for time series (default 2; 0 = all visits)")
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("--overwrite", action="store_true", help="redo datasets that already have an image in --out")
    p.add_argument("--dark", action="store_true", help="white on black (default: black on white, for reports)")
    p.add_argument("--reletter", metavar="OLD:NEW",
                   help="rename existing images to new dataset letters, e.g. GHIJKLMNOPQ:HIJKLMNOPQR (no MAST access)")
    p.add_argument("--from-fits", action="store_true",
                   help="only redraw the PNGs from the .fits mosaics already in --out (no MAST access)")
    a = p.parse_args(argv)

    import csv
    by = defaultdict(set)
    titles, pointings = {}, defaultdict(dict)
    with open(a.visits, newline="") as f:
        for r in csv.DictReader(f):
            v = r["visit_id"].zfill(19)
            by[r["dataset"]].add(v)
            titles[r["dataset"]] = r.get("title", "")
            try:
                pointings[r["dataset"]][v] = (float(r["wfi_cen_ra"]), float(r["wfi_cen_dec"]), float(r["pa_v3"]))
            except (KeyError, TypeError, ValueError):                   # older visits file: no thinning
                pointings[r["dataset"]][v] = None
    a.titles, a.pointings = titles, pointings
    ids = sorted(by) if a.all else [d.upper() for d in a.datasets]
    if a.reletter:
        old, _, new = a.reletter.upper().partition(":")
        if not old or len(old) != len(new):
            p.error("--reletter needs OLD:NEW with letters of equal length, e.g. GHIJKLMNOPQ:HIJKLMNOPQR")
        return reletter(Path(a.out), dict(zip(old, new)), titles, a.dark)
    if a.from_fits:
        return redraw(Path(a.out), ids, a.dark, titles)
    if not ids:
        p.error("give --datasets or --all")
    if not find_token(a.token_file):
        print("No MAST token found.\n" + NO_TOKEN, file=sys.stderr)
        return 2
    m = mast(a.token_file)
    failed = []
    for gid in ids:
        if gid not in by:
            print(f"{gid}: not in {a.visits}")
            continue
        a.dataset_sha1, a.n_dataset_visits = visits_sha1(by[gid]), len(by[gid])
        state, first = _done_state(a.out, gid, a.dataset_sha1)
        if state in ("same", "old") and not a.overwrite:
            note = "" if state == "same" else " (made before visit fingerprints: --overwrite if its visits changed)"
            print(f"{gid}: already done ({first.name}); skipped{note}")
            continue
        if state != "none":
            print(f"{gid}: {'visit list changed since ' + first.name if state == 'changed' else 'redoing ' + first.name}"
                  f"; old files moved to {Path(a.out) / 'superseded'}")
            _supersede(a.out, gid)
        try:
            run(m, gid, by[gid], a)
        except Exception as e:
            if "401" in str(e) or "Unauthorized" in str(e):
                print("MAST refused the query (401 Unauthorized): the token was not accepted (expired, or without "
                      "exclusive-access scope?).\n" + NO_TOKEN, file=sys.stderr)
                return 2
            print(f"{gid}: FAILED ({type(e).__name__}: {e}); continuing with the next dataset", file=sys.stderr)
            failed.append(gid)
            try:
                m = mast(a.token_file)                                    # fresh connection for the next one
            except Exception:
                pass
    if failed:
        print(f"datasets that failed: {' '.join(failed)} (run again with --datasets {' '.join(failed)})",
              file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
