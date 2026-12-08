"""Browse roman-phot outputs stored on S3 (or any folder) from a notebook.

roman-phot writes one folder per exposure:

    {root}/{program}/exposures/{visit_id}_{exposure:04d}_{filter}/{exp_label}_{product}

with per-SCA overlay PNGs in an `overlays/` subfolder and extended-source zoo
pages in `zoo/`. This module lists that tree once, builds a pandas index with
one row per exposure, and offers loaders plus an ipywidgets browser on top.

Only needs numpy, pandas, matplotlib, ipywidgets and s3fs, all of which ship
with the Roman Research Nexus kernels, so it runs without installing
roman-mast-tools.

    from phot_browser import PhotArchive, ProductBrowser
    arc = PhotArchive()                       # DEFAULT_ROOT or $ROMAN_PHOT_ROOT
    idx = arc.index()                         # one row per exposure
    pts = arc.load_table(idx.exp_label[0], 'point_sources')
    ProductBrowser(arc).show()
"""

import hashlib
import io
import os
import pickle
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd

# The roman-phot output root: $ROMAN_PHOT_ROOT or PhotArchive(root).
DEFAULT_ROOT = None   # set $ROMAN_PHOT_ROOT or pass root= (a folder or an s3:// prefix)

CACHE_DIR = Path.home() / '.cache' / 'roman_phot_browser'

_PROGRAM_RE = re.compile(r'^\d{5}$')
# MAST-mode labels are {19-digit visit_id}_{exp:04d}_{filter}; URI-mode labels
# may keep the leading 'r' from the ASDF filename.
_LABEL_RE = re.compile(r'^r?(?P<visit_id>\d{19})_(?P<exposure>\d+)_(?P<filter>[A-Za-z0-9]+)$')
_SCA_PRODUCT_RE = re.compile(r'^sca(?P<sca>\d{2})_(?P<kind>.+)$')
_ZOO_RE = re.compile(r'^extended_zoo_p(?P<page>\d+)\.png$')

# Plain-language guide shown in the browser next to each product.
PRODUCT_INFO = {
    'point_sources.csv': ('Point-source catalog',
                          'Stars and other unresolved sources: position, aperture flux '
                          '(flux_corrected, MJy/sr summed over the aperture), AB magnitude, SNR.'),
    'extended_sources.csv': ('Extended-source catalog',
                             'Galaxies and other resolved objects: Kron flux and AB magnitude, '
                             'size and shape.'),
    'bright_stars.csv': ('Bright (saturated) stars',
                         'Stars whose cores saturated. Positions are good, fluxes are NOT '
                         'reliable.'),
    'artifacts.csv': ('Rejected detections',
                      'Things that were detected but are not real sources: hot pixels, '
                      'cosmic-ray pairs, diffraction-spike and halo fragments of bright stars.'),
    'sources.csv': ('Combined catalog',
                    'Point + extended sources in one table (only the columns they share).'),
    'summary.csv': ('Per-detector summary',
                    'One row per detector (SCA): sky level, source counts, zeropoint, '
                    'measured PSF width.'),
    'metadata.csv': ('Pointing and time',
                     'Where the telescope pointed (RA/Dec, galactic and ecliptic latitude), '
                     'exposure start, pitch and roll.'),
    'image_mosaic.png': ('Image mosaic',
                         'Quick-look picture of all 18 detectors laid out as on the focal plane.'),
    'stamp_mosaic.png': ('Image mosaic (small)', 'Low-resolution version of the image mosaic.'),
    'source_mosaic.png': ('Source-density mosaic',
                          'Where sources were found across the focal plane; gaps or pile-ups '
                          'point to detector or processing issues.'),
    'bkg_mosaic_fit.png': ('Sky background model (coarse)',
                           'Smooth fit to the sky background on each detector, in DN/s.'),
    'bkg_mosaic_residual.png': ('Sky background residual (coarse)',
                                'Data minus the smooth background fit; shows structure the '
                                'model missed, e.g. stray light or scattered light.'),
    'bkg_mosaic_full_fit.png': ('Sky background model (fine)',
                                'Same as the coarse model at finer resolution.'),
    'bkg_mosaic_full_residual.png': ('Sky background residual (fine)',
                                     'Same as the coarse residual at finer resolution.'),
    'bkg_stamp_fit.png': ('Sky background model (small)', 'Low-resolution quick view.'),
    'bkg_stamp_residual.png': ('Sky background residual (small)', 'Low-resolution quick view.'),
    'histograms.png': ('Flux and SNR histograms', 'Distribution of point-source flux and SNR.'),
    'magnitudes.png': ('Magnitude histogram',
                       'Point-source AB magnitudes, with bright stars highlighted.'),
    'epsf_mosaic.png': ('Effective PSF per detector',
                        'The star image shape (PSF) measured from the data on each detector.'),
    'mosaic_data.npz': ('Background maps (arrays)',
                        'The numbers behind the background mosaics, one map per detector, DN/s.'),
    'timing.json': ('Processing log', 'How long each step took; its presence means the '
                    'exposure finished processing.'),
    'errors.json': ('Processing errors', 'Detectors that failed and why.'),
    'overlay.png': ('Detector image with sources',
                    'Full-resolution image of one detector with detected sources circled.'),
    'epsf.fits': ('Effective PSF (FITS)', 'The measured PSF image for one detector.'),
    'gaia_dr3.ecsv': ('Gaia DR3 stars', 'Gaia stars in the detector footprint (cache).'),
    'extended_zoo': ('Extended-source zoo',
                     'Postage stamps of every extended source, brightest first, 400 per page.'),
}

# Columns shown by default in the browser's catalog preview.
_PREVIEW_COLS = ['sca', 'ra', 'dec', 'x', 'y', 'x_centroid', 'y_centroid', 'class', 'mag_ab',
                 'mag_err', 'snr', 'snr_apcorr', 'flux_corrected', 'flux_kron', 'ellipticity',
                 'bs_flag', 'psf_flag', 'ext_flag']
_SUMMARY_COLS = ['sca', 'detector', 'n_point', 'n_extended', 'n_bright_stars', 'n_artifact',
                 'bkg_level_mjysr', 'bkg_rms', 'zp_ab', 'fwhm_psf', 'epsf_fwhm']
_INDEX_COLS = ['program', 'exp_label', 'filter', 'exp_start', 'ra_deg', 'dec_deg', 'gal_b_deg',
               'n_scas', 'n_point', 'n_extended', 'n_bright_stars', 'complete', 'has_errors']

# roman-phot falls back to this AB zeropoint when the CRDS lookup fails.
FALLBACK_ZP_AB = 27.5


def resolve_root(root=None):
    root = root or os.environ.get('ROMAN_PHOT_ROOT') or DEFAULT_ROOT
    if not root:
        raise ValueError('pass root= or set $ROMAN_PHOT_ROOT to a roman-phot output root')
    return root.rstrip('/')


def open_root(root=None, **storage_options):
    """(filesystem, path-without-scheme) for an s3:// URI or a local folder."""
    root = resolve_root(root)
    if root.startswith('s3://'):
        import s3fs
        # No keys: on Nexus the session's AWS credentials are picked up
        # automatically (same as the RST_commissioning notebooks).
        return s3fs.S3FileSystem(**storage_options), root[len('s3://'):]
    from fsspec.implementations.local import LocalFileSystem
    return LocalFileSystem(), os.path.abspath(os.path.expanduser(root))


def parse_exp_label(label):
    """Split an exp_label into visit_id, its PPPPPCCAAASSSOOOVVV parts, exposure and filter."""
    m = _LABEL_RE.match(label)
    if not m:
        return {}
    v = m['visit_id']
    return {'visit_id': v, 'program': int(v[0:5]), 'execution_plan': int(v[5:7]),
            'pass': int(v[7:10]), 'segment': int(v[10:13]), 'observation': int(v[13:16]),
            'visit': int(v[16:19]), 'exposure': int(m['exposure']),
            'filter': m['filter'].upper()}


def product_key(exp_label, filename):
    """'r..._0001_f062_point_sources.csv' -> 'point_sources.csv'."""
    prefix = exp_label + '_'
    return filename[len(prefix):] if filename.startswith(prefix) else filename


def describe(key):
    """(title, description) for a product key, including per-SCA and zoo files."""
    if key in PRODUCT_INFO:
        return PRODUCT_INFO[key]
    m = _SCA_PRODUCT_RE.match(key)
    if m and m['kind'] in PRODUCT_INFO:
        title, text = PRODUCT_INFO[m['kind']]
        return f'{title} — detector {int(m["sca"]):02d}', text
    m = _ZOO_RE.match(key)
    if m:
        title, text = PRODUCT_INFO['extended_zoo']
        return f'{title} — page {int(m["page"])}', text
    return key, ''


def angular_sep_deg(ra1, dec1, ra2, dec2):
    """Great-circle separation in degrees (haversine; arrays broadcast)."""
    ra1, dec1, ra2, dec2 = map(np.radians, (ra1, dec1, ra2, dec2))
    a = (np.sin((dec2 - dec1) / 2) ** 2
         + np.cos(dec1) * np.cos(dec2) * np.sin((ra2 - ra1) / 2) ** 2)
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(a, 0, 1))))


def _modified(info):
    # s3fs gives LastModified (datetime); the local filesystem gives mtime (epoch s).
    t = info.get('LastModified') or info.get('mtime')
    if t is None:
        return pd.NaT
    return pd.Timestamp(t, unit='s', tz='UTC') if isinstance(t, (int, float)) else pd.Timestamp(t)


class PhotArchive:
    """A roman-phot output tree: listing, index, and loaders.

    root: s3:// URI or local folder holding the program folders
    (default: $ROMAN_PHOT_ROOT, else DEFAULT_ROOT). Extra keyword arguments
    go to s3fs.S3FileSystem (e.g. anon=True for a public bucket).
    """

    def __init__(self, root=None, **storage_options):
        self.root = resolve_root(root)
        self.fs, self.path = open_root(self.root, **storage_options)
        self._index = None
        self._files = {}   # exp_label -> {product_key: (full path, size)}
        self._built = None

    def __repr__(self):
        n = 'not indexed' if self._index is None else f'{len(self._index)} exposures'
        return f'PhotArchive({self.root!r}, {n})'

    # ----- listing ---------------------------------------------------------

    def programs(self):
        """Program folders (5-digit names) under the root."""
        try:
            entries = self.fs.ls(self.path, detail=False)
        except (PermissionError, FileNotFoundError, OSError) as e:
            raise RuntimeError(
                f'Cannot list {self.root}: {type(e).__name__}: {e}\n'
                'On Nexus: check your AWS identity with `aws sts get-caller-identity` in a '
                'terminal, and that your account has RRN ROMCOM read access. Elsewhere: '
                'set ROOT to a folder you can read.') from e
        return sorted(os.path.basename(p.rstrip('/')) for p in entries
                      if _PROGRAM_RE.match(os.path.basename(p.rstrip('/'))))

    def color_composites(self):
        """roman-color RGB PNGs saved next to the program folders."""
        rows = []
        for p, info in self.fs.glob(f'{self.path}/*/rgb_*.png', detail=True).items():
            rows.append({'folder': os.path.basename(os.path.dirname(p)),
                         'file': os.path.basename(p), 'size_mb': info.get('size', 0) / 1e6,
                         'modified': _modified(info), 'path': p})
        return pd.DataFrame(rows, columns=['folder', 'file', 'size_mb', 'modified', 'path'])

    def _list_program(self, program):
        base = f'{self.path}/{program}/exposures'
        try:
            found = self.fs.find(base, detail=True)
        except FileNotFoundError:
            return {}
        per_exp = {}
        for p, info in found.items():
            if info.get('type') == 'directory':
                continue
            rel = p[len(base):].lstrip('/').split('/')
            if len(rel) < 2:
                continue
            per_exp.setdefault(rel[0], []).append((p, info))
        return per_exp

    def _exposure_row(self, program, label, entries):
        files = {}
        size = 0
        newest = pd.NaT
        for p, info in entries:
            files[product_key(label, os.path.basename(p))] = (p, info.get('size', 0))
            size += info.get('size', 0) or 0
            t = _modified(info)
            if pd.notna(t) and (pd.isna(newest) or t > newest):
                newest = t
        self._files[label] = files
        keys = set(files)
        row = {'program': int(program), 'exp_label': label, **parse_exp_label(label)}
        row['program'] = int(program)   # folder name wins over the label
        row.update({
            'n_files': len(files),
            'size_mb': round(size / 1e6, 1),
            'last_modified': newest,
            'complete': 'timing.json' in keys,
            'has_errors': 'errors.json' in keys,
            'n_overlays': sum(k.endswith('_overlay.png') for k in keys),
            'n_zoo_pages': sum(bool(_ZOO_RE.match(k)) for k in keys),
            'has_epsf': any(k.endswith('_epsf.fits') for k in keys),
            'products': ';'.join(sorted(k for k in keys if not _SCA_PRODUCT_RE.match(k)
                                        and not _ZOO_RE.match(k))),
            'dir': f'{self.path}/{program}/exposures/{label}',
        })
        return row

    # ----- index -----------------------------------------------------------

    def index(self, refresh=False, programs=None, details=True, max_age_hours=6, verbose=True):
        """One row per exposure (DataFrame).

        The first call lists the tree (one paginated listing per program) and,
        with details=True, reads every metadata.csv and summary.csv to add
        pointing, time and source counts. The result is cached in memory and
        under ~/.cache/roman_phot_browser/ for `max_age_hours`; refresh=True
        rebuilds it.
        """
        if self._index is not None and not refresh and programs is None:
            return self._index
        if not refresh and programs is None and self._load_cache(max_age_hours, verbose):
            return self._index

        t0 = time.time()
        # s3fs caches directory listings; drop them so a rebuild sees new files.
        self.fs.invalidate_cache(self.path)
        progs = programs if programs is not None else self.programs()
        rows = []
        for prog in progs:
            prog = f'{int(prog):05d}'
            per_exp = self._list_program(prog)
            if verbose:
                print(f'program {prog}: {len(per_exp)} exposures')
            rows += [self._exposure_row(prog, label, ents) for label, ents in per_exp.items()]
        idx = pd.DataFrame(rows)
        if len(idx) and details:
            idx = self._add_details(idx)
        if len(idx):
            idx = idx.sort_values(['program', 'exp_label']).reset_index(drop=True)
        self._index = idx
        self._built = pd.Timestamp.now(tz='UTC')
        if verbose:
            print(f'indexed {len(idx)} exposures in {time.time() - t0:.1f} s')
        if programs is None:
            self._save_cache()
        return idx

    def _add_details(self, idx):
        want = {}
        for label in idx['exp_label']:
            for key in ('metadata.csv', 'summary.csv'):
                if key in self._files[label]:
                    want[self._files[label][key][0]] = (label, key)
        # One batched read: s3fs fetches these concurrently.
        blobs = self.fs.cat(list(want), on_error='omit') if want else {}
        meta_rows, summ_rows = [], []
        for path, blob in blobs.items():
            if isinstance(blob, Exception):
                continue
            hit = want.get(path) or want.get(path.split('://')[-1])
            if hit is None:
                continue
            label, key = hit
            try:
                df = pd.read_csv(io.BytesIO(blob))
            except Exception:
                continue
            if key == 'metadata.csv' and len(df):
                r = df.iloc[0].to_dict()
                r['exp_label'] = label
                meta_rows.append(r)
            elif key == 'summary.csv' and len(df):
                meta = {'exp_label': label, 'n_scas': len(df)}
                for c in ('n_point', 'n_extended', 'n_bright_stars', 'n_artifact'):
                    if c in df:
                        meta[c] = int(pd.to_numeric(df[c], errors='coerce').fillna(0).sum())
                for c in ('zp_ab', 'fwhm_psf', 'epsf_fwhm', 'bkg_level_mjysr'):
                    if c in df:
                        meta[c + '_med'] = float(pd.to_numeric(df[c], errors='coerce').median())
                if 'zp_ab' in df:
                    meta['zp_fallback'] = bool(
                        np.isclose(pd.to_numeric(df['zp_ab'], errors='coerce'),
                                   FALLBACK_ZP_AB).any())
                summ_rows.append(meta)
        if meta_rows:
            meta = pd.DataFrame(meta_rows)
            meta = meta[[c for c in meta if c == 'exp_label' or c not in idx.columns]]
            idx = idx.merge(meta, on='exp_label', how='left')
            if 'exp_start' in idx:
                idx['exp_start'] = pd.to_datetime(idx['exp_start'], errors='coerce')
        if summ_rows:
            idx = idx.merge(pd.DataFrame(summ_rows), on='exp_label', how='left')
        return idx

    def _cache_path(self):
        return CACHE_DIR / (hashlib.sha1(self.root.encode()).hexdigest()[:12] + '.pkl')

    def _load_cache(self, max_age_hours, verbose):
        try:
            with open(self._cache_path(), 'rb') as f:
                c = pickle.load(f)
            if c['root'] != self.root:
                return False
            age_h = (pd.Timestamp.now(tz='UTC') - c['built']).total_seconds() / 3600
            if age_h > max_age_hours:
                return False
        except Exception:
            # Missing, unreadable, or pickled by another pandas: just rebuild.
            return False
        self._index, self._files, self._built = c['index'], c['files'], c['built']
        if verbose:
            print(f'using cached index of {len(self._index)} exposures built '
                  f'{age_h:.1f} h ago (index(refresh=True) to rebuild)')
        return True

    def _save_cache(self):
        try:
            CACHE_DIR.mkdir(parents=True, exist_ok=True)
            with open(self._cache_path(), 'wb') as f:
                pickle.dump({'root': self.root, 'built': self._built,
                             'index': self._index, 'files': self._files}, f)
        except Exception:
            pass   # the cache is a convenience only

    # ----- files and loaders -----------------------------------------------

    def files(self, exp_label):
        """DataFrame of every file of one exposure: product, title, size, path."""
        self._ensure_listed(exp_label)
        rows = [{'product': k, 'title': describe(k)[0], 'size_mb': s / 1e6, 'path': p}
                for k, (p, s) in sorted(self._files[exp_label].items())]
        return pd.DataFrame(rows, columns=['product', 'title', 'size_mb', 'path'])

    def _ensure_listed(self, exp_label):
        if exp_label in self._files:
            return
        info = parse_exp_label(exp_label)
        if not info:
            raise KeyError(f'not an exposure label: {exp_label!r}')
        prog = f'{info["program"]:05d}'
        base = f'{self.path}/{prog}/exposures/{exp_label}'
        found = self.fs.find(base, detail=True)
        if not found:
            raise KeyError(f'{exp_label} not found under {self.root}/{prog}/exposures/')
        self._exposure_row(prog, exp_label, list(found.items()))

    def _path(self, exp_label, product, default_ext):
        self._ensure_listed(exp_label)
        key = product if os.path.splitext(product)[1] else product + default_ext
        try:
            return self._files[exp_label][key][0]
        except KeyError:
            have = ', '.join(sorted(self._files[exp_label]))
            raise KeyError(f'{exp_label} has no {key!r}. Available: {have}') from None

    def load_table(self, exp_label, product='point_sources'):
        """A catalog or summary CSV as a DataFrame (product like 'point_sources')."""
        with self.fs.open(self._path(exp_label, product, '.csv'), 'rb') as f:
            return pd.read_csv(f)

    def load_bytes(self, exp_label, product):
        """Raw bytes of any product, e.g. 'image_mosaic.png' or 'sca03_overlay.png'."""
        return self.fs.cat(self._path(exp_label, product, '.png'))

    def load_json(self, exp_label, product='timing'):
        import json
        return json.loads(self.fs.cat(self._path(exp_label, product, '.json')))

    def load_background_maps(self, exp_label):
        """Background maps from mosaic_data.npz as {name: 2D array} (DN/s).

        Names are bkg_fit_NN / bkg_res_NN (coarse) and bkg_full_fit_NN /
        bkg_full_res_NN (fine), NN = detector number.
        """
        blob = self.fs.cat(self._path(exp_label, 'mosaic_data.npz', '.npz'))
        with np.load(io.BytesIO(blob), allow_pickle=False) as z:
            return {k: z[k] for k in z.files}

    def download(self, exp_label, products=None, dest='phot_products'):
        """Copy files of one exposure to dest/exp_label/ (all files if products is None)."""
        self._ensure_listed(exp_label)
        keys = list(self._files[exp_label]) if products is None else [
            p if os.path.splitext(p)[1] else p + '.csv' for p in products]
        out_dir = Path(dest) / exp_label
        out_dir.mkdir(parents=True, exist_ok=True)
        out = []
        for k in keys:
            src = self._path(exp_label, k, '')
            local = out_dir / os.path.basename(src)
            self.fs.get(src, str(local))
            out.append(local)
        return out


def search(index, programs=None, filters=None, text=None, start=None, end=None,
           ra=None, dec=None, radius_deg=None, min_abs_b=None, complete_only=False):
    """Filter an index DataFrame. Every argument is optional."""
    m = pd.Series(True, index=index.index)
    if programs:
        m &= index['program'].isin([int(p) for p in programs])
    if filters:
        m &= index['filter'].isin([f.upper() for f in filters])
    if text:
        m &= index['exp_label'].str.contains(text.strip(), case=False, regex=False)
    if 'exp_start' in index:
        t = index['exp_start']
        if start is not None:
            m &= t >= pd.Timestamp(start)
        if end is not None:
            m &= t < pd.Timestamp(end) + pd.Timedelta(days=1)
    if radius_deg and ra is not None and dec is not None and 'ra_deg' in index:
        sep = angular_sep_deg(ra, dec, index['ra_deg'].astype(float),
                              index['dec_deg'].astype(float))
        m &= sep <= radius_deg
    if min_abs_b and 'gal_b_deg' in index:
        m &= index['gal_b_deg'].astype(float).abs() >= min_abs_b
    if complete_only:
        m &= index['complete']
    return index[m]


def cone_search(index, ra, dec, radius_deg=0.5):
    """Exposures whose pointing is within radius_deg of (ra, dec), nearest first."""
    out = search(index, ra=ra, dec=dec, radius_deg=radius_deg).copy()
    out['sep_deg'] = angular_sep_deg(ra, dec, out['ra_deg'].astype(float),
                                     out['dec_deg'].astype(float))
    return out.sort_values('sep_deg')


def _html_table(df, max_rows=200, height='360px'):
    shown = df.head(max_rows)
    more = (f'<p><i>Showing the first {max_rows} of {len(df)} rows.</i></p>'
            if len(df) > max_rows else '')
    html = shown.to_html(index=False, na_rep='', float_format=lambda v: f'{v:.4g}',
                         border=0, classes='phot-table')
    return (f'<div style="max-height:{height};overflow:auto;font-size:12px">'
            f'<style>.phot-table td,.phot-table th{{padding:2px 8px;white-space:nowrap}}</style>'
            f'{html}</div>{more}')


class ProductBrowser:
    """Interactive search + preview of a PhotArchive (ipywidgets).

    Top half: search exposures. Bottom half: look at one exposure's pictures,
    per-detector summary, catalogs and files, and download them.
    """

    def __init__(self, archive=None, max_rows=200):
        import ipywidgets as w
        self.w = w
        self.arc = archive if isinstance(archive, PhotArchive) else PhotArchive(archive)
        self.max_rows = max_rows
        self._shown = None
        self._switching = False
        self.idx = self.arc.index(verbose=False)
        self.results = self.idx
        self._build()
        self._update_results()

    # ----- layout ----------------------------------------------------------

    def _build(self):
        w = self.w
        idx = self.idx
        progs = sorted(idx['program'].unique()) if len(idx) else []
        filts = sorted(idx['filter'].dropna().unique()) if 'filter' in idx else []
        lab = {'description_width': '110px'}

        self.header = w.HTML()
        self.refresh_btn = w.Button(description='Re-scan bucket', icon='refresh',
                                    tooltip='List the bucket again to pick up new exposures')
        self.refresh_btn.on_click(self._on_refresh)

        self.programs = w.SelectMultiple(options=progs, rows=min(6, max(2, len(progs))),
                                         description='Program', style=lab)
        self.filters = w.SelectMultiple(options=filts, rows=min(6, max(2, len(filts))),
                                        description='Filter', style=lab)
        self.text = w.Text(description='Label contains', placeholder='e.g. 0104300 or _0003_',
                           style=lab)
        self.start = w.DatePicker(description='From', style=lab)
        self.end = w.DatePicker(description='To', style=lab)
        self.use_cone = w.Checkbox(description='Near RA/Dec', value=False, indent=False)
        self.ra = w.FloatText(description='RA (deg)', value=0.0, style=lab)
        self.dec = w.FloatText(description='Dec (deg)', value=0.0, style=lab)
        self.radius = w.BoundedFloatText(description='Radius (deg)', value=0.5, min=0.0,
                                         max=180.0, step=0.1, style=lab)
        self.min_b = w.FloatSlider(description='|gal. b| ≥', min=0, max=90, step=1, value=0,
                                   style=lab, continuous_update=False)
        self.complete = w.Checkbox(description='Finished exposures only', value=True,
                                   indent=False)
        for c in (self.programs, self.filters, self.text, self.start, self.end, self.use_cone,
                  self.ra, self.dec, self.radius, self.min_b, self.complete):
            c.observe(self._on_search, names='value')

        self.count = w.HTML()
        self.table = w.HTML()
        self.save_name = w.Text(value='phot_search_results.csv', description='Save as',
                                style={'description_width': '60px'})
        self.save_btn = w.Button(description='Save results table', icon='save')
        self.save_btn.on_click(self._on_save)
        self.save_msg = w.HTML()

        search_box = w.VBox([
            w.HBox([w.VBox([self.programs, self.filters]),
                    w.VBox([self.text, self.start, self.end, self.min_b]),
                    w.VBox([self.use_cone, self.ra, self.dec, self.radius, self.complete])]),
            self.count, self.table,
            w.HBox([self.save_name, self.save_btn, self.save_msg]),
        ])

        # Exposure viewer
        self.exp = w.Dropdown(description='Exposure', layout=w.Layout(width='520px'),
                              style={'description_width': '70px'})
        self.exp.observe(self._on_exposure, names='value')
        self.exp_info = w.HTML()

        self.pic_choice = w.Dropdown(description='Picture', layout=w.Layout(width='520px'),
                                     style={'description_width': '70px'})
        self.pic_choice.observe(self._on_picture, names='value')
        self.pic_text = w.HTML()
        self.pic = w.Image(format='png', layout=w.Layout(max_width='100%', height='auto'))
        pictures = w.VBox([self.pic_choice, self.pic_text, self.pic])

        self.detectors = w.HTML()

        self.cat_choice = w.Dropdown(description='Catalog', style={'description_width': '70px'})
        self.cat_choice.observe(self._on_catalog, names='value')
        self.cat_text = w.HTML()
        self.cat_table = w.HTML()
        catalogs = w.VBox([self.cat_choice, self.cat_text, self.cat_table])

        self.file_list = w.SelectMultiple(rows=12, layout=w.Layout(width='620px'))
        self.dest = w.Text(value='phot_products', description='Save to',
                           style={'description_width': '60px'})
        self.dl_btn = w.Button(description='Download selected', icon='download')
        self.dl_btn.on_click(self._on_download)
        self.dl_msg = w.HTML()
        files = w.VBox([w.HTML('Select one or more files (shift/ctrl-click), then download '
                               'them to your Nexus home area.'),
                        self.file_list, w.HBox([self.dest, self.dl_btn]), self.dl_msg])

        self.tabs = w.Tab(children=[pictures, self.detectors, catalogs, files])
        for i, t in enumerate(['Pictures', 'Detectors', 'Catalogs', 'Files']):
            self.tabs.set_title(i, t)

        # roman-color RGB composites live beside the program folders, not per exposure.
        try:
            self._rgb = self.arc.color_composites()
        except Exception:
            self._rgb = pd.DataFrame(columns=['folder', 'file', 'size_mb', 'path'])
        self.rgb_choice = w.Dropdown(
            options=[(f'{f}/{n}  ({s:.1f} MB)', p) for f, n, s, p in
                     zip(self._rgb['folder'], self._rgb['file'], self._rgb['size_mb'],
                         self._rgb['path'])],
            value=None, description='Composite', layout=w.Layout(width='620px'),
            style={'description_width': '80px'})
        self.rgb_pic = w.Image(format='png', layout=w.Layout(max_width='100%', height='auto'))
        self.rgb_choice.observe(self._on_rgb, names='value')
        rgb_note = ('Colour (RGB) pictures made with roman-color from three filters of the same '
                    'field. The folder name gives program, pass, exposure and the '
                    'blue/green/red filters.' if len(self._rgb) else
                    '<i>No colour composites under this root.</i>')

        self.ui = w.VBox([
            w.HBox([self.header, self.refresh_btn]),
            w.HTML('<h3>1. Find exposures</h3>'),
            search_box,
            w.HTML('<h3>2. Look at one exposure</h3>'),
            self.exp, self.exp_info, self.tabs,
            w.HTML('<h3>3. Colour composites</h3>'),
            w.HTML(rgb_note), self.rgb_choice, self.rgb_pic,
        ])
        self._update_header()

    def show(self):
        from IPython.display import display
        display(self.ui)

    def _ipython_display_(self):
        self.show()

    # ----- search ----------------------------------------------------------

    def _update_header(self):
        n = len(self.idx)
        built = self.arc._built.strftime('%Y-%m-%d %H:%M UTC') if self.arc._built else '?'
        self.header.value = (f'<b>{self.arc.root}</b> — {n} exposures '
                             f'(listed {built})&nbsp;&nbsp;')

    def _criteria(self):
        return dict(programs=list(self.programs.value), filters=list(self.filters.value),
                    text=self.text.value, start=self.start.value, end=self.end.value,
                    ra=self.ra.value if self.use_cone.value else None,
                    dec=self.dec.value if self.use_cone.value else None,
                    radius_deg=self.radius.value if self.use_cone.value else None,
                    min_abs_b=self.min_b.value, complete_only=self.complete.value)

    def _on_search(self, _change=None):
        self._update_results()

    def _update_results(self):
        res = search(self.idx, **self._criteria()) if len(self.idx) else self.idx
        self.results = res
        self.count.value = f'<b>{len(res)}</b> of {len(self.idx)} exposures match.'
        cols = [c for c in _INDEX_COLS if c in res.columns]
        self.table.value = _html_table(res[cols], self.max_rows) if len(res) else ''
        labels = list(res['exp_label'][:1000]) if len(res) else []
        keep = self.exp.value if self.exp.value in labels else (labels[0] if labels else None)
        self.exp.options = labels
        self.exp.value = keep
        if keep is None:
            self._clear_exposure()

    def _on_save(self, _b):
        try:
            self.results.to_csv(self.save_name.value, index=False)
            self.save_msg.value = f'saved {len(self.results)} rows to {self.save_name.value}'
        except Exception as e:
            self.save_msg.value = f'<span style="color:#c00">{e}</span>'

    def _on_refresh(self, _b):
        self.header.value = 'Listing the bucket …'
        self.idx = self.arc.index(refresh=True, verbose=False)
        progs = sorted(self.idx['program'].unique()) if len(self.idx) else []
        filts = sorted(self.idx['filter'].dropna().unique()) if len(self.idx) else []
        self.programs.options, self.filters.options = progs, filts
        self._update_header()
        self._update_results()

    # ----- one exposure ----------------------------------------------------

    def _clear_exposure(self):
        self._shown = None
        self.exp_info.value = ''
        self.pic_choice.options = []
        self.pic.value = b''
        self.pic_text.value = self.detectors.value = self.cat_text.value = ''
        self.cat_table.value = ''
        self.cat_choice.options = []
        self.file_list.options = []

    def _on_exposure(self, change):
        label = change['new']
        if not label or label == self._shown:
            return
        self._shown = label
        row = self.idx.loc[self.idx['exp_label'] == label].iloc[0]
        bits = [f'program <b>{row["program"]}</b>', f'filter <b>{row.get("filter", "?")}</b>']
        if pd.notna(row.get('exp_start')):
            bits.append(f'start {row["exp_start"]}')
        if pd.notna(row.get('ra_deg')):
            bits.append(f'RA {row["ra_deg"]:.4f}, Dec {row["dec_deg"]:.4f}')
        bits.append(f'{row["n_files"]} files, {row["size_mb"]:.0f} MB')
        warn = []
        if not row['complete']:
            warn.append('processing has not finished (no timing.json)')
        if row['has_errors']:
            warn.append('some detectors failed (see errors.json)')
        if pd.notna(row.get('zp_fallback')) and bool(row.get('zp_fallback')):
            warn.append(f'at least one detector used the fallback zeropoint '
                        f'{FALLBACK_ZP_AB} (magnitudes approximate)')
        self.exp_info.value = (' · '.join(bits) + ''.join(
            f'<br><span style="color:#b36b00">⚠ {x}</span>' for x in warn))

        files = self.arc.files(label)
        pngs = files[files['product'].str.endswith('.png')]
        # Focal-plane overviews first, then per-detector overlays, then zoo pages.
        order = list(PRODUCT_INFO)
        pngs = pngs.assign(_o=[order.index(k) if k in order else
                               (len(order) + 1 if _ZOO_RE.match(k) else len(order))
                               for k in pngs['product']]).sort_values(['_o', 'product'])
        # Keep the same picture/catalog selected across exposures when possible.
        # The value may not change, so the observers would not fire: suppress
        # them while switching and render explicitly.
        pic_keys = list(pngs['product'])
        prev_pic = self.pic_choice.value
        self._switching = True
        try:
            self.pic_choice.options = [(f'{t}  ({s:.1f} MB)', k) for k, t, s in
                                       zip(pngs['product'], pngs['title'], pngs['size_mb'])]
            self.pic_choice.value = (prev_pic if prev_pic in pic_keys
                                     else pic_keys[0] if pic_keys else None)
        finally:
            self._switching = False
        if pic_keys:
            self._show_picture(self.pic_choice.value)
        else:
            self.pic.value = b''
            self.pic_text.value = '<i>no pictures for this exposure</i>'

        if 'summary.csv' in set(files['product']):
            s = self.arc.load_table(label, 'summary')
            cols = [c for c in _SUMMARY_COLS if c in s.columns]
            self.detectors.value = ('<p>One row per detector (SCA). bkg_level in MJy/sr; '
                                    'zp_ab is the AB zeropoint used for magnitudes; fwhm in '
                                    'pixels.</p>' + _html_table(s[cols], 50))
        else:
            self.detectors.value = '<i>no summary.csv</i>'

        cats = [k for k in ('point_sources.csv', 'extended_sources.csv', 'bright_stars.csv',
                            'artifacts.csv', 'sources.csv') if k in set(files['product'])]
        prev_cat = self.cat_choice.value
        self._switching = True
        try:
            self.cat_choice.options = [(describe(k)[0], k) for k in cats]
            self.cat_choice.value = (prev_cat if prev_cat in cats
                                     else cats[0] if cats else None)
        finally:
            self._switching = False
        if cats:
            self._show_catalog(self.cat_choice.value)
        else:
            self.cat_text.value, self.cat_table.value = '<i>no catalogs</i>', ''

        self.file_list.options = [(f'{k}  ({s:.2f} MB)', k)
                                  for k, s in zip(files['product'], files['size_mb'])]
        self.dl_msg.value = ''

    def _on_picture(self, change):
        if not self._switching:
            self._show_picture(change['new'])

    def _show_picture(self, key):
        if not key or not self.exp.value:
            return
        title, text = describe(key)
        self.pic_text.value = f'<b>{title}</b> — {text}' if text else f'<b>{title}</b>'
        try:
            self.pic.value = self.arc.load_bytes(self.exp.value, key)
        except Exception as e:
            self.pic.value = b''
            self.pic_text.value += f'<br><span style="color:#c00">{e}</span>'

    def _on_catalog(self, change):
        if not self._switching:
            self._show_catalog(change['new'])

    def _show_catalog(self, key):
        if not key or not self.exp.value:
            return
        df = self.arc.load_table(self.exp.value, key)
        title, text = describe(key)
        counts = ''
        if 'class' in df:
            vc = df['class'].value_counts()
            counts = ' · '.join(f'{k}: {v}' for k, v in vc.items())
        cols = [c for c in _PREVIEW_COLS if c in df.columns] or list(df.columns[:12])
        self.cat_text.value = (
            f'<b>{title}</b> — {text}<br>{len(df)} rows, {len(df.columns)} columns'
            + (f' ({counts})' if counts else '')
            + f'<br>Preview of key columns. Full table in Python: '
              f'<code>arc.load_table("{self.exp.value}", "{key[:-4]}")</code>')
        self.cat_table.value = _html_table(df[cols], 100)

    def _on_rgb(self, change):
        if change['new']:
            self.rgb_pic.value = self.arc.fs.cat(change['new'])

    def _on_download(self, _b):
        keys = list(self.file_list.value)
        if not keys or not self.exp.value:
            self.dl_msg.value = 'select at least one file first'
            return
        self.dl_msg.value = f'downloading {len(keys)} file(s) …'
        try:
            out = self.arc.download(self.exp.value, keys, dest=self.dest.value)
            self.dl_msg.value = f'saved {len(out)} file(s) to {out[0].parent}'
        except Exception as e:
            self.dl_msg.value = f'<span style="color:#c00">{type(e).__name__}: {e}</span>'
