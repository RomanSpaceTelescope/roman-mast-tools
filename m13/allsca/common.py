# Shared pieces of the all-SCA M13 pipeline (notebooks/m13_allsca_plan.md).
# M13_SCA = 1..18 selects the SCA; outputs in m13_work/scaNN/ (same layout as sca02/).
# L2 files are streamed from MAST (roman_fits._stream_one_sca, retries); M13_L2DIR=<folder> reads local
# files instead (SCA02 regression test against sca02/phot and sca02/dia).
import os, sys, json, time
from pathlib import Path
from collections import defaultdict
import numpy as np
sys.path.insert(0, '/home/mrizzo/roman-mast-tools')
import roman_crowdphot as rcp
from roman_datamodels.dqflags import pixel as _P

WORK = Path('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work')
SCA = int(os.environ.get('M13_SCA', 1))
DET = f'WFI{SCA:02d}'
S = Path(os.environ['M13_OUT']) if os.environ.get('M13_OUT') else WORK / f'sca{SCA:02d}'   # M13_OUT: regression tests
REF = '0105501001001004001_0001'              # astrometric + stack reference exposure
REF_START = '2026-10-02T04:01:42.454'          # its start time (CRDS lookups)
EXCLUDE = '0105501001001003*'                  # observation 3: large dithers
BAD_BITS = rcp.BAD_DQ_BITS | int(_P.GW_AFFECTED_DATA)
UPN = 4                                        # native PSF samples per native px
SIG_N = 0.375                                  # extra Gaussian, native px (SCA02 drizzle_epsf notebook)
HN = 40                                        # native PSF half-size, native px
PSF_DRZ_FULL = WORK.parent / 'm13_timeseries_sca02' / 'psf_drz_full.npy'   # SCA02 empirical outer PSF


def name_of(fn):
    """'r0105501001001004001_0001_wfi01_f146_cal.asdf' -> '0105501001001004001_0001'."""
    return Path(fn).name[1:25]


def pointing_of(name):
    """visit + exposure, e.g. '001_0001': the same pixels in all 10 observations."""
    return name[16:19] + name[19:]


# ---------------------------------------------------------------- file lists
def files():
    """The 720 SCA files (names), cached in scaNN/files.json after one MAST query."""
    S.mkdir(parents=True, exist_ok=True)
    cache = S / 'files.json'
    if os.environ.get('M13_L2DIR'):
        return sorted(p.name for p in Path(os.environ['M13_L2DIR']).glob(f'*_wfi{SCA:02d}_f146_cal.asdf'))
    if cache.exists():
        return json.load(open(cache))
    import roman_mast as rm
    res = rm.list_data(program=1055, detector=DET, optical_element='F146', exclude_visit_id=EXCLUDE,
                       sca_only=True)
    fs = sorted(f for e in res.exposures for f in e.filenames if f.endswith('_cal.asdf'))
    fs = [f for f in fs if '004' <= name_of(f)[13:16] <= '013']
    json.dump(fs, open(cache, 'w'))
    return fs


def groups():
    g = defaultdict(list)
    for f in files():
        g[pointing_of(name_of(f))].append(f)
    return dict(sorted(g.items()))


# ---------------------------------------------------------------- reading
_missions = None


def missions():
    global _missions
    if _missions is None:
        if os.environ.get('M13_L2DIR'):
            import roman_mast as rm
            _missions = rm.LocalMissions(rm.find_local_l2([os.environ['M13_L2DIR']]))
        else:
            import roman_mast as rm
            _missions = rm.connect()
    return _missions


def read(fn, area, dtype=np.float32):
    """Stream one SCA file: I = (data + dumo) x area, E = err x area, bad mask, start time, gwcs.
    bad = BAD_DQ_BITS | GW_AFFECTED_DATA | not finite | err <= 0 (lesson 1 of the SCA02 handoff)."""
    import roman_fits as rf
    t0 = time.time()
    for attempt in range(3):
        _, dm = rf._stream_one_sca(SCA, fn, missions(), extra_attrs=('dumo',))
        if dm is not None:
            break
        time.sleep(30)
    if dm is None:
        raise RuntimeError(f'could not stream {fn}')
    d = (np.asarray(dm.data, dtype) + np.asarray(dm.dumo, dtype)) * area
    e = np.asarray(dm.err, dtype) * area
    bad = ((np.asarray(dm.dq) & BAD_BITS) != 0) | ~np.isfinite(d) | ~np.isfinite(e) | (e <= 0)
    out = dict(d=d, e=e, bad=bad, start=str(dm.meta.exposure.start_time), wcs=dm.meta.wcs, t_read=time.time() - t0)
    try:
        dm.close()
    except Exception:
        pass
    return out


def area_map(dtype=np.float32):
    import asdf
    with asdf.open(rcp.crds_references(DET, 'F146', REF_START, ('area',))['area']) as fa:
        return np.array(fa['roman']['data'], dtype)


def ref_wcs():
    """gwcs of the reference exposure's SCA (cached as asdf in scaNN/ref_wcs.asdf)."""
    import asdf
    p = S / 'ref_wcs.asdf'
    if not p.exists():
        import roman_fits as rf
        fn = f'r{REF}_wfi{SCA:02d}_f146_cal.asdf'
        _, dm = rf._stream_one_sca(SCA, fn, missions())
        S.mkdir(parents=True, exist_ok=True)
        asdf.AsdfFile({'wcs': dm.meta.wcs}).write_to(p)
    with asdf.open(p, lazy_load=False) as af:
        return af['wcs']


# ---------------------------------------------------------------- PSF
def _box_kernel(w):
    n = int(np.ceil(w / 2 + 0.5)); k = np.arange(-n, n + 1)
    ker = np.clip(np.minimum(k + .5, w / 2) - np.maximum(k - .5, -w / 2), 0, None)
    return ker / ker.sum()


def optical_psf(x_nat, y_nat, spec='G2V', defocus=0):
    """CRDS optical PSF of this SCA (4 samples per native px), bilinear between the 3x3 nodes (science px + 4)."""
    import asdf
    with asdf.open(rcp.crds_references(DET, 'F146', REF_START, ('epsf',))['epsf']) as af:
        meta = af['roman']['meta']
        cube = np.asarray(af['roman']['psf'][list(meta['defocus']).index(defocus),
                                             list(meta['spectral_type']).index(spec)], np.float64)
        px, py = np.array(meta['pixel_x']), np.array(meta['pixel_y'])
    gx, gy = np.unique(px), np.unique(py)
    xc, yc = x_nat + 4, y_nat + 4
    i = np.clip(np.searchsorted(gx, xc) - 1, 0, len(gx) - 2); j = np.clip(np.searchsorted(gy, yc) - 1, 0, len(gy) - 2)
    tx = np.clip((xc - gx[i]) / (gx[i + 1] - gx[i]), 0, 1); ty = np.clip((yc - gy[j]) / (gy[j + 1] - gy[j]), 0, 1)
    node = lambda X, Y: cube[np.flatnonzero((px == X) & (py == Y))[0]]
    return ((1 - tx) * (1 - ty) * node(gx[i], gy[j]) + tx * (1 - ty) * node(gx[i + 1], gy[j])
            + (1 - tx) * ty * node(gx[i], gy[j + 1]) + tx * ty * node(gx[i + 1], gy[j + 1]))


def build_native_psf(x_nat=2044, y_nat=2044, sigma=SIG_N):
    """Native PSF stamp for photutils ImagePSF(oversampling=UPN) (sum/UPN^2 = fraction of flux):
    CRDS optical (+IPC) ⊛ native pixel ⊛ Gaussian sigma inside 4 px, SCA02's empirical outer PSF beyond 5 px
    (smoothstep between), as step4.py's 'plain' core + outer. The SCA02 core correction is not used: it was
    measured on SCA02."""
    from scipy.ndimage import convolve1d, gaussian_filter
    opt = optical_psf(x_nat, y_nat)
    k = _box_kernel(UPN)
    core = gaussian_filter(convolve1d(convolve1d(opt, k, axis=0), k, axis=1), sigma * UPN)
    c0 = core.shape[0] // 2
    n = min(HN * UPN, c0)
    core = np.pad(core[c0 - n:c0 + n + 1, c0 - n:c0 + n + 1], HN * UPN - n) * UPN**2
    A = np.load(PSF_DRZ_FULL).astype(np.float64)
    cf = A.shape[0] // 2
    outer = 16 * A[cf - HN * 16:cf + HN * 16 + 1:4, cf - HN * 16:cf + HN * 16 + 1:4]
    t = np.arange(-HN * UPN, HN * UPN + 1) / UPN
    r = np.hypot(*np.meshgrid(t, t))
    ring = (r >= 4) & (r < 5)
    w = np.clip(r - 4, 0, 1); w = w * w * (3 - 2 * w)
    N = (1 - w) * core + w * outer
    return N, float(core[ring].sum() / outer[ring].sum())


def native_psf():
    p = Path(os.environ['M13_PSF']) if os.environ.get('M13_PSF') else S / 'psf_native.npy'
    if not p.exists():
        N, ratio = build_native_psf()
        S.mkdir(parents=True, exist_ok=True)
        np.save(p, N.astype(np.float32))
        print(f'{DET} native PSF: total {N.sum() / UPN**2:.4f}, core/outer at r 4-5 px {ratio:.3f}', flush=True)
    return np.load(p).astype(np.float64)


def ee(r, psf=None):
    p = native_psf() if psf is None else psf
    c = p.shape[0] // 2
    t = (np.arange(p.shape[0]) - c) / UPN
    return p[np.hypot(*np.meshgrid(t, t)) <= r].sum() / UPN**2


# ---------------------------------------------------------------- master list
def master():
    from astropy.table import Table
    m = Table.read(os.environ.get('M13_MASTER') or S / 'master.csv')
    for c in ('saturated', 'near_saturated', 'iso'):
        m[c] = np.array([str(v) == 'True' for v in m[c]])
    return m


def tile_of(x, y):
    return (np.clip(y // 512, 0, 7) * 8 + np.clip(x // 512, 0, 7)).astype(int)
