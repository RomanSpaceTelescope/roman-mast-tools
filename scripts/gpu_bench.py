#!/usr/bin/env python
"""Time the whole-image kernels of roman-phot / roman-stack / roman-mosaic on
CPU (numpy + scipy) and GPU (cupy + cupyx.scipy), on one synthetic SCA.

Companion to plans/gpu_assessment.md: the assessment estimates what a GPU
would save from CPU profiles; this measures the GPU side on a real node.
Each kernel is written once against an array module (`xp`) and an ndimage
module (`ndi`), so CPU and GPU run the same algorithm and their outputs are
compared. GPU times include the host -> device copy of the inputs and the
device -> host copy of the result (what a drop-in swap would pay); the
`transfer` row shows that cost alone.

    python scripts/gpu_bench.py                  # CPU + GPU (needs cupy)
    python scripts/gpu_bench.py --cpu-only       # CPU baseline anywhere
    python scripts/gpu_bench.py --csv bench.csv  # also write the table

Install cupy for the node's CUDA version, e.g. `pip install cupy-cuda12x`.
"""
import argparse
import csv
import platform
import sys
import time

import numpy as np

SCA = 4088


def synthetic_sca(n=SCA, n_stars=20000, seed=1):
    """Sky + noise + Gaussian stars, float32, roughly a Roman L2 SCA in DN/s."""
    rng = np.random.default_rng(seed)
    img = rng.normal(1.0, 0.05, (n, n)).astype(np.float32)
    yy, xx = np.mgrid[-7:8, -7:8]
    psf = np.exp(-(xx ** 2 + yy ** 2) / (2 * 0.7 ** 2)).astype(np.float32)
    psf /= psf.sum()
    ys = rng.integers(8, n - 8, n_stars)
    xs = rng.integers(8, n - 8, n_stars)
    flux = (10 ** rng.uniform(0, 3, n_stars)).astype(np.float32)
    for y, x, f in zip(ys, xs, flux):
        img[y - 7:y + 8, x - 7:x + 8] += f * psf
    return img


# ---------------------------------------------------------------------------
# Kernels: f(xp, ndi, inputs) -> result array (on the module's device)
# ---------------------------------------------------------------------------

def k_box_stats(xp, ndi, d):
    """Background2D core: 3-sigma clipped (5 iter) median of 128 px boxes."""
    img = d['img']
    b = 128
    n = (img.shape[0] // b) * b
    boxes = img[:n, :n].reshape(n // b, b, n // b, b).transpose(0, 2, 1, 3)
    boxes = boxes.reshape(n // b, n // b, b * b)
    v = boxes.copy()
    for _ in range(5):
        med = xp.nanmedian(v, axis=-1, keepdims=True)
        std = xp.nanstd(v, axis=-1, keepdims=True)
        v = xp.where(xp.abs(boxes - med) > 3 * std, xp.nan, boxes)
    return xp.nanmedian(v, axis=-1)


def k_bkg_interp(xp, ndi, d):
    """Background2D map: cubic zoom of the 32x32 mesh to the full SCA."""
    return ndi.zoom(d['mesh'], d['img'].shape[0] / d['mesh'].shape[0], order=3)


def k_dilate(xp, ndi, d):
    """Source-mask growth: 3x3 binary dilation, 10 iterations."""
    return ndi.binary_dilation(d['img'] > 1.3, iterations=10)


def k_convolve(xp, ndi, d):
    """Detection smoothing: separable 17-tap Gaussian (two correlate1d)."""
    k = d['kernel1d']
    return ndi.correlate1d(ndi.correlate1d(d['img'], k, axis=0), k, axis=1)


def k_label(xp, ndi, d):
    """Segmentation: connected components above threshold. Returns the
    sorted segment sizes (label numbering may differ between libraries)."""
    lab, _ = ndi.label(d['img'] > 1.3)
    return xp.sort(xp.bincount(lab.ravel())[1:])


def k_uniform(xp, ndi, d):
    """Box sums (Moran's I, crowding maps): 21x21 uniform filter."""
    return ndi.uniform_filter(d['img'], size=21)


def k_resample(xp, ndi, d):
    """roman_stack/_resample: bilinear map_coordinates onto a shifted,
    slightly rotated grid (4 calls per input SCA there; 1 here)."""
    return ndi.map_coordinates(d['img'], d['coords'], output=xp.float32,
                               order=1, mode='constant', cval=0.0,
                               prefilter=False)


def k_phase_corr(xp, ndi, d):
    """Registration: phase correlation of 16 1024-px tiles (FFT)."""
    a, b = d['img'], d['img2']
    out = []
    for y in range(0, 4096 - 1024 + 1, 1024):
        for x in range(0, 4096 - 1024 + 1, 1024):
            fa = xp.fft.fft2(a[y:y + 1024, x:x + 1024])
            fb = xp.fft.fft2(b[y:y + 1024, x:x + 1024])
            r = fa * xp.conj(fb)
            cc = xp.abs(xp.fft.ifft2(r / (xp.abs(r) + 1e-12)))
            out.append(xp.argmax(cc))
    return xp.stack(out)


KERNELS = [
    ('box_stats', k_box_stats, 'roman-phot background (Background2D box stats)'),
    ('bkg_interp', k_bkg_interp, 'roman-phot background map interpolation'),
    ('dilate', k_dilate, 'roman-phot mask growth (binary_dilation)'),
    ('convolve', k_convolve, 'roman-phot detection kernel'),
    ('label', k_label, 'roman-phot segmentation labels'),
    ('uniform', k_uniform, "Moran's I / crowding box sums"),
    ('resample', k_resample, 'roman-stack / roman-mosaic resampling'),
    ('phase_corr', k_phase_corr, 'roman-stack / roman-mosaic registration'),
]


def make_inputs(xp, img):
    n = img.shape[0]
    rng = np.random.default_rng(2)
    mesh = (1 + 0.01 * rng.standard_normal((32, 32))).astype(np.float32)
    g = np.exp(-np.arange(-8, 9) ** 2 / (2 * 1.5 ** 2))
    th = np.deg2rad(0.05)
    yy, xx = np.mgrid[0:n, 0:n].astype(np.float32)
    cy = (np.cos(th) * yy + np.sin(th) * xx + 0.37).astype(np.float32)
    cx = (-np.sin(th) * yy + np.cos(th) * xx - 1.21).astype(np.float32)
    del yy, xx
    img2 = np.zeros((4096, 4096), np.float32)
    img2[:n, :n] = np.roll(img, (3, -5), axis=(0, 1))
    img1 = np.zeros((4096, 4096), np.float32)
    img1[:n, :n] = img
    host = dict(img=img, mesh=mesh, kernel1d=(g / g.sum()).astype(np.float32),
                coords=np.stack([cy, cx]), img2=img2)
    host['img_pad'] = img1
    return {k: xp.asarray(v) for k, v in host.items()}, host


def _phase_inputs(d):
    """phase_corr reads the 4096-padded pair."""
    return dict(d, img=d['img_pad'])


def _timeit(fn, repeat, sync):
    fn()        # warm-up (cupy compiles kernels on first call)
    sync()
    best = np.inf
    out = None
    for _ in range(repeat):
        t0 = time.perf_counter()
        out = fn()
        sync()
        best = min(best, time.perf_counter() - t0)
    return best, out


def _compare(a, b):
    """Largest |CPU - GPU| relative to the largest |CPU| value."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if a.shape != b.shape:
        return f'shape {a.shape} vs {b.shape}'
    d = np.nanmax(np.abs(a - b)) if a.size else 0.0
    scale = np.nanmax(np.abs(a)) or 1.0
    return f'{d / scale:.1e}'


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    p.add_argument('--size', type=int, default=SCA,
                   help='image side in pixels (default 4088, one SCA)')
    p.add_argument('--repeat', type=int, default=3,
                   help='timed runs per kernel, best kept (default 3)')
    p.add_argument('--cpu-only', action='store_true', help='skip the GPU')
    p.add_argument('--only', default='', help='comma list of kernel names')
    p.add_argument('--csv', help='also write the results table here')
    args = p.parse_args(argv)

    import scipy
    import scipy.ndimage as sndi
    print(f'host: {platform.node()}  python {platform.python_version()}  '
          f'numpy {np.__version__}  scipy {scipy.__version__}')

    gpu = None
    if not args.cpu_only:
        try:
            import cupy as cp
            import cupyx.scipy.ndimage as cndi
            dev = cp.cuda.Device()
            props = cp.cuda.runtime.getDeviceProperties(dev.id)
            name = props['name'].decode() if isinstance(props['name'], bytes) else props['name']
            print(f'gpu:  {name}  {props["totalGlobalMem"] / 2**30:.0f} GB  '
                  f'cupy {cp.__version__}')
            gpu = (cp, cndi, dev.synchronize)
        except Exception as exc:     # no cupy, no driver, no device
            print(f'gpu:  unavailable ({type(exc).__name__}: {exc}); CPU only')

    img = synthetic_sca(args.size)
    d_cpu, host = make_inputs(np, img)
    d_gpu = None
    if gpu:
        cp = gpu[0]
        d_gpu, _ = make_inputs(cp, img)

    names = [n for n in args.only.split(',') if n]
    rows = []
    if gpu:
        cp, _, sync = gpu
        t_h2d, _ = _timeit(lambda: cp.asarray(host['img']), args.repeat, sync)
        dev_img = cp.asarray(host['img'])
        t_d2h, _ = _timeit(lambda: cp.asnumpy(dev_img), args.repeat, sync)
        rows.append(dict(kernel='transfer', cpu_s=np.nan,
                         gpu_s=t_h2d + t_d2h, speedup=np.nan, rel_diff='',
                         used_by='one SCA float32 host->device + device->host'))

    for name, fn, used_by in KERNELS:
        if names and name not in names:
            continue
        dc = _phase_inputs(d_cpu) if name == 'phase_corr' else d_cpu
        t_cpu, out_cpu = _timeit(lambda: fn(np, sndi, dc), args.repeat, lambda: None)
        row = dict(kernel=name, cpu_s=t_cpu, gpu_s=np.nan, speedup=np.nan,
                   rel_diff='', used_by=used_by)
        if gpu:
            cp, cndi, sync = gpu
            dg = _phase_inputs(d_gpu) if name == 'phase_corr' else d_gpu
            hc = _phase_inputs(host) if name == 'phase_corr' else host

            def on_gpu():
                # Pay the copies a drop-in swap would: inputs in, result out.
                dd = {k: cp.asarray(v) for k, v in hc.items()
                      if k in ('img', 'img2', 'mesh')}
                dd.update({k: v for k, v in dg.items() if k not in dd})
                return cp.asnumpy(fn(cp, cndi, dd))

            t_gpu, out_gpu = _timeit(on_gpu, args.repeat, sync)
            row.update(gpu_s=t_gpu, speedup=t_cpu / t_gpu,
                       rel_diff=_compare(out_cpu, out_gpu))
        rows.append(row)
        print(f'  {name:11s} cpu {row["cpu_s"]:7.3f} s   gpu {row["gpu_s"]:7.3f} s   '
              f'x{row["speedup"]:6.1f}   diff {row["rel_diff"]}', flush=True)

    print()
    print(f'{"kernel":11s} {"CPU s":>8s} {"GPU s":>8s} {"speedup":>8s} {"rel diff":>9s}  used by')
    for r in rows:
        print(f'{r["kernel"]:11s} {r["cpu_s"]:8.3f} {r["gpu_s"]:8.3f} '
              f'{r["speedup"]:8.1f} {r["rel_diff"]:>9s}  {r["used_by"]}')
    if args.csv:
        with open(args.csv, 'w', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(f'wrote {args.csv}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
