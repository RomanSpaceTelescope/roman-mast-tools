"""Curve of growth of the CALSPEC standards themselves: does the ~14 % grey offset survive a large aperture?
(notes/gain_from_flats_formalism_2026-11-04.md, "The grey level is still open").

python -I notes/work_absflux/standards_cog.py DETECTIONS_CSV OUT_DIR --task I --ntask N     # one part per task
python -I notes/work_absflux/standards_cog.py DETECTIONS_CSV OUT_DIR --merge               # -> standards_cog.csv + plots

Per detection (analysis/absflux/standards_detections.csv, exposures >= 2026-10-01, matched): re-stream the SCA's L2 (MAST),
sky = 3-sigma-clipped median of the RADII_SKY annulus, flux in each radius (exact apertures). Pixels that are bad (DQ
STACK_BAD_BITS) or within MASK_R px of another catalogued source (point + bright + extended tables, flux > NBR_FRAC of the
standard's) count as sky; a detection with any bad pixel inside 3.75 px, or > 5 % masked in the largest radius, gets NaN there.
mag_R = zp_ab - 2.5 log10(sum_R)  (MJy/sr pixels, same zp as roman-phot), dmag_R = mag_R - syn_model.
Also roman-phot's own numbers for the row: ap_corr, mag_aper (= 3.75 px x ap_corr), mag_ab.
"""
import argparse, glob, os, sys, time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

RADII = (3.75, 5, 7.5, 10, 15, 20, 30, 40, 50)
RADII_SKY = (60.0, 80.0)
MASK_R = 6.0
NBR_FRAC = 1e-3
NBR_MIN = 8.0          # px: closer rows are the star's own (point + bright tables)
MAX_FILLED = 3         # merge: detections with more filled core pixels are left out
FILL_R = 6.0           # px: bad pixels this close are replaced by their point-symmetric pixel
ROOT = os.environ.get('ROMAN_PHOT_OUTPUT_ROOT', '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/')


def detections(path):
    d = pd.read_csv(path)
    d = d[(d.table != 'none') & (d.exp_start >= '2026-10-01')].dropna(subset=['syn_model'])
    d['program'] = d.program.astype(str).str.zfill(5)
    return d.sort_values(['exp_label', 'sca']).reset_index(drop=True)


def catalog(prog, lab):
    out = []
    for t in ('point_sources', 'bright_stars', 'extended_sources'):
        p = os.path.join(ROOT, prog, 'exposures', lab, f'{lab}_{t}.csv')
        if os.path.exists(p):
            c = pd.read_csv(p, usecols=lambda c: c in ('sca', 'x', 'y', 'flux_bkgsub', 'ap_corr', 'flux_aper'))
            out.append(c.assign(table=t))
    return pd.concat(out, ignore_index=True) if out else None


def measure(data, bad, x, y):
    from photutils.aperture import CircularAperture, CircularAnnulus, ApertureStats
    from astropy.stats import SigmaClip
    pos = (x, y)
    st = ApertureStats(np.where(bad, np.nan, data), CircularAnnulus(pos, *RADII_SKY),
                       sigma_clip=SigmaClip(3.0, maxiters=5))
    sky = st.median
    # error of the sky level (per pixel), from the annulus scatter: 1.2533 std / sqrt(n) for a median
    sky_err = 1.2533 * float(st.std) / np.sqrt(max(float(st.sum_aper_area.value), 1.0))
    d0 = np.where(bad, 0.0, data)
    b = bad.astype(float)
    res = {'sky': float(sky), 'sky_err': sky_err}
    for k, r in enumerate(RADII):
        ap = CircularAperture(pos, r)
        s = float(ApertureStats(d0, ap, sum_method='exact').sum)
        nb = float(ApertureStats(b, ap, sum_method='exact').sum)
        f = s + sky * nb - sky * ap.area
        if (k == 0 and nb > 0) or nb > 0.05 * ap.area:
            f = np.nan
        res[f'flux_r{r:g}'] = f
        res[f'badfrac_r{r:g}'] = nb / ap.area
        res[f'skyerr_frac_r{r:g}'] = sky_err * ap.area / f if f > 0 else np.nan   # sky-level error / flux
    return res


def fill_core(data, bad, x, y):
    """In place: bad pixels within FILL_R of (x, y) take the value at the point-symmetric position
    (bilinear); fixed pixels are cleared in `bad`. Returns how many were filled."""
    from scipy.ndimage import map_coordinates
    r = int(FILL_R) + 2
    y0, x0 = int(round(y)) - r, int(round(x)) - r
    sub = (slice(y0, y0 + 2 * r + 1), slice(x0, x0 + 2 * r + 1))
    yy, xx = np.mgrid[sub]
    todo = bad[sub] & (np.hypot(xx - x, yy - y) <= FILL_R)
    if not todo.any():
        return 0
    src = np.where(bad, np.nan, data)
    v = map_coordinates(src, [2 * y - yy[todo], 2 * x - xx[todo]], order=1, mode='constant', cval=np.nan)
    ok = np.isfinite(v)
    ty, tx = yy[todo][ok], xx[todo][ok]
    data[ty, tx] = v[ok]
    bad[ty, tx] = False
    return int(ok.sum())


def run_task(d, out, task, ntask):
    import roman_catalog_force as rcf
    import roman_fits
    keys = d[['program', 'exp_label', 'sca']].drop_duplicates().reset_index(drop=True)
    mine = keys.iloc[task::ntask]
    rows, cats = [], {}
    edge = RADII_SKY[1] + 1
    for _, k in mine.iterrows():
        t0 = time.time()
        sel = d[(d.exp_label == k.exp_label) & (d.sca == k.sca)]
        if k.exp_label not in cats:
            cats.clear()
            cats[k.exp_label] = catalog(k.program, k.exp_label)
        cat = cats[k.exp_label]
        a = rcf.stream_sca(rcf.cal_filename(k.exp_label, int(k.sca)), int(k.sca))
        if a is None:
            print(k.exp_label, int(k.sca), 'stream failed', flush=True)
            continue
        data = a['data'].astype(float) * float(a.get('photcal') or 1.0)   # DN/s -> MJy/sr (zp_ab is for MJy/sr)
        bad = ~np.isfinite(data)
        if a.get('dq') is not None:
            bad |= (a['dq'] & roman_fits.STACK_BAD_BITS) != 0
        ny, nx = data.shape
        for _, s in sel.iterrows():
            row = s.to_dict()
            x, y = float(s.x), float(s.y)
            row['edge'] = not (edge <= x <= nx - 1 - edge and edge <= y <= ny - 1 - edge)
            m = bad.copy()
            row['ap_corr'] = np.nan
            if cat is not None:
                c = cat[cat.sca == s.sca]
                r = np.hypot(c.x - x, c.y - y)
                if len(c) and r.min() < 1.0:
                    me = c.loc[r.idxmin()]
                    row['ap_corr'] = me.get('ap_corr', np.nan)
                    fs = me.get('flux_bkgsub', np.nan)
                else:
                    fs = np.nan
                nb = c[(r > NBR_MIN) & (r < RADII_SKY[1] + MASK_R)]
                if np.isfinite(fs):
                    nb = nb[nb.flux_bkgsub > NBR_FRAC * fs]
                row['n_nbr_masked'] = len(nb)
                yy, xx = np.mgrid[0:2 * MASK_R + 1, 0:2 * MASK_R + 1] - MASK_R
                disk = xx ** 2 + yy ** 2 <= MASK_R ** 2
                for nx_, ny_ in zip(nb.x.round().astype(int), nb.y.round().astype(int)):
                    y0, x0 = ny_ - int(MASK_R), nx_ - int(MASK_R)
                    ys, xs = slice(max(y0, 0), min(y0 + disk.shape[0], ny)), slice(max(x0, 0), min(x0 + disk.shape[1], nx))
                    m[ys, xs] |= disk[ys.start - y0:ys.stop - y0, xs.start - x0:xs.stop - x0]
            row['n_core_filled'] = fill_core(data, m, x, y)
            row.update(measure(data, m, x, y))
            for r_ in RADII:
                f = row[f'flux_r{r_:g}']
                row[f'mag_r{r_:g}'] = s.zp_ab - 2.5 * np.log10(f) if f > 0 else np.nan
                row[f'dmag_r{r_:g}'] = row[f'mag_r{r_:g}'] - s.syn_model
            rows.append(row)
        print(f'{k.exp_label} sca {int(k.sca)}: {len(sel)} det ({time.time() - t0:.0f} s)', flush=True)
    os.makedirs(os.path.join(out, 'parts'), exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(out, 'parts', f'part_{task:04d}.csv'), index=False)
    print('done', len(rows))


def merge(out):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    d = pd.concat([pd.read_csv(p) for p in sorted(glob.glob(os.path.join(out, 'parts', 'part_*.csv')))], ignore_index=True)
    d.to_csv(os.path.join(out, 'standards_cog.csv'), index=False)
    # clean: off the edge, <= MAX_FILLED core pixels replaced, sky-level error < 1 % of the 50 px flux
    g = d[~d.edge.astype(bool) & (d.n_core_filled <= MAX_FILLED) & (d['skyerr_frac_r50'] < 0.01)]
    print(f'{len(g)} of {len(d)} detections kept (edge, n_core_filled <= {MAX_FILLED}, sky error < 1 %)')
    filters = sorted(g['filter'].unique())
    rows = []
    for f in filters:
        h = g[g['filter'] == f]
        r = dict(filter=f, n=len(h),
                 ap_corr=h.ap_corr.median(),
                 dmag_aper_rphot=h.dmag_model.median() if 'dmag_model' in h else np.nan,
                 **{f'dmag_r{r_:g}': h[f'dmag_r{r_:g}'].median() for r_ in RADII})
        r['ratio_3.75_to_50'] = np.nanmedian(10 ** (-0.4 * (h['mag_r3.75'] - h['mag_r50'])))
        r['ee_ratio_vs_apcorr'] = r['ratio_3.75_to_50'] * r['ap_corr']   # 1 if ap_corr is right out to 50 px
        r['own_vs_rphot_3.75'] = np.nanmedian(h['mag_r3.75'] - 2.5 * np.log10(h.ap_corr) - h.mag_aper)
        rows.append(r)
    s = pd.DataFrame(rows)
    s.to_csv(os.path.join(out, 'standards_cog_summary.csv'), index=False)
    print(s.round(4).to_string())
    fig, axs = plt.subplots(1, 2, figsize=(13, 5))
    for f in filters:
        h = g[g['filter'] == f]
        y = [h[f'dmag_r{r:g}'].median() for r in RADII]
        axs[0].plot(RADII, 10 ** (-0.4 * np.array(y)), 'o-', label=f)
        apc = h.ap_corr.median()
        axs[1].plot(RADII, [np.nanmedian(10 ** (-0.4 * (h['mag_r3.75'] - h[f'mag_r{r:g}']))) * apc for r in RADII], 'o-', label=f)
    axs[0].axhline(1, color='k', lw=0.8)
    axs[0].set(xscale='log', xlabel='aperture radius (px)', ylabel='Roman / CALSPEC (no aperture correction)',
               title='standards: count-rate ratio vs radius (median over detections)')
    axs[1].axhline(1, color='k', lw=0.8)
    axs[1].set(xscale='log', xlabel='aperture radius (px)', ylabel='F(3.75)/F(R) × ap_corr',
               title='measured EE(3.75)/EE(R) × STPSF ap_corr (1 = ap_corr right to R)')
    for ax in axs: ax.legend(fontsize=8, ncol=2); ax.grid(color='0.8')
    fig.tight_layout(); fig.savefig(os.path.join(out, 'standards_cog.png'), dpi=120)
    print('wrote', out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('detections'); ap.add_argument('out')
    ap.add_argument('--task', type=int, default=int(os.environ.get('SLURM_ARRAY_TASK_ID', 0)))
    ap.add_argument('--ntask', type=int, default=1)
    ap.add_argument('--merge', action='store_true')
    a = ap.parse_args()
    if a.merge:
        merge(a.out)
    else:
        run_task(detections(a.detections), a.out, a.task, a.ntask)


if __name__ == '__main__':
    main()
