"""Per-band 'paper' catalogues of the 1084 deep mosaics (roman-phot --mosaic-dir output, STPSF apcorr).

Adds to each band's point_sources:
  mag_aper_err_c / mag_psf_err_c : statistical errors × the tile's random-aperture/ERR ratio
                                   (summary depth_ap_err_ratio / depth_psf_err_ratio: correlated noise of the resampled mosaic)
  ap_corr_sys_mag                : (already there) |measured − STPSF| aperture correction of the tile, mag
  mag_err_tot                    : sqrt(stat_c² + sys²) for the recommended magnitude
  psf_ok                         : False where mag_psf − mag_aper of the tile drifts at the bright end
                                   (median |Δ| > 0.05 in any 1-mag bin with ≥ 30 stars brighter than 23)
  mag_best / mag_best_err        : mag_psf where psf_ok and mag ≥ 23, else mag_aper
Writes <out>/<band>_final.csv and a one-row-per-tile <band>_tiles.csv; prints a summary.
Usage: python scripts/phot1084/finalize_bands.py PHOT_ROOT OUTDIR"""
import sys, os, numpy as np, pandas as pd
R, out = sys.argv[1:3]; os.makedirs(out, exist_ok=True)
F = ['F087_n12', 'F106_n24', 'F129_n48', 'F158_n213', 'F184_n108']
for lab in F:
    d = f'{R}/filter_{lab}/filter_{lab}_'
    s = pd.read_csv(d + 'summary.csv')
    p = pd.read_csv(d + 'point_sources.csv')
    p = p.merge(s[['sca', 'depth_ap_err_ratio', 'depth_psf_err_ratio', 'psf_flux_scale']], on='sca', how='left')
    # correlated noise: never shrink errors
    ra = p.depth_ap_err_ratio.fillna(1).clip(lower=1); rp = p.depth_psf_err_ratio.fillna(1).clip(lower=1)
    p['mag_aper_err_c'] = p.mag_aper_err * ra; p['mag_psf_err_c'] = p.mag_psf_err * rp
    p['ap_corr_sys_mag'] = p.ap_corr_sys_mag.fillna(p.ap_corr_sys_mag.median())
    # PSF-vs-aperture drift per tile at the bright end
    clean = p.bs_flag.isna() & p.mag_psf.notna() & p.mag_aper.notna()
    bad = {}
    for t, q in p[clean].groupby('tile'):
        dm = q.mag_psf - q.mag_aper; worst = 0.0
        for lo in range(16, 23):
            m = (q.mag_aper > lo) & (q.mag_aper < lo + 1)
            if m.sum() >= 30: worst = max(worst, abs(float(dm[m].median())))
        bad[t] = worst
    p['psf_bright_drift'] = p.tile.map(bad).fillna(0)
    p['psf_ok'] = p.psf_bright_drift <= 0.05
    use_psf = p.psf_ok & p.mag_psf.notna() & (p.mag_aper >= 23)
    p['mag_best'] = np.where(use_psf, p.mag_psf, p.mag_aper)
    st = np.where(use_psf, p.mag_psf_err_c, p.mag_aper_err_c)
    p['mag_best_err'] = np.sqrt(st ** 2 + p.ap_corr_sys_mag ** 2)
    p['mag_best_src'] = np.where(use_psf, 'psf', 'aper')
    band = lab.split('_')[0]
    p.to_csv(f'{out}/{band}_final.csv', index=False)
    tiles = p.groupby('tile').agg(n=('mag_best', 'size'), nexp=('nexp', 'median'), sys=('ap_corr_sys_mag', 'first'),
                                  err_ratio_ap=('depth_ap_err_ratio', 'first'), err_ratio_psf=('depth_psf_err_ratio', 'first'),
                                  psf_drift=('psf_bright_drift', 'first'), psf_ok=('psf_ok', 'first'))
    tiles.to_csv(f'{out}/{band}_tiles.csv')
    print(band, f'N={len(p)} tiles={len(tiles)} psf_ok tiles={int(tiles.psf_ok.sum())} '
          f'err_ratio ap med={tiles.err_ratio_ap.median():.2f} psf med={tiles.err_ratio_psf.median():.2f} '
          f'sys med(src)={p.ap_corr_sys_mag.median():.3f} mag_best from psf={np.mean(use_psf):.2f} '
          f'median err_tot at 26-27: {p.mag_best_err[(p.mag_best > 26) & (p.mag_best < 27)].median():.3f}', flush=True)
