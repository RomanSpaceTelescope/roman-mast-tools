"""Export the spectra drawn in wavecal_joint_{F}_edges.png, plus a reader.

Same calculation as the last block of wavecal_joint.py: per SCA and feature (A, B),
the traces of both arms (A1+A2 / B1+B2, `--drop` labels removed) from roman-grating-spec's
`grating_spec_{F}_scaNN_traces.npz`, each divided by its own median over
lam_blue+0.01 .. lam_red-0.01 µm, median over traces; λ = r / k with k_A, k_B from
wavecal_joint_{F}.csv. Added: err = 1.25·1.4826·MAD/√n and n (finite traces) per point.

Writes OUT/grating_edges_spectra_{F}.ecsv (long table: sca, feature, r_px, lam_um,
flux_norm, err, n; per-SCA calibration in the meta) and a check plot redrawn from that file.

usage: python export_edges_spectra.py SPEC_DIR WAVECAL_CSV OUT_DIR [--filter F087] [--drop LABELS]
reader: from export_edges_spectra import read_edges_spectra
        t, cal = read_edges_spectra(PATH)          # astropy Table, {sca: dict}
        s = spectrum(t, sca=18, feature='B')       # (lam_um, flux_norm, err, n)
"""
import os, argparse
import numpy as np


def read_edges_spectra(path):
    """Table (one row per sca × feature × radius) and the per-SCA calibration dict."""
    from astropy.table import Table
    t = Table.read(path, format='ascii.ecsv')
    return t, {int(k): v for k, v in t.meta['calibration'].items()}


def spectrum(t, sca, feature):
    m = (t['sca'] == sca) & (t['feature'] == feature)
    return tuple(np.asarray(t[c][m]) for c in ('lam_um', 'flux_norm', 'err', 'n'))


def build(spec_dir, wavecal_csv, F='F087', drop=''):
    import pandas as pd
    from astropy.table import Table
    df = pd.read_csv(wavecal_csv)
    cols = {c: [] for c in ('sca', 'feature', 'r_px', 'lam_um', 'flux_norm', 'err', 'n')}
    cal = {}
    for rw in df.itertuples():
        z = np.load(os.path.join(spec_dir, f'grating_spec_{F}_sca{rw.sca:02d}_traces.npz'))
        okl = np.array([not any(d and d in lb for d in drop.split(',')) for lb in z['labels']])
        for f, kf in (('A', rw.k_A), ('B', rw.k_B)):
            tr = np.concatenate([z[x][okl] for x in ('A1', 'A2', 'B1', 'B2') if x.startswith(f)])
            lam = z['r'] / kf
            inb = (lam > rw.lam_blue_um + 0.01) & (lam < rw.lam_red_um - 0.01)
            x = tr / np.nanmedian(tr[:, inb], axis=1)[:, None]
            med = np.nanmedian(x, axis=0)
            n = np.isfinite(x).sum(0)
            err = 1.25 * 1.4826 * np.nanmedian(np.abs(x - med), axis=0) / np.sqrt(np.maximum(n, 1))
            for c, v in (('sca', np.full(lam.size, rw.sca)), ('feature', np.full(lam.size, f)), ('r_px', z['r']),
                         ('lam_um', lam), ('flux_norm', med), ('err', err), ('n', n)):
                cols[c].append(v)
        cal[int(rw.sca)] = {k: float(getattr(rw, k)) for k in (
            'k_A', 'k_A_err', 'k_B', 'k_B_err', 'kB_over_kA', 'lam_blue_um', 'lam_blue_err', 'lam_red_um',
            'lam_red_err', 'tp_lam_blue_um', 'tp_lam_red_um', 'star_x', 'star_y')}
        cal[int(rw.sca)]['labels_used'] = [str(s) for s in z['labels'][okl]]
    t = Table({c: np.concatenate(v) for c, v in cols.items()})
    t.meta.update({'filter': F, 'spec_dir': os.path.abspath(spec_dir), 'wavecal_csv': os.path.abspath(wavecal_csv),
                   'drop': drop, 'calibration': cal,
                   'description': 'grating streak spectra per SCA/feature: median over traces of trace / own in-band '
                                  'median (lam_blue+0.01..lam_red-0.01 um); lam = r_px / k_feature (um, vacuum); '
                                  'err = 1.25*1.4826*MAD/sqrt(n)'})
    for c, u in (('r_px', 'pix'), ('lam_um', 'um')):
        t[c].unit = u
    return t


def check_plot(path, png):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from roman_psf_grating import FEATURE_COLORS as COL
    t, cal = read_edges_spectra(path)
    fig, axs = plt.subplots(2, 3, figsize=(16, 8), sharex=True)
    for ax, sca in zip(axs.ravel(), sorted(cal)):
        c = cal[sca]
        for f in 'AB':
            col = COL[f]
            lam, y, e, _ = spectrum(t, sca, f)
            ax.plot(lam, y, color=col, lw=1.1, label=f'{f}: {1e3 / c["k_" + f]:.3f} nm/px')
            ax.fill_between(lam, y - e, y + e, color=col, alpha=0.3, lw=0)
        for l in (c['lam_blue_um'], c['lam_red_um']):
            ax.axvline(l, color='k', lw=0.7, ls='--')
        ax.axvspan(c['tp_lam_blue_um'], c['tp_lam_red_um'], color='0.92', zorder=0)
        ax.set_xlim(0.72, 1.02); ax.set_ylim(-0.1, 1.5)
        ax.set_title(f'SCA {sca:02d}', fontsize=9); ax.legend(fontsize=7)
    fig.suptitle(f'{t.meta["filter"]}: exported edges spectra (read back from {os.path.basename(path)})')
    fig.tight_layout(); fig.savefig(png, dpi=100)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('spec_dir'); ap.add_argument('wavecal_csv'); ap.add_argument('out_dir')
    ap.add_argument('--filter', default='F087'); ap.add_argument('--drop', default='')
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    t = build(a.spec_dir, a.wavecal_csv, a.filter, a.drop)
    out = os.path.join(a.out_dir, f'grating_edges_spectra_{a.filter}.ecsv')
    t.write(out, format='ascii.ecsv', overwrite=True)
    check_plot(out, out.replace('.ecsv', '_check.png'))
    print(out, len(t), 'rows')
