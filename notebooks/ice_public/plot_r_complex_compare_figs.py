"""Figures for plot_r_complex_compare.py outputs (one npz per SCA x tile).

python -I plot_r_complex_compare_figs.py DIR
"""
import glob
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

LED = [624, 853, 1039, 1270, 1481, 1670]          # RCS LED centres (nm), roman_telem_ice.RCS_LED_BANDS
FILT = {'F062': (480, 760), 'F087': (760, 977), 'F106': (927, 1192), 'F129': (1131, 1454),
        'F158': (1380, 1774), 'F184': (1683, 2000), 'F213': (1950, 2300)}
C = dict(v3='#1f77b4', mod='#d62728', unmod='#ff9896')


def K(l):
    """wavelength (nm) -> wavenumber 1/lambda (um^-1). Film fringes are periodic in this."""
    return 1000.0 / np.asarray(l, float)


def deco(ax):
    for j, x in enumerate(LED, 1):
        ax.axvline(K(x), color='0.35', lw=1.4, ls=':')
        ax.text(K(x), 0.12, f'LED{j}', transform=ax.get_xaxis_transform(), rotation=90,
                ha='right', va='bottom', fontsize=7, color='0.25',
                bbox=dict(fc='white', ec='none', alpha=0.7, pad=0.5))
    # filter bandpasses: labelled bars along the bottom edge, two rows so neighbours don't collide
    tr = ax.get_xaxis_transform()
    for i, (f, (a, b)) in enumerate(FILT.items()):
        y0 = 0.0 if i % 2 == 0 else 0.055
        ax.add_patch(plt.Rectangle((K(b), y0), K(a) - K(b), 0.05, transform=tr, fc='0.55' if i % 2 else '0.75',
                                   alpha=0.6, ec='none', zorder=0.5))
        ax.text(0.5 * (K(a) + K(b)), y0 + 0.025, f, transform=tr, ha='center', va='center',
                fontsize=6.5, zorder=0.6)
    ax.set_xlim(K(2350), K(470))
    ax.set_xlabel('1/wavelength (um$^{-1}$)')
    top = ax.secondary_xaxis('top', functions=(lambda k: 1000.0 / k, lambda l: 1000.0 / l))
    top.set_xticks([500, 600, 800, 1000, 1300, 1700, 2300])
    top.set_xlabel('wavelength (nm)', fontsize=8)


def one(z, key, out):
    lv, rv = z['lam_v3'], z['r_v3_mean']
    lam = z['lam']
    fig, ax = plt.subplots(2, 2, figsize=(13, 8.5))
    a = ax[0, 0]
    deco(a)
    a.fill_between(K(lv), z['r_v3_lo'], z['r_v3_hi'], color=C['v3'], alpha=0.2, lw=0,
                   label='v3 16-84% over the 256 superpixels')
    a.plot(K(lv), np.abs(rv), color=C['v3'], label='v3 (car-190)')
    a.plot(K(lam), np.abs(z['r_unmod']), color=C['unmod'], label='Paterson unmodulated (TMM)')
    a.plot(K(lam), np.abs(z['r_mod']), color=C['mod'], label='Paterson modulated (CAR-201)')
    a.set_ylabel('|r|'); a.set_title('amplitude'); a.legend(fontsize=8)
    a = ax[0, 1]
    deco(a)
    a.plot(K(lv), np.unwrap(np.angle(rv)), color=C['v3'])
    a.plot(K(lam), np.unwrap(np.angle(z['r_unmod'])), color=C['unmod'])
    a.plot(K(lam), np.unwrap(np.angle(z['r_mod'])), color=C['mod'])
    a.set_ylabel('arg r (rad, unwrapped)'); a.set_title('phase')
    a = ax[1, 0]
    for r, l, c in ((rv, lv, C['v3']), (z['r_unmod'], lam, C['unmod']), (z['r_mod'], lam, C['mod'])):
        a.plot(r.real, r.imag, color=c, lw=1)
        sc = a.scatter(r.real[::40], r.imag[::40], c=l[::40], cmap='viridis', s=12, zorder=3,
                       vmin=475, vmax=2350)
    plt.colorbar(sc, ax=a, label='wavelength (nm)')
    a.axhline(0, color='0.7', lw=0.5); a.axvline(0, color='0.7', lw=0.5)
    a.set_aspect('equal'); a.set_xlabel('Re r'); a.set_ylabel('Im r'); a.set_title('complex plane')
    a = ax[1, 1]
    deco(a)
    q = z['r_mod'] / z['r_unmod']
    mr = np.interp(lam, z['lam_b'], z['mod_ratio'].real) + 1j * np.interp(lam, z['lam_b'], z['mod_ratio'].imag)
    a.plot(K(lam), np.log(np.abs(q)), color='k', label='ln|r_mod/r_unmod| (inverted)')
    a.plot(K(lam), np.log(np.abs(mr)), color='k', ls='--', label='ln|ratio| stored in bundle')
    a.plot(K(lam), np.angle(q), color='C2', label='arg (inverted)')
    a.plot(K(lam), np.angle(mr), color='C2', ls='--', label='arg stored')
    dv = np.interp(lam, lv, np.abs(rv))
    a.plot(K(lam), np.log(np.abs(z['r_mod']) / dv), color=C['v3'], lw=0.8, label='ln|r_mod/r_v3|')
    a.set_title('modulation: inversion check, and Paterson vs v3'); a.legend(fontsize=7)
    fig.suptitle(f'{key}: complex detector reflectance r (v3 convention, seen from the ice)   '
                 f'thickness scale s = {float(z["s_mod"]):.3f}, fit rms = {np.median(z["chi_mod"]):.1e}')
    fig.tight_layout()
    fig.savefig(os.path.join(out, key + '.png'), dpi=120)
    plt.close(fig)


def grid(files, out):
    fig, ax = plt.subplots(2, 1, figsize=(12, 8), sharex=True)
    for i, f in enumerate(files):
        z = np.load(f)
        k = os.path.basename(f)[:-4]
        c = f'C{i % 10}'
        ax[0].plot(K(z['lam_v3']), np.abs(z['r_v3_mean']), color=c, lw=0.8, ls='--')
        ax[0].plot(K(z['lam']), np.abs(z['r_mod']), color=c, lw=1, label=k)
        dphi = np.angle(z['r_mod'] * np.conj(np.interp(z['lam'], z['lam_v3'], z['r_v3_mean'].real)
                                             + 1j * np.interp(z['lam'], z['lam_v3'], z['r_v3_mean'].imag)))
        ax[1].plot(K(z['lam']), dphi, color=c, lw=1)
    for a in ax:
        deco(a)
    ax[0].set_ylabel('|r|  (solid Paterson mod., dashed v3)'); ax[0].legend(fontsize=7, ncol=3)
    ax[1].set_ylabel('arg r_Paterson - arg r_v3 (rad)');     fig.tight_layout()
    fig.savefig(os.path.join(out, 'all_tiles.png'), dpi=120)


if __name__ == '__main__':
    d = sys.argv[1]
    files = sorted(glob.glob(os.path.join(d, 'sca*_tile*.npz')))
    for f in files:
        one(np.load(f), os.path.basename(f)[:-4], d)
    grid(files, d)
    print('wrote', len(files), 'figures in', d)
