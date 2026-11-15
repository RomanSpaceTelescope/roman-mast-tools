# rms per 66 s exposure vs AB magnitude for a light-curve folder (default phot/lc_r2.5_decontam).
# AB from flux_nat (native DN/s, drizzle) x PHOTMJSR (MJy/sr per DN/s) x pixel area (sr) of the L2 metadata.
# rms = 1.4826 MAD of F/median - 1 over exposures; stars with > 80 % coverage.
#   python rms_vs_mag.py [LCDIR] -> var/rms_vs_mag_<lcdir>.png + .csv (median per 0.25 mag)
import sys
from pathlib import Path
import numpy as np, asdf, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.table import Table
S = Path(__file__).resolve().parent.parent
LCD = Path(sys.argv[1]) if len(sys.argv) > 1 else S / 'phot/lc_r2.5_decontam'
with asdf.open('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/l2_mast/F146_wfi02/r0105501001001004001_0001_wfi02_f146_cal.asdf', lazy_load=True) as af:
    ph = af['roman']['meta']['photometry']; PHOT, AREA = float(ph['conversion_megajanskys']), float(ph['pixel_area'])
m = Table.read(S / 'master_sca02.csv')
flag = lambda c: np.array([str(v) == 'True' for v in m[c]])
fn = np.asarray(m['flux_nat'], float)
clean = ~flag('saturated') & ~flag('near_saturated'); iso = flag('iso')
z = np.load(LCD / 'lightcurves.npz', allow_pickle=True)
F, E = z['F'], z['E']
n = len(fn); rms = np.full(n, np.nan); err = rms.copy(); cov = np.zeros(n)
for i0 in range(0, n, 50000):
    f = F[i0:i0 + 50000].astype(np.float64)
    med = np.nanmedian(f, 1)
    rel = f / med[:, None] - 1
    rms[i0:i0 + 50000] = 1.4826 * np.nanmedian(np.abs(rel - np.nanmedian(rel, 1)[:, None]), 1)
    err[i0:i0 + 50000] = np.nanmedian(E[i0:i0 + 50000] / med[:, None], 1)
    cov[i0:i0 + 50000] = np.isfinite(f).mean(1)
ab = -2.5 * np.log10(np.clip(fn, 1e-3, None) * PHOT * AREA * 1e6 / 3631)
ok = (cov > 0.8) & (fn > 1) & np.isfinite(rms) & (rms > 0)
sel = ok & clean & iso
bins = np.arange(14, 27.01, 0.25); mid = 0.5 * (bins[1:] + bins[:-1])
def med_in(mask, v):
    return np.array([np.median(v[mask & (ab >= a) & (ab < b)]) if (mask & (ab >= a) & (ab < b)).sum() >= 20 else np.nan
                     for a, b in zip(bins[:-1], bins[1:])])
r_all, r_sel, e_sel = med_in(ok, rms), med_in(sel, rms), med_in(sel, err)
Table(dict(ab_mid=mid, rms_all=r_all, rms_clean_iso=r_sel, err_clean_iso=e_sel,
           n_all=[(ok & (ab >= a) & (ab < b)).sum() for a, b in zip(bins[:-1], bins[1:])],
           n_clean_iso=[(sel & (ab >= a) & (ab < b)).sum() for a, b in zip(bins[:-1], bins[1:])])).write(
    S / 'var' / f'rms_vs_mag_{LCD.name}.csv', overwrite=True)
fig, ax = plt.subplots(figsize=(7.2, 4.8), dpi=150)
hb = ax.hexbin(ab[ok], np.log10(rms[ok] * 100), gridsize=(140, 90), extent=(14, 27, -1.5, 2), bins='log',
               cmap='Blues', mincnt=1, linewidths=0)
ax.plot(mid, np.log10(r_all * 100), color='#555555', lw=2, label='median, all stars (> 80 % coverage)')
ax.plot(mid, np.log10(r_sel * 100), color='#08306b', lw=2, label='median, clean isolated stars')
ax.plot(mid, np.log10(e_sel * 100), color='#08306b', lw=1.5, ls='--', label='median expected noise (ERR), clean isolated')
ax.set_yticks(np.log10([0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50]))
ax.set_yticklabels(['0.05', '0.1', '0.2', '0.5', '1', '2', '5', '10', '20', '50'])
ax.set_xlabel('F146 AB magnitude'); ax.set_ylabel('rms per 66 s exposure (%)')
ax.axvspan(14, -2.5 * np.log10(5000 * PHOT * AREA * 1e6 / 3631), color='#eeeeee', zorder=0)
ax.text(15.9, 1.85, 'brighter than 5000 DN/s:\npointing-dependent x1.9 jumps,\nnot usable', fontsize=6.5, color='#555555', va='top', ha='center')
ax.set_xlim(14, 27); ax.set_ylim(-1.5, 2); ax.grid(color='#dddddd', lw=0.5); ax.set_axisbelow(True)
ax.set_title(f'M13 SCA02 F146, 720 exposures over 17.5 h: aperture r 2.5 px, {LCD.name}', fontsize=9)
fig.colorbar(hb, ax=ax, pad=0.01, label='stars per cell')
ax.legend(fontsize=7.5, loc='upper left', frameon=False)
ax.text(0.99, 0.02, f'AB = -2.5 log10(DN/s x {PHOT:.4f} MJy/sr x {AREA:.3e} sr / 3631 Jy)', transform=ax.transAxes,
        ha='right', fontsize=6, color='#555555')
fig.tight_layout(); fig.savefig(S / 'var' / f'rms_vs_mag_{LCD.name}.png')
for a in (16, 18, 19, 20, 21, 22, 23, 24):
    k = np.argmin(np.abs(mid - a - 0.125)); print(f'AB {mid[k]:.2f}: all {100*r_all[k]:.2f} %  clean iso {100*r_sel[k]:.2f} %  ERR {100*e_sel[k]:.2f} %')
print('stars plotted', ok.sum(), 'clean iso', sel.sum(), 'saturation (5000 DN/s) at AB', round(-2.5*np.log10(5000*PHOT*AREA*1e6/3631), 2))
