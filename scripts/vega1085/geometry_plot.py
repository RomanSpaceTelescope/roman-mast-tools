"""Extraction geometry on one exposure: image with the four arms (fitted
angle + trace), the extraction strip (|d| <= 4 px), the side-strip background
bands (8-12 px), the tmpl background window (±25 px) and the band ends;
a zoom along one arm; cross-sections across the streak at the blue and red
ends with the fixed profile P and the ±8 px box.
Usage: python geometry_plot.py OUT FIGDIR KEY [ARM]   (KEY = <visit>_<filt>)"""
import os, sys, json, numpy as np, pandas as pd, matplotlib, warnings
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from extract import polar
import roman_psf_grating as g
warnings.filterwarnings('ignore'); plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
out, figs, key = sys.argv[1:4]; zarm = sys.argv[4] if len(sys.argv) > 4 else 'B1'
z = np.load(f'{out}/parts/{key}.npz'); m = json.loads(str(z['meta']))
D = json.load(open(f'{out}/dispersion_refit.json'))
PS = pd.read_csv(f'{out}/platescale.csv', dtype={'visit': str}); ps = PS[PS.visit == m['visit']]
base = f"{out}/cache/{key}_wfi{m['sca']:02d}"
img = np.load(base + '_data.npy'); dq = np.load(base + '_dq.npy')
good = (np.isfinite(img) & ((dq & g._bad_bits()) == 0)).astype(np.float32)
im = np.where(good > 0, img, np.nan) - float(z['sky'])
y0, x0, f = float(z['y']), float(z['x']), m['filter'].upper()
lo, hi, _ = g.band(f)
SC = {'A': 'scale_60', 'B': 'scale_0'}
COL = {'A1': '#ff9f40', 'A2': '#ff9f40', 'B1': '#40b0ff', 'B2': '#40b0ff'}


def arm_geom(arm):
    feat = arm[0]
    d = D[f'{f}_{feat}']['full'] if f'{f}_{feat}' in D else D[f'F087_{feat}']['full']
    s = float(ps[SC[feat]].iloc[0]) if len(ps) else PS[SC[feat]].median()
    r_of = lambda lam: (lam * d['theta'] + d['rho0']) / s
    return float(z[arm + '_angle']), z[arm + '_trace'], r_of


def line_xy(phi, c, r, off):
    ph = np.radians(phi); ux, uy = np.cos(ph), np.sin(ph)
    D_ = off + np.polyval(c, r)
    return x0 + r * ux - D_ * uy, y0 + r * uy + D_ * ux


fig = plt.figure(figsize=(18, 12))
gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1], hspace=0.25, wspace=0.22)
# ---- (a) overview
ax = fig.add_subplot(gs[0, 0]); H = 1300
sub = im[int(y0) - H:int(y0) + H, int(x0) - H:int(x0) + H]
ax.imshow(np.log10(np.clip(sub, 1e-2, None)), origin='lower', cmap='gray', vmin=-1.2, vmax=2.5,
          extent=[-H, H, -H, H])
for arm in ('A1', 'A2', 'B1', 'B2'):
    phi, c, r_of = arm_geom(arm)
    r = np.linspace(r_of(lo - 0.12), r_of(hi + 0.1), 200)
    X, Y = line_xy(phi, c, r, 0)
    ax.plot(X - x0, Y - y0, c=COL[arm], lw=1, alpha=0.9)
    for lam, mk in ((lo, 'o'), (hi, 's')):
        X, Y = line_xy(phi, c, np.array([r_of(lam)]), 0)
        ax.plot(X - x0, Y - y0, mk, mfc='none', mec=COL[arm], ms=9, mew=1.5)
    X, Y = line_xy(phi, c, np.array([r_of(hi + 0.1) + 60]), 0)
    ax.text(X[0] - x0, Y[0] - y0, f'{arm} ({phi:.2f}°)', color=COL[arm], fontsize=9, ha='center', va='center')
ax.add_patch(plt.Circle((0, 0), float(z['r_sat']), fill=False, ec='r', ls='--', lw=1))
ax.set_title(f"(a) {m['file'].split('_cal')[0]}: arms at the fitted angles\n○ blue band end ({lo:.2f} µm), □ red end ({hi:.2f} µm), red dashed = saturated core",
             fontsize=9.5)
ax.set_xlabel('Δx (px)'); ax.set_ylabel('Δy (px)')
# ---- (b) zoom along one arm, in the arm frame (r along, d across)
phi, c, r_of = arm_geom(zarm)
r = np.arange(r_of(lo - 0.1), r_of(hi + 0.08), 1.0); dd = np.arange(-30, 30.01, 0.5)
V = polar(np.nan_to_num(im), good, y0, x0, phi, r, dd, c)
ax = fig.add_subplot(gs[0, 1:])
vlo, vhi = np.nanpercentile(V, [5, 99.5])
ax.imshow(np.arcsinh(V.T / max(vhi * 0.02, 1e-3)), origin='lower', aspect='auto', cmap='magma',
          extent=[r[0], r[-1], dd[0], dd[-1]])
for yb, st, lab in ((4, '-', 'extraction strip |d| ≤ 4 px (fixed profile P)'),
                    (8, '--', 'side background bands 8–12 px (side / lin)'),
                    (12, '--', None), (25, ':', 'tmpl background fit window ±25 px')):
    for sg in (1, -1):
        ax.axhline(sg * yb, c={4: '#40ff80', 8: '#40b0ff', 12: '#40b0ff', 25: 'w'}[yb], ls=st, lw=1.2,
                   label=lab if sg == 1 else None)
for lam, nm in ((lo, 'blue end'), (hi, 'red end')):
    ax.axvline(r_of(lam), c='y', lw=1); ax.text(r_of(lam), 27, f' {nm} {lam:.2f} µm', color='y', fontsize=9)
sec = [r_of(lo + 0.05), r_of(hi - 0.05)]
for rs, cc in zip(sec, ('#00e5ff', '#ff4060')):
    ax.axvline(rs, c=cc, lw=1.5, ls='-.')
ax2 = ax.secondary_xaxis('top', functions=(lambda rr: (rr - r_of(0)) / (r_of(1) - r_of(0)),
                                           lambda lam: r_of(0) + lam * (r_of(1) - r_of(0))))
ax2.set_xlabel('λ (µm)')
ax.set_xlabel('r along the arm (px)'); ax.set_ylabel('d across the arm (px)')
ax.set_title(f'(b) {zarm}: the streak in the arm frame (asinh stretch); dash-dot = cross-sections in (c), (d)', fontsize=9.5)
ax.legend(fontsize=8, loc='lower right', framealpha=0.6)
# ---- (c), (d) cross-sections at the blue and red end
P = z[zarm + '_P']; dP = np.arange(-4, 5, dtype=float)
for k, (rs, cc, nm) in enumerate(zip(sec, ('#00e5ff', '#ff4060'), ('blue', 'red'))):
    ax = fig.add_subplot(gs[1, k])
    rr = np.arange(rs - 10, rs + 10.1, 1.0)
    dfine = np.arange(-30, 30.01, 0.25)
    W = polar(np.nan_to_num(im), good, y0, x0, phi, rr, dfine, c)
    prof = np.nanmedian(W, 0)
    side = (np.abs(dfine) >= 9) & (np.abs(dfine) <= 14) & np.isfinite(prof)
    bl = np.polyval(np.polyfit(dfine[side], prof[side], 1), dfine)
    w = prof - bl
    box = np.nansum(w[np.abs(dfine) <= 8]) * 0.25
    on = np.abs(dfine) <= 4
    Pi = np.interp(dfine, dP, P, left=0, right=0)
    amp = np.nansum(w[on] * Pi[on]) / np.nansum(Pi[on] ** 2)
    ax.plot(dfine, prof, 'k', lw=1.2, label='data (median of 21 radii)')
    ax.plot(dfine, bl, c='#40b0ff', ls='--', label='background: line through 9–14 px')
    ax.plot(dfine, bl + amp * Pi, c='#40ff80', lw=1.5, label='fixed profile P × fitted amplitude')
    ax.axvspan(-8, 8, color='0.8', alpha=0.35, label='±8 px box')
    ax.axvspan(-4, 4, color='#40ff80', alpha=0.12, label='±4 px extraction strip')
    for sg in (1, -1):
        ax.axvspan(sg * 8, sg * 12, color='#40b0ff', alpha=0.12)
    # P integrates to 1 over its 9 samples (1 px each): amplitude = the flux P can see
    ax.set_title(f'({"cd"[k]}) across the streak at the {nm} end, λ ≈ {(lo + 0.05) if k == 0 else (hi - 0.05):.2f} µm\n'
                 f'fixed-P amplitude ÷ ±8 px box = {amp / box:.2f}', fontsize=9.5)
    ax.set_xlabel('d across the arm (px)'); ax.set_ylabel('DN/s → MJy/sr')
    ax.set_xlim(-20, 20); ax.legend(fontsize=7.5)
    ax.set_ylim(np.nanmin(prof[np.abs(dfine) < 20]) * 0.9, np.nanmax(prof) * 1.15)
# ---- (e) the fixed profile vs the measured one, both ends, normalised
ax = fig.add_subplot(gs[1, 2])
for rs, cc, nm in zip(sec, ('#00e5ff', '#ff4060'), ('blue end', 'red end')):
    rr = np.arange(rs - 10, rs + 10.1, 1.0); dfine = np.arange(-12, 12.01, 0.25)
    W = polar(np.nan_to_num(im), good, y0, x0, phi, rr, dfine, c)
    prof = np.nanmedian(W, 0)
    side = (np.abs(dfine) >= 9) & np.isfinite(prof)
    w = prof - np.polyval(np.polyfit(dfine[side], prof[side], 1), dfine)
    ax.plot(dfine, w / np.nanmax(w), c=cc, lw=1.5, label=f'data, {nm}')
ax.step(dP, P / P.max(), where='mid', c='#40ff80', lw=1.5, label='fixed profile P (in-band median)')
ax.axhline(0, c='k', lw=0.5); ax.set_xlim(-10, 10)
ax.set_title('(e) cross profiles, peak-normalised: the red end is wider than P', fontsize=9.5)
ax.set_xlabel('d across the arm (px)'); ax.legend(fontsize=8)
fig.suptitle(f"PID 1085 Vega, {f} WFI{m['sca']:02d}: extraction geometry of the grating streaks", fontsize=13, y=0.97)
plt.savefig(f'{figs}/extraction_geometry_{key}_{zarm}.png', dpi=110, bbox_inches='tight'); print('ok')
