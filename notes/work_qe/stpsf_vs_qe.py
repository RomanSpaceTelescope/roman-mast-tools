"""T_stpsf / QE_flight for all 18 SCAs, and the SCA-relative QE implied by stpsf
(T = A(lam) x QE_old,SCA(lam), A common) vs the flight one.
notes/ice_public_flight_qe_2026-11-03.md"""
import sys
sys.path.insert(0, '.')
import h5py
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import roman_ice

QE = '/mnt/roman-science-internal/eswitzer/QE_reference/QE2a_flight_qe_sca256_v3.h5'
FILT = ['F062', 'F087', 'F106', 'F129', 'F146', 'F158', 'F184', 'F213']
OUT = 'notes/work_qe/'
with h5py.File(QE, 'r') as f:
    lq, scas, qmed = f['wavelength'][:], list(f['sca'][:]), f['qe_median'][:]
grid = np.arange(480, 2350, 2.0)
T = np.full((8, 18, grid.size), np.nan)
for i, F in enumerate(FILT):
    for s in range(1, 19):
        l, t = roman_ice.throughput(F, s)
        v = np.interp(grid, l * 1e3, t, left=0, right=0)
        T[i, s - 1] = np.where(v > 0.5 * t.max(), v, np.nan)   # plateau only
Q = np.array([np.interp(grid, lq, qmed[scas.index(s)]) for s in range(1, 19)])
R = T / Q[None]
cm = plt.get_cmap('turbo')

# 1. T / QE_flight
fig, ax = plt.subplots(figsize=(11, 5))
for s in range(18):
    for i in range(8):
        ax.plot(grid, R[i, s], color=cm(s / 17), lw=0.8, label=f'SCA {s + 1}' if i == 0 else None)
ax.set(xlabel='wavelength (nm)', ylabel='T_stpsf / QE_flight (SCA median)',
       title='stpsf throughput / flight QE, all 18 SCAs (filter plateaus, T > 50 % of peak)')
ax.legend(ncol=6, fontsize=7)
fig.tight_layout(); fig.savefig(OUT + 'stpsf_over_qe_all.png', dpi=120)

# 2. relative patterns: log T_s - median_s, vs log QE_s - median_s
lT = np.log(T); lTr = lT - np.nanmedian(lT, axis=1, keepdims=True)
lQ = np.log(Q); lQr = lQ - np.median(lQ, axis=0, keepdims=True)
fig, axs = plt.subplots(6, 3, figsize=(14, 15), sharex=True, sharey=True)
rows = []
for s in range(18):
    ax = axs.flat[s]
    for i in range(8):
        ax.plot(grid, 100 * lTr[i, s], 'C0', lw=1)
    ax.plot(grid, 100 * lQr[s], 'k', lw=0.8)
    ax.text(0.02, 0.85, f'SCA {s + 1}', transform=ax.transAxes)
    for i, F in enumerate(FILT):
        ok = np.isfinite(lTr[i, s])
        rows.append((s + 1, F, 100 * np.nanmean(lTr[i, s]), 100 * np.mean(lQr[s, ok]),
                     100 * np.nanstd(lTr[i, s] - lQr[s]),
                     100 * (np.nanmax(lTr[i, s] - lQr[s]) - np.nanmin(lTr[i, s] - lQr[s]))))
axs[0, 0].plot([], [], 'C0', label='stpsf: log T_SCA − median'); axs[0, 0].plot([], [], 'k', label='flight: log QE_SCA − median')
axs[0, 0].legend(fontsize=7, loc='lower right')
for ax in axs[-1]: ax.set_xlabel('wavelength (nm)')
for ax in axs[:, 0]: ax.set_ylabel('%')
axs[0, 0].set_ylim(-15, 15)
fig.suptitle('SCA-relative QE: implied by stpsf (blue) vs flight (black)')
fig.tight_layout(); fig.savefig(OUT + 'stpsf_vs_qe_relative.png', dpi=100)

# 3. the common A(lam) = median_s T/QE_old: estimate QE_old ~ QE_flight median x exp(lTr) -> A
A = np.nanmedian(T, axis=1) / np.median(Q, axis=0)[None]
import csv
with open(OUT + 'stpsf_vs_qe.csv', 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['sca', 'filter', 'stpsf_rel_pct', 'flight_rel_pct', 'diff_rms_pct', 'diff_ptp_pct'])
    w.writerows([(a, b, f'{c:.2f}', f'{d:.2f}', f'{e:.2f}', f'{g:.2f}') for a, b, c, d, e, g in rows])
r = np.array([x[2:] for x in rows])
print('corr stpsf vs flight band level:', np.corrcoef(r[:, 0], r[:, 1])[0, 1])
for i, F in enumerate(FILT):
    k = r[i::8]
    print(F, 'band-level rel: stpsf sd %.2f flight sd %.2f  corr %.2f  in-band shape diff rms med %.2f ptp med %.2f'
          % (k[:, 0].std(), k[:, 1].std(), np.corrcoef(k[:, 0], k[:, 1])[0, 1], np.median(k[:, 2]), np.median(k[:, 3])))
fig, ax = plt.subplots(figsize=(10, 4))
for i in range(8): ax.plot(grid, A[i], 'k')
ax.set(xlabel='wavelength (nm)', ylabel='median T / median QE_flight', title='implied common optics × filter A(λ)')
fig.tight_layout(); fig.savefig(OUT + 'stpsf_common_A.png', dpi=120)
