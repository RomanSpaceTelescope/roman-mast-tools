"""One SCA, two CRDS contexts: romancal 1.2.0 with roman_0104 (A) vs roman_0077 (B).
C = B x WFI zp table k x 1006 L-flat (what roman-mosaic would apply to an old-context L2).
Ratios on bright pixels (stars), in 128-px blocks.

usage: python -I compare_ctx.py A_cal.asdf B_cal.asdf OUT_PREFIX
"""
import sys, os, json
sys.path.insert(0, '/home/mrizzo/roman-mast-tools')
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import roman_datamodels as rd
import roman_mosaic as rm
from roman_lflat import FlatCorrection
plt.rcParams['font.family'] = 'serif'

a_path, b_path, out = sys.argv[1:4]
A, B = rd.open(a_path), rd.open(b_path)
filt, sca = str(A.meta.instrument.optical_element), int(str(A.meta.instrument.detector)[-2:])
pa = float(A.meta.photometry.conversion_megajanskys); pb = float(B.meta.photometry.conversion_megajanskys)
da = np.asarray(A.data, float); db = np.asarray(B.data, float)
bad = (np.asarray(A.dq) & 1).astype(bool) | (np.asarray(B.dq) & 1).astype(bool)
# L-flat and zp as roman-mosaic would pick them for a pre-0102 input
fpath = rm.find_flat_correction(None, filt)
flat = FlatCorrection(fpath)
f = flat(sca); f = np.ones_like(db) if f is None else np.where(np.isfinite(f) & (f > 0), f, 1.0)
zp = rm.ZpCorrection(rm.default_zp_table(), mode='sca' if rm.flat_has_zp(flat) else 'level')
k, dmag = zp.lookup(filt, sca)
dc = db * k * f

# bright pixels: 3-sigma-ish above the local median, in both
bg = np.nanmedian(db[~bad])
sel = (~bad) & np.isfinite(da) & np.isfinite(db) & (db > bg + 5 * 1.4826 * np.nanmedian(np.abs(db[~bad] - bg)))
def blocks(r, n=128):
    m = np.full((4096 // n, 4096 // n), np.nan)
    for j in range(m.shape[0]):
        for i in range(m.shape[1]):
            s = sel[j*n:(j+1)*n, i*n:(i+1)*n]
            if s.sum() > 50:
                m[j, i] = np.median(r[j*n:(j+1)*n, i*n:(i+1)*n][s])
    return m
rab = blocks(da / db); rac = blocks(da / dc)
res = dict(filter=filt, sca=sca, photmjsr_0104=pa, photmjsr_0077=pb, photmjsr_ratio=pa / pb,
           zp_dmag=dmag, k=k, lflat=os.path.basename(fpath), lflat_median=float(np.median(f)),
           n_bright_px=int(sel.sum()),
           A_over_B_median=float(np.nanmedian(rab)), A_over_B_block_rms=float(np.nanstd(rab)),
           A_over_C_median=float(np.nanmedian(rac)), A_over_C_block_rms=float(np.nanstd(rac)),
           calver=[str(A.meta.calibration_software_version), str(B.meta.calibration_software_version)],
           crds=[str(A.meta.ref_file.crds.context), str(B.meta.ref_file.crds.context)],
           flat_ref=[str(A.meta.ref_file.flat), str(B.meta.ref_file.flat)])
json.dump(res, open(out + '.json', 'w'), indent=1); print(json.dumps(res, indent=1))

fig, ax = plt.subplots(1, 3, figsize=(15, 4.8), constrained_layout=True)
for a, m, t in [(ax[0], rab, 'roman_0104 / roman_0077 (raw)'), (ax[1], rac, 'roman_0104 / (0077 × zp × L-flat)')]:
    med = np.nanmedian(m)
    im = a.imshow(m / med, origin='lower', cmap='RdBu_r', vmin=0.95, vmax=1.05, extent=[0, 4096, 0, 4096])
    a.set_title(f'{t}\nmedian {med:.4f}, block rms {np.nanstd(m)/med*100:.2f} %'); a.set_xlabel('x [px]'); a.set_ylabel('y [px]')
    fig.colorbar(im, ax=a, label='ratio / median')
for m, lab in [(rab, '0104 / 0077'), (rac, '0104 / (0077 × zp × L-flat)')]:
    v = m[np.isfinite(m)]; ax[2].hist(v, bins=60, histtype='step', lw=1.5, label=f'{lab}: σ = {np.std(v)/np.median(v)*100:.2f} %')
ax[2].set_xlabel('star-pixel flux ratio, 128-px blocks'); ax[2].set_ylabel('blocks'); ax[2].legend(fontsize=9)
fig.suptitle(f'PID 1054 EP2 v006, WFI{sca:02d} {filt} exp 1, romancal 1.2.0: new vs old CRDS context')
fig.savefig(out + '.png', dpi=130)
