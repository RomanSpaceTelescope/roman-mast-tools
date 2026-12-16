#!/usr/bin/env python
"""How accurate is the GDPS grism model? One emission-line PN (SMC SMP 20) on all 18 SCAs: model wavelength minus laboratory
wavelength of unresolved H/He lines, and the cross-dispersion offset of the trace. Cross-checked against the 1091 band-edge
calibration (calib1091_o1anchor_scas.csv). Usage: smp20_accuracy.py PRODDIR OUT.png"""
import sys, glob, csv, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
pdir, out = sys.argv[1:3]; NMPX = 1.06     # nm per detector row (model dispersion at the lines)
rows = []
for f in sorted(glob.glob(pdir + '/prod_sca*_lines.csv')):
    rows += list(csv.DictReader(open(f)))
sca = np.array([int(r['sca']) for r in rows]); lab = np.array([float(r['lab_um']) for r in rows]); mea = np.array([float(r['meas_um']) for r in rows])
err = np.array([float(r['err_um']) for r in rows]) * 1e3; dx0 = {int(r['sca']): float(r['dx0_px']) for r in rows}
amp = np.array([float(r['amp']) for r in rows]); name = np.array([r['line'] for r in rows])
dl = (mea - lab) * 1e3                                    # nm
good = (err < 0.6) & (amp > 3)
S = sorted(set(sca)); med, sd, slope, n = {}, {}, {}, {}
for s in S:
    k = (sca == s) & good
    if k.sum() < 3: continue
    med[s] = np.median(dl[k]); sd[s] = 1.4826 * np.median(np.abs(dl[k] - med[s])) if k.sum() > 4 else np.std(dl[k]); n[s] = int(k.sum())
    A = np.c_[np.ones(k.sum()), lab[k] - 1.4]; slope[s] = np.linalg.lstsq(A, dl[k], rcond=None)[0][1] / 1e3 * 100   # nm per um -> %
ref = list(csv.DictReader(open('notes/figures/gdps/calib1091_o1anchor_scas.csv'))); R1 = {int(r['sca']): r for r in ref}
Ss = sorted(med)
fig = plt.figure(figsize=(14, 8.6)); gs = fig.add_gridspec(2, 3, hspace=0.5, wspace=0.55)
cm = plt.cm.turbo(np.linspace(0, 1, 18))
a = fig.add_subplot(gs[0, 0])
for s in Ss:
    k = (sca == s) & good; a.plot(lab[k], dl[k], '.', color=cm[s - 1], ms=5, alpha=0.7)
for L in sorted(set(name[good])):
    k = good & (name == L); a.plot(np.median(lab[k]), np.median(dl[k]), 'ks', ms=5)
a.axhline(0, color='k', lw=0.6); a.axhspan(-NMPX / 2, NMPX / 2, color='0.9', zorder=0); a.set_xlabel('laboratory wavelength [µm]'); a.set_ylabel('model − laboratory [nm]')
a.set_title('(a) every line, every SCA\n(squares: median over SCAs; grey = ±½ px)', fontsize=9)
b = fig.add_subplot(gs[0, 1]); m = np.array([med[s] for s in Ss]); e = np.array([sd[s] / np.sqrt(n[s]) for s in Ss])
b.errorbar(Ss, m, e, fmt='o', color='C0'); b.axhline(np.median(m), color='C1', ls='--'); b.axhline(0, color='k', lw=0.6)
b.set_xticks(Ss); b.set_xlabel('SCA'); b.set_ylabel('median model − lab [nm]'); b.set_title(f'(b) per SCA: median {np.median(m):+.2f} nm\nSCA-to-SCA rms {np.std(m):.2f} nm ({np.std(m) / NMPX:.2f} px)', fontsize=9)
c = fig.add_subplot(gs[0, 2]); dd = [dx0[s] for s in Ss]
c.plot(Ss, dd, 's', color='C3'); c.axhline(0, color='k', lw=0.6); c.axhline(np.median(dd), color='C1', ls='--'); c.set_xticks(Ss); c.set_xlabel('SCA'); c.set_ylabel('trace x − model [px]')
c.set_title(f'(c) across the dispersion\nmedian {np.median(dd):+.2f} px, SCA rms {np.std(dd):.2f} px', fontsize=9)
d = fig.add_subplot(gs[1, 0]); X = np.array([float(R1[s]['X']) for s in Ss]); Y = np.array([float(R1[s]['Y']) for s in Ss])
sc = d.scatter(X, Y, c=m - np.median(m), cmap='RdBu_r', s=900, marker='s', vmin=-1.5, vmax=1.5, edgecolor='k')
for s, x_, y_, v in zip(Ss, X, Y, m): d.text(x_, y_, f'{s}\n{v - np.median(m):+.1f}', ha='center', va='center', fontsize=7)
plt.colorbar(sc, ax=d, label='offset from median [nm]', fraction=0.04, pad=0.02); d.set_aspect('equal'); d.set_xlabel('field x [px]'); d.set_ylabel('field y [px]'); d.set_title('(d) focal plane', fontsize=9)
e_ = fig.add_subplot(gs[1, 1]); sl = np.array([slope[s] for s in Ss]); st = np.array([float(R1[s]['stretch_pct']) for s in Ss])
e_.plot(st, sl, 'o', color='C2'); 
for s, x_, y_ in zip(Ss, st, sl): e_.text(x_, y_, f' {s}', fontsize=7)
if len(Ss) > 3:
    r = np.corrcoef(st, sl)[0, 1]; p = np.polyfit(st, sl, 1); xx = np.array([st.min(), st.max()]); e_.plot(xx, np.polyval(p, xx), 'k--', lw=0.8); e_.set_title(f'(e) dispersion scale: lines vs 1091\nband edges, r = {r:.2f}', fontsize=9)
e_.set_xlabel('1091 band-edge stretch [%]'); e_.set_ylabel('PN lines: scale error [%]')
f_ = fig.add_subplot(gs[1, 2]); yo = np.array([float(R1[s]['r1y']) for s in Ss]); yl = (m - np.median(m)) / NMPX
f_.plot(yo - np.median(yo), yl, 'o', color='C4')
for s, x_, y_ in zip(Ss, yo - np.median(yo), yl): f_.text(x_, y_, f' {s}', fontsize=7)
r2 = np.corrcoef(yo, yl)[0, 1]; f_.set_title(f'(f) per-SCA y offset: lines vs 1091\nedge midpoint, r = {r2:+.2f}', fontsize=9)
f_.set_xlabel('1091 order-1 y offset (edge midpoint) [px]'); f_.set_ylabel('PN lines: (model − lab) − median [px]'); f_.axhline(0, color='k', lw=0.5); f_.axvline(0, color='k', lw=0.5)
fig.suptitle(f'GDPS grism model accuracy from SMC SMP 20 (program 1014): {len(Ss)} SCAs, {int(good.sum())} line measurements, raw model, no shift', fontsize=11)
fig.savefig(out, dpi=140, bbox_inches='tight')
with open(out.replace('.png', '.csv'), 'w') as f:
    f.write('sca,n_lines,median_dlambda_nm,mad_nm,dlambda_px,slope_pct,trace_dx_px\n')
    for s in Ss: f.write(f'{s},{n[s]},{med[s]:.3f},{sd[s]:.3f},{med[s] / NMPX:.3f},{slope[s]:.3f},{dx0[s]:.2f}\n')
print('median dlambda %.2f nm (%.2f px); SCA rms %.2f nm; trace dx median %.2f rms %.2f px; r(stretch)=%.2f r(yoff)=%.2f' % (np.median(m), np.median(m) / NMPX, np.std(m), np.median(dd), np.std(dd), r, r2))
