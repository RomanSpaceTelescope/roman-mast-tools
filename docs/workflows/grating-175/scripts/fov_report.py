"""#175 outer grating streaks vs field of view (one filter run of roman-psf-grating).

Per unit (an SCA + one star position on it): arm angles (detector and V2/V3),
blue/red half-level edges of features A and B (roman_psf_grating.edges on the
unit's mean profile, bootstrap over its exposures) and the dispersion:
k_red = r_red / lam_red, k_blue = r_blue / lam_blue, k_slope = (r_red - r_blue) /
(lam_red - lam_blue) with its intercept r0. Table + focal-plane mosaic.

usage: python fov_report.py RUN_DIR L2_DIR [OUT_DIR]
"""
import sys, os, glob, json, warnings
import numpy as np, pandas as pd, asdf
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
import roman_psf_grating as g
from roman_fits import STACK_BAD_BITS

warnings.simplefilter('ignore')
run, l2 = sys.argv[1], sys.argv[2]
out = sys.argv[3] if len(sys.argv) > 3 else os.path.join(run, 'fov')
os.makedirs(out, exist_ok=True)
FILT = 'F087'
HALF = 650
N_BOOT = 300
lo, hi, piv = g.band(FILT)
d = g.load_npz(os.path.join(run, f'spectra_{FILT}.npz'))
c = g.prepare(d)
rows = pd.DataFrame(d['rows'])
dis = pd.read_csv(os.path.join(run, 'grating_dispersion.csv'))
K0 = {f: float(dis[(dis.feature == f) & (dis['filter'] == 'all')].k_px_per_um.iloc[0]) for f in 'AB'}
angles = json.load(open(os.path.join(run, 'angles.json')))

# units: SCA + star position (500-px cells; SCA 10 has two stars)
rows['unit'] = [f'{s:02d}' + ('' if abs(x - 2044) < 250 and abs(y - 2044) < 250 else f'@{x:.0f},{y:.0f}')
                for s, x, y in zip(rows.sca, rows.x.round(-2), rows.y.round(-2))]
for u, gr in rows.groupby('unit'):     # label off-centre units by their mean position
    if '@' in u:
        rows.loc[gr.index, 'unit'] = f'{gr.sca.iloc[0]:02d}@{gr.x.mean():.0f},{gr.y.mean():.0f}'


def cal_file(label, sca):
    return glob.glob(os.path.join(l2, label, f'*wfi{sca:02d}_*_cal.asdf'))[0]


def sub(c, m):
    return {**c, 'nf': c['nf'][m], 'ne': c['ne'][m], 'use': c['use'][m], 'sca': c['sca'][m]}


def v2v3_angle(t, x, y, phi, step=50.0):
    """Arm direction phi (deg CCW from detector +x) as an angle in V2/V3
    (deg CCW from +V2, as seen on the V2/V3 plot)."""
    ph = np.radians(phi)
    a = np.array(t(x - step * np.cos(ph), y - step * np.sin(ph)))
    b = np.array(t(x + step * np.cos(ph), y + step * np.sin(ph)))
    return float(np.degrees(np.arctan2(b[1] - a[1], b[0] - a[0])))


res, outlines = [], {}
for u, gr in rows.groupby('unit', sort=True):
    sca = int(gr.sca.iloc[0])
    hm = gr.halo.median()
    drop = gr[(gr.halo > 2 * hm) | (gr.halo < hm / 2)]
    gr = gr.drop(drop.index)        # halo outliers (1028 visit 005: ~3x, profile ~0, tiny errors)
    idx = gr.index.to_numpy()
    cu = sub(c, idx)
    rec = {'unit': u, 'sca': sca, 'n_exp': len(idx), 'x': gr.x.mean(), 'y': gr.y.mean(),
           'labels': ';'.join(gr.label), 'dropped': ';'.join(drop.label)}
    # angles per exposure on a large stamp (the run used the per-SCA angles.json)
    fa = {'A': [], 'B': []}
    with asdf.open(cal_file(gr.label.iloc[0], sca)) as a:
        t = a['roman']['meta']['wcs'].get_transform('detector', 'v2v3')
        v2, v3 = t(rec['x'], rec['y'])
        rec['v2_arcsec'], rec['v3_arcsec'] = float(v2), float(v3)
        if sca not in outlines:
            e = np.array([0, 4087])
            xs = [0, 4087, 4087, 0]; ys = [0, 0, 4087, 4087]
            outlines[sca] = np.array(t(np.array(xs, float), np.array(ys, float))).T
        tr = t
    for _, s in gr.iterrows():
        with asdf.open(cal_file(s.label, sca), lazy_load=True, memmap=False) as a:
            img = np.asarray(a['roman']['data'], np.float32); dq = np.asarray(a['roman']['dq'])
        y0, x0 = int(round(s.y)), int(round(s.x))
        st = np.full((2 * HALF + 1,) * 2, np.nan, np.float32)
        ya, yb, xa, xb = max(0, y0 - HALF), min(4088, y0 + HALF + 1), max(0, x0 - HALF), min(4088, x0 + HALF + 1)
        bad = (dq[ya:yb, xa:xb] & (STACK_BAD_BITS | 2)) > 0
        st[ya - (y0 - HALF):yb - (y0 - HALF), xa - (x0 - HALF):xb - (x0 - HALF)] = np.where(bad, np.nan, img[ya:yb, xa:xb])
        z = g._symmetrised(g._ring_residual(st))
        for feat, a1, phi0 in (('A', 'A1', 60.7), ('B', 'B1', 0.0)):
            r0, r1 = g.edge_range(FILT, K0[feat])
            p = g.angle_profile(z, phi0, r0 + 10, r1 - 10, step=0.05)
            ang, snr = g.profile_peak(phi0, *p) if p is not None else (np.nan, np.nan)
            fa[feat].append(ang)
    for feat in 'AB':
        v = np.array(fa[feat], float); v = v[np.isfinite(v)]
        ang = float(np.mean(v)) if v.size else np.nan
        rec[f'angle_{feat}_det'] = ang
        rec[f'angle_{feat}_det_err'] = float(np.std(v) / np.sqrt(v.size)) if v.size > 1 else np.nan
        rec[f'angle_{feat}_used'] = angles[str(sca)][f'{feat}1']
        rec[f'angle_{feat}_v2v3'] = v2v3_angle(tr, rec['x'], rec['y'], ang) if np.isfinite(ang) else np.nan
        dd = g.dispersion(cu, feat, FILT, K0[feat], n_boot=N_BOOT)
        rb, rr = dd.get('r_blue_px'), dd.get('r_red_px')
        rec[f'r_blue_{feat}'], rec[f'r_blue_{feat}_err'] = rb, dd.get('r_blue_err')
        rec[f'r_red_{feat}'], rec[f'r_red_{feat}_err'] = rr, dd.get('r_red_err')
        rec[f'k_red_{feat}'] = rr / hi if rr else np.nan
        rec[f'k_red_{feat}_err'] = dd.get('k_err')
        rec[f'k_blue_{feat}'] = rb / lo if rb else np.nan
        rec[f'k_blue_{feat}_err'] = (dd.get('r_blue_err') or np.nan) / lo
        if rb and rr:
            rec[f'k_slope_{feat}'] = (rr - rb) / (hi - lo)
            rec[f'k_slope_{feat}_err'] = np.hypot(dd.get('r_red_err') or np.nan, dd.get('r_blue_err') or np.nan) / (hi - lo)
            rec[f'r0_{feat}'] = rr - rec[f'k_slope_{feat}'] * hi
    rec['angle_AB_sep'] = rec['angle_A_det'] - rec['angle_B_det']
    rec['ratio_kB_kA'] = rec['k_red_B'] / rec['k_red_A']
    res.append(rec)
    print(u, {k: round(v, 2) for k, v in rec.items() if k.startswith(('angle_A_det', 'angle_B_det', 'r_', 'k_red')) and v is not None and not k.endswith('err')}, flush=True)

t = pd.DataFrame(res)
t.to_csv(os.path.join(out, f'grating_fov_{FILT}.csv'), index=False, float_format='%.6g')
json.dump({'filter': FILT, 'lam_blue_um': lo, 'lam_red_um': hi, 'pivot_um': piv, 'k0': K0,
           'outlines_v2v3': {str(k): v.tolist() for k, v in outlines.items()}},
          open(os.path.join(out, f'grating_fov_{FILT}.json'), 'w'), indent=1)

# all 18 SCA outlines (one detector -> v2v3 per SCA from any exposure in l2/)
allo = dict(outlines)
for f in sorted(glob.glob(os.path.join(l2, '0102814018001001001_0001_f087', '*_cal.asdf'))):
    s = int(f.split('_wfi')[1][:2])
    if s in allo:
        continue
    with asdf.open(f) as a:
        tt = a['roman']['meta']['wcs'].get_transform('detector', 'v2v3')
        allo[s] = np.array(tt(np.array([0, 4087, 4087, 0.]), np.array([0, 0, 4087, 4087.]))).T

# --- mosaic -------------------------------------------------------------
plt.style.use('dark_background')
panels = [('angle_A_det', 'A angle, detector (deg)', '{:.2f}'), ('angle_B_det', 'B angle, detector (deg)', '{:.2f}'),
          ('angle_A_v2v3', 'A angle, V2/V3 (deg)', '{:.2f}'), ('angle_B_v2v3', 'B angle, V2/V3 (deg)', '{:.2f}'),
          ('k_red_A', 'A dispersion r_red/λ_red (px/µm)', '{:.1f}'), ('k_red_B', 'B dispersion r_red/λ_red (px/µm)', '{:.1f}'),
          ('k_slope_A', 'A slope (r_red−r_blue)/Δλ (px/µm)', '{:.0f}'), ('k_slope_B', 'B slope (r_red−r_blue)/Δλ (px/µm)', '{:.0f}'),
          ('r_blue_A', 'A blue edge (px)', '{:.1f}'), ('r_blue_B', 'B blue edge (px)', '{:.1f}'),
          ('r_red_A', 'A red edge (px)', '{:.1f}'), ('r_red_B', 'B red edge (px)', '{:.1f}')]
fig, axs = plt.subplots(3, 4, figsize=(19, 13))
for ax, (col, title, fmt) in zip(axs.T.ravel(), panels):
    for s, o in allo.items():
        ax.add_patch(Polygon(o, closed=True, fill=False, ec='0.45', lw=0.8))
        cx, cy = o.mean(0)
        ax.text(cx, cy - 170, f'{s:02d}', ha='center', va='center', color='0.5', fontsize=7)
    v = t[col].to_numpy(float)
    sc = ax.scatter(t.v2_arcsec, t.v3_arcsec, c=v, s=260, cmap='viridis', edgecolors='w', lw=0.6, zorder=3)
    for _, rr in t.iterrows():
        e = rr.get(col + '_err')
        lab = fmt.format(rr[col]) + (f'±{fmt.format(e)}' if e is not None and np.isfinite(e) and 'angle' not in col else '')
        ax.text(rr.v2_arcsec, rr.v3_arcsec + 140, lab, ha='center', fontsize=7.5, zorder=4)
    fig.colorbar(sc, ax=ax, shrink=0.8)
    ax.set_title(title, fontsize=10)
    ax.set_aspect('equal'); ax.autoscale_view()
    ax.invert_xaxis()           # V2 increasing to the left, as WFI focal-plane plots
    ax.set_xlabel('V2 (arcsec)', fontsize=8); ax.set_ylabel('V3 (arcsec)', fontsize=8)
    ax.tick_params(labelsize=7)
fig.suptitle(f'1028 {FILT} 11 UMi: outer grating streaks vs field '
             f'(band half-max {lo:.3f}–{hi:.3f} µm; angles CCW from detector +x / from +V2)', fontsize=13)
fig.tight_layout()
fig.savefig(os.path.join(out, f'grating_fov_{FILT}.png'), dpi=110)

# --- trends vs field position --------------------------------------------
fig, axs = plt.subplots(2, 4, figsize=(17, 7.5))
for j, (col, lab) in enumerate([('angle_{}_det', 'angle det (deg)'), ('k_red_{}', 'k_red (px/µm)'),
                                 ('r_blue_{}', 'blue edge (px)'), ('r_red_{}', 'red edge (px)')]):
    for i, (pos, plab) in enumerate([('v2_arcsec', 'V2 (arcsec)'), ('v3_arcsec', 'V3 (arcsec)')]):
        ax = axs[i, j]
        for feat, colr in (('A', 'C1'), ('B', 'C0')):
            cc = col.format(feat)
            ax.errorbar(t[pos], t[cc] - np.nanmean(t[cc]), yerr=t.get(cc + '_err'), fmt='o', color=colr,
                        label=f'{feat} (mean {np.nanmean(t[cc]):.2f})')
            for _, rr in t.iterrows():
                ax.annotate(rr.unit, (rr[pos], rr[cc] - np.nanmean(t[cc])), fontsize=6, color='0.7')
        ax.axhline(0, color='0.4', lw=0.6)
        ax.set_xlabel(plab); ax.set_ylabel(lab + ' − mean'); ax.legend(fontsize=7)
fig.tight_layout()
fig.savefig(os.path.join(out, f'grating_fov_{FILT}_trends.png'), dpi=110)
print('wrote', out)
