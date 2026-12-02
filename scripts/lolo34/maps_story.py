"""Focal-plane CRNL maps (per SCA + superpixel) and the pass-34 story figure.
usage: python scripts/lolo34/maps_story.py NEW_RUN SUPERPIX_DIR OLD_POLY_RUN STACK_METRICS_CSV FIG_DIR TAG"""
import glob, json, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.collections import PatchCollection
sys.path.insert(0, os.getcwd())
from roman_phot import _WFI_SCA_LAYOUT as LAY

new, spd, old, smet, fd, tag = sys.argv[1:7]; os.makedirs(fd, exist_ok=True)
c44 = lambda a: 100 * (10 ** (4.4 * (np.asarray(a, float) - 1)) - 1)
e44 = lambda e: 100 * np.log(10) * 4.4 * np.asarray(e, float)
HALF = 20.44

def units(d):
    U = []
    for f in glob.glob(f'{d}/0102406034001002001_f106_p*/sca_*/fit.json'):
        j = json.load(open(f)); r = dict(p=int(j['set'][-1]), sca=j['sca'])
        for m in ('star', 'pixel'):
            r[m] = c44(j['joint'][m]['alpha']); r[m + '_err'] = e44(j['joint'][m]['alpha_err'])
            for o in ('1', '2'): r[f'{m}_off{o}'] = c44(j['off_exposure_fits'][o]['joint'][m]['alpha'])
        r['off2_pct'] = [e for e in j['exposure_flux'] if e['exposure'] == 'off_2'][0]['bright_pct']
        r['levels'] = {l['counts']: (c44(l['star']['alpha']), c44(l['pixel']['alpha'])) for l in j['levels']}
        U.append(r)
    return pd.DataFrame(U)

def combine(df, v, e, keys):
    out = []
    for k, g in df.groupby(keys):
        g = g[np.isfinite(g[v]) & (g[e] > 0)]
        if not len(g): continue
        w = 1 / g[e] ** 2; m = (g[v] * w).sum() / w.sum(); er = w.sum() ** -.5
        chi = ((g[v] - m) ** 2 * w).sum() / max(len(g) - 1, 1) if len(g) > 1 else 1
        out.append(dict(zip(keys if isinstance(keys, list) else [keys], k if isinstance(k, tuple) else (k,)),
                        val=m, err=er * np.sqrt(max(chi, 1)), chi2=chi, n=len(g)))
    return pd.DataFrame(out)

un, uo = units(new), units(old)
sp = pd.concat([pd.read_csv(f) for f in glob.glob(f'{spd}/superpixel_p*_sca*.csv')])
sca_c = {m: combine(un, m, m + '_err', 'sca').set_index('sca') for m in ('star', 'pixel')}
sp_c = {m: combine(sp[(sp['mode'] == m) & (sp.gy >= 0)], 'crnl', 'crnl_err', ['sca', 'gy', 'gx']) for m in ('star', 'pixel')}
for m in ('star', 'pixel'):
    sca_c[m].to_csv(f'{fd}/crnl_per_sca_{m}.csv'); sp_c[m].to_csv(f'{fd}/crnl_superpixel_{m}.csv', index=False)
    s = sca_c[m]; print(f'{m}: per-SCA CRNL median {s.val.median():+.2f}, rms {s.val.std():.2f}, median err {s.err.median():.2f}, '
                        f'chi2 of SCAs about mean {(((s.val - s.val.mean()) / s.err) ** 2).mean():.1f}')
    q = sp_c[m]; print(f'   superpixel: median err {q.err.median():.2f}, rms {q.val.std():.2f}, '
                       f'within-SCA rms {q.groupby("sca").val.std().median():.2f}, '
                       f'within-SCA chi2 {q.assign(z=lambda d: (d.val - d.groupby("sca").val.transform("mean")) / d.err).z.pow(2).mean():.2f}')

def fp_axes(a, title):
    a.set_aspect('equal'); a.set_xlim(-140, 140); a.set_ylim(-100, 70); a.set_xticks([]); a.set_yticks([])
    a.set_title(title, fontsize=10)

def draw_sca(a, vals, cmap, vmin, vmax, labels=None):
    pt, cv = [], []
    for s, v in vals.items():
        cx, cy, _ = LAY[s]; pt.append(Rectangle((-cx - HALF, cy - HALF), 2 * HALF, 2 * HALF)); cv.append(v)
        if labels is not None: a.text(-cx, cy, labels[s], ha='center', va='center', fontsize=7)
    pc = PatchCollection(pt, cmap=cmap, edgecolor='k', lw=.5); pc.set_array(np.array(cv)); pc.set_clim(vmin, vmax)
    a.add_collection(pc); return pc

def draw_sp(a, q, col, cmap, vmin, vmax, G=4):
    pt, cv = [], []
    w = 2 * HALF / G
    for _, r in q.iterrows():
        cx, cy, _ = LAY[int(r.sca)]
        pt.append(Rectangle((-cx - HALF + r.gx * w, cy - HALF + r.gy * w), w, w)); cv.append(r[col])
    pc = PatchCollection(pt, cmap=cmap, edgecolor='none'); pc.set_array(np.array(cv)); pc.set_clim(vmin, vmax); a.add_collection(pc)
    for s in range(1, 19):
        cx, cy, _ = LAY[s]; a.add_patch(Rectangle((-cx - HALF, cy - HALF), 2 * HALF, 2 * HALF, fill=False, lw=.6))
        a.text(-cx - HALF + 1, cy + HALF - 5, str(s), fontsize=6)
    return pc

V = 4
fig, ax = plt.subplots(2, 4, figsize=(22, 9.5))
for i, m in enumerate(('star', 'pixel')):
    s = sca_c[m]
    pc = draw_sca(ax[i, 0], s.val.to_dict(), 'RdBu_r', -V, V, {k: f'{k}\n{v:+.2f}\n±{e:.2f}' for k, v, e in zip(s.index, s.val, s.err)})
    fp_axes(ax[i, 0], f'{m} mode: CRNL per SCA (3 pointings)'); fig.colorbar(pc, ax=ax[i, 0], fraction=.03, label='% per 4.4 dex')
    pc = draw_sca(ax[i, 1], s.err.to_dict(), 'viridis', 0, 1.0, {k: f'{k}\nχ²={c:.1f}' for k, c in zip(s.index, s.chi2)})
    fp_axes(ax[i, 1], f'{m}: error (inflated by √χ² of the 3 pointings)'); fig.colorbar(pc, ax=ax[i, 1], fraction=.03, label='% per 4.4 dex')
    q = sp_c[m]
    pc = draw_sp(ax[i, 2], q, 'val', 'RdBu_r', -V, V); fp_axes(ax[i, 2], f'{m}: 4×4 superpixels (1022 px)')
    fig.colorbar(pc, ax=ax[i, 2], fraction=.03, label='% per 4.4 dex')
    pc = draw_sp(ax[i, 3], q, 'err', 'viridis', 0, 2.0); fp_axes(ax[i, 3], f'{m}: superpixel error')
    fig.colorbar(pc, ax=ax[i, 3], fraction=.03, label='% per 4.4 dex')
fig.suptitle(f'Program 1024 pass 34, F106, LED {tag}: count-rate non-linearity over the WFI focal plane '
             f'(+X left, +Y up; 3-dither pedestal)', fontsize=12)
fig.tight_layout(); fig.savefig(f'{fd}/crnl_focal_plane_maps.png', dpi=110); plt.close(fig)

# ---------- story figure
C = {1: '#1f77b4', 2: '#d62728', 3: '#2ca02c'}
fig, ax = plt.subplots(2, 3, figsize=(19, 11))
a = ax[0, 0]; M = pd.read_csv(smet); O = ['off2-off1', '60:1', '60:2', '300:1', '300:2', '600:1', '600:2', '1200:1', '1200:2', '3000:1', '3000:2', 'off9']
for k, lab, mk in (('peak', 'integer peak (as now)', 'o'), ('global', 'one shift per exposure removed', 's'), ('star', 'per-star shift removed', '^')):
    med = M.groupby('tag')[f'{k}_chi_2'].median().reindex(O); a.plot(range(len(O)), med.values, mk + '-', label=lab)
a.axhline(1, color='k', lw=.8); a.set_xticks(range(len(O))); a.set_xticklabels(O, rotation=40, fontsize=8)
a.set(ylabel='bright-star stack rms / noise (median of 54)', title='(a) difference stamps: a global pointing shift explains the dipoles'); a.legend(fontsize=8); a.grid(alpha=.3)
a = ax[0, 1]; b = np.linspace(-10, 10, 41)
for d, lab, cl in ((uo, 'degree-4 polynomial, 1 pointing', '0.6'), (un, '3-dither 64-px cell map', 'C3')):
    a.hist(d.pixel, b, histtype='step', lw=2, color=cl, label=f'pixel, {lab}: rms {d.pixel.std():.2f}')
    a.hist(d.star, b, histtype='stepfilled', alpha=.25, color=cl, label=f'star, {lab}: rms {d.star.std():.2f}')
a.set(xlabel='joint CRNL (% per 4.4 dex)', ylabel='units (SCA × pointing)', title='(b) pedestal map: the 3-dither map halves the scatter'); a.legend(fontsize=7)
a = ax[0, 2]
for i_, (d, lab, mk) in enumerate(((uo, 'polynomial', 'x'), (un, '3-dither', 'o'))):
    t = d.pivot(index='sca', columns='p', values='star')
    for p in (2, 3): a.scatter(t[1], t[p], marker=mk, color=C[p], s=25, alpha=.5 if i_ == 0 else 1, label=f'p{p} vs p1, {lab}')
a.plot([-8, 8], [-8, 8], 'k:'); a.set(xlim=(-8, 6), ylim=(-8, 6), xlabel='star CRNL at pointing 1', ylabel='same SCA at pointing 2 / 3',
                                     title='(c) same detector, different field'); a.legend(fontsize=7); a.grid(alpha=.3)
a = ax[1, 0]
for d, ls, lab in ((uo, ':', 'polynomial'), (un, '-', '3-dither')):
    lv = pd.DataFrame([dict(counts=c, star=v[0], pixel=v[1]) for L_ in d.levels for c, v in L_.items()])
    med = lv.groupby('counts').median()
    a.plot(med.index, med.star, 'o' + ls, color='C0', label=f'star, {lab}'); a.plot(med.index, med.pixel, 's' + ls, color='C1', label=f'pixel, {lab}')
a.axhline(0, color='k', lw=.8); a.set(xscale='log', xlabel='LED counts', ylabel='per-level CRNL, median of 54 (% per 4.4 dex)',
                                     title='(d) the per-level pattern is not the pedestal'); a.legend(fontsize=8); a.grid(alpha=.3)
a = ax[1, 1]; du = un.star_off2 - un.star_off1
for p in (1, 2, 3): a.scatter(un.off2_pct[un.p == p], du[un.p == p], color=C[p], s=22, label=f'p{p}')
sl = np.polyfit(un.off2_pct, du, 1); xx = np.linspace(un.off2_pct.min(), un.off2_pct.max(), 5); a.plot(xx, np.polyval(sl, xx), 'k--', label=f'{sl[0]:.1f} % per 4.4 dex per %')
a.axhline(0, color='.5', lw=.8); a.axvline(0, color='.5', lw=.8)
a.set(xlabel='lamp-off exp 2 vs 1: bright-star flux (%)', ylabel='CRNL(ref off 2) − CRNL(ref off 1)',
      title=f'(e) the lamp-off pair still limits star mode (r = {np.corrcoef(un.off2_pct, du)[0, 1]:.2f})'); a.legend(fontsize=8); a.grid(alpha=.3)
a = ax[1, 2]; s = sca_c['star']
pc = draw_sca(a, s.val.to_dict(), 'RdBu_r', -V, V, {k: f'{k}\n{v:+.1f}±{e:.1f}' for k, v, e in zip(s.index, s.val, s.err)})
fp_axes(a, '(f) star-mode CRNL per SCA, 3 pointings (% per 4.4 dex)'); fig.colorbar(pc, ax=a, fraction=.03)
fig.suptitle(f'LOLO, program 1024 pass 34, F106 (LED {tag})', fontsize=13)
fig.tight_layout(); fig.savefig(f'{fd}/lolo34_story.png', dpi=110); plt.close(fig)
print('wrote', fd)
