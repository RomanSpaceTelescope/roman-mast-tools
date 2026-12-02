"""Star-flux histograms of the two LOLO fields (program 1024 F106): pass 27 (RA 294.75, Dec +39.69, 145 s) and
pass 34 (RA 69.18, Dec −61.64, 47 s, pointing 1).
- usable stars: roman-lolo lamp-off aperture flux (DN/s, r = 3 px) of the stars it kept (stars.csv, one level),
  per SCA (median over 18 SCAs) and summed over the focal plane
- bright / saturated: roman-phot catalog bs_flag (stars lost to saturation at that exposure time)
- markers: for each LED level, the star flux whose peak pixel equals the lamp pedestal per pixel
  (F = P_pix / peak fraction; peak fraction from the pass 27 stamps), the regime where CRNL shows most
usage: python field_star_hist.py ROOT OUT_PNG"""
import glob, json, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.coordinates import SkyCoord; import astropy.units as u
root, out = sys.argv[1:3]
F = {'pass 27': (f'{root}/lolo27_hybrid_dumo/0102405027001012001_f106', f'{root}/exposures/0102405027001012001_0001_f106', 294.7538, 39.6943, 145.5),
     'pass 34': (f'{root}/lolo34_pedref_no60_dumo/0102406034001002001_f106_p1', f'{root}/exposures/0102406034001002001_0001_f106', 69.1781, -61.6390, 47.4)}
# peak fraction of bright stars (pass 27 stamps)
o = np.arange(-7, 8); yy, xx = np.meshgrid(o, o, indexing='ij'); AP = np.hypot(xx, yy) <= 3; pf = []
for f in glob.glob(f'{root}/lolo27_hybrid_dumo/stamps/*_c600.npz'):
    T = np.load(f)['T']; Fa = T[:, AP].sum(1); k = (Fa > 300) & (Fa < 3000); pf.append(T[k, 7, 7] / Fa[k])
peak = float(np.median(np.concatenate(pf))); print('peak-pixel fraction of the 3 px aperture flux:', round(peak, 3))
e = np.geomspace(1, 2e4, 44); xc = np.sqrt(e[:-1] * e[1:])
res = {}
for name, (run, cat, ra, dec, texp) in F.items():
    per, P = [], {}
    for fj in sorted(glob.glob(f'{run}/sca_*/dumo/fit.json')):
        d = json.load(open(fj)); s = pd.read_csv(fj.rsplit('/', 1)[0] + '/stars.csv')
        lv = max(range(len(d['levels'])), key=lambda i: d['levels'][i]['counts'] == 600)
        t = s[s.level == lv]; per.append(np.histogram(t.flux_off, e)[0])
        for l in d['levels']: P.setdefault(l['counts'], []).append(l['P_median'])
    c = pd.read_csv(glob.glob(f'{cat}/*_point_sources.csv')[0], usecols=['sca', 'bs_flag', 'snr_psf'])
    bs = c.bs_flag.fillna(False).astype(bool).groupby(c.sca).sum()
    g = SkyCoord(ra * u.deg, dec * u.deg).galactic
    per = np.array(per)
    res[name] = dict(per=per, P={k: np.median(v) for k, v in P.items()}, bs=bs.median(), ndet=c.groupby('sca').size().median(),
                     l=g.l.deg, b=g.b.deg, texp=texp, nkept=per.sum(1))
    print(name, f'l={g.l.deg:.1f} b={g.b.deg:.1f}', 'kept stars per SCA (median)', np.median(per.sum(1)),
          'bright/saturated per SCA', bs.median(), 'catalog detections per SCA', c.groupby('sca').size().median())
    for lo, hi in ((10, 100), (100, 1000), (1000, 1e4)):
        k = (xc >= lo) & (xc < hi); print(f'   {lo:g}-{hi:g} DN/s: {np.median(per[:, k].sum(1)):.0f} per SCA')
cols = {'pass 27': '#c0392b', 'pass 34': '#2471a3'}
fig, axs = plt.subplots(1, 2, figsize=(17, 6), gridspec_kw={'width_ratios': [1.6, 1]})
ax = axs[0]
for name, r in res.items():
    md = np.median(r['per'], 0); lo, hi = np.percentile(r['per'], [16, 84], axis=0)
    ax.step(xc, md, where='mid', c=cols[name], lw=2,
            label=f"{name}: l = {r['l']:.0f}°, b = {r['b']:+.0f}°, {r['texp']:.0f} s; {np.median(r['nkept']):.0f} usable stars / SCA")
    ax.fill_between(xc, lo, hi, step='mid', color=cols[name], alpha=.15)
    fmax = xc[np.nonzero(md)[0].max()]
    ax.axvline(fmax, c=cols[name], ls=':', lw=1.2); ax.text(fmax * 1.05, ax.get_ylim()[1] * .02 + 1, f'brightest usable\n({name})', color=cols[name], fontsize=8, rotation=90, va='bottom')
for lvl, ls in ((300, '-'), (600, '--'), (1200, '-.'), (3000, ':')):
    Pp = res['pass 27']['P'].get(lvl, res['pass 34']['P'].get(lvl))   # pass 27 own pedestal; LED 3000 only in pass 34
    if Pp is None: continue
    ax.axvline(Pp / peak, c='k', ls=ls, lw=1,
               label=f'LED {lvl}: pedestal {Pp:.0f} DN/s per pixel = peak pixel of a star with F ≈ {Pp / peak:.0f} DN/s')
top = ax.secondary_xaxis('top', functions=(lambda x: x * peak, lambda y: y / peak))
top.set_xlabel(f"star's peak-pixel rate (DN/s) = {peak:.3f} × F; compare with the pedestal per pixel")
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('lamp-off aperture flux F (DN/s, r = 3 px, F106)')
ax.set_ylabel('stars per SCA per bin (median of 18 SCAs; band 16–84 %)'); ax.legend(fontsize=8, loc='lower left')
ax.set_title('Stars roman-lolo star mode uses (SNR ≥ 10, unsaturated, not flagged), lamp-off image', fontsize=11)
ax = axs[1]; names = list(res)
x = np.arange(3); w = .38
lab = ['10–100 DN/s', '100–1000 DN/s', '1000–10⁴ DN/s']
for i, name in enumerate(names):
    per = res[name]['per']; v = [np.median(per[:, (xc >= lo) & (xc < hi)].sum(1)) for lo, hi in ((10, 100), (100, 1000), (1000, 1e4))]
    b = ax.bar(x + (i - .5) * w, v, w, color=cols[name], label=f"{name} (+{res[name]['bs']:.0f} bright/saturated per SCA)")
    for xi, vi in zip(x + (i - .5) * w, v): ax.text(xi, vi * 1.1, f'{vi:.0f}', ha='center', fontsize=9)
ax.set_yscale('log'); ax.set_xticks(x); ax.set_xticklabels(lab); ax.set_ylabel('usable stars per SCA (median)')
ax.set_title('Per flux decade', fontsize=11); ax.legend(fontsize=8)
fig.suptitle('LOLO star fields, program 1024 F106: pass 27 vs pass 34', fontsize=13); fig.tight_layout(); fig.savefig(out, dpi=125)
