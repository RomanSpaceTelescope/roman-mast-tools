#!/usr/bin/env python
"""Stack the per-SCA 1-D spectra of smp20_product.py (median on a common grid) + labelled plot. Usage: smp20_stack.py PRODDIR OUTSTEM"""
import sys, glob, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
sys.argv = sys.argv[:1] + sys.argv[1:]; pdir, stem = sys.argv[1:3]
exec(open('scripts/gdps/smp20_product.py').read().split('def gauss')[0].split('LINES =')[0].replace('"""', '#', 2)) if False else None
LINES = [('Paδ', 1.00521), ('HeI', 1.08333), ('Paγ', 1.09411), ('HeI', 1.19700), ('HeI', 1.25300), ('Paβ', 1.28216), ('HeI', 1.29720), ('Br22', 1.5088), ('Br21', 1.5137), ('Br20', 1.5196), ('Br19', 1.5265), ('Br18', 1.5346), ('Br17', 1.5439), ('Br16', 1.5561), ('Br15', 1.5705), ('Br14', 1.5885), ('Br13', 1.6114), ('Br12', 1.6416), ('Br11', 1.6811), ('HeI', 1.70069), ('Br10', 1.7367), ('Brε', 1.8181), ('HeI', 1.8691), ('Paα', 1.87561)]
g = np.arange(0.98, 1.92, 0.001); st = []
for f in sorted(glob.glob(pdir + '/prod_sca*_spec.csv')):
    d = np.genfromtxt(f, delimiter=',', names=True); k = np.isfinite(d['flux_DN_s_per_row']); st.append(np.interp(g, d['wavelength_um'][k], d['flux_DN_s_per_row'][k], left=np.nan, right=np.nan))
st = np.array(st); med = np.nanmedian(st, 0); mad = 1.4826 * np.nanmedian(np.abs(st - med), 0)
np.savetxt(stem + '.csv', np.c_[g, med, mad, np.sum(np.isfinite(st), 0)], delimiter=',', header='wavelength_um,median_flux_DN_s_per_row,mad,n_sca', fmt='%.5f')
fig, ax = plt.subplots(figsize=(13, 4.5)); ax.fill_between(g, med - mad, med + mad, color='0.8', lw=0); ax.plot(g, med, 'k', lw=0.9)
top = np.nanpercentile(med, 97) * 1.5; ax.set_ylim(0, top); ax.set_xlim(0.98, 1.92)
for nm, w0 in LINES: ax.plot([w0, w0], [top * .78, top * .9], 'r', lw=.8); ax.text(w0, top * .74, nm, color='r', rotation=90, ha='center', va='top', fontsize=6.5)
ax.set_xlabel('Wavelength [µm]'); ax.set_ylabel('Counts [DN/s per row] (±4 px box)'); ax.set_title(f'SMC SMP 20: median of {len(st)} SCAs (grey: MAD between SCAs), program 1014 grism, raw GDPS model')
fig.savefig(stem + '.png', dpi=130, bbox_inches='tight'); print(len(st), 'SCAs stacked')
