"""Money plot: F213 L-flat star scatter for the flux variants (values from the fit logs)."""
import sys, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
rows = [('L4 PSF\n(93 exp)', 28.8, 22.7), ('L4 aper04\n(93 exp)', 21.0, 12.6),
        ('roman-phot\nPSF (flux_corrected)', 24.4, 20.6), ('roman-phot\nPSF + dumo', 24.2, 20.4),
        ('roman-phot\naper', 14.8, 9.3), ('roman-phot\naper + dumo', 13.7, 7.3)]
fig, ax = plt.subplots(figsize=(10, 4.8)); x = range(len(rows))
ax.bar([i - .2 for i in x], [r[1] for r in rows], .4, color='0.72', label='before L-flat')
ax.bar([i + .2 for i in x], [r[2] for r in rows], .4, color='C0', label='after L-flat (deg 4)')
for i, r in enumerate(rows): ax.text(i + .2, r[2] + .4, f'{r[2]:.1f}', ha='center', fontsize=9)
ax.axvline(1.5, color='k', lw=.6, ls=':')
ax.set_xticks(list(x)); ax.set_xticklabels([r[0] for r in rows], fontsize=8)
ax.set_ylabel('robust star scatter (mmag)'); ax.legend(frameon=False)
ax.set_title('1006 F213: which flux sets the repeat-scatter floor? (roman-phot: 53 tight-grid exposures)')
fig.tight_layout(); fig.savefig(sys.argv[1], dpi=130)
