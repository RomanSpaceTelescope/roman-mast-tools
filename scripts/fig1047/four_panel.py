"""2x2 panel of four 1047 cal images: shared axes, one colorbar."""
import sys, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import roman_datamodels as rdm
import matplotlib.patheffects as pe
OUT = [pe.withStroke(linewidth=2, foreground='k', alpha=0.85)]
OUTL = [pe.withStroke(linewidth=4, foreground='k', alpha=0.85)]

plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
KW = dict(foreground='k', alpha=0.85)


def overlays(ax, w, shape, gap=250, L=450):
    """N/E compass (filled heads) and 2' bar, outlined in black."""
    ny = shape[0]
    x0 = 600
    ra, dec = w(x0, 3000)
    vecs = []
    for dra, ddec, t in [(0, 1, 'N'), (1 / np.cos(np.radians(dec)), 0, 'E')]:
        x1, y1 = w.invert(ra + dra / 60, dec + ddec / 60)
        v = np.array([x1 - x0, y1 - 3000]); vecs.append((L * v / np.hypot(*v), t))
    # put the compass so N's gap to the top = E's gap to the left
    (vN, _), (vE, _) = vecs
    x0 = gap - 1.2 * vE[0]
    y0 = ny - gap - 1.2 * vN[1]
    # two passes: all black outlines first, then white arrows on top,
    # so the outlines never cross over the white at the shared base
    from matplotlib.patches import FancyArrow
    for fc, ec, lw, z in [('k', 'k', 2.0, 5), ('w', 'none', 0, 6)]:
        for v, t in vecs:
            ax.add_patch(FancyArrow(x0, y0, v[0], v[1], width=22, head_width=85,
                                    head_length=110, length_includes_head=True,
                                    fc=fc, ec=ec, lw=lw, joinstyle='miter',
                                    alpha=0.85 if fc == 'k' else 1, zorder=z))
    for v, t in vecs:
        dx = -40 if t == 'E' else 0      # nudge E off the arrow tip
        ax.text(x0 + 1.2 * v[0] + dx, y0 + 1.2 * v[1], t, color='w', fontsize=12,
                ha='center', va='center', zorder=7, path_effects=OUT)
    # 2' scale bar (pixel scale from WCS)
    ra, dec = w(600, 3000); r2, d2 = w(700, 3000)
    pscale = np.hypot((r2 - ra) * np.cos(np.radians(dec)), d2 - dec) * 3600 / 100
    Lb = 120 / pscale
    ax.plot([200, 200 + Lb], [250, 250], 'w-', lw=2, path_effects=OUTL)
    ax.text(200 + Lb / 2, 320, "2′", color='w', fontsize=12, ha='center',
            va='bottom', path_effects=OUT)


def dispersion(ax, up, x=3700, L=700, ymid=2000):
    """Vertical arrow along the dispersion axis, pointing to increasing wavelength
    (up for the grism, down for the prism; image y runs up), labelled 'λ'."""
    from matplotlib.patches import FancyArrow
    y0, dy = (ymid - L / 2, L) if up else (ymid + L / 2, -L)
    for fc, ec, lw, z in [('k', 'k', 2.0, 5), ('w', 'none', 0, 6)]:
        ax.add_patch(FancyArrow(x, y0, 0, dy, width=22, head_width=85, head_length=110,
                                length_includes_head=True, fc=fc, ec=ec, lw=lw,
                                joinstyle='miter', alpha=0.85 if fc == 'k' else 1, zorder=z))
    ax.text(x - 90, y0 + dy / 2, 'λ', color='w', fontsize=12, ha='right', va='center',
            zorder=7, path_effects=OUT)


D = 's3-nexus/01047/'
F = [('r0104701001001001001_0002_wfi02_grism', 'WFI02 grism'),
     ('r0104701001001003001_0002_wfi02_f062', 'WFI02 F062'),
     ('r0104701001001006001_0002_wfi02_prism', 'WFI02 prism'),
     ('r0104701001001007001_0002_wfi02_f158', 'WFI02 F158')]
out = sys.argv[1] if len(sys.argv) > 1 else D + 'p1047_four_panel.pdf'
norm = LogNorm(0.3, 150)
fig, axs = plt.subplots(2, 2, figsize=(9, 8.4), sharex=True, sharey=True,
                        gridspec_kw=dict(wspace=0.03, hspace=0.03))
for ax, (stem, lab) in zip(axs.flat, F):
    m = rdm.open(D + 'l2/' + stem + '_cal.asdf')
    im = ax.imshow(np.clip(np.asarray(m.data), 1e-3, None), origin='lower',
                   cmap='gray', norm=norm, interpolation='nearest')
    ax.text(0.97, 0.95, lab, transform=ax.transAxes, ha='right', va='top',
            color='w', fontsize=11, bbox=dict(fc='k', alpha=0.5, lw=0))
    if 'F062' in lab:        # compass + scale bar only in the F062 panel
        overlays(ax, m.meta.wcs, m.data.shape)
    if 'grism' in lab:       # wavelength increases up in the grism, down in the prism
        dispersion(ax, up=True)
    elif 'prism' in lab:
        dispersion(ax, up=False)
    m.close()
for ax in axs[1]: ax.set_xlabel('x (pixels)')
for ax in axs[:, 0]: ax.set_ylabel('y (pixels)')
for ax in axs.flat:
    ax.set_xticks([1000, 2000, 3000, 4000]); ax.set_yticks([1000, 2000, 3000, 4000])
fig.canvas.draw()
top, bot = axs[0, 1].get_position(), axs[1, 1].get_position()
cax = fig.add_axes([top.x1 + 0.015, bot.y0, 0.025, top.y1 - bot.y0])
cb = fig.colorbar(im, cax=cax, extend='both', extendfrac=0.025)
cb.set_label('DN/s')
fig.savefig(out, bbox_inches='tight', dpi=500)
fig.savefig(out.replace('.pdf', '.png'), bbox_inches='tight', dpi=500)
print('wrote', out)
