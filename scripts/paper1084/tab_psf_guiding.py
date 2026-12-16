"""Paper table: ePSF size/shape and guiding NEA per 1084 plan and filter.
Input: per-exposure CSV of scripts/epochs1084/epsf_per_epoch.py. usage: python tab_psf_guiding.py EXPOSURES_CSV OUT_TEX"""
import sys, numpy as np, pandas as pd
x = pd.read_csv(sys.argv[1]); x = x[x.plan != 14]          # plan 14 is not in the release used in the paper
x['date'] = pd.to_datetime(x.t).dt.strftime('%m-%d')
SCALE = 0.11                                                 # arcsec / native px (nominal WFI)
q = lambda s, p: np.nanpercentile(s, p)
rows = []
F = ['F087', 'F106', 'F129', 'F158', 'F184']
for (pl, f), g in sorted(x.groupby(['plan', 'filter']), key=lambda k: (k[0][0], F.index(k[0][1]))):
    med = x[x['filter'] == f].ee50.median()
    rows.append(f"{pl:02d} & {g.date.min()} & {f} & {len(g)} & "
                f"{g.ee50.median()*SCALE*1e3:.0f} & {100*(g.ee50.median()/med-1):+.1f} & {100*g.ee50.std()/g.ee50.median():.1f} & "
                f"{g.ee80.median()*SCALE*1e3:.0f} & {100*g.ellip.median():.1f} & "
                f"{g.nea.median():.1f} & {q(g.nea, 90):.1f} & {g.n_psf.median():.0f} & {g.bkg.median():.3f} \\\\")
tex = r"""\begin{deluxetable*}{cclrrrrrrrrrr}
\tablecaption{PSF and guiding per plan and filter. \label{tab:psfguide}}
\tablehead{\colhead{Plan} & \colhead{Date} & \colhead{Filter} & \colhead{$N_{\rm exp}$} &
 \colhead{$r_{50}$} & \colhead{$\Delta r_{50}$} & \colhead{$\sigma(r_{50})$} & \colhead{$r_{80}$} & \colhead{$e$} &
 \colhead{NEA} & \colhead{NEA$_{90}$} & \colhead{$N_\star$} & \colhead{Sky} \\
 & (2026) & & & \colhead{(mas)} & \colhead{(\%)} & \colhead{(\%)} & \colhead{(mas)} & \colhead{(\%)} & \colhead{(mas)} & \colhead{(mas)} & & \colhead{(MJy\,sr$^{-1}$)}}
\startdata
""" + "\n".join(rows) + r"""
\enddata
\tablecomments{Per exposure, $r_{50}$, $r_{80}$ (radii enclosing 50\% and 80\% of the light) and the ellipticity $e$ are medians over the
SCAs of the empirical PSF built from each SCA's own stars (SCAs with $\geq 10$ stars), converted at 0.11\arcsec\,px$^{-1}$; the table gives the median
over the plan's exposures. $\Delta r_{50}$: relative to the filter's median over all plans; $\sigma(r_{50})$: exposure-to-exposure scatter within
the plan. NEA: rms of the FGS pointing error over the exposure (both axes in quadrature), median and 90th percentile over the plan's exposures. $N_\star$: usable PSF stars on a typical SCA (median over SCAs and exposures); each SCA PSF uses the brightest 100 of them. Sky: median background level.}
\end{deluxetable*}
"""
open(sys.argv[2], 'w').write(tex); print(tex)
