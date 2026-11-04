# M13 (1055) light curves: how the background is handled (read-only review, 2026-10-30)

Sources: notebooks/m13_timeseries_next_steps.md, notebooks/m13_allsca_plan.md, notebooks/m13_lc_tools.py,
s3-nexus/01055/analysis/m13_work/sca02/{lc.py,dia.py,dia_lc.py,decontam.py}.

- Master list: CrowdPhot on the x4 drizzle (local bkg_box ~100 drz px), saturated-star wings fitted + subtracted first.
- Aperture path (lc.py): raw sums r 1.5/2.5 on (data+dumo)*area, NO annulus; per exposure raw_ij = z_j T_i + c_j
  (zeropoint + additive sky offset, robust alternating line fits over clean stars); F = S_i + (L_ij - T_i).
- DIA path (dia.py/dia_lc.py): leave-one-out median of the 9 other exposures at the same pointing, per 512-px tile
  I = zR + c on pixels, PSF fit of the difference at fixed positions, then per-tile residual a F + b on constant stars.
- decontam.py: variable neighbours' changes removed from apertures.
