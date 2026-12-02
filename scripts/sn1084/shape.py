"""Shape numbers from a 21x21 difference stamp (used by events.py, calibrated in the note §5).
elong = sqrt(l_max/l_min) of the flux-weighted second moments of the positive part inside r<=5 px
        (PSF ~1.0-1.3; diffraction spikes / satellite trails >> 1.5)
sharp = peak pixel / sum of the positive 3x3 core (PSF ~0.2-0.35 for this undersampled mosaic;
        a cosmic ray / hot pixel left in one exposure ~> 0.5)"""
import numpy as np
yy, xx = np.mgrid[-10:11, -10:11]; RR = np.hypot(xx, yy) <= 5


def shape(D):
    D = np.nan_to_num(np.asarray(D, float))
    q = np.where(RR, np.clip(D, 0, None), 0); s = q.sum()
    if s <= 0:
        return np.nan, np.nan
    mx, my = (q * xx).sum() / s, (q * yy).sum() / s
    cxx = (q * (xx - mx) ** 2).sum() / s; cyy = (q * (yy - my) ** 2).sum() / s; cxy = (q * (xx - mx) * (yy - my)).sum() / s
    t = np.sqrt(((cxx - cyy) / 2) ** 2 + cxy ** 2); l1, l2 = (cxx + cyy) / 2 + t, (cxx + cyy) / 2 - t
    core = np.clip(D[9:12, 9:12], 0, None)
    return float(np.sqrt(l1 / max(l2, 1e-6))), float(D[10, 10] / max(core.sum(), 1e-30))
