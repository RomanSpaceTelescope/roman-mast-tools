import numpy as np
LUMA = np.array([0.2126, 0.7152, 0.0722])
def look(c, sat, floor):
    """Pixel Clarity look (as roman_pixclarity.apply_look, on floats in [0,1])."""
    Yl = c @ LUMA; t = np.clip((Yl - floor) / 0.15, 0, 1); sv = 1 + (sat - 1) * t*t*(3 - 2*t)
    d = sv[:, None] * (c - Yl[:, None])
    with np.errstate(divide='ignore', invalid='ignore'):
        room = np.where(d > 0, (1 - Yl[:, None]) / d, np.where(d < 0, -Yl[:, None] / d, np.inf))
    k = np.minimum(1, room.min(1))[:, None]; return np.clip(Yl[:, None] + k * d, 0, 1)
