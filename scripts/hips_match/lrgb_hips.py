"""LRGB colour HiPS: brightness from the fitted (grey) Pixel Clarity file, colour from the
sky-subtracted per-filter fluxes.
  L      = luminance of the fitted file's render (the stretch that matches the pro image)
  colour = sum_k w_k (x_k - sky_k) hue_k, w_k balanced so bright compact pixels are white,
           normalised to unit mean, saturation S, faded to grey where L is near black
  out    = L * colour, shrunk toward grey where a channel would exceed 1
usage: lrgb_hips.py FIT.json SCATTER.npz SKYDIR OUT_HIPS HIPS_ROOT [--sat S] [--workers N]
 SKYDIR holds sky_<F>_deg2.json (their (0,0) coefficient = sky level kept by skysub_hips.py)"""
import sys, json, colorsys, argparse, numpy as np
sys.path.insert(0, '/home/mrizzo/roman-mast-tools')
import roman_pixclarity as pc, roman_hips as rh
ap = argparse.ArgumentParser(); ap.add_argument('fit'); ap.add_argument('npz'); ap.add_argument('skydir')
ap.add_argument('out'); ap.add_argument('root'); ap.add_argument('--sat', type=float, default=1.0)
ap.add_argument('--workers', type=int, default=16); A = ap.parse_args()
S = pc.ColorScheme.load(A.fit); fl = [c.filter for c in S.channels]; n = len(fl)
sky = np.array([json.load(open(f'{A.skydir}/sky_{f}_deg2.json'))['coef'][0] for f in fl])
order = np.argsort([int(f[1:]) for f in fl]); H = np.zeros((n, 3))
for rank, k in enumerate(order): H[k] = colorsys.hsv_to_rgb(np.linspace(240, 0, n)[rank] / 360, 1, 1)
z = np.load(A.npz); F = np.stack([z[f] for f in fl], 1) - sky; F = F[np.isfinite(F).all(1)]
tot = F.sum(1); sel = (tot > np.percentile(tot, 99.5)) & (tot < np.percentile(tot, 99.95)) & (F > 0).all(1)
ref = np.median(F[sel] / F[sel].mean(1, keepdims=True), 0); W = 1 / ref      # each filter equal on bright pixels
M = W[:, None] * H; M /= M[np.ones(n, bool)].sum(0)                            # white: equal fluxes -> equal R,G,B
print('filters', fl, 'sky', sky.round(4), 'bright-pixel flux ratios', ref.round(3))
class LRGB(pc.ColorScheme):
    def render(self, pixels):
        rgb, ok = S.render(pixels); L = (rgb / 255.0).mean(-1)
        x = np.stack([np.where(np.isfinite(p[0]), p[0], s) - s for p, s in zip(pixels, sky)], -1)
        c = np.clip(x, 0, None) @ M; m = c.mean(-1, keepdims=True)
        with np.errstate(all='ignore'): col = np.where(m > 0, c / m, 1.0)
        t = np.clip((L - 0.04) / 0.12, 0, 1)[..., None]
        col = 1 + A.sat * t * (col - 1)
        out = L[..., None] * col
        k = np.minimum(1, np.where(out.max(-1) > 1, (1 - L) / np.maximum(out.max(-1) - L, 1e-9), 1))[..., None]
        out = L[..., None] + k * (out - L[..., None])
        return np.floor(255 * np.clip(out, 0, 1) + .5).astype(np.uint8), ok
sch = LRGB.__new__(LRGB); sch.__dict__.update(S.__dict__)
roots = pc.match_inputs(S, rh._hips_candidates([A.root], rebuild=False, order=None, width=512, quality=90, workers=A.workers))
print(rh.export_color(sch, roots, out_dir=A.out, workers=A.workers))
