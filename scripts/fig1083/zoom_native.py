"""roman-zoom of the 1083 Orion colour image rendered at full resolution with the GigaViewer-matched
settings (orion1083_match_gigaviewer.json + star-core fill + unsharp mask 22", amount 1).
The picture = the 16 band files full_NN.npy from native_rgb.py fullband (top-down rows of the native
55301 x 57824 grid). The source object gives roman_zoom.export the native WCS (RA/Dec readout, Aladin layer)
and the SCA outlines of the F158 mosaic.
usage: zoom_native.py [--formats html,tiff] [--dest DIR] [--name NAME]"""
import sys, os, json, argparse, numpy as np
sys.path.insert(0, '/home/mrizzo/roman-mast-tools')
import roman_zoom as rz
from roman_mosaic import MosaicProducts
D = '/home/mrizzo/roman-mast-tools/s3-nexus/01083/mosaics_clean'

class NativeRGBSource:
    bands = 3
    def __init__(self, band_dir, json_path, ntasks=16):
        self.parts = [np.load(f'{band_dir}/full_{i:02d}.npy', mmap_mode='r') for i in range(ntasks)][::-1]  # top band first
        self.starts = np.cumsum([0] + [p.shape[0] for p in self.parts])
        self.mp = MosaicProducts(f'{D}/filter_F158_n24'); g = self.mp.grid
        self.height, self.width = int(self.starts[-1]), self.parts[0].shape[1]
        assert (self.width, self.height) == (g.nx, g.ny), (self.width, self.height, g.nx, g.ny)
        self.wcs = g.wcs; self.name = 'orion1083_gigaviewer_native'; self.out_dir = D
        self.scheme_raw = json.load(open(json_path))
        self.title = ('PID 1083 Orion  |  F062 F106 F146 F158 F213, 24 exposures each\n'
                      'colour: orion1083_match_gigaviewer.json (fit to the GigaViewer composite), '
                      'saturated-core fill, unsharp mask 22" x1.0, rendered per native pixel\n'
                      f'{self.width}x{self.height} px at 0.11"/px, zoom to full resolution')
    def read(self, r0, r1):
        out = np.empty((r1 - r0, self.width, 3), np.uint8); r = r0
        while r < r1:
            k = int(np.searchsorted(self.starts, r, side='right') - 1); a = r - self.starts[k]
            b = min(r1, self.starts[k + 1]) - self.starts[k]
            out[r - r0:r - r0 + (b - a)] = self.parts[k][a:b]; r += b - a
        bg = np.all(out == 0, -1); out[bg] = rz.BG            # blank = roman-zoom background
        return out
    def colorbar(self): return None
    def to_grid(self): return 0, self.height
    def outlines(self):
        x0, y1 = self.to_grid()
        return {sca: ([x - x0 + 0.5 for x in xs], [y1 - 0.5 - y for y in ys]) for sca, (xs, ys) in sorted(self.mp.footprint.items())}
    def tiff_meta(self): return {'pixel_clarity': self.scheme_raw, 'display': 'core fill + unsharp 22" x1.0'}

ap = argparse.ArgumentParser(); ap.add_argument('--formats', default='html'); ap.add_argument('--dest', default=None)
ap.add_argument('--band-dir', default=f'{D}/native_rgb'); ap.add_argument('--json', default='/home/mrizzo/roman-mast-tools/notes/figures/orion1083/orion1083_match_gigaviewer.json')
ap.add_argument('--quality', type=int, default=90); ap.add_argument('--workers', type=int, default=8); ap.add_argument('--overlay-px', type=int, default=4096)
a = ap.parse_args()
src = NativeRGBSource(a.band_dir, a.json)
out = rz.export(src, formats=rz.parse_formats(a.formats), quality=a.quality, workers=a.workers, tool='scripts/fig1083/zoom_native.py',
                work_dir=rz.default_work_dir(), dest=a.dest or D, overlay_px=a.overlay_px)
json.dump(src.scheme_raw, open(f'{a.dest or D}/{src.name}_pixel_clarity_color.json', 'w'), indent=1)
print(out)
