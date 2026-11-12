import json, sys, os, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
outdir = sys.argv[2]; os.makedirs(outdir, exist_ok=True); n = [0]
def show(*a, **k):
    n[0] += 1; plt.savefig(f'{outdir}/fig{n[0]:02d}.png', dpi=70); plt.close('all')
plt.show = show
os.chdir('/home/mrizzo/roman-mast-tools/notebooks')
g = {}
for c in json.load(open(sys.argv[1]))['cells']:
    if c['cell_type'] == 'code':
        exec(''.join(c['source']), g)
