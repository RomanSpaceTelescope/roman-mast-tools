"""fit2.py json -> Pixel Clarity colour file (version 2, with tabulated curve)."""
import sys, json, numpy as np
f = json.load(open(sys.argv[1])); out = sys.argv[2]
HUE = {'F062': 240, 'F106': 200, 'F146': 120, 'F158': 60, 'F213': 0}
labels = {'F062': 'filter_F062_n36', 'F106': 'filter_F106_n18', 'F146': 'filter_F146_n18', 'F158': 'filter_F158_n18', 'F213': 'filter_F213_n18'}
chans = []
for k, flt in enumerate(f['filters']):
    a = f['a'][k]; x = np.linspace(0, 1, 1024); curve = np.log10(a * x + 1) / np.log10(a)
    chans.append(dict(color=flt, hue=HUE[flt], mix=[round(m[k], 5) for m in f['M']], filter=flt,
        lo=f['lo'][k], hi=f['hi'][k], limits='user',
        stretch=dict(name='log', formula=f'log10({a:.6g}*x + 1) / log10({a:.6g})', exp=a),
        contrast=1.0, bias=0.5, invert=False,
        inputs=[dict(file=labels[flt] + '_hips', array=f'{labels[flt]} {flt}', gain=1, offset=0)],
        curve=[round(float(c), 5) for c in curve]))
d = {'format': 'pixel-clarity-color', 'version': 2, 'generator': 'scripts/hips_match/to_pixclarity.py (fit to GigaViewer NGC 1316 composite)',
     'view': 'mosaic', 'channels': chans, 'requireAll': True}
if f.get('sat', 1) != 1: d['look'] = dict(saturation=f['sat'], floor=f['floor'])
json.dump(d, open(out, 'w'), indent=1)
