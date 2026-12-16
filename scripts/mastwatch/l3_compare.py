"""Render one group's L3 picture with the 3 improvements switched on one by one.
usage: l3_compare.py GROUP_ID FILTER OUTDIR   (run from the repo root, state in mast-watch/)"""
import json, os, sys
import roman_mast_watch as w
import roman_mast as rm
from astroquery.mast import MastMissions

gid, filt, outdir = sys.argv[1:4]
state = json.load(open('mast-watch/state.json'))
g = next(x for x in w.group_visits(state['visits']) if x['id'] == gid)
os.makedirs(outdir, exist_ok=True)
m = MastMissions(mission='roman')
tiles = w.order_tiles(w.query_coadd_tiles(m, g['visit_ids']), g['visit_ids'])
tiles = [t for t in tiles if t['filter'] == filt]
variants = [('0_current', dict(AVG=False, MATCH=False, PER=0)),
            ('1_average', dict(AVG=True, MATCH=False, PER=0)),
            ('2_average_match', dict(AVG=True, MATCH=True, PER=0)),
            ('3_average_match_thin', dict(AVG=True, MATCH=True, PER=2))]
for name, o in variants:
    w.L3_AVERAGE, w.L3_MATCH = o['AVG'], o['MATCH']
    ft = w.select_tiles(w.thin_tiles(tiles, g, o['PER']), g['visit_ids'], 400)
    imgs = w.fetch_previews(ft, 'mast-watch/cache/l3', size='thumb')
    n, left = w.plot_l3(g, filt, ft, imgs, f'{outdir}/{name}.png')
    print(name, len(ft), 'tiles', n, 'pasted', left, 'left out', flush=True)
