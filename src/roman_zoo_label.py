#!/usr/bin/env python
"""roman-zoo-label: mark zoo objects in a web page and feed the marks back to roman-phot.

roman-phot writes `zoo/{exp_label}_zoo.html` next to the zoo PNGs: one
self-contained page (stamps inline) with three tabs,

  extended   the extended sources (what the zoo PNGs show)
  screened   extended detections that roman-phot's screens (Fix F/G) moved
             to the artifact table or flagged (edge, multi, fragment, on_spike)
  points     point sources closest to the extended cut (largest ext_score)
             and the ones Fix F turned back into points (size_locus, pair)

Click a stamp to mark it `artifact` (not a real sky object), `star`,
`galaxy` or `unsure`. Marks are kept in the browser (localStorage) and
saved with "Download labels" as `{exp_label}_zoo_labels.csv`; under
`roman-zoo-label serve ROOT` they are written next to the page as you click.
Each row carries the object's position and the classifier's own numbers
(ext_score, concentration, ...), so the labels need nothing else to learn from.

Back into roman-phot, two ways (both opt-in):

  roman-phot ... --zoo-labels LABELS     the labelled objects themselves:
        every detection within 0.3" of a labelled position gets that class
        (galaxy -> extended, star -> point, artifact -> artifact with
        psf_flag 'user_label'), in any later exposure of the field.
  roman-zoo-label train LABELS -o M.json  then  roman-phot ... --class-model M.json
        a logistic regression on the classifier's numbers (galaxy vs not),
        trained on the labelled extended sources, with a cross-validated
        report; extended rows it scores below the threshold get ext_flag
        'model_doubt' (kept, shown on the Screened tab), or with
        --class-model-action remove go to the artifact table (psf_flag
        'class_model').

`train` also reports which --psf-ext-nsigma / --conc-ext-nsigma would have
sorted the labelled stars and galaxies best, the two existing knobs of the
star/galaxy split.

Subcommands: serve, collect, train. See docs/reference/program-tools.md.
"""
from __future__ import annotations

import argparse
import base64
import csv
import datetime
import glob
import html
import io
import json
import os
import sys
from functools import lru_cache

import numpy as np

import roman_cmdlog

LABELS = ('galaxy', 'star', 'artifact', 'unsure')
# The classifier's own numbers (roman_pointext_demo), all PSF-relative or
# dimensionless. SNR is recorded (snr_est) but not a model input: which
# objects get labelled depends on brightness (stars and bright galaxies on
# top, artifacts faint), so the model would learn the selection.
FEATURES = ('ext_score', 'ext_sig_size', 'ext_sig_conc', 'concentration', 'ellipticity',
            'compactness', 'top2_frac', 'win_big_excess')
LABEL_MATCH_ARCSEC = 0.3
PIX_ARCSEC = 0.11           # WFI plate scale, for the SIMBAD search radius
# Right-click on a stamp asks SIMBAD's TAP service (answers file:// pages too).
SIMBAD_TAP = 'https://simbad.cds.unistra.fr/simbad/sim-tap/sync'
# Rows the screens moved out of the extended class, or kept but hid from the
# zoo; and the ones --class-model / --zoo-labels moved, so they can be checked.
SCREEN_PSF_FLAGS = ('star_fan', 'streak', 'masked_border', 'no_core', 'spike_ray',
                    'class_model', 'user_label')
SCREEN_EXT_FLAGS = ('edge', 'multi', 'fragment', 'on_spike', 'model_doubt')
# Fix F: extended rows turned back into points.
POINT_PSF_FLAGS = ('size_locus', 'pair')
CSV_COLS = ('exp_label', 'table', 'sca', 'x', 'y', 'ra', 'dec', 'mag', 'snr_est', 'class',
            'ext_flag', 'psf_flag', 'label', 'labelled_at') + FEATURES


def _log(msg):
    print(f'[roman_zoo_label] {msg}', file=sys.stderr)


def _col(tbl, name, default=np.nan, dtype=float):
    if tbl is not None and name in tbl.colnames:
        v = np.asarray(tbl[name])
        if dtype is float:
            return np.array([_float(x) for x in v], float) if v.dtype.kind in 'OUS' else v.astype(float)
        return v.astype(str)
    return np.full(0 if tbl is None else len(tbl), default, dtype=object if dtype is str else float)


def _float(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


def feature_matrix(tbl):
    """(n, len(FEATURES)) float array from an astropy Table; missing -> NaN."""
    out = np.full((len(tbl), len(FEATURES)), np.nan)
    for j, f in enumerate(FEATURES):
        if f in tbl.colnames:
            out[:, j] = _col(tbl, f)
    return out


# ---------------------------------------------------------------------------
# The page (written by roman-phot)
# ---------------------------------------------------------------------------

def _magma_table():
    """matplotlib magma for the page's SVG colour filter: three strings (R,
    G, B) of 256 values in 0-1 (feComponentTransfer tableValues)."""
    import matplotlib
    lut = matplotlib.colormaps['magma'](np.linspace(0, 1, 256))[:, :3]
    return [' '.join(f'{v:.4f}' for v in lut[:, c]) for c in range(3)]


def _png_b64(v):
    """0-1 tile (origin lower) -> base64 8-bit grayscale PNG (origin upper).
    The page colours it with magma (an SVG filter): a palette in every
    stamp would make the PNG ~1.8x bigger."""
    from PIL import Image
    im = Image.fromarray(np.ascontiguousarray((np.nan_to_num(v[::-1], nan=0) * 255)
                                              .clip(0, 255).astype(np.uint8)), mode='L')
    buf = io.BytesIO()
    im.save(buf, format='PNG', optimize=True)
    return base64.b64encode(buf.getvalue()).decode('ascii')


def _rows(tbl, table, sca, img, sel, order, limit, tile, a_pix=None):
    from roman_phot import zoo_cut, zoo_stretch
    if tbl is None or len(tbl) == 0:
        return []
    xcol = 'x' if 'x' in tbl.colnames else 'x_centroid'
    ycol = 'y' if 'y' in tbl.colnames else 'y_centroid'
    x, y = _col(tbl, xcol), _col(tbl, ycol)
    mag = _col(tbl, 'mag_ab')
    ra, dec = _col(tbl, 'ra'), _col(tbl, 'dec')
    cls, ef, pf = (_col(tbl, c, '', str) for c in ('class', 'ext_flag', 'psf_flag'))
    snr = _col(tbl, 'snr_est')
    feats = feature_matrix(tbl)
    idx = np.flatnonzero(sel & np.isfinite(x) & np.isfinite(y))
    idx = idx[np.argsort(order[idx], kind='stable')][:limit] if limit else idx
    out = []
    for i in idx:
        cut = zoo_cut(img, x[i], y[i], a_pix[i] if a_pix is not None else np.nan, tile=tile)
        if cut is None:
            continue
        im, scale, peak = cut
        out.append(dict(t=table, sca=int(sca), x=round(float(x[i]), 2), y=round(float(y[i]), 2),
                        w=int(round(tile / scale)),
                        ra=_num(ra[i], 7), dec=_num(dec[i], 7), mag=_num(mag[i], 3),
                        snr=_num(snr[i], 1),
                        cls=str(cls[i]), ef=str(ef[i]), pf=str(pf[i]),
                        f=[_num(v, 4) for v in feats[i]],
                        png=_png_b64(zoo_stretch(im, peak))))
    return out


def _num(v, nd):
    v = float(v)
    return round(v, nd) if np.isfinite(v) else None


def zoo_tiles(results, *, max_extended=0, max_screened=400, max_points=400, tile=64):
    """Stamps + catalog numbers for the zoo page, from roman-phot's per-SCA
    results (full_image + the tables). Returns {tab: [row dict, ...]};
    each tab is sorted over the whole exposure (brightest / most
    galaxy-like first). Caps (0 = all): `max_extended` on the Extended tab
    (default all), `max_screened` on the artifact-table rows of the
    Screened tab (the extended rows hidden by an ext_flag are all shown),
    `max_points` on the Borderline points tab."""
    from roman_phot import _extract_morph
    tabs = {'extended': [], 'screened': [], 'points': []}
    keyed = {k: [] for k in (*tabs, 'screened_art')}
    for r in results:
        img = r.get('full_image')
        if img is None:
            continue
        sca = r['sca']
        ext, art, pts = r.get('ext_table'), r.get('artifact_table'), r.get('point_table')
        if ext is not None and len(ext):
            morph = _extract_morph(ext)
            a = morph[0] if morph is not None else np.full(len(ext), np.nan)
            ef = _col(ext, 'ext_flag', '', str)
            hidden = np.isin(ef, SCREEN_EXT_FLAGS)
            mag = _col(ext, 'mag_ab')
            m = np.where(np.isfinite(mag), mag, np.inf)
            for tab, sel in (('extended', ~hidden), ('screened', hidden)):
                for row in _rows(ext, 'extended', sca, img, sel, m, 0, tile, a):
                    keyed[tab].append((row['mag'] if row['mag'] is not None else np.inf, row))
        if art is not None and len(art):
            pf = _col(art, 'psf_flag', '', str)
            snr = _col(art, 'snr_est')
            for row in _rows(art, 'artifact', sca, img, np.isin(pf, SCREEN_PSF_FLAGS),
                             -np.nan_to_num(snr, nan=-np.inf), max_screened, tile):
                # No Kron mag in the artifact table: sort among the screened
                # rows by a pseudo-magnitude 30 - 2.5 log10 SNR.
                keyed['screened_art'].append((30 - 2.5 * np.log10(max(row['snr'] or 1, 1)), row))
        if pts is not None and len(pts):
            pf = _col(pts, 'psf_flag', '', str)
            score = _col(pts, 'ext_score')
            snr = _col(pts, 'snr_est')
            snr = np.where(np.isfinite(snr), snr, _col(pts, 'snr'))
            sel = np.isin(pf, POINT_PSF_FLAGS) | (np.isfinite(score) & (snr >= 10))
            # Fix-F demotions first, then the largest ext_score.
            key = np.where(np.isin(pf, POINT_PSF_FLAGS), -np.inf, -np.nan_to_num(score, nan=-np.inf))
            for row in _rows(pts, 'point', sca, img, sel, key, max_points, tile):
                sc = row['f'][FEATURES.index('ext_score')]
                k = -np.inf if row['pf'] in POINT_PSF_FLAGS else (-sc if sc is not None else np.inf)
                keyed['points'].append((k, row))
    def first(kr, lim):
        kr = sorted(kr, key=lambda k: k[0])
        return kr[:lim] if lim else kr
    keyed['screened'] += first(keyed.pop('screened_art'), max_screened)
    for tab, lim in (('extended', max_extended), ('screened', 0), ('points', max_points)):
        tabs[tab] = [r for _, r in first(keyed[tab], lim)]
    return tabs


_TAB_INFO = {
    'extended': ('Extended', 'artifact',
                 "Every extended source of the exposure, brightest first (rows with an ext_flag "
                 "the zoo hides are on Screened out). Click the ones that are not galaxies."),
    'screened': ('Screened out', 'galaxy',
                 'Extended detections that the screens moved to the artifact table '
                 '(psf_flag), or hid from the zoo (ext_flag), and the rows --class-model doubted '
                 '(model_doubt) or removed (class_model) or --zoo-labels made artifacts '
                 '(user_label). Click the real galaxies.'),
    'points': ('Borderline points', 'galaxy',
               'Point sources that Fix F turned back into points (size_locus, pair), then the '
               'ones closest to the extended cut (largest ext_score, SNR >= 10). Click the galaxies.'),
}


def write_zoo_html(tabs, out_path, *, exp_label, title=None, version='', quiet=False):
    """Write the self-contained labelling page. `tabs` from zoo_tiles.
    Written row by row: with every extended source a page can hold tens of
    thousands of stamps (~5 kB each), so the JSON is never built whole."""
    def dump(o):
        return json.dumps(o, separators=(',', ':'), allow_nan=False).replace('</', '<\\/')
    data = dict(exp_label=exp_label, title=title or exp_label, version=version,
                created=datetime.date.today().isoformat(), features=list(FEATURES),
                csv_cols=list(CSV_COLS), labels=list(LABELS), pix_arcsec=PIX_ARCSEC,
                simbad_tap=SIMBAD_TAP)
    rgb = _magma_table()
    head, tail = _HTML.split('__DATA__')
    tmp = out_path + '.tmp'
    with open(tmp, 'w', encoding='utf-8') as fh:
        fh.write(head.replace('__TITLE__', html.escape(data['title']))
                     .replace('__MAGMA_R__', rgb[0]).replace('__MAGMA_G__', rgb[1])
                     .replace('__MAGMA_B__', rgb[2]))
        fh.write(dump(data)[:-1] + ',"tabs":{')
        for j, (k, rows) in enumerate(tabs.items()):
            info = dict(name=_TAB_INFO[k][0], mode=_TAB_INFO[k][1], hint=_TAB_INFO[k][2])
            fh.write((',' if j else '') + dump(k) + ':' + dump(info)[:-1] + ',"rows":[')
            for i, r in enumerate(rows):
                fh.write((',' if i else '') + dump(r))
            fh.write(']}')
        fh.write('}}')
        fh.write(tail)
    os.replace(tmp, out_path)
    if not quiet:
        n = {k: len(v) for k, v in tabs.items()}
        print(f'[roman_phot] zoo labelling page ({n["extended"]} extended, {n["screened"]} '
              f'screened, {n["points"]} points) -> {out_path}', file=sys.stderr)
    return out_path


_HTML = r'''<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<title>__TITLE__ — zoo labels</title>
<style>
body{margin:0;background:#111;color:#ddd;font:13px/1.4 system-ui,sans-serif}
header{position:sticky;top:0;z-index:2;background:#1b1b1b;border-bottom:1px solid #333;padding:8px 12px}
h1{font-size:15px;margin:0 0 6px 0;font-weight:600}
.row{display:flex;flex-wrap:wrap;gap:6px;align-items:center;margin:4px 0}
button,select{background:#2a2a2a;color:#ddd;border:1px solid #444;border-radius:4px;padding:3px 9px;font:inherit;cursor:pointer}
button.on{background:#ddd;color:#111;border-color:#ddd}
.mode-artifact.on{background:#e5534b;border-color:#e5534b;color:#fff}
.mode-star.on{background:#39c5cf;border-color:#39c5cf;color:#111}
.mode-galaxy.on{background:#57ab5a;border-color:#57ab5a;color:#111}
.mode-unsure.on{background:#d4a72c;border-color:#d4a72c;color:#111}
.hint{color:#999;max-width:1100px}
#status{color:#999;margin-left:8px}
main{display:flex;flex-wrap:wrap;gap:4px;padding:10px 12px}
.tile{position:relative;width:96px;cursor:pointer;border:2px solid #222;border-radius:3px;background:#000}
.tile img{display:block;width:96px;height:96px;image-rendering:pixelated;filter:url(#magma)}
.tile .cap{position:absolute;left:2px;bottom:1px;font:10px monospace;color:#fff;text-shadow:0 0 2px #000}
.tile .flag{position:absolute;right:2px;top:1px;font:9px monospace;color:#bbb;text-shadow:0 0 2px #000}
.tile .lab{position:absolute;left:2px;top:1px;font:bold 12px monospace;text-shadow:0 0 2px #000}
.tile.artifact{border-color:#e5534b}.tile.artifact .lab{color:#e5534b}
.tile.star{border-color:#39c5cf}.tile.star .lab{color:#39c5cf}
.tile.galaxy{border-color:#57ab5a}.tile.galaxy .lab{color:#57ab5a}
.tile.unsure{border-color:#d4a72c}.tile.unsure .lab{color:#d4a72c}
#more{padding:6px 12px 30px;color:#999}
#what{position:fixed;z-index:4;display:none;background:#1b1b1bf4;border:1px solid #555;border-radius:4px;padding:7px 10px;max-width:560px;box-shadow:0 2px 12px #000}
#what .pos{font:11px monospace;white-space:pre;color:#bbb;margin-right:18px}
#what .x{position:absolute;right:6px;top:2px;cursor:pointer;color:#999}
#what table{border-collapse:collapse;margin-top:4px}
#what td{padding:1px 8px 1px 0;vertical-align:top}#what td.num{text-align:right;font:11px monospace;white-space:nowrap}
#what .links{margin-top:6px;display:flex;gap:12px}
#what a{color:#6cb6ff}
#info{position:fixed;right:10px;bottom:10px;background:#1b1b1bee;border:1px solid #444;border-radius:4px;padding:6px 9px;font:11px monospace;white-space:pre;display:none;z-index:3}
</style></head><body>
<svg width="0" height="0" style="position:absolute"><filter id="magma" color-interpolation-filters="sRGB">
<feComponentTransfer><feFuncR type="table" tableValues="__MAGMA_R__"/><feFuncG type="table" tableValues="__MAGMA_G__"/>
<feFuncB type="table" tableValues="__MAGMA_B__"/></feComponentTransfer></filter></svg>
<header>
<h1 id="title"></h1>
<div class="row" id="tabs"></div>
<div class="row hint" id="hint"></div>
<div class="row">Click marks as:<span id="modes"></span>
 <span style="margin-left:14px">Show</span>
 <select id="show"><option value="all">all</option><option value="unl">unlabelled</option><option value="lab">labelled</option></select>
 <button id="save" title="Save the labels of every tab as a CSV">Download labels (CSV)</button>
 <button id="loadbtn" title="Merge a labels CSV saved earlier">Load labels…</button>
 <input type="file" id="file" accept=".csv" hidden>
 <button id="clear" title="Forget every label on this page">Clear all</button>
 <span id="status"></span></div>
<div class="row hint">Keys: 1 artifact (not a real sky object) · 2 star · 3 galaxy · 4 unsure · 0 erase.
 Clicking a stamp with the label it already has removes it. Stamps: native detector orientation, asinh stretch, label = SCA and AB mag.
 Right-click a stamp: what SIMBAD knows there, links to SIMBAD / NED / Aladin Lite.</div>
</header>
<main id="grid"></main>
<div id="more"></div>
<div id="info"></div>
<div id="what"></div>
<script>const ZOO = __DATA__;</script>
<script>
(function(){
const MODES=[['artifact','1 Artifact'],['star','2 Star'],['galaxy','3 Galaxy'],['unsure','4 Unsure'],['','0 Erase']];
const LETTER={artifact:'A',star:'S',galaxy:'G',unsure:'?'};
const KEY='roman-zoo-labels:'+ZOO.exp_label;
let labels={};      // id -> {label, at}
let tab=Object.keys(ZOO.tabs).find(k=>ZOO.tabs[k].rows.length)||'extended';
let mode=ZOO.tabs[tab].mode, server=false, timer=null;
const $=id=>document.getElementById(id);
const rid=r=>r.t+':'+r.sca+':'+r.x.toFixed(1)+':'+r.y.toFixed(1);
const ROWS={}; for(const k in ZOO.tabs) for(const r of ZOO.tabs[k].rows) ROWS[rid(r)]=r;
try{labels=JSON.parse(localStorage.getItem(KEY)||'{}')}catch(e){labels={}}
$('title').textContent=ZOO.title+'  —  zoo labels  (roman-phot '+ZOO.version+', '+ZOO.created+')';

function csv(){
  const lines=[ZOO.csv_cols.join(',')];
  for(const id in labels){const r=ROWS[id], L=labels[id]; if(!r||!L.label) continue;
    const v={exp_label:ZOO.exp_label,table:r.t,sca:r.sca,x:r.x,y:r.y,ra:r.ra,dec:r.dec,mag:r.mag,snr_est:r.snr,
      'class':r.cls,ext_flag:r.ef,psf_flag:r.pf,label:L.label,labelled_at:L.at};
    ZOO.features.forEach((f,j)=>v[f]=r.f[j]);
    lines.push(ZOO.csv_cols.map(c=>v[c]===null||v[c]===undefined?'':String(v[c])).join(','));}
  return lines.join('\n')+'\n';
}
function persist(){
  localStorage.setItem(KEY,JSON.stringify(labels));
  const n=Object.values(labels).filter(l=>l.label).length;
  if(!server){$('status').textContent=n+' labelled · kept in this browser; Download to save a file';return;}
  clearTimeout(timer); $('status').textContent=n+' labelled · saving…';
  timer=setTimeout(()=>fetch('/api/labels?page='+encodeURIComponent(location.pathname),
      {method:'POST',headers:{'Content-Type':'text/csv'},body:csv()})
    .then(r=>r.ok?r.text():Promise.reject(r.status))
    .then(p=>$('status').textContent=n+' labelled · saved to '+p)
    .catch(e=>$('status').textContent=n+' labelled · SAVE FAILED ('+e+'), use Download'),400);
}
function merge(text){
  const ln=text.trim().split(/\r?\n/), h=ln.shift().split(',');
  const ix=c=>h.indexOf(c); let n=0;
  for(const l of ln){const v=l.split(',');
    if(v[ix('exp_label')]!==ZOO.exp_label) continue;
    const id=v[ix('table')]+':'+v[ix('sca')]+':'+(+v[ix('x')]).toFixed(1)+':'+(+v[ix('y')]).toFixed(1);
    if(!ROWS[id]) continue;
    const at=v[ix('labelled_at')]||'';
    if(!labels[id]||(labels[id].at||'')<=at){labels[id]={label:v[ix('label')],at:at};n++;}}
  return n;
}
function tabs(){
  const el=$('tabs'); el.innerHTML='';
  for(const k in ZOO.tabs){const t=ZOO.tabs[k], b=document.createElement('button');
    const nl=t.rows.filter(r=>(labels[rid(r)]||{}).label).length;
    b.textContent=t.name+' ('+t.rows.length+(nl?', '+nl+' labelled':'')+')';
    b.className=k===tab?'on':''; b.onclick=()=>{tab=k;mode=ZOO.tabs[k].mode;render()}; el.appendChild(b);}
  $('hint').textContent=ZOO.tabs[tab].hint;
  const m=$('modes'); m.innerHTML='';
  for(const [k,txt] of MODES){const b=document.createElement('button');
    b.textContent=txt; b.className='mode-'+(k||'erase')+(k===mode?' on':''); b.onclick=()=>{mode=k;tabs()}; m.appendChild(b);}
}
function paint(div,r){
  const L=(labels[rid(r)]||{}).label||''; div.className='tile '+L;
  div.querySelector('.lab').textContent=LETTER[L]||'';
}
function info(r){
  const lines=[r.t+'  SCA '+r.sca+'  x '+r.x+'  y '+r.y,'ra '+r.ra+'  dec '+r.dec,
    'mag '+r.mag+'  snr '+r.snr+'  class '+r.cls+(r.pf?'  psf_flag '+r.pf:'')+(r.ef?'  ext_flag '+r.ef:'')];
  ZOO.features.forEach((f,j)=>lines.push(f.padEnd(15)+(r.f[j]===null?'—':r.f[j])));
  return lines.join('\n');
}
// Tiles are added CHUNK at a time as the page scrolls down: a tab can hold
// every extended source of the exposure (tens of thousands of stamps).
const CHUNK=500; let pending=[], nshown=0;
function render(){
  tabs(); $('grid').innerHTML=''; const show=$('show').value;
  pending=ZOO.tabs[tab].rows.filter(r=>{const has=!!(labels[rid(r)]||{}).label;
    return !((show==='unl'&&has)||(show==='lab'&&!has));});
  nshown=0; fill();
}
function fill(){
  const g=$('grid'), more=$('more');
  while(pending.length&&more.getBoundingClientRect().top<innerHeight+2000){
    for(const r of pending.splice(0,CHUNK)) g.appendChild(tile(r));
    nshown=g.childElementCount;}
  more.textContent=pending.length?'Showing '+nshown+' of '+(nshown+pending.length)+' stamps; scroll down for more.':
    (nshown?nshown+' stamps.':'No stamps.');
}
addEventListener('scroll',fill,{passive:true}); addEventListener('resize',fill);
function tile(r){
    const d=document.createElement('div');
    d.innerHTML='<img alt="" src="data:image/png;base64,'+r.png+'"><span class="lab"></span>'+
      '<span class="cap">'+String(r.sca).padStart(2,'0')+(r.mag!==null?' '+r.mag.toFixed(1):'')+'</span>'+
      '<span class="flag">'+(r.pf||r.ef||'')+'</span>';
    paint(d,r);
    d.onclick=()=>{const id=rid(r), cur=(labels[id]||{}).label||'';
      const nxt=(mode===''||cur===mode)?'':mode;
      labels[id]={label:nxt,at:new Date().toISOString()}; paint(d,r); persist(); tabs();};
    d.onmouseenter=()=>{$('info').textContent=info(r);$('info').style.display='block'};
    d.onmouseleave=()=>{$('info').style.display='none'};
    d.oncontextmenu=e=>{e.preventDefault(); what(r,e.clientX,e.clientY);};
    return d;
}

// "What is this?" (right-click): SIMBAD objects at the stamp's centre (TAP,
// nearest first; radius a quarter of the stamp width, at least 2"; if
// nothing, once more 5x wider up to 1'), links to SIMBAD / NED / Aladin Lite.
const enc=encodeURIComponent;
const esc=t=>String(t).replace(/[&<>"]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[c]));
const fmtArcsec=a=>a>=60?(a/60).toPrecision(3)+'′':a.toPrecision(a<10?2:3)+'″';
const radec=(ra,dec)=>ra.toFixed(6)+' '+(dec>=0?'+':'')+dec.toFixed(6);
function sexa(v,hours){const s=v<0?'-':(hours?'':'+'); v=Math.abs(hours?v/15:v);
  const d=Math.floor(v), m=Math.floor((v-d)*60), x=((v-d)*60-m)*60;
  return s+String(d).padStart(2,'0')+':'+String(m).padStart(2,'0')+':'+x.toFixed(hours?3:2).padStart(hours?6:5,'0');}
const ext=(url,text)=>'<a target="_blank" rel="noopener" href="'+url+'">'+text+' &#8599;</a>';
let simbadAbort=null;
function simbadNear(ra,dec,r){
  if(simbadAbort) simbadAbort.abort(); simbadAbort=new AbortController();
  const c=ra.toFixed(7)+', '+dec.toFixed(7), pt="POINT('ICRS', "+c+")";
  const q='SELECT TOP 10 b.main_id, b.otype, d.description, f.G, f.J, f.H, '+
    "DISTANCE(POINT('ICRS', b.ra, b.dec), "+pt+') * 3600 AS sep '+
    'FROM basic AS b LEFT JOIN otypedef AS d ON b.otype = d.otype LEFT JOIN allfluxes AS f ON f.oidref = b.oid '+
    "WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', "+c+', '+(r/3600).toPrecision(6)+')) = 1 ORDER BY sep';
  return fetch(ZOO.simbad_tap+'?request=doQuery&lang=adql&format=json&query='+enc(q),{signal:simbadAbort.signal})
    .then(res=>{if(!res.ok) throw new Error('HTTP '+res.status); return res.json();})
    .then(j=>{const k=j.metadata.map(m=>m.name); return j.data.map(row=>Object.fromEntries(k.map((n,i)=>[n,row[i]])));});
}
function simbadTable(rows){
  return '<table>'+rows.map(o=>{
    const mags=['G','J','H'].filter(b=>o[b]!==null).map(b=>b+' '+o[b].toFixed(1)).join(' ');
    return '<tr><td>'+ext('https://simbad.cds.unistra.fr/simbad/sim-id?Ident='+enc(o.main_id),esc(o.main_id.replace(/\s+/g,' ')))+
      '</td><td>'+esc(o.description||o.otype||'')+'</td><td class="num">'+fmtArcsec(o.sep)+'</td><td class="num">'+mags+'</td></tr>';
  }).join('')+'</table>';
}
function what(r,cx,cy){
  const box=$('what');
  if(r.ra===null||r.dec===null){box.innerHTML='<span class="x">✕</span>No sky position for this object.';}
  else{
    const ra=r.ra, dec=r.dec, w=(r.w||32)*ZOO.pix_arcsec;
    const rad=Math.max(2,w/4), rad2=Math.min(5*rad,60);
    const simbad=rr=>'https://simbad.cds.unistra.fr/simbad/sim-coo?Coord='+enc(radec(ra,dec))+
      '&CooFrame=ICRS&CooEpoch=2000&CooEqui=2000&Radius='+rr.toFixed(2)+'&Radius.unit=arcsec&submit=submit+query';
    const ned='https://ned.ipac.caltech.edu/conesearch?search_type=Near%20Position%20Search&in_csys=Equatorial'+
      '&in_equinox=J2000&ra='+ra.toFixed(6)+'d&dec='+dec.toFixed(6)+'d&radius='+(Math.max(rad,6)/60).toPrecision(3)+
      '&Z_CONSTRAINT=Unconstrained';
    const aladin='https://aladin.cds.unistra.fr/AladinLite/?target='+enc(radec(ra,dec))+
      '&fov='+Math.max(4*w/3600,1/60).toPrecision(3)+'&survey='+enc('CDS/P/DSS2/color');
    box.innerHTML='<span class="x" title="Close (Esc)">✕</span><div class="pos">'+
      esc(r.t+'  SCA '+r.sca+'  x '+r.x+'  y '+r.y+(r.mag!==null?'  mag '+r.mag:''))+'\n'+
      sexa(ra,true)+'  '+sexa(dec,false)+'\n'+radec(ra,dec)+'</div>'+
      '<div class="res">SIMBAD within '+fmtArcsec(rad)+': asking…</div>'+
      '<div class="links">'+ext(simbad(rad2),'SIMBAD')+ext(ned,'NED')+ext(aladin,'Aladin Lite')+'</div>';
    const res=box.querySelector('.res');
    const show=(rows,rr,none)=>{res.innerHTML=rows.length?none+'SIMBAD within '+fmtArcsec(rr)+
      (rows.length===10?', 10 nearest:':':')+simbadTable(rows):'Nothing in SIMBAD within '+fmtArcsec(rr)+'.'; place();};
    simbadNear(ra,dec,rad).then(rows=>{
      if(rows.length||rad2===rad) return show(rows,rad,'');
      res.textContent='Nothing in SIMBAD within '+fmtArcsec(rad)+'; asking within '+fmtArcsec(rad2)+'…';
      return simbadNear(ra,dec,rad2).then(rows2=>show(rows2,rad2,'Nothing within '+fmtArcsec(rad)+'. '));
    }).catch(e=>{if(e.name!=='AbortError') res.textContent='SIMBAD did not answer ('+e.message+'); offline?';});
  }
  box.querySelector('.x').onclick=()=>{box.style.display='none'};
  box.style.display='block';
  function place(){   // next to the cursor, inside the window
    const b=box.getBoundingClientRect();
    box.style.left=Math.max(4,Math.min(cx+8,innerWidth-b.width-8))+'px';
    box.style.top=Math.max(4,Math.min(cy+8,innerHeight-b.height-8))+'px';}
  place();
}
document.addEventListener('mousedown',e=>{if(!$('what').contains(e.target)) $('what').style.display='none';});
document.addEventListener('keydown',e=>{if(e.target.tagName==='INPUT') return;
  if(e.key==='Escape'){$('what').style.display='none';return;}
  const k={'1':'artifact','2':'star','3':'galaxy','4':'unsure','0':''}[e.key];
  if(k!==undefined){mode=k;tabs();}});
$('show').onchange=render;
$('save').onclick=()=>{const a=document.createElement('a');
  a.href=URL.createObjectURL(new Blob([csv()],{type:'text/csv'}));
  a.download=ZOO.exp_label+'_zoo_labels.csv'; a.click();};
$('loadbtn').onclick=()=>$('file').click();
$('file').onchange=e=>{const f=e.target.files[0]; if(!f) return;
  f.text().then(t=>{const n=merge(t); persist(); render(); $('status').textContent+=' · loaded '+n;});};
$('clear').onclick=()=>{if(confirm('Forget every label on this page?')){
  for(const id in labels) labels[id]={label:'',at:new Date().toISOString()}; persist(); render();}};
render(); persist();
if(location.protocol.startsWith('http'))
  fetch('/api/labels?page='+encodeURIComponent(location.pathname))
    .then(r=>{if(r.status===404||r.ok){server=true;} return r.ok?r.text():'';})
    .then(t=>{if(t) merge(t); render(); persist();}).catch(()=>{});
})();
</script></body></html>
'''


# ---------------------------------------------------------------------------
# Label files
# ---------------------------------------------------------------------------

def find_label_files(paths):
    """Label CSVs from files and folders (searched recursively for
    *zoo_labels*.csv, which also catches browser renames like '(1)')."""
    out = []
    for p in paths:
        if os.path.isdir(p):
            out += sorted(glob.glob(os.path.join(p, '**', '*zoo_labels*.csv'), recursive=True))
        elif os.path.exists(p):
            out.append(p)
        else:
            raise FileNotFoundError(p)
    return out


def read_labels(paths):
    """Rows (dicts) from every label file, the newest label per object
    (exp_label, table, sca, x, y to 0.1 px), erased and unknown labels dropped."""
    best = {}
    for fn in find_label_files(paths):
        with open(fn, newline='') as fh:
            for row in csv.DictReader(fh):
                try:
                    key = (row['exp_label'], row['table'], int(row['sca']),
                           round(float(row['x']), 1), round(float(row['y']), 1))
                except (KeyError, ValueError):
                    continue
                if key not in best or (best[key].get('labelled_at') or '') <= (row.get('labelled_at') or ''):
                    best[key] = row
    return [r for r in best.values() if r.get('label') in LABELS]


def write_labels(rows, path):
    with open(path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(CSV_COLS), extrasaction='ignore')
        w.writeheader()
        for r in rows:
            w.writerow(r)


# ---------------------------------------------------------------------------
# Model: logistic regression, galaxy vs not, on FEATURES
# ---------------------------------------------------------------------------

def _fit_logistic(X, y, w, lam=1.0):
    from scipy.optimize import minimize
    n, d = X.shape
    A = np.hstack([X, np.ones((n, 1))])

    def f(beta):
        z = A @ beta
        # log(1 + e^z) - y z, stable
        loss = np.sum(w * (np.logaddexp(0, z) - y * z)) + 0.5 * lam * beta[:-1] @ beta[:-1]
        p = 1 / (1 + np.exp(-z))
        g = A.T @ (w * (p - y))
        g[:-1] += lam * beta[:-1]
        return loss, g
    res = minimize(f, np.zeros(d + 1), jac=True, method='L-BFGS-B')
    return res.x[:-1], float(res.x[-1])


def _prepare(X, stats=None):
    if stats is None:
        med = np.nanmedian(np.where(np.isfinite(X), X, np.nan), axis=0)
        med = np.where(np.isfinite(med), med, 0.0)
        Xi = np.where(np.isfinite(X), X, med)
        mu, sd = Xi.mean(0), Xi.std(0)
        sd = np.where(sd > 0, sd, 1.0)
        stats = dict(median=med, mean=mu, std=sd)
    Xi = np.where(np.isfinite(X), X, stats['median'])
    return (Xi - stats['mean']) / stats['std'], stats


def fit_model(X, y, lam=1.0):
    """Class-balanced L2 logistic regression; returns the model dict."""
    Z, st = _prepare(X)
    w = np.where(y == 1, 0.5 / max(y.mean(), 1e-9), 0.5 / max(1 - y.mean(), 1e-9))
    coef, b = _fit_logistic(Z, y.astype(float), w, lam)
    return dict(features=list(FEATURES), median=st['median'].tolist(), mean=st['mean'].tolist(),
                std=st['std'].tolist(), coef=coef.tolist(), intercept=b, lam=lam, threshold=0.5)


def p_galaxy(model, X):
    """P(galaxy) for rows of X (columns in model['features'] order)."""
    st = {k: np.asarray(model[k], float) for k in ('median', 'mean', 'std')}
    Z, _ = _prepare(X, st)
    return 1 / (1 + np.exp(-(Z @ np.asarray(model['coef'], float) + model['intercept'])))


def _folds(y, k, seed=144):
    rng = np.random.default_rng(seed)
    fold = np.empty(len(y), int)
    for c in (0, 1):
        idx = rng.permutation(np.flatnonzero(y == c))
        fold[idx] = np.arange(len(idx)) % k
    return fold


def _rates(pred, y):
    tp, tn = int(((pred == 1) & (y == 1)).sum()), int(((pred == 0) & (y == 0)).sum())
    ng, nn = int((y == 1).sum()), int((y == 0).sum())
    rg, rn = tp / ng if ng else np.nan, tn / nn if nn else np.nan
    return dict(galaxy_kept=rg, not_galaxy_removed=rn, balanced_accuracy=np.nanmean([rg, rn]))


def threshold_sweep(rows):
    """For the labelled stars and galaxies with both significances: which
    (--psf-ext-nsigma, --conc-ext-nsigma) calls them best. Extended =
    ext_sig_size > p or ext_sig_conc > c, as roman_pointext_demo's two tests
    (its guards and the later screens are not modelled)."""
    s = np.array([_float(r.get('ext_sig_size')) for r in rows])
    c = np.array([_float(r.get('ext_sig_conc')) for r in rows])
    lab = np.array([r['label'] for r in rows])
    # Rows a later step decided (Fix F/G screens, bright-star zones, the
    # sharpness tests) don't move with these two knobs: leave them out.
    pf = np.array([r.get('psf_flag') or '' for r in rows])
    keep = (np.isin(lab, ('star', 'galaxy')) & (np.isfinite(s) | np.isfinite(c))
            & np.isin(pf, ('', 'unmeasured')) & np.isin([r.get('table') for r in rows],
                                                        ('point', 'extended')))
    if (lab[keep] == 'star').sum() < 3 or (lab[keep] == 'galaxy').sum() < 3:
        return None
    s, c, y = np.nan_to_num(s[keep], nan=-np.inf), np.nan_to_num(c[keep], nan=-np.inf), (lab[keep] == 'galaxy').astype(int)
    grid = []
    for p in np.arange(1.0, 6.01, 0.5):
        for q in np.arange(1.0, 8.01, 0.5):
            r = _rates(((s > p) | (c > q)).astype(int), y)
            grid.append(dict(psf_ext_nsigma=float(p), conc_ext_nsigma=float(q), **r))
    cur = next(g for g in grid if g['psf_ext_nsigma'] == 2.0 and g['conc_ext_nsigma'] == 3.0)
    best = max(grid, key=lambda g: (round(g['balanced_accuracy'], 6),
                                    -abs(g['psf_ext_nsigma'] - 2) - abs(g['conc_ext_nsigma'] - 3)))
    return dict(n_star=int((y == 0).sum()), n_galaxy=int(y.sum()), current=cur, best=best, grid=grid)


MIN_PER_CLASS = 10


def train(rows, *, lam=1.0, k=5):
    """Fit the model on the labelled rows of the extended table (unsure
    dropped): the population --class-model acts on. Labels on points and
    artifacts still count in the as-run comparison and the cut sweep, not
    in the model: their numbers come from rows the classifier already
    rejected, and a model trained on them removes faint galaxies (1062
    test, issue #144). Returns (model, per-row predictions dict, report).
    """
    rows = [r for r in rows if r['label'] in ('galaxy', 'star', 'artifact')]
    y_all = np.array([r['label'] == 'galaxy' for r in rows], int)
    current = np.array([r.get('class') == 'extended' for r in rows], int)
    ext = [r for r in rows if r.get('table') == 'extended']
    y = np.array([r['label'] == 'galaxy' for r in ext], int)
    if y.sum() < MIN_PER_CLASS or (1 - y).sum() < MIN_PER_CLASS:
        raise ValueError(
            f'the model learns from labelled extended sources (the rows it acts on) and needs '
            f'at least {MIN_PER_CLASS} galaxies and {MIN_PER_CLASS} non-galaxies among them; '
            f'have {int(y.sum())} and {int((1 - y).sum())} (of {len(rows)} labels). Label '
            f'more stamps on the Extended tab, over the whole magnitude range.')
    X = np.array([[_float(r.get(f)) for f in FEATURES] for r in ext], float)
    model = fit_model(X, y, lam)
    p_in = p_galaxy(model, X)
    p_cv = np.full(len(y), np.nan)
    kk = min(k, int(y.sum()), int((1 - y).sum()))
    fold = _folds(y, kk)
    for f in range(kk):
        tr = fold != f
        p_cv[~tr] = p_galaxy(fit_model(X[tr], y[tr], lam), X[~tr])
    snr = np.array([_float(r.get('snr_est')) for r in ext])
    snr_min = float(np.nanmin(snr)) if np.isfinite(snr).any() else None
    report = dict(
        n_labels=len(rows), n_galaxy=int(y_all.sum()), n_not_galaxy=int((1 - y_all).sum()),
        by_label={l: int(sum(r['label'] == l for r in rows)) for l in ('galaxy', 'star', 'artifact')},
        n_model=len(ext), n_model_galaxy=int(y.sum()), n_model_not_galaxy=int((1 - y).sum()),
        snr_min=snr_min,
        exposures=sorted({r['exp_label'] for r in rows}),
        filters=sorted({r['exp_label'].rsplit('_', 1)[-1].upper() for r in rows}),
        roman_phot_now=_rates(current, y_all), model_cv=_rates((p_cv >= 0.5).astype(int), y),
        model_in_sample=_rates((p_in >= 0.5).astype(int), y), cv_folds=kk,
        # Cross-validated trade-off for train --threshold.
        thresholds={t: _rates((p_cv >= t).astype(int), y) for t in (0.1, 0.2, 0.3, 0.5, 0.7)},
        sweep=threshold_sweep(rows))
    model.update(n_galaxy=report['n_model_galaxy'], n_not_galaxy=report['n_model_not_galaxy'],
                 snr_min=snr_min, filters=report['filters'], exposures=report['exposures'],
                 cv=report['model_cv'], created=datetime.datetime.now().isoformat(timespec='seconds'))
    return model, dict(p_in=p_in, p_cv=p_cv, y=y, X=X, rows=ext), report


def _fmt_rates(r):
    if not r:
        return 'n/a'
    pc = lambda v: f'{v:.0%}' if np.isfinite(v) else 'n/a (none labelled)'
    return (f"galaxies kept {pc(r['galaxy_kept'])}, non-galaxies removed "
            f"{pc(r['not_galaxy_removed'])}, balanced accuracy {pc(r['balanced_accuracy'])}")


def format_report(model, rep):
    L = [f"{rep['n_labels']} labels: {rep['by_label']} from {len(rep['exposures'])} exposure(s), "
         f"filters {', '.join(rep['filters'])}",
         f"  roman-phot as run (extended = galaxy), all labels: {_fmt_rates(rep['roman_phot_now'])}",
         f"  model on the {rep['n_model']} labelled extended sources ({rep['n_model_galaxy']} galaxies, "
         f"{rep['n_model_not_galaxy']} not), the rows --class-model acts on:",
         f"    {rep['cv_folds']}-fold cross-validated: {_fmt_rates(rep['model_cv'])}",
         f"    on its own training labels: {_fmt_rates(rep['model_in_sample'])}",
         f"    acts only on rows with snr_est >= {rep['snr_min']:.1f} (the faintest labelled one)"
         if rep.get('snr_min') is not None else
         "    WARNING: labels carry no snr_est (page from before issue #144): no SNR limit",
         "    --threshold   galaxies kept   non-galaxies removed  (cross-validated)"]
    for t, r in rep['thresholds'].items():
        L.append(f"    {t:9.1f}   {r['galaxy_kept']:13.0%}   {r['not_galaxy_removed']:20.0%}"
                 + ('   <- this model' if abs(t - model['threshold']) < 1e-9 else ''))
    L.append('  weights (standardized features; + = more galaxy-like):')
    for f, c in sorted(zip(model['features'], model['coef']), key=lambda fc: -abs(fc[1])):
        L.append(f'    {f:15s} {c:+.2f}')
    sw = rep.get('sweep')
    if sw:
        cu, be = sw['current'], sw['best']
        L.append(f"  star/galaxy cut on {sw['n_star']} labelled stars + {sw['n_galaxy']} galaxies:")
        L.append(f"    now (--psf-ext-nsigma 2 --conc-ext-nsigma 3): {_fmt_rates(cu)}")
        L.append(f"    best (--psf-ext-nsigma {be['psf_ext_nsigma']:g} --conc-ext-nsigma "
                 f"{be['conc_ext_nsigma']:g}): {_fmt_rates(be)}")
    else:
        L.append('  star/galaxy cut: needs >= 3 labelled stars and 3 galaxies that the cut itself '
                 'decided (ext_sig_* values, no psf_flag from a later screen)')
    return '\n'.join(L)


def plot_training(pred, rep, model, out_png):
    import matplotlib
    import matplotlib.pyplot as plt
    y, p = pred['y'], pred['p_cv']
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    ax = axes[0]
    bins = np.linspace(0, 1, 21)
    ax.hist(p[y == 1], bins, histtype='step', lw=2, color='#57ab5a', label=f'galaxy ({int(y.sum())})')
    ax.hist(p[y == 0], bins, histtype='step', lw=2, color='#e5534b',
            label=f'not galaxy ({int((1 - y).sum())})')
    ax.axvline(model['threshold'], color='0.4', ls='--', lw=1)
    ax.set_xlabel('P(galaxy), cross-validated')
    ax.set_ylabel('labelled objects')
    ax.legend(frameon=False)
    ax = axes[1]
    js, jc = FEATURES.index('ext_sig_size'), FEATURES.index('ext_sig_conc')
    X = pred['X']
    lab = np.where(y == 1, 'galaxy', 'not galaxy')
    for name, col in (('not galaxy', '#e5534b'), ('galaxy', '#57ab5a')):
        k = lab == name
        ax.scatter(np.clip(X[k, js], -10, 40), np.clip(X[k, jc], -10, 40), s=14, color=col,
                   alpha=0.8, label=name, edgecolors='none')
    ax.axvline(2, color='0.4', ls='--', lw=1)
    ax.axhline(3, color='0.4', ls='--', lw=1)
    ax.set_xlabel('ext_sig_size (σ wider than the PSF)')
    ax.set_ylabel('ext_sig_conc (σ below the stellar locus)')
    ax.set_title('dashed: the current cut (2σ, 3σ); later screens not shown', fontsize=9)
    ax.legend(frameon=False)
    t = model['threshold']
    fig.suptitle(f"zoo labels, model at --threshold {t:g}, cross-validated: "
                 f"{_fmt_rates(rep['thresholds'][t])}", fontsize=9)
    fig.tight_layout()
    fig.savefig(out_png, dpi=120)
    plt.close(fig)


def save_model(model, pred, rep, path, *, threshold=0.5):
    """Write the model JSON at `path` plus, next to it, {base}_report.txt /
    .json / .png and {base}_labels.csv (every training label with its
    in-sample and cross-validated P(galaxy)). Returns the report text."""
    model['threshold'] = threshold
    rep['thresholds'].setdefault(threshold, _rates((pred['p_cv'] >= threshold).astype(int),
                                                   pred['y']))
    tmp = path + '.tmp'
    with open(tmp, 'w') as fh:
        json.dump(model, fh, indent=1)
    os.replace(tmp, path)
    load_model.cache_clear()
    base = os.path.splitext(path)[0]
    text = format_report(model, rep)
    with open(base + '_report.txt', 'w') as fh:
        fh.write(text + '\n')
    with open(base + '_report.json', 'w') as fh:
        json.dump(rep, fh, indent=1, default=float)
    with open(base + '_labels.csv', 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(list(CSV_COLS) + ['p_galaxy', 'p_galaxy_cv'])
        for r, pi, pc in zip(pred['rows'], pred['p_in'], pred['p_cv']):
            w.writerow([r.get(c, '') for c in CSV_COLS] + [f'{pi:.4f}', f'{pc:.4f}'])
    plot_training(pred, rep, model, base + '_report.png')
    return text


# ---------------------------------------------------------------------------
# roman-phot side: apply labels / model to the classified table
# ---------------------------------------------------------------------------

@lru_cache(maxsize=8)
def _labels_cached(paths):
    rows = read_labels(list(paths))
    ra = np.array([_float(r.get('ra')) for r in rows])
    dec = np.array([_float(r.get('dec')) for r in rows])
    lab = np.array([r['label'] for r in rows], dtype='U8')
    ok = np.isfinite(ra) & np.isfinite(dec) & (lab != 'unsure')
    return ra[ok], dec[ok], lab[ok]


@lru_cache(maxsize=8)
def load_model(path):
    with open(path) as fh:
        m = json.load(fh)
    if list(m.get('features', [])) != list(FEATURES):
        raise ValueError(f'{path}: model features {m.get("features")} != {list(FEATURES)}')
    return m


def apply_feedback(merged, wcs_hdr, *, label_paths=(), model_path=None, model_action='flag',
                   match_arcsec=LABEL_MATCH_ARCSEC, filter_name=None):
    """Re-class rows of roman_pointext_demo's classified table in place.

    1. Labels (sky match within `match_arcsec`, nearest label): galaxy ->
       'extended', star -> 'point', artifact -> 'artifact' (psf_flag
       'user_label'). Needs the SCA's WCS.
    2. Model: remaining 'extended' rows with P(galaxy) < threshold and
       snr_est at least the faintest training label's get ext_flag
       'model_doubt' (model_action 'flag': they stay extended) or become
       'artifact' with psf_flag 'class_model' ('remove'). Every row gets
       p_galaxy.

    Adds class_source ('' / 'label' / 'model'). Returns counts
    {galaxy, star, artifact, model}.
    """
    n = len(merged)
    counts = dict(galaxy=0, star=0, artifact=0, model=0)
    cls = np.asarray(merged['class']).astype('U16')
    pf = (np.asarray(merged['psf_flag']).astype('U16') if 'psf_flag' in merged.colnames
          else np.full(n, '', 'U16'))
    src = np.full(n, '', 'U8')
    if label_paths and n:
        lra, ldec, llab = _labels_cached(tuple(label_paths))
        xy = np.column_stack([np.asarray(merged['x_centroid'], float),
                              np.asarray(merged['y_centroid'], float)])
        if wcs_hdr is None:
            print('[roman_zoo_label] WARNING: no WCS for this SCA; --zoo-labels not applied',
                  file=sys.stderr)
        elif len(llab):
            from astropy.wcs import WCS
            from scipy.spatial import cKDTree
            sky = WCS(wcs_hdr).pixel_to_world(xy[:, 0], xy[:, 1])
            ra, dec = np.asarray(sky.ra.deg, float), np.asarray(sky.dec.deg, float)

            def unit(a, d):
                a, d = np.radians(a), np.radians(d)
                return np.column_stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
            ok = np.isfinite(ra) & np.isfinite(dec)
            if ok.any():
                dist, j = cKDTree(unit(lra, ldec)).query(unit(ra[ok], dec[ok]))
                hit = dist < np.radians(match_arcsec / 3600.0)
                rows, labs = np.flatnonzero(ok)[hit], llab[j[hit]]
                new = {'galaxy': 'extended', 'star': 'point', 'artifact': 'artifact'}
                for i, l in zip(rows, labs):
                    if l == 'artifact':
                        pf[i] = 'user_label'
                    elif cls[i] == 'artifact' or (l == 'galaxy' and pf[i] in POINT_PSF_FLAGS):
                        pf[i] = ''
                    cls[i] = new[l]
                    src[i] = 'label'
                    counts[l] += 1
    pg = np.full(n, np.nan)
    if model_path and n:
        model = load_model(model_path)
        if filter_name and model.get('filters') and filter_name.upper() not in model['filters']:
            print(f'[roman_zoo_label] WARNING: --class-model trained on {model["filters"]}, '
                  f'applied to {filter_name}', file=sys.stderr)
        pg = p_galaxy(model, feature_matrix(merged))
        # Not below the faintest labelled source: the model has not seen them.
        snr = (np.asarray(merged['snr_est'], float) if 'snr_est' in merged.colnames
               else np.full(n, np.nan))
        seen = snr >= model['snr_min'] if model.get('snr_min') is not None else np.ones(n, bool)
        drop = (cls == 'extended') & (src == '') & seen & (pg < model['threshold'])
        if model_action == 'remove':
            cls[drop] = 'artifact'
            pf[drop] = 'class_model'
        else:
            ef = (np.asarray(merged['ext_flag']).astype('U16') if 'ext_flag' in merged.colnames
                  else np.full(n, '', 'U16'))
            ef[drop] = 'model_doubt'
            merged['ext_flag'] = ef
        src[drop] = 'model'
        counts['model'] = int(drop.sum())
    merged['class'] = cls
    merged['psf_flag'] = pf
    merged['is_point'] = cls == 'point'
    merged['class_source'] = src
    merged['p_galaxy'] = pg
    return counts


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _serve(root, port, host):
    from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
    from urllib.parse import parse_qs, unquote, urlparse
    root = os.path.realpath(root)

    class Handler(SimpleHTTPRequestHandler):
        def __init__(self, *a, **kw):
            super().__init__(*a, directory=root, **kw)

        def _labels_path(self):
            q = parse_qs(urlparse(self.path).query)
            page = unquote((q.get('page') or [''])[0]).lstrip('/')
            full = os.path.realpath(os.path.join(root, page))
            if not page.endswith('.html') or not full.startswith(root + os.sep):
                return None
            stem = os.path.basename(full)[:-len('.html')]
            stem = stem[:-len('_zoo')] if stem.endswith('_zoo') else stem
            return os.path.join(os.path.dirname(full), f'{stem}_zoo_labels.csv')

        def do_GET(self):
            if not self.path.startswith('/api/labels'):
                return super().do_GET()
            p = self._labels_path()
            if p is None or not os.path.exists(p):
                return self.send_error(404)
            body = open(p, 'rb').read()
            self.send_response(200)
            self.send_header('Content-Type', 'text/csv')
            self.send_header('Content-Length', str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def do_POST(self):
            p = self._labels_path() if self.path.startswith('/api/labels') else None
            n = int(self.headers.get('Content-Length') or 0)
            if p is None or not os.path.isdir(os.path.dirname(p)) or n > 50_000_000:
                return self.send_error(400)
            body = self.rfile.read(n)
            if not body.startswith(b'exp_label,'):
                return self.send_error(400)
            with open(p + '.tmp', 'wb') as fh:
                fh.write(body)
            os.replace(p + '.tmp', p)
            out = os.path.relpath(p, root).encode()
            self.send_response(200)
            self.send_header('Content-Type', 'text/plain')
            self.send_header('Content-Length', str(len(out)))
            self.end_headers()
            self.wfile.write(out)

        def log_message(self, fmt, *a):
            if self.command == 'POST':
                _log(f'saved labels for {self.path}')

    pages = sorted(glob.glob(os.path.join(root, '**', '*_zoo.html'), recursive=True))
    srv = ThreadingHTTPServer((host, port), Handler)
    _log(f'serving {root} on http://{host}:{srv.server_address[1]}/  (Ctrl-C to stop)')
    for pg in pages[:20]:
        _log(f'  http://{host}:{srv.server_address[1]}/{os.path.relpath(pg, root)}')
    if len(pages) > 20:
        _log(f'  ... {len(pages) - 20} more *_zoo.html pages')
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


def _build_parser():
    ap = argparse.ArgumentParser(prog='roman-zoo-label', description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    s = sub.add_parser('serve', help='Serve a folder of zoo pages; labels are saved next to '
                       'each page as you click')
    s.add_argument('root', help='Folder to serve (a roman-phot output root, program or exposure folder)')
    s.add_argument('--port', type=int, default=8144)
    s.add_argument('--host', default='127.0.0.1',
                   help='Address to listen on (default 127.0.0.1: this machine only; '
                        'tunnel the port to view from elsewhere)')
    c = sub.add_parser('collect', help='Merge label CSVs (files or folders) into one')
    c.add_argument('paths', nargs='+')
    c.add_argument('-o', '--output', required=True)
    t = sub.add_parser('train', help='Fit the galaxy-vs-not model on labels and report')
    t.add_argument('paths', nargs='+', help='Label CSVs or folders holding them')
    t.add_argument('-o', '--output', required=True, help='Model JSON for roman-phot --class-model')
    t.add_argument('--lam', type=float, default=1.0, help='L2 regularization (default 1)')
    t.add_argument('--threshold', type=float, default=0.5,
                   help='P(galaxy) below which --class-model removes an extended row (default 0.5)')
    return ap


@roman_cmdlog.logged('roman-zoo-label')
def main(argv=None):
    args = _build_parser().parse_args(argv)
    if args.cmd == 'serve':
        _serve(args.root, args.port, args.host)
        return 0
    rows = read_labels(args.paths)
    if args.cmd == 'collect':
        write_labels(rows, args.output)
        by = {l: sum(r['label'] == l for r in rows) for l in LABELS}
        _log(f'{len(rows)} labelled objects {by} -> {args.output}')
        return 0
    try:
        model, pred, rep = train(rows, lam=args.lam)
    except ValueError as exc:
        _log(f'ERROR: {exc}')
        return 1
    text = save_model(model, pred, rep, args.output, threshold=args.threshold)
    print(text)
    base = os.path.splitext(args.output)[0]
    _log(f'model -> {args.output}; report, per-label table and plot -> {base}_report.*, {base}_labels.csv')
    return 0

if __name__ == '__main__':
    sys.exit(main())
