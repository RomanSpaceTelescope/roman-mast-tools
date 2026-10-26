#!/usr/bin/env python3
"""Interactive ice thickness + CAR/OAR event timeline (self-contained HTML, plotly.js from CDN).

Top: thickness per detector (click legend to toggle).  Bottom: every event of the
CSV on the same time axis (one lane per CAR family / TEMP; bar length = duration).
Hover the top plot: the side panel lists events within +-WINDOW hours of the cursor.
Hover an event marker: full name, detail, duration.  The panel also lists events in
the visible x-range (zoom/pan to update).  Search box filters the panel by text.

Usage: python ice_timeline.py [--offline] [thickness.txt] [car_summary.csv] [out.html]
--offline inlines plotly.js (~4.5 MB, downloaded once, cached in ~/.cache/ice_timeline/) so the HTML needs no internet.
"""
import json, os, re, sys, urllib.request
import numpy as np
import pandas as pd

OFFLINE = "--offline" in sys.argv
sys.argv = [a for a in sys.argv if a != "--offline"]
PLOTLY_URL = "https://cdn.plot.ly/plotly-2.35.2.min.js"
THICK = sys.argv[1] if len(sys.argv) > 1 else "thickness-261023.txt"
EVENTS = sys.argv[2] if len(sys.argv) > 2 else "car_summary.csv"
OUT = sys.argv[3] if len(sys.argv) > 3 else "ice_timeline.html"
NLANES = 14  # most frequent CAR activity groups get their own lane
MJD0 = 61295.05972  # same zero as ice_plot.py


def mjd_to_iso(mjd):
    return pd.to_datetime((np.asarray(mjd) - 40587.0) * 86400.0, unit="s").strftime("%Y-%m-%dT%H:%M:%S")


d = np.loadtxt(THICK)
order = np.argsort(d[:, 0])
d = d[order]
iso = list(mjd_to_iso(MJD0 + d[:, 0]))
dets = {f"DET{i:02d}": [None if not np.isfinite(v) else float(v) for v in d[:, i]] for i in range(1, 19)}

ev = pd.read_csv(EVENTS)
ev["t0"] = pd.to_datetime(ev["Time_UTC"])
dur = pd.to_timedelta(ev["Duration"].fillna("00:00:00"))
ev["t1"] = ev["t0"] + dur
grp = ev["Name"].str.split(" - ").str[0].str.replace(r"\(.*", "", regex=True).str.strip()
top = grp[ev["Type"] != "TEMP"].value_counts().head(NLANES).index
ev["lane"] = np.where(ev["Type"] == "TEMP", "TEMP/OAR", np.where(grp.isin(top), grp, "other CAR"))
ev["Detail"] = ev["Detail"].fillna("")
events = [dict(t0=r.t0.strftime("%Y-%m-%dT%H:%M:%S"), t1=r.t1.strftime("%Y-%m-%dT%H:%M:%S"),
               type=r.Type, id=r.ID, name=r.Name, detail=r.Detail, dur=r.Duration if isinstance(r.Duration, str) else "",
               lane=r.lane) for r in ev.itertuples()]
# lane order: by first appearance in time
lanes = list(ev["lane"].value_counts().index)

html = """<!doctype html><meta charset=utf-8><title>Ice thickness + events</title>
<script src="https://cdn.plot.ly/plotly-2.35.2.min.js"></script>
<style>
body{margin:0;font:13px sans-serif;display:flex;height:100vh}
#main{flex:1;min-width:0;display:flex;flex-direction:column}
#side{width:420px;border-left:1px solid #ccc;display:flex;flex-direction:column}
#side h3{margin:6px 8px;font-size:13px}
#q,#win{margin:4px 8px}
#list{overflow:auto;flex:1;padding:0 8px}
.e{border-bottom:1px solid #eee;padding:3px 0}.e b{color:#134}.CAR{border-left:3px solid #4477aa;padding-left:5px}
.TEMP{border-left:3px solid #cc6677;padding-left:5px}.t{color:#666}.d{color:#444;font-size:12px}
.hot{background:#fff6d6}
</style>
<div id=main><div style="padding:4px 8px"><label><input type=radio name=m value=v checked> thickness</label>
<label><input type=radio name=m value=r> rate d(thickness)/dt [per day]</label></div><div id=top style="flex:5"></div><div id=ev style="flex:3"></div></div>
<div id=side><h3 id=hdr></h3>
<input id=q placeholder="filter text (name, id, detail)">
<label style="margin:0 8px">cursor window ±<input id=win type=number value=6 style="width:50px"> h</label>
<div id=list></div></div>
<script>
const iso=%ISO%, dets=%DETS%, events=%EVENTS%, lanes=%LANES%;
const pd=s=>Date.parse(s.replace(' ','T')+(/Z$/.test(s)?'':'Z'));
const ms=s=>Date.parse(s+'Z');
const pal=['#4477aa','#ee6677','#228833','#ccbb44','#66ccee','#aa3377','#bbbbbb','#994455','#997700','#004488',
 '#ddaa33','#bb5566','#117733','#88ccee','#882255','#44aa99','#999933','#cc6677'];
const tr=Object.keys(dets).map((k,i)=>({x:iso,y:dets[k],name:k,mode:'lines',line:{width:1.3,color:pal[i]},
  hovertemplate:k+' %{y:.3g}<extra></extra>'}));
const td=iso.map(s=>ms(s)/864e5);
function grad(y){return y.map((v,i)=>{const a=Math.max(i-1,0),b=Math.min(i+1,y.length-1);
  return (y[a]==null||y[b]==null||b==a)?null:(y[b]-y[a])/(td[b]-td[a]);});}
const rates=Object.keys(dets).map(k=>grad(dets[k]));
document.querySelectorAll('input[name=m]').forEach(r=>r.onchange=()=>{const rate=r.value=='r'&&r.checked;if(!r.checked)return;
  Plotly.restyle('top',{y:Object.keys(dets).map((k,i)=>rate?rates[i]:dets[k])});
  Plotly.relayout('top',{'yaxis.title.text':rate?'d(thickness)/dt [units per day]':'ice thickness (units?)','yaxis.autorange':true});});
const tmin=iso[0],tmax=iso[iso.length-1];
const pad=(ms(tmax)-ms(tmin))*0.02, xr=[new Date(ms(tmin)-pad).toISOString(),new Date(ms(tmax)+pad).toISOString()];
Plotly.newPlot('top',tr,{margin:{t:30,b:30,l:190,r:10},title:{text:'Ice thickness (hover: events nearby are listed at right)',font:{size:14}},
  yaxis:{title:'ice thickness (units?)',zeroline:true},xaxis:{range:xr,showspikes:true,spikemode:'across',spikethickness:1,spikecolor:'#888'},
  hovermode:'x',legend:{orientation:'h',y:-0.08}},{responsive:true});
// event lanes: marker at start, line to end for durations
const et=[];
const typeCol={CAR:'#4477aa',TEMP:'#cc6677'};
events.forEach(e=>{
  const y=lanes.indexOf(e.lane);
  const txt='<b>'+e.id+'</b> '+e.name+(e.detail?'<br>'+e.detail:'')+'<br>'+e.t0.replace('T',' ')+(e.dur?'  ('+e.dur+')':'');
  et.push({x:[e.t0,e.t1],y:[y,y],mode:'lines+markers',marker:{size:[7,0.1],color:typeCol[e.type]},line:{width:3,color:typeCol[e.type]},
    text:[txt,txt],hoverinfo:'text',showlegend:false});
});
Plotly.newPlot('ev',et,{margin:{t:5,b:35,l:170,r:10},hovermode:'closest',
  yaxis:{tickmode:'array',tickvals:lanes.map((_,i)=>i),ticktext:lanes,autorange:'reversed',tickfont:{size:9}},
  xaxis:{range:xr,showspikes:true,spikemode:'across',spikethickness:1,spikecolor:'#888'}},{responsive:true});
// link x axes
let busy=false;
function link(src,dst){document.getElementById(src).on('plotly_relayout',u=>{
  if(busy)return;const a=u['xaxis.range[0]'],b=u['xaxis.range[1]'];
  if(u['xaxis.autorange']){busy=true;Plotly.relayout(dst,{'xaxis.range':xr}).then(()=>busy=false);render();return}
  if(a===undefined)return;busy=true;Plotly.relayout(dst,{'xaxis.range':[a,b]}).then(()=>busy=false);render();});}
link('top','ev');link('ev','top');
// side panel
const list=document.getElementById('list'),hdr=document.getElementById('hdr'),q=document.getElementById('q');
let cursor=null;
function row(e,hot){return '<div class="e '+e.type+(hot?' hot':'')+'"><span class=t>'+e.t0.replace('T',' ')+(e.dur?' +'+e.dur:'')+'</span><br><b>'+e.id+'</b> '+e.name+
  (e.detail?'<div class=d>'+e.detail+'</div>':'')+'</div>';}
function render(){
  const f=q.value.toLowerCase(),match=e=>!f||(e.id+' '+e.name+' '+e.detail).toLowerCase().includes(f);
  let a,b,title;
  if(cursor!==null){const w=+document.getElementById('win').value*3.6e6;a=cursor-w;b=cursor+w;
    title='Events within ±'+document.getElementById('win').value+' h of '+new Date(cursor).toISOString().slice(0,16).replace('T',' ')+' UTC';}
  else{const r=document.getElementById('top').layout.xaxis.range;a=pd(r[0]);b=pd(r[1]);title='Events in visible range';}
  const sel=events.filter(e=>ms(e.t1)>=a&&ms(e.t0)<=b&&match(e));
  hdr.textContent=title+' ('+sel.length+')';
  list.innerHTML=sel.slice(0,400).map(e=>row(e,cursor!==null&&ms(e.t0)<=cursor&&ms(e.t1)>=cursor)).join('')+(sel.length>400?'<i>… zoom in for more</i>':'');
}
const topEl=document.getElementById('top');
topEl.on('plotly_hover',d=>{cursor=pd(String(d.points[0].x));render();});
topEl.addEventListener('mouseleave',()=>{cursor=null;render();});
q.oninput=render;document.getElementById('win').oninput=render;
render();
</script>"""
for k, v in {"%ISO%": iso, "%DETS%": dets, "%EVENTS%": events, "%LANES%": lanes}.items():
    html = html.replace(k, json.dumps(v))
if OFFLINE:
    cache = os.path.expanduser("~/.cache/ice_timeline/plotly-2.35.2.min.js")
    if not os.path.exists(cache):
        os.makedirs(os.path.dirname(cache), exist_ok=True)
        urllib.request.urlretrieve(PLOTLY_URL, cache)
    js = open(cache, encoding="utf-8").read()
    tag = f'<script src="{PLOTLY_URL}"></script>'
    assert tag in html
    html = html.replace(tag, "<script>" + js + "</script>")
open(OUT, "w").write(html)
print(f"wrote {OUT}: {len(iso)} thickness rows, {len(events)} events, {len(lanes)} lanes")
