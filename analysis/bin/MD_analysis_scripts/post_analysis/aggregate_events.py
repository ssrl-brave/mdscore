#!/usr/bin/env python
"""
aggregate_events.py  --  collect every ProLIF event across all systems in a folder
(e.g. fragments_in) into master tables + one interactive HTML dashboard.

For each trial it reads prolif/<set>/events.csv (ALL events) and, where present,
MMGBSA/<set>_results.csv (the per-event MM-GBSA scores; only pocket-engaging events
get one). Frames are 1-based throughout (only Arup's cpptraj cluster numbers are
0-based, untouched here).

OUTPUTS (in --out-dir, default <folder>/analysis_output):
  all_events.csv        one row per event (scored or not) across all systems
  events_scored.csv     only events that have an MM-GBSA score
  events_dashboard.html self-contained: scatter (x=ΔG, y=duration) + synced table,
                        hover shows full event info + on-hover error bar, filters
                        drive both plot and table, download-filtered-CSV button.

USAGE
  conda activate mdpipe
  python aggregate_events.py                      # defaults to fragments_in
  python aggregate_events.py --folder <dir> --residues-file pocket_residues.txt
"""
import argparse, glob, json, os, re, sys
import pandas as pd

DEF_FOLDER = "/data/scratch/mansur/brave_systems/fragments_in"
DEF_RESFILE = "/data/mansur/mac1_boltz_inliers/least_contacts/pocket_residues.txt"
POCKET_LABELS = []   # set in main() from the residues file; used when filling templates


def sysname(mapped_path):
    b = os.path.basename(mapped_path)
    return re.sub(r"^system_", "", re.sub(r"_mapped$", "", b))


def resnums(s):
    return set(int(x) for x in re.findall(r"(\d+)", s or ""))


def load_pocket(path):
    labels = re.findall(r"[A-Za-z]{2,4}\d+", open(path).read()) if path and os.path.isfile(path) else []
    seen, out = set(), []
    for l in labels:
        L = l.upper()
        if L not in seen:
            seen.add(L); out.append(L)
    nums = [int(re.search(r"(\d+)", l).group(1)) for l in out]
    return out, nums


def fnum(x):
    try:
        v = float(x)
        return None if pd.isna(v) else round(v, 3)
    except (TypeError, ValueError):
        return None


def collect(folder, sets, pocket_labels, pocket_nums):
    rows = []
    trials = sorted(glob.glob(os.path.join(folder, "system_*_mapped",
                                           "analysis_output", "trial_*")))
    for tdir in trials:
        sysn = sysname(os.path.dirname(os.path.dirname(tdir)))
        trial = int(re.search(r"trial_(\d+)", tdir).group(1))
        for setname in sets:
            ev_csv = os.path.join(tdir, "prolif", setname, "events.csv")
            if not os.path.isfile(ev_csv):
                continue
            ev = pd.read_csv(ev_csv)
            res_csv = os.path.join(tdir, "MMGBSA", f"{setname}_results.csv")
            scored = {}
            if os.path.isfile(res_csv):
                try:
                    rdf = pd.read_csv(res_csv)
                    scored = {int(r.event_id): r for r in rdf.itertuples(index=False)}
                except Exception:
                    scored = {}
            for e in ev.itertuples(index=False):
                nums = resnums(e.residues)
                present = [l for l, n in zip(pocket_labels, pocket_nums) if n in nums]
                sc = scored.get(int(e.event_id))
                rows.append(dict(
                    system=sysn, trial=trial, set=setname, event_id=int(e.event_id),
                    recurrence_group=int(e.recurrence_group), group_size=int(e.group_size),
                    start_frame=int(e.start_frame), end_frame=int(e.end_frame),
                    n_frames=int(e.duration), n_residues=int(e.n_residues),
                    event_forming_residues=e.residues,
                    pocket_residues=";".join(present), n_pocket=len(present),
                    pct_pocket=round(100.0 * len(present) / len(pocket_nums), 1) if pocket_nums else "",
                    gb_mean=fnum(getattr(sc, "gb_mean", None)) if sc is not None else None,
                    gb_std=fnum(getattr(sc, "gb_std", None)) if sc is not None else None,
                    pb_mean=fnum(getattr(sc, "pb_mean", None)) if sc is not None else None,
                    pb_std=fnum(getattr(sc, "pb_std", None)) if sc is not None else None,
                    has_mmgbsa=int(sc is not None),
                ))
    return pd.DataFrame(rows)


def make_records(df):
    """compact per-scored-event dicts for the browser (short keys => smaller file)."""
    sc = df[df["has_mmgbsa"] == 1]
    return [dict(
        s=r.system, t=int(r.trial), set=("B" if r.set == "Bernoulli" else "G"),
        id=int(r.event_id), grp=int(r.recurrence_group),
        sf=int(r.start_frame), ef=int(r.end_frame), dur=int(r.n_frames),
        nres=int(r.n_residues), res=r.event_forming_residues,
        pk=r.pocket_residues, npk=int(r.n_pocket), pct=r.pct_pocket,
        g=r.gb_mean, gsd=r.gb_std, p=r.pb_mean, psd=r.pb_std,
    ) for r in sc.itertuples(index=False)]


def _fill(template, df, recs):
    html = template
    html = html.replace("__DATA__", json.dumps(recs, separators=(",", ":"), default=lambda x: None))
    html = html.replace("__POCKET__", json.dumps(POCKET_LABELS))
    html = html.replace("__NSCORED__", str(len(recs)))
    html = html.replace("__NSYS__", str(df["system"].nunique()))
    return html


def build_html(df, out_path):
    """Plotly (SVG/WebGL) dashboard."""
    import plotly.offline as po
    recs = make_records(df)
    html = _fill(TEMPLATE, df, recs).replace("/*PLOTLY_JS*/", po.get_plotlyjs())
    with open(out_path, "w") as fh:
        fh.write(html)


def build_canvas(df, out_path):
    """HTML5-Canvas dashboard: no Plotly, no WebGL, no lag; all points shown."""
    recs = make_records(df)
    with open(out_path, "w") as fh:
        fh.write(_fill(CANVAS_TEMPLATE, df, recs))


TEMPLATE = r"""<!doctype html><html><head><meta charset="utf-8">
<title>MAC-1 event MMGBSA dashboard</title>
<script>/*PLOTLY_JS*/</script>
<style>
 body{font-family:system-ui,Arial,sans-serif;margin:14px;color:#222}
 h2{margin:0 0 4px} .sub{color:#666;font-size:13px;margin-bottom:10px}
 #controls{display:flex;flex-wrap:wrap;gap:14px;align-items:flex-end;
   background:#f6f7f9;border:1px solid #e0e0e0;border-radius:8px;padding:10px 12px;margin-bottom:10px}
 .ctl{display:flex;flex-direction:column;font-size:12px;gap:3px}
 .ctl label{font-weight:600;color:#444} input,select{font-size:13px;padding:3px 5px}
 input[type=number]{width:80px} input[type=text]{width:150px}
 .chk{display:flex;gap:8px;flex-wrap:wrap;max-width:340px}
 .chk label{font-weight:400}
 button{font-size:13px;padding:5px 10px;border:1px solid #888;border-radius:6px;background:#fff;cursor:pointer}
 #main{display:flex;gap:12px;align-items:flex-start}
 #plot{flex:1;min-width:0}
 #info{width:330px;flex:none;position:sticky;top:8px;background:#fffbe6;border:1px solid #e5d99a;
   border-radius:6px;padding:10px 12px;font-size:12px;min-height:60px;line-height:1.6}
 #count{font-size:13px;color:#444;margin:8px 0}
 table{border-collapse:collapse;font-size:12px;width:100%}
 th,td{border:1px solid #ddd;padding:3px 6px;text-align:left;white-space:nowrap}
 th{background:#eef;position:sticky;top:0;cursor:pointer}
 #tablewrap{max-height:460px;overflow:auto;border:1px solid #ccc}
 td.res{white-space:normal;max-width:300px;font-size:11px;color:#555;
   overflow-wrap:anywhere;word-break:break-word;vertical-align:top}
</style></head><body>
<h2>MAC-1 per-event MM-GBSA</h2>
<div class="sub">__NSCORED__ MM-GBSA events (pocket-engaging only) across __NSYS__ systems (fragments_in). y-axis = system. Frames 1-based. Hover a point &rarr; details in the side panel + error bar. All points shown (WebGL).</div>

<div id="controls">
 <div class="ctl"><label>Set</label><div class="chk">
   <label><input type="checkbox" id="setB" checked> Bernoulli</label>
   <label><input type="checkbox" id="setG" checked> Gaussian</label></div></div>
 <div class="ctl"><label>&Delta;G min</label><input type="number" id="gmin" step="0.5" placeholder="min"></div>
 <div class="ctl"><label>&Delta;G max</label><input type="number" id="gmax" step="0.5" placeholder="max"></div>
 <div class="ctl"><label>Duration min</label><input type="number" id="dmin" placeholder="frames"></div>
 <div class="ctl"><label>Duration max</label><input type="number" id="dmax" placeholder="frames"></div>
 <div class="ctl"><label>System / event search</label><input type="text" id="txt" placeholder="e.g. Azure_Crow"></div>
 <div class="ctl"><label>Event-forming residue(s)</label><input type="text" id="resTxt" placeholder="e.g. PHE154,ASP20 (any)"></div>
 <div class="ctl"><label>Pocket residues (any of 16)</label><div class="chk" id="pocketChk"></div></div>
 <div class="ctl"><label>&nbsp;</label><button id="reset">Reset filters</button></div>
 <div class="ctl"><label>&nbsp;</label><button id="dl">Download filtered CSV</button></div>
</div>

<div id="main">
 <div id="plot"></div>
 <div id="info">Hover a point for event details.<br>Colors: <b style="color:#1f77b4">Bernoulli</b> &nbsp; <b style="color:#d62728">Gaussian</b>.</div>
</div>
<div id="count"></div>
<div id="tablewrap"><table id="tbl"><thead></thead><tbody></tbody></table></div>

<script>
const DATA = __DATA__;
const POCKET = __POCKET__;
const SETNAME = {B:"Bernoulli", G:"Gaussian"};
const TABLE_CAP = 3000;

// build pocket checkboxes
const pc = document.getElementById('pocketChk');
POCKET.forEach(r=>{ const l=document.createElement('label');
  l.innerHTML='<input type="checkbox" class="pk" value="'+r+'"> '+r; pc.appendChild(l); });

function num(v){ return (v===""||v===null||v===undefined||isNaN(parseFloat(v)))?null:parseFloat(v); }

function currentFilter(){
  const setB=document.getElementById('setB').checked, setG=document.getElementById('setG').checked;
  const gmin=num(document.getElementById('gmin').value), gmax=num(document.getElementById('gmax').value);
  const dmin=num(document.getElementById('dmin').value), dmax=num(document.getElementById('dmax').value);
  const txt=document.getElementById('txt').value.trim().toLowerCase();
  const resTxt=document.getElementById('resTxt').value.trim().toUpperCase()
        .split(',').map(x=>x.trim()).filter(Boolean);
  const pks=[...document.querySelectorAll('.pk:checked')].map(e=>e.value.toUpperCase());
  return DATA.filter(d=>{
    if(d.set==='B' && !setB) return false;
    if(d.set==='G' && !setG) return false;
    if(gmin!==null && d.g<gmin) return false;
    if(gmax!==null && d.g>gmax) return false;
    if(dmin!==null && d.dur<dmin) return false;
    if(dmax!==null && d.dur>dmax) return false;
    if(txt){ const key=(d.s+' '+SETNAME[d.set]+' event '+d.id).toLowerCase(); if(key.indexOf(txt)<0) return false; }
    if(resTxt.length){ const R=(d.res||'').toUpperCase(); if(!resTxt.some(x=>R.indexOf(x)>=0)) return false; }
    if(pks.length){ const P=(d.pk||'').toUpperCase(); if(!pks.some(x=>P.split(';').indexOf(x)>=0)) return false; }
    return true;
  });
}

function hovertext(d){
  return d.s+' | '+SETNAME[d.set]+' | event '+d.id+' (group '+d.grp+')'
    +'<br>frames '+d.sf+'–'+d.ef+'  ('+d.dur+' frames)'
    +'<br>ΔG = '+d.g+(d.gsd!==null?(' ± '+d.gsd):'')+' kcal/mol'
    +(d.p!==null?('<br>ΔG(PB) = '+d.p+(d.psd!==null?(' ± '+d.psd):'')):'')
    +'<br>residues: '+(d.res||'')
    +'<br>pocket ('+d.npk+'/'+POCKET.length+'): '+(d.pk||'—');
}

let PLOT=document.getElementById('plot');
let NBASE=0;
const INFO=document.getElementById('info');
function clearHL(){ if(PLOT.data && PLOT.data.length>NBASE){
  const idx=[]; for(let i=NBASE;i<PLOT.data.length;i++) idx.push(i); Plotly.deleteTraces(PLOT, idx); } }
function draw(rows){
  const groups={B:[],G:[]};
  rows.forEach(d=>groups[d.set].push(d));
  const sys=[...new Set(rows.map(d=>d.s))].sort((a,b)=>a.localeCompare(b));
  const colors={B:'#1f77b4', G:'#d62728'};
  // scattergl (WebGL) so all points render smoothly; details go to the side panel
  const traces=Object.keys(groups).filter(k=>groups[k].length).map(k=>({
    type:'scattergl', mode:'markers', name:SETNAME[k],
    x:groups[k].map(d=>d.g), y:groups[k].map(d=>d.s),
    customdata:groups[k], hoverinfo:'none',
    marker:{size:6, color:colors[k], opacity:0.6, line:{width:0}}
  }));
  NBASE=traces.length;
  const H=Math.min(1200, Math.max(500, sys.length*4+150));
  const layout={hovermode:'closest', height:H,
    xaxis:{title:'ΔG MM-GBSA (kcal/mol)', zeroline:false},
    yaxis:{title:'System', type:'category', categoryorder:'array', categoryarray:sys,
           automargin:true, tickfont:{size:9}},
    legend:{orientation:'h'}, margin:{t:10,r:10,b:45,l:10}};
  Plotly.react(PLOT, traces, layout, {responsive:true, displaylogo:false});
  PLOT.removeAllListeners && PLOT.removeAllListeners('plotly_hover');
  PLOT.removeAllListeners && PLOT.removeAllListeners('plotly_unhover');
  PLOT.on('plotly_hover', ev=>{ const p=ev.points[0]; const d=p.customdata; if(!d) return;
    INFO.innerHTML=hovertext(d);
    clearHL(); const gsd=d.gsd; if(gsd===null||gsd===undefined) return;
    Plotly.addTraces(PLOT, {type:'scatter', mode:'markers', x:[p.x], y:[p.y],
      showlegend:false, hoverinfo:'skip', marker:{size:9,color:'#000'},
      error_x:{type:'data', array:[gsd], visible:true, color:'#333', thickness:2, width:6}}); });
  PLOT.on('plotly_unhover', ()=>clearHL());
}

const COLS=[['system','System'],['trial','T'],['set','Set'],['id','Event'],['grp','Grp'],
  ['sf','Start'],['ef','End'],['dur','Dur'],['g','ΔG'],['gsd','±SD'],
  ['nres','#Res'],['npk','#Pkt'],['pct','%Pkt'],['pk','Pocket res'],['res','Event residues']];
function cell(d,k){
  if(k==='system')return d.s; if(k==='set')return SETNAME[d.set];
  if(k==='id')return d.id; if(k==='grp')return d.grp; if(k==='trial')return d.t;
  let v=(d[k]===null||d[k]===undefined)?'':d[k];
  if((k==='res'||k==='pk') && v) v=(''+v).replace(/;/g,'; ');   // spaces => wrap points
  return v;
}
function drawTable(rows){
  const th=document.querySelector('#tbl thead'), tb=document.querySelector('#tbl tbody');
  th.innerHTML='<tr>'+COLS.map(c=>'<th>'+c[1]+'</th>').join('')+'</tr>';
  const show=rows.slice(0,TABLE_CAP);
  tb.innerHTML=show.map(d=>'<tr>'+COLS.map(c=>{
     const cls=(c[0]==='res'||c[0]==='pk')?' class="res"':''; return '<td'+cls+'>'+cell(d,c[0])+'</td>';
  }).join('')+'</tr>').join('');
  document.getElementById('count').textContent=
    'Showing '+show.length+' of '+rows.length+' filtered events'
    +(rows.length>TABLE_CAP?(' (table capped at '+TABLE_CAP+'; plot shows all)'):'');
}

let LAST=[];
function apply(){ LAST=currentFilter(); draw(LAST); drawTable(LAST); }

function toCSV(rows){
  const keys=['system','trial','set','id','grp','sf','ef','dur','nres','npk','pct','g','gsd','p','psd','pk','res'];
  const head=['system','trial','set','event_id','recurrence_group','start_frame','end_frame','n_frames','n_residues','n_pocket','pct_pocket','gb_mean','gb_std','pb_mean','pb_std','pocket_residues','event_forming_residues'];
  const esc=v=>{ v=(v===null||v===undefined)?'':(''+v); return /[",\n]/.test(v)?'"'+v.replace(/"/g,'""')+'"':v; };
  return head.join(',')+'\n'+rows.map(d=>keys.map(k=>{
     if(k==='set')return SETNAME[d.set]; if(k==='system')return esc(d.s); return esc(d[k]);
  }).join(',')).join('\n');
}

document.querySelectorAll('#controls input, #controls select').forEach(el=>{
  el.addEventListener('input', apply); el.addEventListener('change', apply); });
document.getElementById('reset').addEventListener('click', ()=>{
  document.querySelectorAll('#controls input[type=number],#controls input[type=text]').forEach(e=>e.value='');
  document.getElementById('setB').checked=true; document.getElementById('setG').checked=true;
  document.querySelectorAll('.pk').forEach(e=>e.checked=false);
  apply(); });
document.getElementById('dl').addEventListener('click', ()=>{
  const blob=new Blob([toCSV(LAST)],{type:'text/csv'}); const a=document.createElement('a');
  a.href=URL.createObjectURL(blob); a.download='events_filtered.csv'; a.click(); });

apply();
</script></body></html>
"""


CANVAS_TEMPLATE = r"""<!doctype html><html><head><meta charset="utf-8">
<title>MAC-1 event MMGBSA dashboard (canvas)</title>
<style>
 body{font-family:system-ui,Arial,sans-serif;margin:14px;color:#222}
 h2{margin:0 0 4px} .sub{color:#666;font-size:13px;margin-bottom:10px}
 #controls{display:flex;flex-wrap:wrap;gap:14px;align-items:flex-end;
   background:#f6f7f9;border:1px solid #e0e0e0;border-radius:8px;padding:10px 12px;margin-bottom:10px}
 .ctl{display:flex;flex-direction:column;font-size:12px;gap:3px}
 .ctl label{font-weight:600;color:#444} input,select{font-size:13px;padding:3px 5px}
 input[type=number]{width:80px} input[type=text]{width:150px}
 .chk{display:flex;gap:8px;flex-wrap:wrap;max-width:340px}
 .chk label{font-weight:400}
 button{font-size:13px;padding:5px 10px;border:1px solid #888;border-radius:6px;background:#fff;cursor:pointer}
 #main{display:flex;gap:12px;align-items:flex-start}
 #plotwrap{position:relative;flex:1;min-width:0;border:1px solid #ddd;background:#fff}
 #plotwrap canvas{position:absolute;left:0;top:0}
 #info{width:330px;flex:none;position:sticky;top:8px;background:#fffbe6;border:1px solid #e5d99a;
   border-radius:6px;padding:10px 12px;font-size:12px;min-height:60px;line-height:1.6}
 #count{font-size:13px;color:#444;margin:8px 0}
 table{border-collapse:collapse;font-size:12px;width:100%}
 th,td{border:1px solid #ddd;padding:3px 6px;text-align:left;white-space:nowrap}
 th{background:#eef;position:sticky;top:0}
 #tablewrap{max-height:460px;overflow:auto;border:1px solid #ccc}
 td.res{white-space:normal;max-width:300px;font-size:11px;color:#555;
   overflow-wrap:anywhere;word-break:break-word;vertical-align:top}
</style></head><body>
<h2>MAC-1 per-event MM-GBSA <span style="font-size:13px;color:#888">(canvas)</span></h2>
<div class="sub">__NSCORED__ MM-GBSA events (pocket-engaging only) across __NSYS__ systems. y-axis = system, x = &Delta;G. All points drawn on canvas (no WebGL, no lag). Hover &rarr; side panel (shows &Delta;G &plusmn; SD). Drag a box to zoom; double-click (or Reset zoom) to reset.</div>

<div id="controls">
 <div class="ctl"><label>Set</label><div class="chk">
   <label><input type="checkbox" id="setB" checked> Bernoulli</label>
   <label><input type="checkbox" id="setG" checked> Gaussian</label></div></div>
 <div class="ctl"><label>&Delta;G min</label><input type="number" id="gmin" step="0.5" placeholder="min"></div>
 <div class="ctl"><label>&Delta;G max</label><input type="number" id="gmax" step="0.5" placeholder="max"></div>
 <div class="ctl"><label>Duration min</label><input type="number" id="dmin" placeholder="frames"></div>
 <div class="ctl"><label>Duration max</label><input type="number" id="dmax" placeholder="frames"></div>
 <div class="ctl"><label>System / event search</label><input type="text" id="txt" placeholder="e.g. Azure_Crow"></div>
 <div class="ctl"><label>Event-forming residue(s)</label><input type="text" id="resTxt" placeholder="e.g. PHE154,ASP20 (any)"></div>
 <div class="ctl"><label>Pocket residues (any of 16)</label><div class="chk" id="pocketChk"></div></div>
 <div class="ctl"><label>&nbsp;</label><button id="reset">Reset filters</button></div>
 <div class="ctl"><label>&nbsp;</label><button id="rzoom">Reset zoom</button></div>
 <div class="ctl"><label>&nbsp;</label><button id="dl">Download filtered CSV</button></div>
</div>

<div id="main">
 <div id="plotwrap"><canvas id="base"></canvas><canvas id="over"></canvas></div>
 <div id="info">Hover a point for event details.<br>Colors: <b style="color:#1f77b4">Bernoulli</b> &nbsp; <b style="color:#d62728">Gaussian</b>.</div>
</div>
<div id="count"></div>
<div id="tablewrap"><table id="tbl"><thead></thead><tbody></tbody></table></div>

<script>
const DATA = __DATA__;
const POCKET = __POCKET__;
const SETNAME = {B:"Bernoulli", G:"Gaussian"};
const TABLE_CAP = 3000;

const pc=document.getElementById('pocketChk');
POCKET.forEach(r=>{ const l=document.createElement('label');
  l.innerHTML='<input type="checkbox" class="pk" value="'+r+'"> '+r; pc.appendChild(l); });

function num(v){ return (v===""||v===null||v===undefined||isNaN(parseFloat(v)))?null:parseFloat(v); }
function currentFilter(){
  const setB=document.getElementById('setB').checked, setG=document.getElementById('setG').checked;
  const gmin=num(document.getElementById('gmin').value), gmax=num(document.getElementById('gmax').value);
  const dmin=num(document.getElementById('dmin').value), dmax=num(document.getElementById('dmax').value);
  const txt=document.getElementById('txt').value.trim().toLowerCase();
  const resTxt=document.getElementById('resTxt').value.trim().toUpperCase().split(',').map(x=>x.trim()).filter(Boolean);
  const pks=[...document.querySelectorAll('.pk:checked')].map(e=>e.value.toUpperCase());
  return DATA.filter(d=>{
    if(d.set==='B' && !setB) return false;
    if(d.set==='G' && !setG) return false;
    if(gmin!==null && d.g<gmin) return false;
    if(gmax!==null && d.g>gmax) return false;
    if(dmin!==null && d.dur<dmin) return false;
    if(dmax!==null && d.dur>dmax) return false;
    if(txt){ const key=(d.s+' '+SETNAME[d.set]+' event '+d.id).toLowerCase(); if(key.indexOf(txt)<0) return false; }
    if(resTxt.length){ const R=(d.res||'').toUpperCase(); if(!resTxt.some(x=>R.indexOf(x)>=0)) return false; }
    if(pks.length){ const P=(d.pk||'').toUpperCase().split(';'); if(!pks.some(x=>P.indexOf(x)>=0)) return false; }
    return true;
  });
}
function hovertext(d){
  return '<b>'+d.s+'</b> | '+SETNAME[d.set]+' | event '+d.id+' (group '+d.grp+')'
    +'<br>frames '+d.sf+'&ndash;'+d.ef+'  ('+d.dur+' frames)'
    +'<br>&Delta;G = '+d.g+(d.gsd!==null?(' &plusmn; '+d.gsd):'')+' kcal/mol'
    +(d.p!==null?('<br>&Delta;G(PB) = '+d.p+(d.psd!==null?(' &plusmn; '+d.psd):'')):'')
    +'<br>residues: '+(d.res||'')
    +'<br>pocket ('+d.npk+'/'+POCKET.length+'): '+(d.pk||'&mdash;');
}

// ---------- canvas scatter ----------
const base=document.getElementById('base'), over=document.getElementById('over');
const wrap=document.getElementById('plotwrap'), INFO=document.getElementById('info');
const bctx=base.getContext('2d'), octx=over.getContext('2d');
const PADR=16, PADT=14, PADB=40; let PADL=66;   // PADL recomputed to fit y labels
let GX0=-1, GX1=1;                               // x-range recomputed from filtered data
let FR=[], SYS=[], SIDX={}, W=800, H=500, ROWH=6;
function xPx(g){ return PADL + (g-GX0)/(GX1-GX0)*(W-PADL-PADR); }
function yPx(s){ return PADT + (SIDX[s]+0.5)*ROWH; }

function setup(){
  W = Math.max(320, wrap.clientWidth||800);
  SYS = [...new Set(FR.map(d=>d.s))].sort((a,b)=>a.localeCompare(b));
  SIDX = {}; SYS.forEach((s,i)=>SIDX[s]=i);
  ROWH = Math.max(12, Math.min(18, Math.floor(900/Math.max(1,SYS.length))));  // >=12 so every label fits
  H = PADT+PADB+Math.max(1,SYS.length)*ROWH;
  // left margin sized to the longest y label (capped)
  bctx.font='10px sans-serif'; let mw=0;
  SYS.forEach(s=>{ const t=s.length>24?s.slice(0,23)+'…':s; const w=bctx.measureText(t).width; if(w>mw)mw=w; });
  PADL=Math.min(210, Math.max(66, Math.ceil(mw)+12));
  // x-range from the FILTERED data so the axis rescales when you filter on ΔG
  GX0=Infinity; GX1=-Infinity;
  FR.forEach(d=>{ if(d.g<GX0)GX0=d.g; if(d.g>GX1)GX1=d.g; });
  if(!isFinite(GX0)){ GX0=-1; GX1=1; }
  if(GX0===GX1){ GX0-=1; GX1+=1; }
  { const pad=(GX1-GX0)*0.04||1; GX0-=pad; GX1+=pad; }
  if(zoomX){ GX0=zoomX[0]; GX1=zoomX[1]; }   // override with zoom window
  const dpr=window.devicePixelRatio||1;
  [base,over].forEach(c=>{ c.width=Math.round(W*dpr); c.height=Math.round(H*dpr);
    c.style.width=W+'px'; c.style.height=H+'px';
    c.getContext('2d').setTransform(dpr,0,0,dpr,0,0); });
  wrap.style.height=H+'px';
}
function drawBase(){
  bctx.clearRect(0,0,W,H);
  bctx.font='10px sans-serif'; bctx.lineWidth=1;
  // x gridlines + ticks
  const nt=6; bctx.textAlign='center'; bctx.textBaseline='top';
  for(let i=0;i<=nt;i++){ const g=GX0+(GX1-GX0)*i/nt, x=xPx(g);
    bctx.strokeStyle='#eee'; bctx.beginPath(); bctx.moveTo(x,PADT); bctx.lineTo(x,H-PADB); bctx.stroke();
    bctx.fillStyle='#555'; bctx.fillText(g.toFixed(1), x, H-PADB+4); }
  bctx.fillStyle='#333'; bctx.fillText('ΔG MM-GBSA (kcal/mol)', (PADL+(W-PADR))/2, H-16);
  // y labels (all if row tall enough, else sparse)
  bctx.textAlign='right'; bctx.textBaseline='middle'; bctx.fillStyle='#555';
  const stepL=Math.max(1, Math.ceil(SYS.length/45)); const showAll=ROWH>=11;
  SYS.forEach((s,i)=>{ if(showAll || i%stepL===0){ const y=PADT+(i+0.5)*ROWH;
    bctx.fillText(s.length>24?s.slice(0,23)+'…':s, PADL-5, y); } });
  // points
  FR.forEach(d=>{ bctx.fillStyle = d.set==='B'?'rgba(31,119,180,0.55)':'rgba(214,39,40,0.55)';
    bctx.beginPath(); bctx.arc(xPx(d.g), yPx(d.s), 2.6, 0, 6.2832); bctx.fill(); });
}
function drawHL(d){
  octx.clearRect(0,0,W,H);
  if(!d) return;
  const x=xPx(d.g), y=yPx(d.s);
  octx.fillStyle='#000'; octx.beginPath(); octx.arc(x,y,4,0,6.2832); octx.fill();
  octx.strokeStyle='#fff'; octx.lineWidth=1.5; octx.stroke();
}
function nearest(mx,my){
  let best=null, bd=100;   // 10px radius
  for(let i=0;i<FR.length;i++){ const d=FR[i]; const dx=xPx(d.g)-mx, dy=yPx(d.s)-my;
    const dd=dx*dx+dy*dy; if(dd<bd){ bd=dd; best=d; } }
  return best;
}
let dragging=false, dsx=0, dsy=0, dcx=0, dcy=0;
over.style.cursor='crosshair';
function drawSelRect(){ octx.clearRect(0,0,W,H);
  const x=Math.min(dsx,dcx), y=Math.min(dsy,dcy), w=Math.abs(dcx-dsx), h=Math.abs(dcy-dsy);
  octx.fillStyle='rgba(70,130,180,0.15)'; octx.fillRect(x,y,w,h);
  octx.strokeStyle='#4682b4'; octx.lineWidth=1; octx.setLineDash([4,3]);
  octx.strokeRect(x,y,w,h); octx.setLineDash([]); }
function endDrag(){ if(!dragging) return; dragging=false; octx.clearRect(0,0,W,H);
  const x0=Math.min(dsx,dcx), x1=Math.max(dsx,dcx), y0=Math.min(dsy,dcy), y1=Math.max(dsy,dcy);
  if((x1-x0)<4 && (y1-y0)<4) return;                       // tiny drag = click, no zoom
  const xData=px=> GX0 + (px-PADL)/(W-PADL-PADR)*(GX1-GX0);
  const nx0=Math.max(GX0, xData(x0)), nx1=Math.min(GX1, xData(x1));
  if(nx1>nx0) zoomX=[nx0,nx1];                             // x window
  const i0=Math.max(0, Math.floor((y0-PADT)/ROWH)),
        i1=Math.min(SYS.length-1, Math.floor((y1-PADT)/ROWH));
  if(i1>=i0 && (i1-i0+1)<SYS.length) zoomSys=new Set(SYS.slice(i0,i1+1)); // system band
  render(); }
over.addEventListener('mousedown', e=>{ const r=over.getBoundingClientRect();
  dragging=true; dsx=dcx=e.clientX-r.left; dsy=dcy=e.clientY-r.top; });
over.addEventListener('mousemove', e=>{ const r=over.getBoundingClientRect();
  const mx=e.clientX-r.left, my=e.clientY-r.top;
  if(dragging){ dcx=mx; dcy=my; drawSelRect(); return; }
  const d=nearest(mx,my); drawHL(d); if(d) INFO.innerHTML=hovertext(d); });
over.addEventListener('mouseup', endDrag);
window.addEventListener('mouseup', ()=>{ if(dragging) endDrag(); });
over.addEventListener('mouseleave', ()=>{ if(!dragging) drawHL(null); });
over.addEventListener('dblclick', ()=>{ zoomX=null; zoomSys=null; render(); });

// ---------- table ----------
const COLS=[['system','System'],['trial','T'],['set','Set'],['id','Event'],['grp','Grp'],
  ['sf','Start'],['ef','End'],['dur','Dur'],['g','ΔG'],['gsd','±SD'],
  ['nres','#Res'],['npk','#Pkt'],['pct','%Pkt'],['pk','Pocket res'],['res','Event residues']];
function cell(d,k){
  if(k==='system')return d.s; if(k==='set')return SETNAME[d.set];
  if(k==='id')return d.id; if(k==='grp')return d.grp; if(k==='trial')return d.t;
  let v=(d[k]===null||d[k]===undefined)?'':d[k];
  if((k==='res'||k==='pk') && v) v=(''+v).replace(/;/g,'; ');   // spaces => wrap points
  return v;
}
function drawTable(rows){
  const th=document.querySelector('#tbl thead'), tb=document.querySelector('#tbl tbody');
  th.innerHTML='<tr>'+COLS.map(c=>'<th>'+c[1]+'</th>').join('')+'</tr>';
  const show=rows.slice(0,TABLE_CAP);
  tb.innerHTML=show.map(d=>'<tr>'+COLS.map(c=>{
     const cls=(c[0]==='res'||c[0]==='pk')?' class="res"':''; return '<td'+cls+'>'+cell(d,c[0])+'</td>';
  }).join('')+'</tr>').join('');
  document.getElementById('count').textContent=
    'Showing '+show.length+' of '+rows.length+' filtered events'
    +(rows.length>TABLE_CAP?(' (table capped at '+TABLE_CAP+'; plot shows all)'):'');
}
function toCSV(rows){
  const keys=['system','trial','set','id','grp','sf','ef','dur','nres','npk','pct','g','gsd','p','psd','pk','res'];
  const head=['system','trial','set','event_id','recurrence_group','start_frame','end_frame','n_frames','n_residues','n_pocket','pct_pocket','gb_mean','gb_std','pb_mean','pb_std','pocket_residues','event_forming_residues'];
  const esc=v=>{ v=(v===null||v===undefined)?'':(''+v); return /[",\n]/.test(v)?'"'+v.replace(/"/g,'""')+'"':v; };
  return head.join(',')+'\n'+rows.map(d=>keys.map(k=>{
     if(k==='set')return SETNAME[d.set]; if(k==='system')return esc(d.s); return esc(d[k]);
  }).join(',')).join('\n');
}

let zoomX=null, zoomSys=null, LAST=[];
function inZoom(d){ if(zoomX && (d.g<zoomX[0]||d.g>zoomX[1])) return false;
  if(zoomSys && !zoomSys.has(d.s)) return false; return true; }
function render(){ FR=LAST.filter(inZoom); setup(); drawBase(); drawHL(null); drawTable(LAST); }
function apply(){ LAST=currentFilter(); zoomX=null; zoomSys=null; render(); }
document.getElementById('rzoom').addEventListener('click', ()=>{ zoomX=null; zoomSys=null; render(); });
window.addEventListener('resize', ()=>render());
document.querySelectorAll('#controls input, #controls select').forEach(el=>{
  el.addEventListener('input', apply); el.addEventListener('change', apply); });
document.getElementById('reset').addEventListener('click', ()=>{
  document.querySelectorAll('#controls input[type=number],#controls input[type=text]').forEach(e=>e.value='');
  document.getElementById('setB').checked=true; document.getElementById('setG').checked=true;
  document.querySelectorAll('.pk').forEach(e=>e.checked=false); apply(); });
document.getElementById('dl').addEventListener('click', ()=>{
  const blob=new Blob([toCSV(LAST)],{type:'text/csv'}); const a=document.createElement('a');
  a.href=URL.createObjectURL(blob); a.download='events_filtered.csv'; a.click(); });

apply();
</script></body></html>
"""


def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description="Aggregate all ProLIF events + per-event MMGBSA into tables + a dashboard.")
    ap.add_argument("--folder", default=DEF_FOLDER, help="folder of system_*_mapped dirs")
    ap.add_argument("--out-dir", default=None, help="output dir [<folder>/analysis_output]")
    ap.add_argument("--residues-file", default=DEF_RESFILE, help="pocket residues file (the 16)")
    ap.add_argument("--sets", default="Bernoulli,Gaussian")
    args = ap.parse_args()
    folder = os.path.abspath(args.folder)
    out_dir = os.path.abspath(args.out_dir) if args.out_dir else os.path.join(folder, "analysis_output")
    os.makedirs(out_dir, exist_ok=True)
    sets = [s.strip() for s in args.sets.split(",") if s.strip()]

    global POCKET_LABELS
    pocket_labels, pocket_nums = load_pocket(args.residues_file)
    POCKET_LABELS = pocket_labels
    print(f"pocket residues ({len(pocket_labels)}): {';'.join(pocket_labels)}")
    print(f"scanning {folder} ...")
    df = collect(folder, sets, pocket_labels, pocket_nums)
    if df.empty:
        sys.exit("no events found.")

    all_csv = os.path.join(out_dir, "all_events.csv")
    sc_csv = os.path.join(out_dir, "events_scored.csv")
    html = os.path.join(out_dir, "events_dashboard.html")
    canvas_html = os.path.join(out_dir, "events_dashboard_canvas.html")
    df.to_csv(all_csv, index=False)
    df[df["has_mmgbsa"] == 1].to_csv(sc_csv, index=False)
    build_html(df, html)
    build_canvas(df, canvas_html)

    ns = df["system"].nunique(); nsc = int((df["has_mmgbsa"] == 1).sum())
    print(f"\nsystems: {ns}   trials-with-events: "
          f"{df.groupby(['system','trial']).ngroups}")
    print(f"events total: {len(df)}   scored (MMGBSA): {nsc}")
    print(f"  Bernoulli: {int((df.set=='Bernoulli').sum())}  Gaussian: {int((df.set=='Gaussian').sum())}")
    print(f"\nwrote:\n  {all_csv}\n  {sc_csv}\n  {html}  (Plotly)\n  {canvas_html}  (Canvas, no WebGL)")


if __name__ == "__main__":
    main()
