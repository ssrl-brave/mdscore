#!/usr/bin/env python
"""
mmgbsa_events.py  --  per-event MM-GBSA / MM-PBSA binding free energies.

For every "event" detected by the ProLIF event analysis (prolif_events.py), this
runs an MMPBSA.py calculation using ONLY that event's frames, so each event gets
its own binding free energy +/- std. It does this for BOTH event sets
(Bernoulli and Gaussian) and can compute GB (MM-GBSA), PB (MM-PBSA), or both.

WHY per event: an event is a stretch of frames where a particular set of residues
is engaged with the ligand. Its binding energy over just those frames is more
meaningful than a single number over the whole trajectory.

INPUTS per trial (already produced by the pipeline):
  protein.nc, protein.top                    dry complex trajectory + topology
  mmgbsa/com.prmtop, rec.prmtop, ligand.prmtop   MMPBSA topologies (dry complex,
                                             receptor, ligand). If absent they are
                                             built with ante-MMPBSA.py from
                                             ../../mdout.parmed/system_hmass.top.
  prolif/<set>/events.csv                     events (start_frame, end_frame, ...)

FRAMES: events.csv frames are converted to 1-based cpptraj frames by adding
--frame-offset (default 1, because the current events.csv is 0-based). MMPBSA is
run with startframe/endframe = the event's 1-based range, interval 1 (all frames).
[The upstream frame/cluster/residue numbering discrepancies are to be fixed later;
this script just needs frames to start at 1.]

PARALLELISM: each event's MMPBSA is an independent single-process job; --cores
runs that many events concurrently. (mdpipe also has MPI, but with ~40 events per
trial, event-level parallelism keeps all cores busy without MPI oversubscription.)

RUN MODES (paths are not hard-coded to any user):
  --trial-dir  DIR    one trial directory (has protein.nc)
  --system-dir DIR    one mapped system -> all its analysis_output/trial_*
  --all        DIR    a folder of mapped systems -> every system, every trial

OUTPUTS (in  analysis_output/MMGBSA/<trial>/):
  Bernoulli/ , Gaussian/     per-event working dirs (event_<id>/FINAL_RESULTS.dat)
  <set>_results.csv          per event: group, frames, residues, GB/PB mean+std
  mmgbsa_events.html         interactive plot (events + recurrence groups)
  timing.txt                 wall-clock timing for the trial

USAGE
  conda activate mdpipe
  python mmgbsa_events.py --system-dir <system_mapped> --method gb --cores 16
  python mmgbsa_events.py --system-dir <system_mapped> --method both --cores 16
  python mmgbsa_events.py --all <folder_of_systems> --method gb --cores 32
"""
import argparse
import csv
import glob
import json
import os
import re
import shutil
import subprocess
import sys
import time


# --------------------------------------------------------------------------- #
#  MMPBSA input + result parsing
# --------------------------------------------------------------------------- #
def mmpbsa_input(method, start, end):
    """MMPBSA.py input restricted to an event's 1-based frame range."""
    txt = ("Per-event MMPBSA (frames %d-%d)\n&general\n"
           "  startframe=%d, endframe=%d, interval=1,\n"
           "  keep_files=0,\n/\n" % (start, end, start, end))
    if method in ("gb", "both"):
        txt += "&gb\n  igb=8, saltcon=0.1,\n/\n"
    if method in ("pb", "both"):
        txt += "&pb\n  istrng=0.100, radiopt=0,\n/\n"
    return txt


def parse_results(path):
    """Return {'gb': (mean, std), 'pb': (mean, std)} for whichever ran."""
    out = {}
    section = None
    if not os.path.isfile(path):
        return out
    for line in open(path):
        s = line.strip()
        if s.startswith("GENERALIZED BORN"):
            section = "gb"
        elif s.startswith("POISSON BOLTZMANN"):
            section = "pb"
        elif s.startswith("DELTA TOTAL") and section:
            p = s.split()
            try:
                out[section] = (float(p[2]), float(p[3]))
            except (IndexError, ValueError):
                pass
    return out


# --------------------------------------------------------------------------- #
#  per-event worker (module level -> picklable for multiprocessing)
# --------------------------------------------------------------------------- #
def run_event(task):
    (mmpbsa_bin, com, rec, lig, traj, method, start, end, workdir, force) = task
    t0 = time.time()
    dat = os.path.join(workdir, "FINAL_RESULTS.dat")
    if not force:
        res = parse_results(dat)
        need = {"gb"} if method == "gb" else {"pb"} if method == "pb" else {"gb", "pb"}
        if need.issubset(res):
            return (workdir, res, "cached", 0.0)
    os.makedirs(workdir, exist_ok=True)
    for f in glob.glob(os.path.join(workdir, "_MMPBSA_*")):   # clean stale temp
        try:
            os.remove(f)
        except OSError:
            pass
    inp = os.path.join(workdir, "mmpbsa.in")
    open(inp, "w").write(mmpbsa_input(method, start, end))
    cmd = [sys.executable, mmpbsa_bin, "-O", "-i", inp, "-o", "FINAL_RESULTS.dat",
           "-cp", com, "-rp", rec, "-lp", lig, "-y", traj]
    log = open(os.path.join(workdir, "mmpbsa.log"), "w")
    rc = subprocess.run(cmd, cwd=workdir, stdout=log, stderr=subprocess.STDOUT).returncode
    log.close()
    res = parse_results(dat)
    return (workdir, res, "ok" if rc == 0 else f"exit{rc}", time.time() - t0)


# --------------------------------------------------------------------------- #
#  topology handling
# --------------------------------------------------------------------------- #
def protein_nres(protein_top, atoms=False):
    """Number of protein residues (for the ante-MMPBSA receptor mask), or the
    total atom count if atoms=True (used to detect a stale/solvated topology)."""
    import mdtraj as md
    try:
        top = md.load_prmtop(protein_top)
    except Exception:
        return None
    return top.n_atoms if atoms else len([r for r in top.residues if r.is_protein])


def ensure_topologies(tdir, ante_bin):
    """Return (com, rec, lig) prmtop paths, generating them if needed.
    com must be the DRY complex (matching protein.nc); if a stale/solvated com is
    found (atom count != protein.top) it is rebuilt."""
    mg = os.path.join(tdir, "mmgbsa")
    com = os.path.join(mg, "com.prmtop")
    rec = os.path.join(mg, "rec.prmtop")
    lig = os.path.join(mg, "ligand.prmtop")
    protein_top = os.path.join(tdir, "protein.top")
    ndry = protein_nres(protein_top, atoms=True)             # dry complex atom count
    if all(os.path.isfile(p) for p in (com, rec, lig)) \
       and ndry and protein_nres(com, atoms=True) == ndry:
        return com, rec, lig
    sysdir = os.path.dirname(os.path.dirname(tdir))          # .../<system>
    hmass = os.path.join(sysdir, "mdout.parmed", "system_hmass.top")
    if not os.path.isfile(hmass):
        raise FileNotFoundError(
            f"MMPBSA topologies missing/stale in {mg} and cannot build them: "
            f"{hmass} not found/readable.")
    nres = protein_nres(protein_top)
    if not nres:
        raise RuntimeError(f"could not count protein residues in {protein_top}")
    os.makedirs(mg, exist_ok=True)
    for p in (com, rec, lig):                                # drop any stale ones
        if os.path.isfile(p):
            os.remove(p)
    shutil.copy(hmass, os.path.join(mg, "system_hmass.top"))
    cmd = [sys.executable, ante_bin, "-p", "system_hmass.top",
           "-m", f":1-{nres}", "-s", ":WAT,Na+,Cl-",
           "-c", "com.prmtop", "-r", "rec.prmtop", "-l", "ligand.prmtop",
           "--radii", "mbondi3"]
    subprocess.run(cmd, cwd=mg, check=True)
    return com, rec, lig


# --------------------------------------------------------------------------- #
#  per-trial driver
# --------------------------------------------------------------------------- #
def read_events(events_csv, offset):
    events = []
    with open(events_csv) as fh:
        for row in csv.DictReader(fh):
            s = int(row["start_frame"]) + offset
            e = int(row["end_frame"]) + offset
            resnums = set(int(m) for m in re.findall(r"(\d+)", row["residues"] or ""))
            events.append(dict(
                event_id=int(row["event_id"]),
                group=int(row["recurrence_group"]),
                group_size=int(row.get("group_size", 1)),
                residues=row["residues"], n_residues=int(row["n_residues"]),
                resnums=resnums, start=s, end=e, n_frames=e - s + 1))
    return events


def fmt_hms(sec):
    sec = int(round(sec))
    h, r = divmod(sec, 3600); m, s = divmod(r, 60)
    return (f"{h}h{m:02d}m{s:02d}s" if h else f"{m}m{s:02d}s" if m else f"{s}s")


def process_trial(tdir, args, mmpbsa_bin, ante_bin):
    traj = os.path.abspath(os.path.join(tdir, "protein.nc"))
    if not os.path.isfile(traj):
        print(f"  [skip] no protein.nc in {tdir}")
        return None
    com, rec, lig = ensure_topologies(tdir, ante_bin)
    com, rec, lig = map(os.path.abspath, (com, rec, lig))

    # outputs go inside the trial's own folder:  <trial>/MMGBSA/
    out_root = os.path.join(tdir, "MMGBSA")
    os.makedirs(out_root, exist_ok=True)

    ntgt = len(args.res_nums)
    tasks, meta = [], []
    for setname in args.sets:
        ev_csv = os.path.join(tdir, "prolif", setname, "events.csv")
        if not os.path.isfile(ev_csv):
            print(f"  [skip] {setname}: no events.csv")
            continue
        n_all = 0
        for ev in read_events(ev_csv, args.frame_offset):
            n_all += 1
            if args.res_nums:                       # keep only events touching a target residue
                present = sorted(args.res_nums & ev["resnums"])
                if not present:
                    continue
                ev["targets_present"] = present     # residue NUMBERS of the 16 present
                ev["pct_targets"] = round(100.0 * len(present) / ntgt, 1)
            else:
                ev["targets_present"] = sorted(ev["resnums"])
                ev["pct_targets"] = 100.0
            wd = os.path.abspath(os.path.join(out_root, setname, f"event_{ev['event_id']}"))
            tasks.append((mmpbsa_bin, com, rec, lig, traj, args.method,
                          ev["start"], ev["end"], wd, args.force))
            meta.append((setname, ev, wd))
        if args.res_nums:
            kept = sum(1 for sn, _, _ in meta if sn == setname)
            print(f"  {setname}: {kept}/{n_all} events touch a target residue")

    if not tasks:
        print(f"  [skip] no matching events for {tdir}")
        return None
    print(f"  {len(tasks)} event calculations ({args.method}) on {args.cores} core(s)")

    import multiprocessing as mp
    results = {}
    t_start = time.time()
    if args.cores <= 1:
        for t in tasks:
            wd, res, status, dt = run_event(t)
            results[wd] = res
            print(f"    {os.path.relpath(wd, out_root)} -> {status} ({fmt_hms(dt)})")
    else:
        with mp.Pool(min(args.cores, len(tasks))) as pool:
            for wd, res, status, dt in pool.imap_unordered(run_event, tasks):
                results[wd] = res
                print(f"    {os.path.relpath(wd, out_root)} -> {status} ({fmt_hms(dt)})")
    wall = time.time() - t_start

    res_labels = args.res_labels                       # ordered target labels e.g. ASP20
    res_nums = [int(re.search(r"(\d+)", l).group(1)) for l in res_labels]
    html_data = {}
    for setname in args.sets:
        rows = [(ev, wd) for (sn, ev, wd) in meta if sn == setname]
        if not rows:
            continue
        rows.sort(key=lambda r: r[0]["start"])
        csv_path = os.path.join(out_root, f"{setname}_results.csv")
        with open(csv_path, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["event_id", "recurrence_group", "group_size",
                        "start_frame", "end_frame", "n_frames", "n_residues",
                        "event_forming_residues", "n_target_present", "pct_targets",
                        "targets_present", "gb_mean", "gb_std", "pb_mean", "pb_std"])
            data_events = []
            for ev, wd in rows:
                res = results.get(wd, {})
                gb = res.get("gb", (None, None)); pb = res.get("pb", (None, None))
                present = [l for l, n in zip(res_labels, res_nums) if n in ev["resnums"]]
                w.writerow([ev["event_id"], ev["group"], ev["group_size"],
                            ev["start"], ev["end"], ev["n_frames"], ev["n_residues"],
                            ev["residues"], len(present), ev["pct_targets"],
                            ";".join(present),
                            "" if gb[0] is None else round(gb[0], 2),
                            "" if gb[1] is None else round(gb[1], 2),
                            "" if pb[0] is None else round(pb[0], 2),
                            "" if pb[1] is None else round(pb[1], 2)])
                data_events.append(dict(
                    event_id=ev["event_id"], group=ev["group"],
                    group_size=ev["group_size"], start=ev["start"], end=ev["end"],
                    n_frames=ev["n_frames"], residues=ev["residues"],
                    present=present, pct_targets=ev["pct_targets"],
                    gb_mean=gb[0], gb_std=gb[1], pb_mean=pb[0], pb_std=pb[1]))
            html_data[setname] = data_events
        print(f"  wrote {csv_path}")

        # residue-presence matrix (event x the target residues) + per-residue %
        if res_labels:
            mpath = os.path.join(out_root, f"{setname}_residue_matrix.csv")
            with open(mpath, "w", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["event_id"] + res_labels)
                for ev, wd in rows:
                    w.writerow([ev["event_id"]]
                               + [1 if n in ev["resnums"] else 0 for n in res_nums])
                nev = len(rows)
                w.writerow(["PCT_EVENTS"]
                           + [round(100.0 * sum(1 for ev, _ in rows if n in ev["resnums"]) / nev, 1)
                              for n in res_nums])
            print(f"  wrote {mpath}")

    timing = (f"MMGBSA per-event timing\n"
              f"  trial      : {tdir}\n"
              f"  method     : {args.method}   sets: {','.join(args.sets)}\n"
              f"  events     : {len(tasks)}   cores: {args.cores}\n"
              f"  wall clock : {fmt_hms(wall)} ({wall:.1f} s)\n")
    open(os.path.join(out_root, "timing.txt"), "w").write(timing)
    print(f"  wall clock : {fmt_hms(wall)} ({wall:.1f} s)")

    try:
        sysname = os.path.basename(os.path.dirname(os.path.dirname(tdir)))
        title = f"{sysname} / {os.path.basename(tdir)}"
        write_html(html_data, args.method, title, res_labels,
                   os.path.join(out_root, "mmgbsa_events.html"))
        print(f"  wrote {os.path.join(out_root, 'mmgbsa_events.html')}")
    except Exception as e:
        print(f"  [warn] HTML skipped: {e}")
    return out_root


# --------------------------------------------------------------------------- #
#  trial resolution + main
# --------------------------------------------------------------------------- #
def resolve_trials(args):
    if args.trial_dir:
        return [os.path.abspath(args.trial_dir)]
    if args.system_dir:
        return sorted(glob.glob(os.path.join(os.path.abspath(args.system_dir),
                                             "analysis_output", "trial_*")))
    trials = []
    for sysdir in sorted(glob.glob(os.path.join(os.path.abspath(args.all), "*"))):
        trials += sorted(glob.glob(os.path.join(sysdir, "analysis_output", "trial_*")))
    return trials


def main():
    ap = argparse.ArgumentParser(
        description="Per-event MM-GBSA / MM-PBSA over ProLIF events.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--trial-dir", help="one trial dir (contains protein.nc)")
    g.add_argument("--system-dir", help="one mapped system -> all its trials")
    g.add_argument("--all", help="folder of mapped systems -> all systems/trials")
    ap.add_argument("--method", choices=["gb", "pb", "both"], default="gb",
                    help="gb = MM-GBSA, pb = MM-PBSA, both = run both")
    ap.add_argument("--sets", default="Bernoulli,Gaussian",
                    help="comma list of event sets to process")
    ap.add_argument("--cores", type=int, default=4,
                    help="events run concurrently (each MMPBSA is single-process)")
    ap.add_argument("--frame-offset", type=int, default=0,
                    help="added to events.csv frames to reach 1-based cpptraj frames "
                         "(0 = events.csv is already 1-based, the current default)")
    ap.add_argument("--residues", default=None,
                    help="comma list of pocket residues (e.g. ASP20,ILE21,PHE154). "
                         "Only events containing >=1 of these (matched by residue "
                         "NUMBER) are kept and sent to MMPBSA. Omit = all events.")
    ap.add_argument("--residues-file", default=None,
                    help="file listing pocket residues (e.g. define_pocket's "
                         "pocket_residues.txt); residue labels like ASP20 are "
                         "extracted. Combined with --residues if both given.")
    ap.add_argument("--force", action="store_true",
                    help="recompute even if FINAL_RESULTS.dat already exists")
    ap.add_argument("--mmpbsa-bin", default=None, help="path to MMPBSA.py")
    ap.add_argument("--ante-bin", default=None, help="path to ante-MMPBSA.py")
    args = ap.parse_args()
    args.sets = [s.strip() for s in args.sets.split(",") if s.strip()]
    # target pocket residues: labels (ASP20) + the set of their numbers (20) for matching.
    # Collected from --residues and/or --residues-file (labels like ASP20 extracted).
    labels = []
    if args.residues_file:
        labels += re.findall(r"[A-Za-z]{2,4}\d+", open(args.residues_file).read())
    if args.residues:
        labels += [x.strip() for x in args.residues.split(",") if x.strip()]
    seen = set(); args.res_labels = []
    for l in labels:
        L = l.upper()
        if L not in seen:
            seen.add(L); args.res_labels.append(L)
    args.res_nums = set(int(re.search(r"(\d+)", l).group(1)) for l in args.res_labels
                        if re.search(r"(\d+)", l))

    mmpbsa_bin = args.mmpbsa_bin or shutil.which("MMPBSA.py")
    ante_bin = args.ante_bin or shutil.which("ante-MMPBSA.py") or "ante-MMPBSA.py"
    if not mmpbsa_bin:
        sys.exit("ERROR: MMPBSA.py not found on PATH (activate the mdpipe env, "
                 "or pass --mmpbsa-bin).")
    # MMPBSA.py requires AMBERHOME; conda activate sets it, but set it here too
    # (derived from the MMPBSA.py location) so the script is robust either way.
    if not os.environ.get("AMBERHOME"):
        os.environ["AMBERHOME"] = os.path.dirname(os.path.dirname(mmpbsa_bin))
    print(f"AMBERHOME: {os.environ['AMBERHOME']}")

    trials = resolve_trials(args)
    if not trials:
        sys.exit("ERROR: no trial directories found.")
    print(f"MMPBSA.py: {mmpbsa_bin}")
    print(f"method: {args.method} | sets: {args.sets} | trials: {len(trials)}")
    t_all = time.time()
    for tdir in trials:
        print(f"\n=== {tdir} ===")
        try:
            process_trial(tdir, args, mmpbsa_bin, ante_bin)
        except Exception as e:
            print(f"  [error] {e}")
    print(f"\nDone. total wall clock: {fmt_hms(time.time() - t_all)} "
          f"({time.time() - t_all:.1f} s)")


# --------------------------------------------------------------------------- #
#  interactive HTML
# --------------------------------------------------------------------------- #
def write_html(html_data, method, title, res_labels, out_path):
    import plotly
    data = dict(sets=html_data, method=method, title=title, residues=res_labels)
    html = _HTML.replace("/*__PLOTLYJS__*/", plotly.offline.get_plotlyjs())
    html = html.replace("/*__DATA__*/", json.dumps(data))
    open(out_path, "w").write(html)


_HTML = r"""<!doctype html><html><head><meta charset="utf-8"><title>MMGBSA per event</title>
<style>
 body{font-family:sans-serif;margin:0;} #c{background:#f7f7f7;border-bottom:1px solid #ccc;
 padding:10px 14px;} #c label{margin-right:12px;} select,input{padding:3px 6px;} button{padding:4px 10px;cursor:pointer;}
 #hint{color:#666;font-size:12px;margin-top:6px;} .row{margin-bottom:6px;}
 table{border-collapse:collapse;font-size:12px;margin:10px 14px;} td,th{border:1px solid #bbb;
 padding:3px 6px;vertical-align:top;} th{background:#eee;}
</style><script>/*__PLOTLYJS__*/</script></head><body>
<div id="c">
 <b id="ttl"></b>
 <div class="row">
  <label>Event set: <select id="setsel"></select></label>
  <label>Energy: <select id="methsel"></select></label>
  <label>Residue (name/number): <input id="fres" size="14" placeholder="all; e.g. PHE154, 20"></label>
  <label>% of target residues: <input id="p1" size="4" placeholder="min"> <input id="p2" size="4" placeholder="max"></label>
  <button onclick="draw()">Show</button><button onclick="reset()">Reset</button>
 </div>
 <div id="hint">Top: each point = one event at its frame midpoint; bar = std over the
  event's frames; coloured by recurrence group. Bottom: which of the target (16)
  residues each shown event contains. Filters: pick a residue (name/number) to keep
  only events containing it; set % min/max to keep events containing that fraction
  of the target residues. Hover points for details.</div>
</div>
<div id="plot"></div>
<div id="heat"></div>
<div id="tbl"></div>
<script>
const DATA=/*__DATA__*/;
const PALETTE=["#1f77b4","#ff7f0e","#2ca02c","#d62728","#9467bd","#8c564b","#e377c2","#7f7f7f","#bcbd22","#17becf"];
document.getElementById("ttl").textContent=DATA.title;
const setNames=Object.keys(DATA.sets);
const methods=(DATA.method==="both")?["gb","pb"]:[DATA.method];
const methLabel={gb:"MM-GBSA (GB)",pb:"MM-PBSA (PB)"};
function opt(sel,vals,labels){const s=document.getElementById(sel);s.innerHTML="";
 vals.forEach((v,i)=>{const o=document.createElement("option");o.value=v;o.textContent=labels?labels[i]:v;s.appendChild(o);});}
opt("setsel",setNames);
opt("methsel",methods,methods.map(m=>methLabel[m]));
function toks(s){return s.split(/[,\s]+/).map(t=>t.trim().toUpperCase()).filter(t=>t.length);}
function num(id){const v=parseFloat(document.getElementById(id).value);return isNaN(v)?null:v;}
function resMatch(e,tok){return (e.present||[]).some(l=>{const L=l.toUpperCase();
 if(L===tok) return true;
 if(/^\d+$/.test(tok)) return L.replace(/\D/g,"")===tok;
 if(/^[A-Z]+$/.test(tok)) return L.replace(/[0-9]/g,"")===tok;
 return false;});}
function draw(){
 const setn=document.getElementById("setsel").value;
 const m=document.getElementById("methsel").value;
 const fres=toks(document.getElementById("fres").value);
 const p1=num("p1"),p2=num("p2");
 let evs=(DATA.sets[setn]||[]).filter(e=>
   (!fres.length||fres.some(t=>resMatch(e,t))) &&
   (p1===null||e.pct_targets>=p1)&&(p2===null||e.pct_targets<=p2));
 const groups=[...new Set(evs.map(e=>e.group))].sort((a,b)=>a-b);
 const traces=[];
 groups.forEach(g=>{
   const ge=evs.filter(e=>e.group===g && e[m+"_mean"]!==null);
   if(!ge.length) return;
   traces.push({
     x:ge.map(e=>(e.start+e.end)/2), y:ge.map(e=>e[m+"_mean"]),
     error_y:{type:"data",array:ge.map(e=>e[m+"_std"]||0),visible:true},
     text:ge.map(e=>"event "+e.event_id+" (group "+e.group+")<br>frames "+e.start+"-"+e.end+
       " ("+e.n_frames+")<br>"+e[m+"_mean"]+" &plusmn; "+(e[m+"_std"]||0)+" kcal/mol<br>"+
       e.pct_targets+"% of targets: "+(e.present||[]).join(", ")),
     hoverinfo:"text", mode:"markers", type:"scatter", name:"group "+g,
     marker:{size:11,color:PALETTE[g%PALETTE.length]}});
 });
 Plotly.react("plot",traces,{title:methLabel[m]+" per event -- "+setn+" ("+evs.length+" events)",
   xaxis:{title:"Frame (event midpoint)"},yaxis:{title:"Binding free energy (kcal/mol)"},
   height:440,hovermode:"closest",margin:{l:70,r:20,t:50,b:50}},{responsive:true});
 if(DATA.residues && DATA.residues.length){
   const x=evs.map(e=>"ev"+e.event_id);
   const z=DATA.residues.map(r=>evs.map(e=>(e.present||[]).includes(r)?1:0));
   Plotly.react("heat",[{z:z,x:x,y:DATA.residues,type:"heatmap",xgap:1,ygap:1,
     colorscale:[[0,"#f2f2f2"],[1,"#1f77b4"]],showscale:false,hoverinfo:"x+y"}],
    {title:"Target-residue presence per event (blue = present)",
     xaxis:{title:"event",automargin:true},yaxis:{automargin:true},
     height:Math.max(260,16*DATA.residues.length+120),margin:{l:80,t:50,b:60}},{responsive:true});
 }
 let h="<table><tr><th>event</th><th>group</th><th>frames</th><th>#frames</th>"+
   "<th>"+methLabel[m]+" mean</th><th>std</th><th>% targets</th><th>targets present</th></tr>";
 evs.forEach(e=>{h+="<tr><td>"+e.event_id+"</td><td>"+e.group+"</td><td>"+e.start+"-"+e.end+
   "</td><td>"+e.n_frames+"</td><td>"+(e[m+"_mean"]===null?"-":e[m+"_mean"])+
   "</td><td>"+(e[m+"_std"]===null?"-":e[m+"_std"])+"</td><td>"+e.pct_targets+
   "</td><td>"+((e.present||[]).join(", "))+"</td></tr>";});
 document.getElementById("tbl").innerHTML=h+"</table>";
}
function reset(){["fres","p1","p2"].forEach(id=>document.getElementById(id).value="");draw();}
["setsel","methsel"].forEach(id=>document.getElementById(id).addEventListener("change",draw));
["fres","p1","p2"].forEach(id=>document.getElementById(id).addEventListener("keydown",e=>{if(e.key==="Enter")draw();}));
draw();
</script></body></html>
"""


if __name__ == "__main__":
    main()
