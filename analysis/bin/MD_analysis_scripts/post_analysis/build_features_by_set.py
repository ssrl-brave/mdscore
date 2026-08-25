#!/usr/bin/env python
"""build_features_by_set.py -- build TWO full feature tables, one per event-detection set:
  rich_features_gaussian.csv   (event+energy features from Gaussian events only)
  rich_features_bernoulli.csv  (event+energy features from Bernoulli events only)
Non-event features (nf_ dynamics, ProLIF rf_/int_/hb_pocket, mw/hac, labels) are shared/identical.
Mirrors 1_build_features.py but with load_events() parametrised by the event set. Writes to
/home/mansur/Brave/binding_analysis/."""
import os, re, glob, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
OUT = "/home/mansur/Brave/binding_analysis"
FOLD = {"in": "/data/scratch/mansur/brave_systems/fragments_in", "out": "/home/mansur/Brave/fragments_out"}
RESFILE = "/data/mansur/mac1_boltz_inliers/least_contacts/pocket_residues.txt"
POCK = [l.upper() for l in dict.fromkeys(re.findall(r"[A-Za-z]{2,4}\d+", open(RESFILE).read()))]
PNUM = [int(re.search(r"\d+", l).group()) for l in POCK]; PSET = set(PNUM)
def num_of(s):
    m = re.search(r"(\d+)", str(s)); return int(m.group(1)) if m else None
def resnums(s): return set(int(x) for x in re.findall(r"\d+", str(s)))


def load_nf():
    rows = {}
    for folder in FOLD.values():
        for f in glob.glob(folder + "/system_*_mapped/analysis_output/*_features_numeric.csv"):
            s = re.search(r"system_(.+?)_mapped", f).group(1)
            try: d = pd.read_csv(f)
            except: continue
            r = {}
            for c in d.columns:
                if c == "System" or c.startswith("GIST") or c.startswith("Avg_Energy"): continue
                v = pd.to_numeric(pd.Series([d[c].iloc[0]]), errors="coerce").iloc[0]
                if pd.notna(v): r["nf_" + c] = float(v)
            rows[s] = r
    return pd.DataFrame(rows).T


def load_prolif():
    rows = {}
    for folder in FOLD.values():
        for m in glob.glob(folder + "/system_*_mapped"):
            s = os.path.basename(m)[7:-7]
            rf_acc = {}; if_type = {}; hb_pocket = []; ncontact = []; totc = []; maxc = []; pocket_sum = []
            for t in sorted(glob.glob(m + "/analysis_output/trial_*")):
                rf = t + "/prolif/residue_frequency.csv"; iff = t + "/prolif/interaction_frequency.csv"
                if not os.path.isfile(rf): continue
                try:
                    d = pd.read_csv(rf); d["num"] = d.protein.map(num_of)
                    for _, r in d.iterrows(): rf_acc.setdefault(r["num"], []).append(r.percent_frames)
                    ncontact.append((d.percent_frames > 5).sum()); totc.append(d.percent_frames.sum())
                    maxc.append(d.percent_frames.max()); pocket_sum.append(d[d.num.isin(PSET)].percent_frames.sum())
                except: pass
                try:
                    di = pd.read_csv(iff); di["num"] = di.protein.map(num_of)
                    for it, g in di.groupby("interaction"): if_type.setdefault(it, []).append(g.percent_frames.sum())
                    hb = di[di.interaction.isin(["HBAcceptor", "HBDonor"]) & di.num.isin(PSET)].percent_frames.sum()
                    hb_pocket.append(hb)
                except: pass
            r = {}
            for lab, n in zip(POCK, PNUM):
                vals = rf_acc.get(n, []); r["rf_" + lab] = np.mean(vals) if vals else 0.0
            for it in ["Hydrophobic", "VdWContact", "HBAcceptor", "HBDonor", "PiStacking", "PiCation", "CationPi", "Anionic", "Cationic", "HBond"]:
                v = if_type.get(it, []); r["int_" + it] = np.mean(v) if v else 0.0
            r["hb_pocket"] = np.mean(hb_pocket) if hb_pocket else 0.0
            r["n_contact_res"] = np.mean(ncontact) if ncontact else 0.0
            r["total_contact"] = np.mean(totc) if totc else 0.0
            r["max_res_freq"] = np.mean(maxc) if maxc else 0.0
            r["pocket_contact_sum"] = np.mean(pocket_sum) if pocket_sum else 0.0
            if r: rows[s] = r
    return pd.DataFrame(rows).T


def load_all_events():
    ev = [pd.read_csv(FOLD["in"] + "/analysis_output/all_events.csv"),
          pd.read_csv(FOLD["out"] + "/analysis_output/all_events.csv")]
    return pd.concat(ev, ignore_index=True)


def load_events(ev, setname):
    """Event + energy features from ONE event set (Gaussian or Bernoulli)."""
    g = ev[ev.set == setname].copy()
    sc = ev[(ev.set == setname) & (ev.has_mmgbsa == 1) & ev.gb_mean.notna()].copy()
    rows = []
    for s, gg in g.groupby("system"):
        trlen = gg.groupby("trial").end_frame.max(); tot = float(trlen.sum()) or 1.0; nt = gg.trial.nunique()
        pk = gg[gg.n_pocket > 0]; r = {"system": s}
        r["n_events"] = len(gg); r["n_pocket_events"] = len(pk); r["frac_pocket_events"] = len(pk) / max(1, len(gg))
        r["pocket_occupancy"] = pk.n_frames.sum() / tot; r["max_pocket_res"] = int(gg.n_pocket.max())
        r["mean_pocket_res"] = float(pk.n_pocket.mean()) if len(pk) else 0.0
        r["union_pocket_res"] = len(set().union(*[resnums(x) & PSET for x in gg.event_forming_residues])) if len(gg) else 0
        r["longest_pocket_frac"] = (pk.n_frames.max() / (tot / max(1, nt))) if len(pk) else 0.0
        r["n_trials_with_pocket"] = pk.trial.nunique(); r["mean_event_len"] = float(gg.n_frames.mean())
        r["event_len_std"] = float(gg.n_frames.std()) if len(gg) > 1 else 0.0
        trans = []
        for tt, gt in gg.groupby("trial"):
            seq = (gt.sort_values("start_frame").n_pocket > 0).astype(int).values
            trans.append(int(np.sum(np.abs(np.diff(seq)))) if len(seq) > 1 else 0)
        r["pocket_transitions"] = np.mean(trans) if trans else 0.0
        for lab, n in zip(POCK, PNUM):
            r["occ_" + lab] = gg.loc[gg.event_forming_residues.apply(lambda s: n in resnums(s)), "n_frames"].sum() / tot
        rows.append(r)
    ef = pd.DataFrame(rows).set_index("system")
    gb = sc.groupby("system")
    ef["best_dG"] = gb.gb_mean.min(); ef["mean_dG"] = gb.gb_mean.mean(); ef["median_dG"] = gb.gb_mean.median()
    ef["q10_dG"] = gb.gb_mean.quantile(.1); ef["dG_std"] = gb.gb_mean.std()
    ef["frac_strong_dG"] = sc.assign(strong=sc.gb_mean < -15).groupby("system").strong.mean()
    ef["n_scored_events"] = gb.size(); ef["mean_gb_std"] = gb.gb_std.mean()
    return ef


def labels_and_props():
    kv = pd.concat([pd.read_csv(f"{OUT}/../experimental_check/fragments_in/key_validation.csv"),
                    pd.read_csv(f"{OUT}/../fragments_out/experimental_check/key_validation.csv")], ignore_index=True)
    mw = {}; hac = {}
    try:
        from rdkit import Chem, RDLogger; from rdkit.Chem import Descriptors; RDLogger.DisableLog("rdApp.*")
        for r in kv.itertuples(index=False):
            if isinstance(r.key_canonical, str):
                mm = Chem.MolFromSmiles(r.key_canonical)
                if mm: mw[r.alias] = round(Descriptors.MolWt(mm), 2); hac[r.alias] = mm.GetNumHeavyAtoms()
    except Exception as e:
        print("rdkit", e)
    def truthy(v): return str(v).strip().lower() in ("true", "1", "yes")
    def cat(r, k): return k in (str(r.binding_category) if isinstance(r.binding_category, str) else "")
    L = pd.DataFrame({r.alias: dict(bound=truthy(r.fragment_bound), pocket=cat(r, "pocket"),
                                    surface=cat(r, "surface"), xtal=cat(r, "xtal"))
                      for r in kv.itertuples(index=False)}).T
    return L, pd.Series(mw), pd.Series(hac)


def main():
    print("loading shared features (nf_, ProLIF) — reads per-trial files, ~minutes ...")
    nf = load_nf(); print("  nf:", nf.shape)
    pf = load_prolif(); print("  prolif:", pf.shape)
    ev = load_all_events()
    L, mw, hac = labels_and_props()
    for setname in ["Gaussian", "Bernoulli"]:
        ef = load_events(ev, setname); print(f"[{setname}] events:", ef.shape)
        feats = ef.join(nf, how="outer").join(pf, how="outer")
        feats["mw"] = mw; feats["hac"] = hac
        feats["best_LE"] = -feats["best_dG"] / feats["hac"]; feats["mean_LE"] = -feats["mean_dG"] / feats["hac"]
        feats["bei"] = -feats["best_dG"] / (feats["mw"] / 1000.0)
        feats = feats.join(L, how="left")
        feats = feats[feats["bound"].notna()].copy()
        for c in ("bound", "pocket", "surface", "xtal"): feats[c] = feats[c].astype(bool)
        out = f"{OUT}/rich_features_{setname.lower()}.csv"
        feats.to_csv(out)
        print(f"[{setname}] wrote {out}: {feats.shape} | pocket binders {int(feats.pocket.sum())} | "
              f"systems with any {setname} event: {ef.shape[0]}")


if __name__ == "__main__":
    main()
