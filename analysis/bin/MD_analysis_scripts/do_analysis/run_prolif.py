#!/usr/bin/env python
"""
run_prolif.py
Protein-ligand interaction fingerprint (ProLIF) for a mapped MD system.

Input (already imaged + water-stripped by do_analysis step [b]):
    <base>/protein.top   (Amber topology, protein + ligand UNL)
    <base>/protein.nc    (NetCDF trajectory)

Outputs -> <out>/  (default <base>/prolif)
    interactions_per_frame.csv   one row per frame, one column per (residue, interaction)
    interaction_frequency.csv    % of frames each interaction is present
    residue_frequency.csv        % of frames each residue has ANY interaction
    fingerprint.pkl              pickled ProLIF Fingerprint
    barcode.png                  interactions over time
    lignetwork.html              2D interaction network (if it can be generated)

This is the ONLY multi-core step; choose cores with --n_jobs.

Usage (activate the ProLIF conda env first):
    python run_prolif.py --base <analysis_output/trial_1> --n_jobs 16
    python run_prolif.py --base ... --stride 10       # quick test
"""
import os
import argparse

import MDAnalysis as mda
import prolif as plf


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default="analysis_output",
                    help="folder containing protein.top / protein.nc")
    ap.add_argument("--top", default=None, help="topology (default: <base>/protein.top)")
    ap.add_argument("--traj", default=None, help="trajectory (default: <base>/protein.nc)")
    ap.add_argument("--out", default=None, help="output folder (default: <base>/prolif)")
    ap.add_argument("--lig", default="resname UNL", help="MDAnalysis ligand selection")
    ap.add_argument("--prot", default="protein", help="MDAnalysis protein selection")
    ap.add_argument("--stride", type=int, default=1, help="use every Nth frame")
    ap.add_argument("--n_jobs", type=int, default=8, help="parallel workers (1 = serial)")
    ap.add_argument("--parallel_strategy", choices=["chunk", "queue"], default=None,
                    help="strategy when n_jobs>1 (default 'chunk', the fast one)")
    args = ap.parse_args()

    top = args.top or os.path.join(args.base, "protein.top")
    traj = args.traj or os.path.join(args.base, "protein.nc")
    out = args.out or os.path.join(args.base, "prolif")
    os.makedirs(out, exist_ok=True)

    print(f"ProLIF version : {plf.__version__}")
    print(f"Topology       : {top}")
    print(f"Trajectory     : {traj}")
    print(f"Output folder  : {out}")

    # Force Amber parm7 + NetCDF so the .top extension is not misread as GROMACS.
    print("\nLoading universe...")
    u = mda.Universe(top, traj, topology_format="PARM7", format="NCDF")

    # ProLIF/RDKit need per-atom elements; an Amber prmtop may not carry them.
    if not hasattr(u.atoms, "elements"):
        try:
            u.guess_TopologyAttrs(to_guess=["elements"])       # MDAnalysis >= 2.8
        except (AttributeError, TypeError):                    # older MDAnalysis
            from MDAnalysis.topology.guessers import guess_types
            u.add_TopologyAttr("elements", guess_types(u.atoms.names))

    n_frames = len(u.trajectory)
    print(f"  frames: {n_frames}, atoms: {u.atoms.n_atoms}")

    lig = u.select_atoms(args.lig)
    prot = u.select_atoms(args.prot)
    print(f"  ligand '{args.lig}': {lig.n_atoms} atoms in "
          f"{len(lig.residues)} residue(s) -> {set(lig.residues.resnames)}")
    print(f"  protein '{args.prot}': {prot.n_atoms} atoms in {len(prot.residues)} residues")
    if lig.n_atoms == 0:
        raise SystemExit("ERROR: no ligand atoms selected. Check --lig.")
    if prot.n_atoms == 0:
        raise SystemExit("ERROR: no protein atoms selected. Check --prot.")

    print(f"\nRunning fingerprint (stride={args.stride}, n_jobs={args.n_jobs})...")
    fp = plf.Fingerprint()
    if args.n_jobs == 1:
        # serial: reliably iterates a plain slice
        fp.run(u.trajectory[0:n_frames:args.stride], lig, prot, n_jobs=1)
    else:
        # parallel: pass explicit frame INDICES (a FrameIteratorIndices). This makes
        # ProLIF's fast "chunk" strategy reset to the base reader and actually process
        # frames. Passing a *sliced* trajectory instead triggers a ProLIF 2.2.0 bug
        # (a slice has .n_frames, so traj is never reset) that yields 0 frames.
        indices = list(range(0, n_frames, args.stride))
        strategy = args.parallel_strategy or "chunk"
        fp.run(u.trajectory[indices], lig, prot,
               n_jobs=args.n_jobs, parallel_strategy=strategy)

    df = fp.to_dataframe()

    # Safety net: if a parallel run still produced nothing, fall back to serial.
    if df.shape[1] == 0 and args.n_jobs != 1:
        print("  WARNING: parallel run produced 0 interactions -- retrying serially...")
        fp = plf.Fingerprint()
        fp.run(u.trajectory[0:n_frames:args.stride], lig, prot, n_jobs=1)
        df = fp.to_dataframe()

    # ---- tabular results ----
    # frame index -> 1-based (everything downstream is 1-based; only Arup's
    # cluster NUMBERS stay as-is).
    df.index = df.index + 1
    df.index.name = "Frame"
    csv_frames = os.path.join(out, "interactions_per_frame.csv")
    df.to_csv(csv_frames)
    print(f"\nwrote {csv_frames}  ({df.shape[0]} frames x {df.shape[1]} interaction columns)")

    if df.shape[1] == 0:
        raise SystemExit(
            "No interactions detected in any frame -- check ligand/protein contact "
            "and bond/element perception."
        )

    freq = (df.mean() * 100).sort_values(ascending=False)
    freq.to_csv(os.path.join(out, "interaction_frequency.csv"), header=["percent_frames"])
    print("\nTop interactions (% of frames present):")
    print(freq.head(20).to_string())

    byres = (df.T.groupby(level=["ligand", "protein"]).sum().T.astype(bool)
             .mean() * 100).sort_values(ascending=False)
    byres.to_csv(os.path.join(out, "residue_frequency.csv"), header=["percent_frames"])
    print("\nTop residues by contact frequency (% of frames):")
    print(byres.head(15).to_string())

    fp.to_pickle(os.path.join(out, "fingerprint.pkl"))
    print(f"\nwrote {os.path.join(out, 'fingerprint.pkl')}")

    # ---- plots (best-effort; CSVs above are the primary output) ----
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        ax = fp.plot_barcode()
        fig = ax.figure if hasattr(ax, "figure") else plt.gcf()
        fig.savefig(os.path.join(out, "barcode.png"), dpi=150, bbox_inches="tight")
        plt.close(fig)
        print(f"wrote {os.path.join(out, 'barcode.png')}")
    except Exception as e:
        print(f"(barcode plot skipped: {e})")

    try:
        lig_mol = plf.Molecule.from_mda(lig)
        view = fp.plot_lignetwork(lig_mol, kind="aggregate", threshold=0.3)
        html_path = os.path.join(out, "lignetwork.html")
        if hasattr(view, "save"):
            view.save(html_path)
        else:
            with open(html_path, "w") as fh:
                fh.write(getattr(view, "data", str(view)))
        print(f"wrote {html_path}")
    except Exception as e:
        print(f"(lignetwork plot skipped: {e})")

    print(f"\nDONE. All outputs in {out}")


if __name__ == "__main__":
    main()
