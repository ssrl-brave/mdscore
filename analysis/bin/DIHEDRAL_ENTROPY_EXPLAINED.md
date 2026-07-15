# Dihedral (Torsional) Configurational Entropy — Explained

This document explains what `dihedral_entropy.py` computes, what each output file
means, and the math behind the numbers. Worked example uses **Azure_Crow, trial 1**.

---

## 1. The idea in one sentence

A ligand's rotatable bonds twist during an MD simulation. The **more freely a bond
explores different angles, the more configurational entropy it has**. We measure how
spread-out each bond's rotation is and convert that spread into an entropy value.

---

## 2. What gets measured

For each **rotatable bond**, we track its **dihedral angle** (the torsion angle,
which can be anything from −180° to +180°) at every frame of the trajectory.

- A bond that stays near one angle the whole time = rigid = **low entropy**.
- A bond that swings through many angles = flexible = **high entropy**.

The bond selection (which torsions count as "rotatable") uses the standard RDKit
rotatable-bond definition — single, non-ring bonds between two non-terminal atoms.

---

## 3. The output files

| File | What it is | Use it for |
|------|------------|------------|
| **`dihedral_entropy_summary.csv`** | **The result**: total entropy for the whole ligand | The number you report |
| `dihedral_entropy_per_bond.csv` | Entropy of each rotatable bond separately | See which bond contributes what |
| `dihedral_entropy_per_bin.csv` | The full bin-by-bin Shannon calculation | See *how* the number was built |
| `rotatable_bonds.txt` | Audit: which torsions were measured / which were dropped and why | Verify the same bonds are used across systems |
| `dihedral_angles.dat` | Raw cpptraj output: the angle of each bond at each frame | Rarely need to open |
| `_dihedral.in` | The cpptraj input script used | Ignore |

**If you just want the answer:** open `dihedral_entropy_summary.csv` and read
`S_total_MM_cal_per_molK` (the entropy) and `TS_MM_kcal_per_mol` (the energy term T·S).

---

## 4. `dihedral_entropy_per_bin.csv` — the histogram + the math

This is the "show your work" file. The full 360° range of a bond is chopped into
**36 bins of 10°**. Over all trajectory frames we count how often the angle fell in
each bin.

Columns:

| Column | Meaning |
|--------|---------|
| `bond` | which rotatable bond (d1, d2, …) |
| `bin_index` | slice number, 0–35 |
| `bin_low_deg`, `bin_high_deg` | the angle range of that slice |
| `count` | how many frames had the angle in that slice |
| `fraction_p` | `count / total_frames` = probability **pᵢ** the bond sits there |
| `neg_p_ln_p_nats` | `−pᵢ · ln(pᵢ)` = that slice's contribution to the entropy |

**One row, concretely** (Azure_Crow trial 1, bin 3 = −150° to −140°):
- `count = 461` out of 5000 frames
- `fraction_p = 461 / 5000 = 0.0922`
- `neg_p_ln_p = −0.0922 × ln(0.0922) = 0.2198`

---

## 5. How the bins add up to the entropy

Step 1 — **Shannon entropy** (sum the last column over all bins of a bond):

    H = − Σ pᵢ ln pᵢ            (units: "nats", a pure number)

For Azure_Crow trial 1: H = 2.9938 nats.

Step 2 — **convert to thermodynamic entropy** by multiplying by the gas constant R:

    S = − R Σ pᵢ ln pᵢ = R · H

    S = 1.987 × 2.9938 = 5.95 cal/mol/K

Checks that always hold (verified for this file):
- `count` column sums to the total number of frames (5000)
- `fraction_p` column sums to 1.0
- `neg_p_ln_p` column sums to H (2.9938 nats)

---

## 6. Where `S = R·H` comes from

It is the **Gibbs entropy formula** from statistical mechanics. For a system
distributed over microstates with probabilities pᵢ:

    S = − k_B Σ pᵢ ln pᵢ          (k_B = Boltzmann constant, per molecule)

To express it **per mole**, multiply by Avogadro's number N_A. Since
k_B · N_A = R (the gas constant), we get, per mole:

    S = − R Σ pᵢ ln pᵢ

So **R just carries the units** — it turns the dimensionless information entropy
(nats) into a molar thermodynamic entropy:

    R = 1.987 cal/(mol·K)   =   8.314 J/(mol·K)

Here each "microstate" is a dihedral bin, and pᵢ is the fraction of MD frames the
bond spent in that bin. That is, we treat the bond's rotamer populations as the
probability distribution.

---

## 7. Miller–Madow correction (plugin vs MM)

The summary lists two totals:
- `S_total_plugin` — the raw `S = R·H` from above.
- `S_total_MM` — with a small **Miller–Madow bias correction**, which compensates
  for the fact that a finite number of frames slightly *underestimates* entropy:

      H_MM = H_plugin + (m − 1) / (2N)

  where m = number of occupied bins, N = number of frames. With thousands of frames
  the correction is tiny (5.9486 → 5.9556 here). **Report `S_total_MM`.**

---

## 8. Reading the number — reference points

For a single bond with 36 bins:

| Situation | Entropy S |
|-----------|-----------|
| Rigid (all frames in one bin, pᵢ = 1) | 0 cal/mol/K |
| Perfectly free (evenly spread over all 36 bins) | R·ln(36) = 7.11 cal/mol/K |
| Azure_Crow trial 1 (C12–N19–C18–C16) | 5.95 cal/mol/K → quite flexible |

The **total** ligand entropy in the summary is the **sum over all rotatable bonds**.
More bonds and/or more flexible bonds → larger total.

---

## 9. Temperature and T·S

Temperature does **not** change S (S depends only on the pᵢ distribution). It only
appears when we express the entropy as an **energy**:

    T·S    (kcal/mol)

which is `TS_MM_kcal_per_mol` in the summary. For Azure_Crow trial 1:
T·S = 298.15 K × 5.9556 cal/mol/K / 1000 = **1.78 kcal/mol**.

This is the bound-state configurational-entropy energy content. A full binding
ΔS would require running the same analysis on the *free* (unbound) ligand and taking
the difference — not done here (bound state only).
