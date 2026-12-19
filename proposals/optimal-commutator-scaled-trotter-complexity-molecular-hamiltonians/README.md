# Optimal Commutator-Scaled Second-Order Suzuki–Trotter Complexity of Active-Space Molecular Hamiltonians

This proposal formalizes the open problem of minimizing certified second-order Suzuki–Trotter gate complexity $R_{\mathrm{tot}} = r \cdot C_{\mathrm{step}}$ for active-space electronic-structure Hamiltonians via $\hat{N}$-BLISS symmetry shifts, fast-forwardable Cartan-subalgebra (CSA / Fermionic Gaussian / DF / FFF) fragment decompositions, global fragment ordering, and tighter fixed-$\eta$ commutator bounds, anchored in Kivlichan et al. (*PRL* **120**, 110501, 2018; *Quantum* **4**, 296, 2020), Childs et al. (*PRX* **11**, 011020, 2021), Su–Huang–Campbell (*Quantum* **5**, 495, 2021), Yen–Izmaylov (*PRX Quantum* **2**, 040320, 2021), Martínez-Martínez–Yen–Izmaylov (*Quantum* **7**, 1086, 2023), Oumarou et al. (*Quantum* **8**, 1371, 2024), and Morgan et al. (`arXiv:2612.19465`).

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission matching `submit-problem.yml`.
- `verify.py` — Independent Python + NumPy/SciPy verification suite checking exact rational Signed-Cayley orthogonality, CSA fast-forwardability, $\hat{N}$-BLISS invariance, exact `expm` $S_2(t)$ error vs. Childs et al. Proposition 10 bounds, and live benchmark costs (`< 0.05 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
