# Minimum LCU 1-Norm and Qubitization QPE Walk Cost for Active-Space Electronic-Structure Hamiltonians

This proposal formalizes the open problem of determining the minimum achievable LCU 1-norm $\lambda$ (relative to symmetry-aware spectral bounds) and QROAM-balanced qubitization QPE walk cost $S_{\mathrm{QPE}} = \lceil \lambda \cdot C_{\mathrm{walk}} \rceil$ for benchmark active-space molecular Hamiltonians (Reiher FeMoco $54\text{e}/54\text{o}$, Goings P450 Compound I $63\text{e}/58\text{o}$, von Burg Ru XVIII $64\text{e}/56\text{o}$, Li–Chan $[\mathrm{Fe}_4\mathrm{S}_4]$ $54\text{e}/36\text{o}$), anchored in von Burg et al. (*PRR* **3**, 033055, 2021), Lee et al. (*PRX Quantum* **2**, 030305, 2021), Loaiza et al. (*QST* **8**, 035019, 2023; *JCTC* **19**, 8201, 2023), Cortes et al. (*PRA* **110**, 022420, 2024), Rocca et al. (*JCTC* **20**, 4639, 2024), Deka–Zak (`arXiv:2412.01338`), Caesura et al. (*PRX Quantum*, 2025), Low et al. (*PRX* **15**, 041016, 2025), and Losey et al. (`arXiv:2611.05603`).

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission matching `submit-problem.yml`.
- `verify.py` — Independent Python + NumPy verification suite checking exact $N=4$ Fock-space BLISS invariance, spectral-width lower bounds, full-Fock nuclear-norm error certificates, DF/THC/DFTHC equivalence, and exact QROAM walk costs (`< 1 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
