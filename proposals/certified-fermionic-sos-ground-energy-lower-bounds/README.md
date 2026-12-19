# Certified Ground-State Energy Lower Bounds for Strongly Correlated Iron-Sulfur Clusters and the 4x4 Fermi–Hubbard Lattice via Fermionic Sum-of-Squares Relaxations

This proposal formalizes the open problem of determining sharp fermionic sum-of-squares (SOS) / dual v2RDM $N$-representability lower bounds and closing certified two-sided energy brackets on Li and Chan's $[\mathrm{Fe}_4\mathrm{S}_4(\mathrm{SCH}_3)_4]^{2-}$ ($54\text{e}/36\text{o}$) and $[\mathrm{Fe}_2\mathrm{S}_2(\mathrm{SCH}_3)_4]^{2-}$ ($30\text{e}/20\text{o}$) active spaces and the half-filled periodic $4\times 4$ Fermi–Hubbard lattice ($U = 4t$), anchored in Zhao et al. (*J. Chem. Phys.* **120**, 2095, 2004), Mazziotti (*PRL* **108**, 263002, 2012; *PRL* **130**, 153001, 2023), Hastings–O'Donnell (`arXiv:2110.10701`), Low et al. (*PRX* **15**, 041016, 2025), Rubin–Low–DePrince (`arXiv:2602.05069`), and Kumar et al. (`arXiv:2611.04496`).

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission matching `submit-problem.yml`.
- `verify.py` — Independent Python + NumPy verification suite checking exact Fock-space Hubbard dimer and 4-site ring SOS certificates, exact $T_1/T_2'$ cubic cancellation, $O(N^3)$ scaling dimensions, and published/QArena brackets (`< 0.2 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
