# Exact Minimum CNOT Count and Computational Complexity of Ancilla-Free Pauli-Exponential and Parity-Network Synthesis

This proposal formalizes the open questions of (1) the computational complexity of ancilla-free Minimal Parity Network (`MPNP`; Amy, Azimzadeh, and Mosca, *QST* **4**, 015002, 2018), (2) sharp CNOT lower bounds and the asymptotic excess above $|S| + 1$ for structured $k$-body phase polynomials such as LABS (`arXiv:2308.02342`), and (3) tight symplectic lower bounds and sub-unity CX/term synthesis frontiers for ordered and unordered Hamiltonian simulation Pauli-exponential networks, anchored in Amy–Azimzadeh–Mosca (*QST* 2018), Cowtan et al. (*EPTCS* 2020), Paulihedral (*ASPLOS* 2022), PCOAST (*IEEE QCE* 2023), Rustiq (`arXiv:2404.03280`), Pauli Forest (`arXiv:2605.03545`), and Symphony (`arXiv:2608.11579`, *PPoPP* 2027).

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission matching `submit-problem.yml`.
- `verify.py` — Pure Python 3 standard-library binary symplectic Clifford-frame verifier in $\mathrm{Sp}(2n, \mathbb{F}_2)$, exact $\mathrm{GL}(3, \mathbb{F}_2)$ BFS optimality proofs (`4` vs `5` CX), numerical $U(4)$ verification of $0.50$ CX/term non-commuting synthesis, LABS/Hubbard/HamLib calibrations, and negative controls (`< 0.25 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
