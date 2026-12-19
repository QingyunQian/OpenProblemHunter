# Rigorous Proof of the Berezinskii–Kosterlitz–Thouless Phase in the 2D Spin-$1/2$ Quantum $XY$ Model

This proposal formalizes the classic mathematical physics open problem of rigorously proving algebraic decay of two-point spin correlations and a strictly positive thermodynamic helicity modulus (spin stiffness) at low positive temperature in the two-dimensional spin-$1/2$ quantum $XY$ model on $\mathbb{Z}^2$, extending Fröhlich–Spencer (*CMP* 1981) and modern classical height-duality proofs (Lammers 2022; Aizenman–Harel–Peled–Shapiro `arXiv:2110.09498`; van Engelenburg–Lis *CMP* 2023) to the non-commuting spin-$1/2$ quantum Hamiltonian, anchored in Mermin–Wagner (*PRL* 1966), Dyson–Lieb–Simon (*JSP* 1978), Kennedy–Lieb–Shastry (*PRL* 1988), Ding–Makivić (*PRB* 1990), and Harada–Kawashima (*PRB* 1997; *JPSJ* 1998).

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission matching `submit-problem.yml`.
- `verify.py` — Exact diagonalization calibration on $4 \times 2$ and $3 \times 3$ periodic tori verifying $\mathrm{U}(1)$ symmetry, bipartite FM/AFM equivalence vs. non-bipartite frustration, exact twisted-free-energy vs. Kubo/Matsubara helicity modulus identity, and thermal crossover across $T_{\mathrm{KT}}/J = 0.3427(2)$ (`< 1.3 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
