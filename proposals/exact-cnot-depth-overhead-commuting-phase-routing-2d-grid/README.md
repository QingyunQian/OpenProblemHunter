# Exact Minimum CNOT Count and Swap-Depth Overhead for Commuting Controlled-Phase Routing on 2D Grids and Trees

This proposal formalizes the open questions of (1) whether architecture-aware parity-network synthesis breaks the $\Omega(n^{3/2})$ SWAP-routing bisection barrier (or what exact asymptotic separation ratio it achieves) for commuting controlled-phase QAOA layers on 2D $W \times W$ grids, and (2) Stargalla and Wagner's Conjecture 3.12 (`arXiv:2507.12199`) asking whether every $n$-vertex hardware tree admits an $\Theta(n)$-step parallel Token Meeting schedule for $K_n$ (notably on quadratic subdivided stars $\mathrm{QSST}_n$), anchored in Kivlichan et al. (*PRL* 2018), Cowtan et al. (*TQC* 2019), Childs–Schoute–Unsal (*TQC* 2019), O'Gorman et al. (2019), Nash–Gheorghiu–Mosca (*QST* 2020), Harrigan et al. (*Nature Phys.* 2021), Vandaele–Martiel–Goubault de Brugière (*QST* 2022), Bapat–Childs–Gorshkov–Schoute (*PRX Quantum* 2023), and Stargalla–Wagner (`arXiv:2507.12199`, 2025).

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission matching `submit-problem.yml`.
- `verify.py` — Pure Python 3 standard-library symbolic phase-polynomial and hardware-local SWAP/parity verifier, exact $P_3$ BFS optimality proof (`5` CX vs `7` CX), `cycle-matching-v1` scaling calibration, and parallel swap-matching verification on $P_n$ and $\mathrm{QSST}_n$ (`< 0.05 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
