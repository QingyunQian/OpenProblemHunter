# Strict Additivity of the Mixed-State Bosonic Stellar Rank under Tensor Products

This proposal formalizes the foundational non-Gaussian quantum-optics open problem posed by Chabaud and Mehraban (*Quantum* **6**, 831, 2022, Section 4.1) and still open in the 2026 resource-theoretic framework of Hahn, Garnier, Ferrini, Ferraro, and Chabaud (*Quantum* **10**, 2095, 2026, Section 3.2): whether the exact minimax convex-roof **mixed-state stellar rank** $r^\star(\bm{\rho}) := \inf_{\bm{\rho} = \sum_i p_i |\bm{\psi}_i\rangle\langle\bm{\psi}_i|} \sup_i r^\star(|\bm{\psi}_i\rangle)$ is strictly additive under tensor products, $r^\star(\bm{\rho} \otimes \bm{\sigma}) = r^\star(\bm{\rho}) + r^\star(\bm{\sigma})$, for all finite-rank mixed bosonic states $\bm{\rho}, \bm{\sigma}$—or whether entangled multimode Gaussian decompositions permit strict subadditivity (already in the minimal case $r^\star(\rho) = r^\star(\sigma) = 1$ with $r^\star(\rho \otimes \sigma) = 1$).

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission.
- `verify.py` — Quantitative calibration and negative-control suite verifying pure-state Segal–Bargmann additivity and beam-splitter invariance, the Chabaud–Mehraban (2022, Eq. (95)) phase-averaged coherent-state control, exact algebraic additivity for finite-support lossy single-photon states, exact single- and two-mode stellar fidelity witnesses ($f_0^\star(|1\rangle) = \frac{3\sqrt{3}}{4e}$, entangling TMSV and rank-$1$ enhancements, and the explicit open-gap regime for thermalized single-photon states), and the Hahn et al. (2026) fixed-$\varepsilon$ approximate stellar-rank non-subadditivity control (`~ 1.2 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
