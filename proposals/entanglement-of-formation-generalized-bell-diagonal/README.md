# Entanglement of Formation of Generalized Bell-Diagonal States (`op_a3a8680c50800797`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_a3a8680c50800797`**: determining an evaluable exact formula and optimal pure-state ensemble for the entanglement of formation $E_F(\rho_{\mathbf{p}})$ of an arbitrary Weyl–Bell-diagonal bipartite qudit state in every local dimension $d \ge 3$.

## Problem Summary

For local dimension $d \ge 3$ and $\omega_d := e^{2\pi i / d}$, define the generalized Pauli (Weyl–Heisenberg) shift and clock operators $X|j\rangle = |j + 1 \bmod d\rangle$, $Z|j\rangle = \omega_d^j |j\rangle$, and the generalized Bell basis $|\Phi_{a,b}\rangle := (I \otimes X^a Z^b)|\Phi_d\rangle$ ($a, b \in \mathbb{Z}_d$), where $|\Phi_d\rangle := d^{-1/2}\sum_{j=0}^{d-1}|j, j\rangle$. A **Weyl–Bell-diagonal state** (a point in the $d$-dimensional magic simplex $\mathcal{M}_d$) is
$$\rho_{\mathbf{p}} := \sum_{a, b \in \mathbb{Z}_d} p_{a, b} |\Phi_{a, b}\rangle\langle\Phi_{a, b}|, \qquad p_{a, b} \ge 0,\quad \sum_{a, b \in \mathbb{Z}_d} p_{a, b} = 1.$$
Its **entanglement of formation** (in bits) is the convex roof $E_F(\rho_{\mathbf{p}}) := \inf_{\rho_{\mathbf{p}} = \sum_i q_i |\psi_i\rangle\langle\psi_i|} \sum_i q_i S(\operatorname{Tr}_B |\psi_i\rangle\langle\psi_i|)$.

- **Open question:** For every local dimension $d \ge 3$ and every probability array $\mathbf{p}$ on $\mathbb{Z}_d^2$, determine an evaluable exact formula and optimal pure-state ensemble for $E_F(\rho_{\mathbf{p}})$—equivalently, evaluate Vollbrecht and Werner's phase minimum $\varepsilon_d(\mathbf{p}) := \min_{\boldsymbol{\theta} \in [0, 2\pi)^{d^2}} S(\operatorname{Tr}_B |\psi_{\mathbf{p}, \boldsymbol{\theta}}\rangle\langle\psi_{\mathbf{p}, \boldsymbol{\theta}}|)$ and its lower convex envelope $E_F(\rho_{\mathbf{p}}) = \operatorname{co}\varepsilon_d(\mathbf{p})$.
- **Best known results (as of December 2026):**
  - *Exact $d = 2$ and isotropic $d \ge 3$ subfamilies:* Wootters (1998) solved all two-qubit states ($d = 2$). For $d \ge 3$, Terhal and Vollbrecht (2000) and Fei and Li-Jost (2006) solved the one-parameter isotropic line $p_{0,0} = F$, $p_{a,b} = (1-F)/(d^2-1)$ (whose convex hull develops a nonanalytic linear tail on $F \in [\frac{4(d-1)}{d^2}, 1]$), and Fang (`arXiv:2610.00187v2`, December 13, 2026) proved $E_C = E_F$ along the isotropic line (while Adesso–Fang `arXiv:2612.26557v1` proved $E_C = E_F$ for all $2 \times d$ states).
  - *Unresolved general simplex ($d \ge 3$):* Beyond the one-dimensional isotropic slice and trivial separable Weyl-line mixtures, neither $\varepsilon_d(\mathbf{p})$ nor $\operatorname{co}\varepsilon_d(\mathbf{p})$ is known. Even the exact zero locus $E_F(\rho_{\mathbf{p}}) = 0$ (the separable boundary inside $\mathcal{M}_d$) remains unresolved: Popp and Hiesmayr (*Sci. Rep.* **13**, 2037, 2023) left $22.6\%$ of sampled PPT Bell-diagonal ququart ($d = 4$) states unclassified between separable and bound entangled. Meanwhile, Chen–Albeverio–Fei (2005) lower bounds via partial-transpose and Fourier realignment norms already certify strictly positive $E_F > 0$ on explicit PPT bound-entangled qutrit states (such as the symmetric cross state $p_{0,0} = 1/6$, $p_{0,1}=p_{0,2}=p_{1,0}=p_{2,0}=5/24$, where $\lambda_{\min}(\rho^\Gamma) = +0.004719 > 0$ yet $\|\mathcal{R}(\rho)\|_1 = 7/6 > 1$, yielding $E_F \in [0.035675, 0.434915]$ bits).

## Files

- `verify.py`: Pure Python 3 standard library calibration suite (Weyl–Bell basis and finite-Weyl twirl verification, exact $d = 2$ Wootters and $d = 3, 4$ isotropic benchmarks, exact Fourier-vs-SVD realignment and Jacobi partial-transpose checks, PPT bound-entangled qutrit cross-state certification, non-isotropic $d = 3, 4$ EoF brackets, and `--check-json` checker).
- `verification_output.txt`: Verbatim output of `python3 -B verify.py`.
- `title.txt` / `issue.md`: Physics Commons `[New problem]` issue title and exact 12-heading submission body.

## Usage

Run the deterministic calibration suite:
```bash
python3 -B verify.py
```

Check a candidate generalized Bell-diagonal state, phase vector, or proposed $E_F$ value:
```bash
python3 -B verify.py --check-json candidate.json
```
