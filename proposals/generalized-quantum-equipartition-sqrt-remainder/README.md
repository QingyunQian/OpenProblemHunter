# Square-Root Remainder in Generalized Quantum Asymptotic Equipartition (`op_eb5ca2d40deb7a38`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_eb5ca2d40deb7a38`**: determining whether the finite-blocklength remainder in the generalized quantum asymptotic equipartition property (AEP) of Fang, Fawzi, and Fawzi (`Commun. Math. Phys.` **407**, 208, 2026; `arXiv:2411.04035v4`) can be tightened from $O(n^{2/3}\log n)$ to the optimal i.i.d. scale $O(\sqrt{n})$.

## Problem Summary

Let $H$ be a finite-dimensional Hilbert space ($d = \dim H < \infty$), and let $\{\mathcal{A}_n \subseteq \mathcal{D}(H^{\otimes n})\}_{n \ge 1}$ and $\{\mathcal{B}_n \subseteq \mathcal{L}(H^{\otimes n})_+\}_{n \ge 1}$ be two sequences of nonempty compact, convex, permutation-invariant sets closed under tensor products whose positive polars $\mathcal{C}_+^\circ := \{X \succeq 0 : \operatorname{Tr}(XY) \le 1\ \forall Y \in \mathcal{C}\}$ are also closed under tensor products (`Assumption 24` of `FFF26`). Assume linear-growth regularity: there exists $C < \infty$ such that $D_{\max}(\rho_n\|\sigma_n) \le Cn$ and $\log_2 \operatorname{Tr}(\sigma_n) \le Cn$ for all $\rho_n \in \mathcal{A}_n$, $\sigma_n \in \mathcal{B}_n$, and $n \ge 1$.

- **Open question:** With $D(\mathcal{A}_n\|\mathcal{B}_n) := \inf_{\rho_n \in \mathcal{A}_n, \sigma_n \in \mathcal{B}_n} D(\rho_n\|\sigma_n)$, $D_H^\varepsilon(\mathcal{A}_n\|\mathcal{B}_n) := \inf_{\rho_n \in \mathcal{A}_n, \sigma_n \in \mathcal{B}_n} D_H^\varepsilon(\rho_n\|\sigma_n)$, and $D^\infty(\mathcal{A}\|\mathcal{B}) := \lim_{n\to\infty}\frac{1}{n}D(\mathcal{A}_n\|\mathcal{B}_n)$, does every fixed $\varepsilon \in (0, 1)$ admit a constant $K_\varepsilon < \infty$ (independent of $n$) such that for all sufficiently large $n$,
  $$\left|D_H^\varepsilon(\mathcal{A}_n\|\mathcal{B}_n) - n D^\infty(\mathcal{A}\|\mathcal{B})\right| \le K_\varepsilon \sqrt{n}?$$
- **Best known results:**
  - *General non-i.i.d. remainder (`FFF26`, Theorem 25 Eq. (72) & Section 7):* Establishes $-C' n^{2/3}\log_2 n\,\log_2^{1/3}(1/\varepsilon) \le D_H^\varepsilon(\mathcal{A}_n\|\mathcal{B}_n) - n D^\infty(\mathcal{A}\|\mathcal{B}) \le C' n^{2/3}\log_2 n\,\log_2^{1/3}(1/(1-\varepsilon))$ (where $C'$ depends only on $C$ and $d$), together with explicit regularization bounds $\frac{1}{m}D_M(\mathcal{A}_m\|\mathcal{B}_m) \le D^\infty(\mathcal{A}\|\mathcal{B}) \le \frac{1}{m}D(\mathcal{A}_m\|\mathcal{B}_m)$ differing by at most $\frac{2(d^2+d)\log_2(m+d)}{m}$ (`Eqs. (70)–(71)`), while explicitly leaving improvement from $O(n^{2/3}\log n)$ to $O(\sqrt{n})$ open.
  - *i.i.d. singleton benchmark (`Li14`, `TH13`, `GW26`):* For fixed i.i.d. states ($\mathcal{A}_n = \{\rho^{\otimes n}\}$, $\mathcal{B}_n = \{\sigma^{\otimes n}\}$), $D_H^\varepsilon(\rho^{\otimes n}\|\sigma^{\otimes n}) = n D(\rho\|\sigma) + \sqrt{n V(\rho\|\sigma)}\Phi^{-1}(\varepsilon) + \frac{1}{2}\log_2 n + O(1)$, showing that $\Omega(\sqrt{n})$ is tight whenever $V(\rho\|\sigma) > 0$.

## Files

- `verify.py`: Deterministic NumPy/SciPy calibration suite (`0.4345 s` runtime).
- `verification_output.txt`: Verbatim output of `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic calibration and verification suite:
```bash
python3 -W error -B verify.py
```
