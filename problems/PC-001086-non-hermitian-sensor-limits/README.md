# PC-001086: Joint Quantum Precision Limits of Passive Non-Hermitian Optical Sensors

**Claim:** **Full solution** establishing the exact multiparameter quantum precision limits, measurement-incompatibility frontiers, optimal single-shot linear-optical receivers, and exceptional-point (EP) / mode-nonorthogonality scaling laws for arbitrary passive non-Hermitian optical scattering sensors probed by coherent light with fixed photon budget $N$.

## Main Theorems

1. **Lemma 1 & Proposition 1 (Pure Coherent-State Output & Wigner–Smith Commutator Duality):** Proves that arbitrary passive internal losses $\Gamma_{\mathrm{int}} \succeq 0$ and arbitrary detected channel projections $\Pi$ preserve exact purity of the detected product coherent state $|\boldsymbol{\beta}(\boldsymbol{\theta})\rangle = |A(\boldsymbol{\theta})\boldsymbol{\alpha}\rangle$ with quantum geometric tensor $Q = 4 B^\dagger B = F + i U \succeq 0$. For lossless full-port sensors, conservative perturbations satisfy $F_{12} = 2\langle\{Q_1, Q_2\}\rangle$, $U_{12} = -2i\langle[Q_1, Q_2]\rangle$, whereas pairing a conservative perturbation with an infinitesimal internal-loss perturbation swaps commutator and anticommutator identically.
2. **Theorem 1 (Exact $p$-Parameter Joint Attainability & Single-Shot Linear-Optical Realization):** Proves that $\Sigma \succ 0$ is locally unbiasedly attainable (single-shot or asymptotically with arbitrary collective POVMs) iff $\exists \tilde X \in \mathbb{C}^{d \times p}$ with $2\operatorname{Re}(B^\dagger \tilde X) = I_p$ and $\Sigma \succeq \tilde X^\dagger \tilde X$, realized **single-shot** by a passive unitary interferometer $U_{\mathrm{opt}} \in U(d+r)$ with $r = \operatorname{rank}(\Sigma - \tilde X^\dagger \tilde X) \le p$ vacuum ancillas plus $p$ homodynes. Corrects `arXiv:2606.01445` Appendix B ($\Sigma = F^{-1}$ is attainable iff $U = 0$).
3. **Theorem 2 (Exact Closed-Form Two-Parameter Master Inequality & Zero-Gap Primal–Dual Holevo Bound):** Characterizes exact attainable $I_C = \Sigma^{-1}$ via $0 \prec I_C \preceq F$ and $\sqrt{\det I_C} - \sqrt{\det(F - I_C)} \le \sqrt{\det F\,(1 - \mathcal{R}^2)}$, proves the zero-gap closed-form primal–dual Holevo bound $C_H(W)$, exact D-optimal bound $\max \det I_C = \bigl(\frac{1 + \sqrt{1 - \mathcal{R}^2}}{2}\bigr)^2 \det F$, and zero-ancilla optimality ($r = 0$) for all $\mathcal{R} < 1$.
4. **Theorems 3–4 (Global Probe Optimization & Holomorphic Cauchy–Riemann No-Go Theorem):** Proves $\mathcal{Q}(N) = \operatorname{conv}$ of single-frequency rank-1 probes (Carathéodory bound $\le 4$ for $p = 2$). For same-mode $(\omega_j, \kappa_j)$ (or common $(\omega_0, \kappa)$), analyticity locks $\mathcal{R} \equiv 1$ unbreakably across all ports and polychromatic probes, yielding exact frontier $\frac{1}{\mathcal{I}_j^{\max}\Sigma_{\omega_j}} + \frac{4}{\mathcal{I}_j^{\max}\Sigma_{\kappa_j}} \le 1$ ($16\times$ $\det I_C$ boost at EP$_2$, $4096/81 \approx 50.57\times$ at EP$_3$).
5. **Theorem 5 (Localized-Perturbation Factorization & Correlation-to-Incompatibility Conversion):** Proves probe-independence of $\mu_{jk}(\omega) = \sqrt{\rho_{\mathrm{cl}}^2 + (1-\rho_{\mathrm{cl}}^2)\mathcal{R}^2}$ via the generalized optical theorem, and proves wavefront phase tuning to $\Phi = \pi/2$ ($\rho_{\mathrm{cl}} = 0, \mathcal{R} = \mu_{jk}$) strictly beats classical correlation ($\Phi = 0$) for every $\mu_{jk} \in (0, 1)$.
6. **Theorems 6–8 (Universal Passive EP$_2$ Four-Class Dichotomy, General EP$_n$ Jordan Collapse, Petermann Scaling & Polychromatic Escape):** Classifies all parameter pairs of any lossless 2-mode passive EP$_2$ sensor via canonical Pauli Wigner–Smith operators (Classes I–IV, with Class II strictly optimal at intermediate non-normality $\eta_D^* = 1/2$ [$27/16\times$ DP] and $\eta_A^* = 1/3$ [$27/32\times$ DP variance]); proves rank-1 passivity–compatibility dichotomy at general EP$_n$; proves smoothness across $V = V_{\mathrm{EP}}$ despite $K_P(V) \to \infty$ and super-multiplicative $7.170\times$ 2-tone and $\mathcal{R} = 0$ 3-tone polychromatic enhancements for non-holomorphic $(\omega_0, \ln\gamma)$.

## Contents

- [`proof.md`](proof.md): Complete self-contained mathematical proof of Lemma 1, Proposition 1, and Theorems 1–8.
- [`verify_all.py`](verify_all.py): Independent symbolic (`SymPy`) and numerical (`NumPy`/`SciPy`) verification suite (35/35 checks passing to machine precision).
- [`verification_output.txt`](verification_output.txt): Verbatim output of `python3 -B verify_all.py`.
- [`log.md`](log.md): Investigation and audit log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted solver trajectory.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums of all tracked files.

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B verify_all.py
shasum -a 256 -c SHA256SUMS
```
