# Nonmaximal Scrambling from an Algebraic Stringy Horizon (PC-009565)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Problem:** [PC-009565](https://openrsi.foundation/openrsi-physics/#commons/p/PC-009565) (gravitation / black-hole-information-and-holography) · **Result:** Complete negative resolution with constructive algebraic extension and 7-suite independent verification

## Answer & Main Theorems

**No — the bare half-sided modular inclusion (HSMI) stringy horizon alone cannot account for the higher-spin string exchange that reduces the early-time OTOC Lyapunov exponent below $\lambda_{\max} = 2\pi/\beta$.**

1. **Theorem 1 (Borchers–Wiesbrock Modular Rigidity) & Corollary 1.1:** Any nonzero positive self-adjoint operator $Q \ge 0$ with $Q\Omega = 0$ and thermal boost scaling $\Delta_{\mathcal{M}}^{-is} Q \Delta_{\mathcal{M}}^{is} = e^{\kappa s} Q$ ($\kappa > 0$) satisfying $e^{iaQ}\mathcal{M}e^{-iaQ} \subseteq \mathcal{M}$ ($\forall a \ge 0$) is strictly forced to have $\kappa = 2\pi$ ($\lambda = 2\pi/\beta$). Values $\kappa > 2\pi$ violate Hadamard three-lines contractivity inside the Tomita strip $0 \le \operatorname{Im} z \le 1/2$, while $0 < \kappa < 2\pi$ violates unitarity of $J_{\mathcal{M}} e^{iaQ} J_{\mathcal{M}}$ at $\operatorname{Im} z = 1/2$. Replacing the Einstein twist $e^{i P_A P_B}$ of Penington–Tabor (`arXiv:2508.21062`) by a Regge power $e^{i\gamma(P_A P_B)^{j_0 - 1}}$ ($1 < j_0 < 2$) breaks left–right locality $[\mathcal{A}_L, \mathcal{A}_R] = 0$ and fails to capture the mandatory real-time inelasticity $\operatorname{Im}\delta/\operatorname{Re}\delta = \cot(\frac{\pi}{2}(j_0 - 1)) > 0$.
2. **Theorem 2 (Exact Collapse of HSMI & Zero Causal Depth in Large-$q$ SYK for All $0 < v < 1$):** From the exact closed-form thermal Wightman weight $G_+(\omega; v, \Delta) \propto e^{\beta\omega/2}|\Gamma(\Delta + i\frac{\beta\omega}{2\pi v})|^2$, we derive exact exponential UV decay $G_+(\omega) \sim \mathcal{C}_{v,\Delta}\omega^{2\Delta - 1} e^{-\tau_{\mathrm{fake}}\omega}$ ($\tau_{\mathrm{fake}} = \frac{\beta(1-v)}{2v} > 0$) and prove by Hahn–Banach, Cauchy–Schwarz, and Paley–Wiener analyticity that $\mathcal{S}_I = \mathcal{S}_R$ for every nonempty open time interval $I \subset \mathbb{R}$ (both bosonic CCR and fermionic CAR). Hence $\mathcal{T}(v) = 0$ and **no physical HSMI horizon exists** for any $0 < v < 1$ (resolving Section 2.5.3 of Gesteau–Liu, `arXiv:2408.12642`), even though the $O(1/N)$ retarded ladder kernel $K_R$ produces nonmaximal scrambling $\lambda_L = 2\pi v/\beta$ (geometrized only on the auxiliary fake disk $\beta_{\mathrm{fake}} = \beta/v$ of Lin–Stanford, `arXiv:2307.15725`).
3. **Theorem 3 (Spectral Non-Identifiability in Finite-$\lambda$ Holographic CFTs):** In UV-complete $\mathcal{N}=4$ SYM above $T_{\mathrm{HP}}$ (or AdS-Rindler CFT), polynomial UV spectral growth preserves the HSMI horizon at finite $\lambda > 0$, yet (a) protected subalgebras ($T_{\mu\nu}$, $1/2$-BPS) have strictly $\lambda$-independent HSMIs across all $\lambda \in (0, \infty]$ while $\lambda_L(\lambda) = \frac{2\pi}{\beta}(j_0(\lambda) - 1)$ varies continuously, and (b) even the full spectrum $\{\Delta_J(\lambda), J\}$ is shared with a non-interacting free string field GFF (`arXiv:2510.01556`) whose connected OTOC vanishes identically.
4. **Theorem 4 (Constructive Extension via One-Sided $\alpha$-Stable Lévy Subordination):** For any Regge intercept $1 < j_0 < 2$ ($\alpha = j_0 - 1 \in (0, 1)$), we prove the exact operator identity $\exp(-(-i\kappa_{\mathrm{eff}}(t) P_A P_B)^\alpha) = \int_0^\infty p_\alpha(\xi) e^{+i\kappa_{\mathrm{eff}}(t)\xi P_A P_B} d\xi$, lifting the Penington–Tabor algebra to a local, modular-covariant, Stinespring-dilated direct-integral algebra $\widetilde{\mathcal{R}}_{\mathrm{Regge}} = \int_{(0,\infty)}^\oplus \mathcal{R}_\xi\,p_\alpha(\xi)\,d\xi$ that reproduces all four-point Shenker–Stanford OTOCs (`arXiv:1412.6087`), exact tensor/free product limits, and exact inelasticity — proving explicitly that the HSMI supplies only the kinematic boost generators $P_A, P_B$ while the nonmaximal exponent $j_0 - 1$ is external $O(1/N^2)$ dynamical Regge data carried by $p_{j_0 - 1}(\xi)$.

## Reproduce

Run the self-contained 7-suite symbolic and high-precision numerical verification script (~60 s on a single core):

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
```

## Contents

- [proof.md](proof.md) — Complete mathematical proof of Theorems 1–4, Corollary 1.1, and verified references
- [verify_all.py](verify_all.py) — Deterministic 7-suite symbolic (`sympy`) and numerical (`mpmath` 50-digit, `numpy`, `scipy`) verification script
- [verification_output.txt](verification_output.txt) — Exact captured output of `verify_all.py` (`ALL 7 VERIFICATION SUITES PASSED`)
- [log.md](log.md) — Chronological research, derivation, debugging, and verification log
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl) — Full redacted session trajectory
- [SHA256SUMS](SHA256SUMS) — SHA-256 integrity manifest for all tracked files
