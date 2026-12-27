# PC-003931: Action and Generalized Volume for Timelike Observer Anchoring in de Sitter

## Problem Summary

In pure $(d+1)$-dimensional de Sitter spacetime $\mathrm{dS}_{d+1}$ of radius $L$ ($d \ge 2$), consider two points $p = (-\tau/2, r=0)$ and $q = (+\tau/2, r=0)$ on the central geodesic of a single static patch with proper-time separation $\tau > 0$. This package resolves both parts of **PC-003931** across **all** dimensions $d \ge 2$:

1. **Part I — Causal-Diamond Complexity = Action (CA) for all $d \ge 2$:**
   We evaluate the complete Lehner–Myers–Poisson–Sorkin (LMPS) gravitational action $I_{\mathrm{WDW}}(\tau) = I_{\mathrm{EH}+\Lambda} + I_{\mathrm{NB}} + I_{\mathrm{joints}} + I_{\mathrm{ct}}$ on the observer causal diamond $D(p,q) = J^+(p) \cap J^-(q)$ at fixed counterterm length scale $\ell_{\mathrm{ct}} > 0$ (Theorem 1). We derive the exact closed-form finite-$\tau$ action and its exact single-term derivative, prove finiteness at every finite $\tau > 0$ and convergence to an exact finite late-time plateau $I_\infty$ with exponentially vanishing late-time slope $dI_{\mathrm{WDW}}/d\tau = O(\tau e^{-\tau/L}) \to 0$ for every $d \ge 2$, and resolve the $d = 2$ central-limit subtlety in Fang et al. (`arXiv:2606.03049`, Appendix A) by showing that excising a worldtube $r = \varepsilon \to 0$ introduces a spurious 2D Gauss–Bonnet GHY boundary artifact $-\tau/(4G_N)$ that cancels identically against the excised solid cylinder $C_\varepsilon$ (and never arises under a non-puncturing constant-$t$ tip cutoff).

2. **Part II — Codimension-One Observer-Anchored Complexity = Anything (CAny) for all $d \ge 2$:**
   Because pure $\mathrm{dS}_{d+1}$ is maximally symmetric, all purely bulk curvature invariants are constant; genuine embedding dependence requires intrinsic and/or extrinsic geometric densities on the timelike hypersurface $\Sigma$. Fixing the timelike branch $\sqrt{h} = +i\sqrt{-h}$, canonical outward spacelike unit normal $n^\mu$ ($n_\mu n^\mu = +1$), and reference scale $\ell_r = i\ell_{\mathrm{ref}}$ ($\ell_{\mathrm{ref}} > 0$), we establish three complementary theorems:
   - **Theorem 2 (Primary All-$d$ Construction — Linear Mean Curvature $F_2 = 1 + \alpha L K$, $F_1 = 1 + \alpha_1 L K$, $\alpha > 0$, $\alpha_1 \ge 0$):** Valid for **every** $d \ge 2$ (both $F_1 = F_2$ and $F_1 \neq F_2$). Admits an exact first-order reduction with vanishing tip boundary term, strictly positive pointwise mean curvature $K > 0$ everywhere on the extremal hypersurface $\Sigma_K(\tau)$, a unique global accumulation radius $r_a(\alpha) = L x_a(\alpha)$ (closed-form in $d = 2$), strictly finite positive complexity at every finite $\tau > 0$ (with $\mathcal{C} \propto \alpha_1 L \tau^{d-1}$ as $\tau \to 0^+$), and a strictly positive asymptotic linear slope proportional to $S_{\mathrm{dS}} T_{\mathrm{dS}}$ with exponential convergence rate $\gamma_\alpha$ (exact $\gamma_\alpha \equiv \sqrt{2}$ in $d = 2$).
   - **Theorem 3 (Volume-Extremized $F_2 = 1$ with $F_1(K_{ab}K^{ab})$ — Exact Tip-Integrability Criterion & All-$d$ Finite Construction):** On the Mohan–Sybesma extremal-volume hypersurface $\Sigma_{\mathrm{vol}}$ ($K = 0$), $N = r^{d-1}f/P \to 0$ at $p, q$, yielding $K_{ab}K^{ab} = d(d-1)P^2/r^{2d}$. Consequently, $(L^2 K_{ab}K^{ab})^p$ is integrable iff $p < 1 - 1/(2d)$, so naive quadratic evaluators ($K_{ab}K^{ab}$ and $\mathcal{R}[h]$) diverge linearly ($\propto \int_0 dr/r^2$) in every $d \ge 2$. By contrast, bounded smooth densities such as $F_1^{(\mathrm{rat})} = 1 + \gamma L^2 K_{ab}K^{ab}/(1 + \mu L^2 K_{ab}K^{ab})$ ($\mu > 0, \gamma > -\mu$) and sub-critical norms $F_1^{(\mathrm{sqrt})} = 1 + \gamma L\sqrt{K_{ab}K^{ab}}$ ($\gamma > 0$) are strictly finite at every finite $\tau > 0$ and grow linearly at late times for every $d \ge 2$ with exact closed-form slopes $(1 + \gamma d/(1+\mu d))$ and $(1 + \gamma\sqrt{d})$ times the pure-volume slope.
   - **Theorem 4 (Lovelock Intrinsic Ricci Functional $F_2 = F_1 = 1 + \lambda L^2 \mathcal{R}[h]$, $\lambda > 0$ — Exact Dimensional Taxonomy):** Reduces to a depressed cubic with positive coefficients and covariant Euler–Lagrange equation $K - 2\lambda L^2 G^{ab}K_{ab} = 0$, showing Gauss–Bonnet degeneracy and tip divergence in $d = 2$, an exact finite-time bifurcation threshold $\tau_{\min}(\lambda) = \pi L\sqrt{3\lambda/(1-\lambda)}$ for $d = 3$ ($\lambda \in (0,1)$), and unique finite all-$\tau$ existence with nonzero linear late-time slope for every $d \ge 4$ and $\lambda > 0$.

**Answer to the problem's main question:** **Yes** — explicit observer-anchored codimension-one Complexity = Anything prescriptions with genuinely embedding-dependent local geometric densities (both with $F_2 \neq 1$ and with $F_2 = 1, F_1 \neq 1$) exist for every $d \ge 2$ with finite, smooth, positive complexity at every finite $\tau > 0$ and a strictly positive asymptotic linear slope, in sharp contrast to the causal-diamond action which saturates to a finite plateau with zero late-time slope in every $d \ge 2$.

## Contents

- `proof.md`: Complete, self-contained mathematical derivations and proofs of Theorems 1–4.
- `verify_all.py`: Self-contained Python verification script testing all closed-form formulas, raw Christoffel/extrinsic/intrinsic tensors, direct 2nd-order covariant ODE integration (`DOP853`), cancellation-free quadratures, small-$\tau$ scaling, tip-divergence asymptotics, and large-$\tau$ linear slopes across $d = 2, 3, 4, 5$.
- `verification_output.txt`: Exact stdout of `verify_all.py` (`ALL VERIFICATION CHECKS PASSED`, zero warnings).
- `log.md`: Research and verification log.
- `trace/session_trajectory_redacted.jsonl`: Redacted research and verification trajectory.
- `SHA256SUMS`: SHA-256 integrity manifest for all tracked files in this directory.

## Reproducibility

```bash
python3 verify_all.py
```

Requires Python 3 with `numpy` and `scipy`. Runs in ~20 seconds on a single CPU core and exits with status `0` after printing `ALL VERIFICATION CHECKS PASSED`.
