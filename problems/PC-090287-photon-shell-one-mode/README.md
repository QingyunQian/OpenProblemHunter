# PC-90287: On the One-Mode Radial Instability Conjecture for Self-Gravitating Photon Shells

**Physics Commons Problem:** `PC-90287` (Issue `#2742`) — *The one-mode radial instability conjecture for self-gravitating photon shells*.

**Result:** Partial result — Unconditional self-adjoint operator realization and constrained reconstruction (**Theorem 1**), unconditional universal linear instability $`\operatorname{ind}(H) \ge 1`$ for every regular single-shell equilibrium (**Theorem 2**), exact infinite-dimensional-to-1D Sturm–Liouville reduction $`1 \le \operatorname{ind}(H) \le \operatorname{ind}_{H^1_0}(\mathcal{L}) < \infty`$ (**Theorem 3**), universal background geometry bounds, unconditional outer positivity, universal thin-shell one-mode theorem $`\operatorname{ind}(H) = 1`$, and turning-point continuation (**Theorem 4**), together with the first rigorous full-Hilbert-space interval-arithmetic proofs of $`\operatorname{ind}(H) = 1`$ for five explicit $`C^1`$/$`C^2`$-interior regular equilibria across all physical regimes (**Theorem 5**).

## Main Results

1. **Theorem 1 (Self-Adjoint Operator Realization & Constrained Reconstruction):** Constructs $`H = A^* A - c_4 P`$ uniquely via Kato's First Representation Theorem on $`\mathcal{D}(L) = \int_{U_3}^{U_1\oplus} H^1_0(0, T(Q))\,dQ`$ with $`\mathcal{D}(A^*) = \mathcal{D}(L^*)`$, and reconstructs unique regular constrained metric perturbations $`(\delta a, \delta\alpha)`$ obeying all linearized Einstein constraints and inner Minkowski / exterior Schwarzschild matching ($`\delta M = 0`$).
2. **Theorem 2 (Universal Unconditional Linear Instability, $`\operatorname{ind}(H) \ge 1`$, & 3-Line Master Identity):** Explicit admissible trial mode $`\psi_*(r,Q) = w(Q)\,r\,a_0(r)\,v(r,Q) \in \mathcal{D}(q_H)`$ yields the exact strictly negative energy identity

   ```math
   \langle \psi_*, H\psi_* \rangle = -\int_{r_{1-}}^{r_{1+}} \alpha_0 a_0 I_1(r)\bigl(2\beta + \beta^2 + 8\pi r^2 a_0^2 p_0\bigr)\,dr < 0
   ```

   for every regular single-shell equilibrium (and $`\operatorname{ind}(H) \ge N`$ for $N$ separated shells, plus an exact 3-line Master Identity for arbitrary 2D perturbations).
3. **Theorem 3 (Exact Infinite-Dimensional to 1D Sturm–Liouville Reduction):** Proves $`\langle\psi, H\psi\rangle \ge \mathcal{L}[y]`$ for $`y = J/(\alpha_0 a_0) \in H^1_0(r_{1-}, r_{1+})`$ (saturated by $`\psi_*`$), $`\sigma_{\mathrm{ess}}(H) \subset [0,\infty)`$, $`1 \le \operatorname{ind}(H) \le \operatorname{ind}_{H^1_0}(\mathcal{L}) < \infty`$, and exact equivalence of $\mathcal{L} Z = 0$ with the fixed-$`\bar{k}`$ linearized static Einstein ODE ($`Z(r_{1+}) \propto -dM/dr_{1-}`$).
4. **Theorem 4 (Universal Geometry, Outer Positivity, Universal Thin-Shell One-Mode Theorem & Turning-Point Continuation):** Proves $`b > 1/3`$ on $`[0, r_3]`$, unique global minimizer $`r_\Gamma`$ with $`m(r_\Gamma) > M/2`$ and $`\frac{9}{8}M < r_\Gamma < r_{1+} \le 3M`$, unconditional outer positivity $`\operatorname{ind}_{H^1_0(r_\Gamma, r_{1+})}(\mathcal{L}) = 0`$, the unconditional thin-shell one-mode theorem $`\operatorname{ind}(H) = 1`$ as $\Gamma \to 8/9$ for arbitrary regular monotone profiles via exact Picone factorization, and turning-point continuation whenever $`dM/dr_{1-} \neq 0`$.
5. **Theorem 5 (First Rigorous Infinite-Dimensional Interval-Arithmetic Certificates of $`\operatorname{ind}(H) = 1`$):** Outward-rounded `mpmath.iv` Picard–Lindelöf + Order-4 Lohner-QR ODE certification proves $`\operatorname{ind}(H) = 1`$ in the full infinite-dimensional Hilbert space for five explicit $`C^1`$/$`C^2`$-interior regular equilibria (`E1`–`E5`), including a smooth low-compactness rational plateau with $`\Gamma \in [0.7950411, 0.7951025] < 4/5`$ and a smooth bimodal core-halo shell.

## Reproduction

```bash
python3 -I verify_all.py
```

Requires Python 3.9+, `mpmath`, `sympy`, `numpy`, and `scipy` (zero network calls; completes in ~40 s with exit code `0`).
