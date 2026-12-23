# PC-90253: Sharp Error Prefactor for a Collective Qubit Test Against a Cap of States

**Physics Commons Problem:** `PC-90253` (Issue `#2530`) — *Sharp error prefactor for a collective qubit test against a cap of states*.

**Result:** **Complete Solution (`Result: Solution`)** — Proves that along positive even $n$, $`n\beta_n / h_n`$ **converges** to a finite positive limit $`L_*`$ characterized by an exact strong-duality variational problem on $`L^2(-\infty, 0) \times \mathcal{P}(\mathbb{T})`$ admitting certified arbitrary-precision evaluation, and certifies in `mpmath.iv` interval arithmetic (width $`5.25 \times 10^{-14}`$):

$$
0.33672965579952517155 < \lim_{\substack{n \to \infty \\ n \text{ even}}} \frac{n \beta_n}{h_n} = L_* < 0.33672965579957766325.
$$

## Key Results

1. **Exact Strong-Duality Characterization ($`L_* = L_{\mathrm{prim}} = L_{\mathrm{dual}}`$):** Expresses the exact limit via the half-line thermal harmonic-oscillator operator $`R_- = P_- \hat{\rho}_{\mathrm{th}} P_-`$ ($`q = 1/19`$) on $`L^2(-\infty, 0)`$ and Borel probability measures $`\mu \in \mathcal{P}(\mathbb{T})`$, proving strong duality via finite-dimensional Sion's minimax theorem on nested Hermite-span subspaces padded with an explicit Legendre polynomial kernel and a two-stage sequential limit.
2. **Matching Asymptotic Lower Bound ($`\liminf_{n\text{ even}} n\beta_n / h_n \ge L_*`$):** Proved via boundary-circle phase mixtures $`\Omega_{\mu, n} = \int \sigma_{0.9, \phi}^{\otimes n}\,d\mu(\phi)`$, Cauchy–Schwarz elimination of the $l \ge K$ thermal tail ($`O(q^K/n)`$), rank-$`K`$ Sylvester reduction, an exact discrete $`[P_-, J_x]`$ commutator identity for the Krawtchouk half-line Gram matrix, and Kato's cluster trace perturbation formula.
3. **Matching Asymptotic Upper Bound ($`\limsup_{n\text{ even}} n\beta_n / h_n \le L_*`$):** Proved via an explicit double-graph orthogonal projection $`M_{n, j}`$ on typical spin sectors $`j \in \mathcal{J}_n`$, controlling the entire cap $\mathcal{C}$ uniformly via Hoeffding spin concentration and interior exponential decay $`g_m(p) \le e^{-9n(p - 19/20)}`$.
4. **Arbitrary-Precision Certified Evaluation:** Zero-inversion Hilbert-space Fenchel dual lower bound with analytic-strip periodic trapezoid quadrature error bound ($`\alpha = 0.22`$, $`N = 256`$) + Hilbert-space primal upper bound with closed-form Legendre tails in `mpmath.iv`.

## Reproduction

```bash
python3 -I verify_all.py
```

Requires Python 3.9+, `mpmath`, `numpy`, and `scipy` (zero network calls; completes in ~70–135 s with exit code `0`).
