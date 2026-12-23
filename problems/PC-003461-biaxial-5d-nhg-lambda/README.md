# PC-003461 · Rigidity and local bifurcation

Partial result. The negative cosmological constant analysis gives local branches and nonuniqueness. Exhaustiveness for this sign is open. The revised proof uses a positive Dirichlet inverse, zonal chart estimates, and the smooth lens superlattice.

1. **$`\Lambda > 0`$ (Complete Classification — Theorem 1):** Every smooth compact nonstatic $`U(1)^2`$-invariant vacuum near-horizon geometry ($`\mathrm{Ric}(g) = \Lambda g`$) with locally $S^3$ horizon cross-section ($`S^3`$ or any lens space $`L(p,q)`$), for arbitrary base curvature $A \in \mathbb{R}$ and both pole regimes (Case A and Case B), satisfies $`\Gamma''(x) \equiv 0`$ via exact integration by parts of the master ODE. Exhaustive root analysis yields a closed-form global bijection onto the complete degenerate 5D Kerr–dS$`_5`$ family (equal-spin and doubly-spinning extremal black holes, ultracold horizons, rotating Nariai horizons, and the singly-spinning rotating Nariai limit at $`x_2 = -x_1, k = 0`$) and its smooth lens-space quotients $`L(p,q)`$.
2. **Coordinate-Free Obstruction Invariant (Theorem 2):** The intrinsic scalar $`\mathcal{J} = \operatorname{div}_\gamma(h - \frac{d(h^2)}{2(h^2+\Lambda)}) = -\frac{1}{2}\Delta_\gamma\log[\Gamma^2(h^2+\Lambda)]`$ vanishes identically on the entire 5D Kerr–(A)dS$`_5`$ family.
3. **$`\Lambda < 0`$ (Refutation of Uniqueness & Affine-$`\Gamma`$ Rigidity — Theorem 3):** Linearization around equal-spin extremal Kerr–AdS$`_5`$ yields the $`SO(6)`$-invariant zonal Laplacian $`-\Delta_{S^6}`$ on $S^6$ with simple eigenvalues $`\lambda_n = n(n+5)`$ and Jacobi eigenfunctions $`P_n^{(2,2)}(x)`$. By Crandall–Rabinowitz (1971) bifurcation on $`C^{2,\beta}_{\mathrm{zonal}}(S^6) \to C^{0,\beta}_{\mathrm{zonal}}(S^6)`$, at every integer $n \ge 1$ a real-analytic one-parameter branch of smooth compact nonstatic $S^3$ (and all $`L(p,q)`$) vacuum near-horizon geometries bifurcates off extremal Kerr–AdS$`_5`$ at $`C_n^2 = (3 + \frac{10}{n(n+5)})|\Lambda|\Gamma_0`$, and is proved locally non-isometric to Kerr–AdS$`_5`$ via $`\mathcal{J}_1^{(n)}(x) = -\frac{\alpha_n^2}{2 U_0^{(n)}}\frac{d^2}{dx^2}[(1-x^2)^2 P_n^{(2,2)}(x)] \not\equiv 0`$.

## Contents

- `proof.md` — Complete self-contained mathematical proof (Theorems 1–3), exact perturbative tables, spectral continuation data, and verified references.
- `verify_all.py` — Independent 8-suite symbolic (SymPy) and high-precision spectral (NumPy/SciPy) verification script.
- `verification_output.txt` — Verbatim output of running `python3 -W error -B verify_all.py` (all 8 suites passing, exit code `0`).
- `log.md` — Research log documenting the literature review, derivations, sign checks, and verification history.
- `trace/session_trajectory_redacted.jsonl` — Redacted chronological trajectory of the derivation and verification process.
- `SHA256SUMS` — SHA-256 checksums for all 6 files above.

## Reproduction

Requires Python 3 with `numpy`, `scipy`, and `sympy`:

```bash
python3 -W error -B verify_all.py
shasum -a 256 -c SHA256SUMS
```

Runs all 8 verification suites in parallel using `concurrent.futures.ProcessPoolExecutor` and exits `0` with `ALL 8 VERIFICATION SUITES PASSED!`.
