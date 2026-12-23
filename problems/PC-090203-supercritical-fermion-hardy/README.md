# PC-90203: Sharp Endpoint Asymptotics, Uniform Second-Nearest-Neighbor Stability, and Spinless BCS Pairing for 3D Supercritical Fermionic Hardy Inequalities

Unconditional partial resolution of Physics Commons `PC-90203` (GitHub Issue `#2135`), establishing five theorems:

1. **Theorem 1 (Exact $a \to 0^+$ limit — Fermi-ball asymptotic optimality):** $`\lim_{a \to 0^+} A(a)/a = 3\pi/2`$ ($`\lim_{a \to 0^+} A(a)/F(a) = 1`$).
2. **Theorem 2A (Uniform Endpoint Second-Nearest-Neighbor Hardy Inequality):** Universal $`C_2 > 0`$ such that $`\sum_{i=1}^N \int |\Psi(X)|^2 / \tau_{i,2}(X)^{2s}\,dX \le C_2 K_N(\Psi)`$ for all $N \ge 3$ and all $`s \in [9/4, 5/2]`$ (uniformly up to the $s = 5/2$ endpoint).
3. **Theorem 2B (Exact $a \to 2^-$ limit — Two-body odd-pair asymptotic optimality):** $`\lim_{a \to 2^-} A(a)/P(a) = 1`$ ($`\lim_{a \to 2^-} A(a)/(2-a)^2 = 9\pi/4`$).
4. **Theorems 3A & 3B (Whole-Space Spinless BCS Variational Principle & Universal $`p`$-Wave Cooper Instability):** Rigorous proof of $`A(a) \le Q_{\mathrm{BCS}}(n, \alpha)`$ and $`\inf Q_{\mathrm{BCS}}(a) < F(a)`$ for every $`a \in (0, 2)`$.
5. **Theorem 3C (50-Digit Interval-Certified Extension of $`A(a) < P(a)`$ to $`(0, 0.748615]`$):** Closed-form elementary shell kernels $`B_0, B_1`$, exact $\ell = 2$ Bochner Hardy constant $`H_7(3+a)`$, and 50-digit `mpmath.iv` adaptive bisection (169 cells; plus independent zero-$`V_2`$ pure-radial $e^{i\phi}$ certificate on $`[0.74854895, 0.74859]`$ in 128 cells).

## Reproduction
```bash
python3 -I verify_all.py
shasum -a 256 -c SHA256SUMS
```
