# PC-005100: Transverse Scaling Exponents and Spacetime Completions of Five-Dimensional Constant-Electric-Field Extremal Horizons

- **Physics Commons ID:** `PC-5100` (`PC-005100`)
- **Field:** `gravitation`
- **Status:** Complete analytical & computational resolution

## Summary of Main Results

We solve PC-5100 for all nonhomogeneous $U(1)^2$-invariant ($c_1 \neq c_2$) rotating $S^3$ near-horizon geometries with constant nonzero co-rotating electric field constructed by Colling and Liu (`arXiv:2606.26263`, Sec. 4) in 5D Einstein–Maxwell–Chern–Simons theory across all Chern–Simons couplings $\lambda$:

1. **Exact GNC Gauge Quotient & Spectrum at $\lambda = 1$ (Minimal 5D Supergravity):** After completely quotienting residual Gaussian null coordinate diffeomorphisms and electromagnetic gauge modes, dimensional reduction to the 3D $G_{2(+2)}/SO(4)$ symmetric-space sigma model proves analytically that **every** gauge-inequivalent scaling exponent on all three nonhomogeneous $\lambda = 1$ branches (SUGRA Family 1, Region I, Region V) is a non-negative integer $\gamma \in \mathbb{Z}_{\ge 0}$, controlled by the 8 eigenvalues $|\mu| \in \{0,0,0,1,1,1,1,2\}$ of $|\operatorname{ad}_N|$ on $\mathfrak{p} = \mathfrak{g}_{2(+2)}/\mathfrak{so}(4)$. Universal physical multiplicities are **5** at $\gamma = 0$, **7** at $\gamma = 1$ (6 traceless + 1 nonzero Li–Lucietti MTS expansion $\Theta \neq 0$), and **8** at every integer $\gamma \ge 2$.
2. **Complete Nonhomogeneous Spectra for $\lambda \neq 1$:** High-precision Chebyshev–Gauss collocation of the raw 5D linearized EMCS quadratic pencil (benchmarked against Horowitz–Santos `arXiv:2411.07295` analytic 5D RN to $10^{-15}$ and their rotating $\lambda = 0$ benchmark to 6/6 digits: $\gamma_0 = 0.37709498, \gamma_1 = 0.47806906$) determines the full 8-channel spectrum:
   - **$\lambda = 0$ Family 1:** 2 universal exact integer channels ($\gamma \in \mathbb{Z}_{\ge 1}$) + 6 non-integer channels (positive irrational $\gamma_0 \in (0, 1/2)$ on the blue branch $q^2 > c_1 c_2 / 2$; negative and complex BF-violating $\gamma = -\frac{1}{2} \pm i\nu$ on the orange branch $q^2 < c_1 c_2 / 2$).
   - **$\lambda = 0$ Family 2 ($F^2 = 0$):** 4 exact integer channels + 4 strictly positive non-integer channels across $0 < q^2 < 2c_1 c_2$, collapsing to all 8 integers in the vacuum limit $q^2 = 2c_1 c_2$.
   - **General $0 < \lambda < 1$:** 2 universal integer channels + 6 non-integer channels (positive irrational in Regions I, V and upper Region II; negative in lower Region II and Region III).
   - **General $\lambda > 1$:** 2 universal integer channels + 6 non-integer channels, with negative and/or complex BF-violating modes in **all three** regions (I, IV, V).
3. **Smooth Transverse Extension Criterion:** Only positive integer modes $\gamma \in \mathbb{Z}_{\ge 1}$ (modulo pure gauge at $\gamma = 1$) can occur in a $C^\infty$ transverse extension. At $\lambda = 1$, all 8 channels are smooth positive integers; at $\lambda \neq 1$, generic exterior asymptotics excite non-integer $0 < \gamma < 1$ modes ($C^0$, non-$C^1$ horizons with diverging tidal forces) or negative/BF-violating modes.
4. **Spacetime Completions & Concrete $\lambda = 1$ Six-Charge KK Black Hole Test:** Using the $SL(2,\mathbb{R})$-invariant 4D Einstein-frame warp factor $[x^4]\,\Omega_4(x)^2$ along primitive Hopf fibers $m_1 \pm m_2$:
   - **Nonhomogeneous $\lambda = 1$ Family 1 ($c_1 \neq c_2$): NO** — strictly obstructed ($[x^4]\,\Omega_4^\pm < 0$ on both Hopf fibers, ruling out Tomizawa–Mizoguchi six-charge KK black holes; and $\Gamma'' = 2(c_1 - c_2)^2 > 0$ ruling out asymptotically flat CCLP).
   - **Nonhomogeneous $\lambda = 1$ Region V ($\kappa < -3$) and Region I ($\kappa > \sqrt{3}$): YES** — realized explicitly inside the fast-rotating ($a = m$) Tomizawa–Mizoguchi (`arXiv:1210.6723`) six-charge KK black hole family **if and only if** $u = c_1/c_2 + c_2/c_1 > 2$ satisfies
     $$P_{\text{TM}}(u, \kappa) = -(u^2 - 2) + \frac{2(\kappa - 1)(\kappa + 2)^2}{(\kappa + 1)^3}\,u + \frac{2(\kappa + 3)(\kappa^2 - 3)}{(\kappa + 1)^3} > 0,$$
     generalizing Kunduri–Lucietti's vacuum Rasheed golden-ratio window ($\kappa \to \pm\infty$). Matched solutions have smooth $S^3$ horizons ($s_1 = s_2 = 1$), globally regular CTC-free exteriors ($r > m$), all six asymptotic charges nonzero and independent, and Taub–NUT / squashed-$S^3$ Kaluza–Klein asymptotics ($\Delta x^5 = 8\pi |P|$).

## Directory Contents

- `proof.md`: Complete self-contained mathematical proof (Theorems 1–5).
- `verify_all.py`: Self-contained Python verification script running all 6 independent computational and symbolic suites.
- `verification_output.txt`: Exact verbatim output of `verify_all.py`.
- `log.md`: Concise research and verification log.
- `trace/session_trajectory_redacted.jsonl`: Sanitized research trajectory.
- `SHA256SUMS`: SHA-256 checksums of all tracked files in this directory.

## Reproduction

```bash
python3 verify_all.py
```

Requires Python 3 with `numpy`, `scipy`, and `sympy`.
