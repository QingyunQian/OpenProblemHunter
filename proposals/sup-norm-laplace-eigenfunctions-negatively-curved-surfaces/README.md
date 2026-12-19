# Pointwise $L^\infty$ Sup-Norm Conjecture and Power-Saving Problem for Laplace–Beltrami Eigenfunctions on Compact Negatively Curved Surfaces

This proposal formalizes the landmark pointwise localization problem in quantum chaos and semiclassical spectral theory: whether $L^2$-normalized Laplace–Beltrami eigenfunctions $-\Delta_g \psi_\lambda = \lambda^2 \psi_\lambda$ on a compact connected smooth surface $(M, g)$ of strictly negative Gaussian curvature $K_g < 0$ satisfy (1) **any polynomial power saving** $\|\psi_\lambda\|_{L^\infty(M)} \le C \lambda^{1/2 - \delta}$ ($\delta > 0$) over Bérard's 1977 logarithmic bound $O(\lambda^{1/2}/\sqrt{\log\lambda})$ without arithmetic Hecke-operator symmetries, and (2) the sharp **Iwaniec–Sarnak $L^\infty$ sup-norm conjecture** $\|\psi_\lambda\|_{L^\infty(M)} \le C_\varepsilon \lambda^\varepsilon$ for every $\varepsilon > 0$.

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission matching `submit-problem.yml`.
- `verify.py` — Exact analytical and numerical calibration verifying: (1) positive-curvature saturation on the round 2-sphere $S^2$ ($K = +1$, zonal spherical harmonics reaching $\|Y_{\ell, 0}\|_{L^\infty}/\lambda_\ell^{1/2} \to (2\pi)^{-1/2} = 0.39894228$); (2) zero-curvature negative control on the flat 2-torus $\mathbb{T}^2$ ($K = 0$, exact sum-of-two-squares degeneracy $r_2(N) = 1024$ yielding unbounded super-logarithmic growth $\|\psi_N\|_{L^\infty} = 5.092958$ yet subpolynomial effective exponent `0.1263`); (3) hyperbolic plane $\mathbb{H}^2$ ($K = -1$) radial eigenfunction $P_{-1/2 + i\lambda}(\cosh r)$ solving the exact radial Helmholtz ODE to `1.97e-09` with dispersive crest `0.797559` matching $\sqrt{2/\pi} = 0.797885$; and (4) the exact asymptotic hierarchy comparing Hörmander, Bérard, Iwaniec–Sarnak, and random-wave extreme-value scales (`< 1.0 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
