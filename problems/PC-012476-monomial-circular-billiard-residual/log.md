# Research and Verification Log — PC-012476

## Overview
- **Problem:** PC-012476 (PC-12476) — Leading reflection residual for a monomial deformation of a circular billiard.
- **Outcome:** Complete unconditional negative proof (Theorem 2) plus exact true large-$q$ asymptotic formula with $q^{-11/3}$ scaling, negative $\varepsilon$-independent offset $\xi_0(n) = \frac{1}{n}\log\varepsilon_*(n)$, and explicit periodic prefactor $|B_\varepsilon(q)|$ (Theorem 1).

## Key Steps
1. **Primary-source verification:** Opened and inspected the arXiv LaTeX sources of Koudjinan–Ram\'irez-Ros (arXiv:2503.07488), Mart\'in–Ram\'irez-Ros–Tamarit-Sariol (arXiv:1410.1623), and Mart\'in–Ram\'irez-Ros–Tamarit-Sariol (arXiv:1504.08243) to lock down the exact Bialy–Mironov generating function, recursive perturbative definitions of $\varphi_k, \psi_k, \theta_k$, vanishing-$q\mathbb{Z}$-mode normalization, and reflection residual $E_\varepsilon^{[1/q]}(t)$.
2. **High-precision discovery:** Implemented exact 50-digit `mpmath` and FFT-spectral perturbative solvers for $x^2 + y^2 = 1 - \varepsilon y^n$ ($n = 3, 4, 5, 6$, $q$ up to $80$). Discovered that:
   - The non-resonant Fourier modes of $E_\varepsilon^{[1/q]}(t)$ overwhelm the resonant obstruction $\mu_{q\mathbb{Z}}\{E_\varepsilon^{[1/q]}\}$ by an exponentially growing factor ($\sim 10^4\times$ already at $q = 20$).
   - The perturbative coefficients $\varphi_k^{[1/q]}(t)$ converge to the exact Lazutkin normal-angle coefficients $\Psi_k^{\mathrm{Laz}}(t)$ up to $O(q^{-2} k^{1/3})$, whose radius of convergence in $\varepsilon$ is the algebraic pinch threshold $\varepsilon_*(n) = 2(n-2)^{n/2-1}/n^{n/2}$.
   - The $O(\omega^3)$ reflection operator is $\frac{\omega^3}{12 F'(s)}\frac{d}{ds}[\rho_\varepsilon(F) F'^3]$, yielding the exact multiplier $C(\varepsilon)\rho_\varepsilon(\psi_{\mathrm{dom}})^{2/3}/|1 - \varepsilon/\varepsilon_{\mathrm{dom}}|$ and the polynomial exponent $q^{-3} \cdot q^{-2/3} = q^{-11/3}$.
3. **Complete analytic proofs:**
   - Proved strict convexity on $(-\varepsilon_*(n), \varepsilon_*(n))$ via $p'(y) = r(y)B'(y)$.
   - Factored the branch-point discriminant as $n^2((n-2)\cot^2\psi - 1)^2$ and proved the sharp Rouch\'e bound $|y(\varepsilon;\psi)| \le |y(-\operatorname{sgn}(\sin\psi)^n|\varepsilon|;\psi)| < y_c$, $\Delta$-domain holomorphicity, and pointwise positivity $\operatorname{Re}(\rho_\varepsilon(\psi)^{1/3}) > 0 \implies \operatorname{Re} I(\varepsilon) > 0$ for all $n \ge 3$.
   - Derived the exact elliptic corner boundary-layer profile $\Phi_n(w)$ and Hankel-contour constant $\kappa_n > 0$.
   - Established the exact discrete Sturm–Liouville / Jacobi factorization of $\mathcal{J}_*$ and constructed the holomorphic non-resonant solution $\varphi_{q, \varepsilon}^{\mathrm{nr}}$ on compact disks and on the Hankel $\Delta$-domain $\mathcal{D}_{q, M_0}$ via Banach contraction mapping, completing both Theorem 1 and the unconditional disproof (Theorem 2).
4. **Verification:** Executed `verify_all.py` (all 5 symbolic, complex-analytic, Hankel-integral, 50-digit `mpmath`, and large-$q$ stages passed 100%).
