# PC-7191 · Verification Summary (Revision 2)

[Reproduction](README.md) · [Raw output](verification_output.txt) · [Proof](proof.md)

All 3 independent verification suites in `verify.py` passed cleanly with zero assertion failures:

- **Suite 1 (Nonperturbative $S$–$P$ barrier overlap & current brackets):** Verified exact $I(D)$ vs 5000-point midpoint quadrature (`< 1e-8` rel. error), universal width bound $D I(D)^2 < (\log(30)/2)^3/900 = 5.464658 \times 10^{-3}$ across $D \in [0.05, 25]$, wide-side crossing $D_{\mathrm{crit}} = 17.0097$, and exact brackets $j(16) > 2.536\,nv$ and $j(D \ge 20) < 0.00326\,nv$.
- **Suite 2 (Channel 1 — Vortex-driven entrainment at $d_n$):** Evaluated triangular ($m_n^*=0.9m_n$, $d_n=1.1265\times 10^{-4}\,\mathrm{m}$; bare $m_n$, $d_n=1.0686\times 10^{-4}\,\mathrm{m}$) and square ($d_n=9.9449\times 10^{-5}\,\mathrm{m}$) lattices across $\omega \in \{v/d_n, 2\pi v/d_n, 4\pi v/d_n\}$, confirming pure London screening $(k_V \lambda_L)^2 \le 1.62 \times 10^{-16}$, verifying exact bounds against single-mode numerical sweeps, comparing with Eq. (20) vacuum dipole power ($9.49 \times 10^{-4}\,\mathrm{W}$), and confirming $g_{\mathrm{crit}} \approx 433$ (at $2\pi v/d_n$, $\epsilon=0.15, \lambda_L=228\,\mathrm{fm}$).
- **Suite 3 (Channel 2 — Two-fluid flux-tube Andreev–Bashkin backflow on $\Delta\theta_n$):**
  - 1D Fourier transform identity of $v_{p,x}(x_0, y) = -\frac{\hbar}{2m_p}\partial_y K_0$: `rel_err = 2.02e-16`.
  - 2D finite-difference Laplace verification ($N_x=400$) of Neumann BC at $x=0^\pm$: `rel_err = 2.77e-4`.
  - Uniform $L^\infty$ bound $\sup_{a>0} \frac{\pi}{2}(I_0(a) - \mathbf{L}_0(a)) = \pi/2$ verified numerically.
  - Closed-form UV-convergent continuum integral $\iint_{\mathbb{R}_+^2} u / [(w^2+1)(u^2+w^2+1)^2]\,du\,dw = \pi/8$ verified by `dblquad` (`err = 1.99e-10`).
  - Square, $0^\circ$-triangular, and $30^\circ$-triangular flux-tube lattice Parseval sums verified strictly below the continuum ceiling (`0.790–0.968` of continuum).
  - Exact nonlinear $\sin(2\phi_0 + 2\Delta\theta_n)$ vs linearized Parseval functional verified on a $256\times 256$ lattice grid (`0.999856` at $\phi_0=0$, `3.41e-4` at $\phi_0=\pi/4$, $\max|\Delta\theta_n| = 2.09\times 10^{-2} < 2.34\times 10^{-2}\,\mathrm{rad}$).
