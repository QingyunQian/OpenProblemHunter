# Research and Verification Log — PC-90288

## 1. Audit of Earlier Submission `#2829` Against Proposal `#2741`
- Directly opened proposal `#2741`, earlier submission `#2829` (`proof.md` and `log.md`), and H. Andréasson (2021), *Ann. Henri Poincaré* 22, 4271–4297 (`arXiv:2102.08170` PDF, Eq. (2.9)–(2.10), Remark 2.1, Theorem 3.5, Remark 3.6, Theorem 3.10, Section 5.1).
- Confirmed verbatim that `#2741` defines $m_n(r) = M_0 + 4\pi\int_{2M_0}^r s^2\rho_n(s)\,ds$ and $\Gamma_{\mathrm{shell},n} = \sup_{r \ge R_{0,n}} 2m_n(r)/r$, explicitly excluding the inner vacuum region near the black-hole horizon.
- Independently re-derived and audited every algebraic step of `#2829`, filling in:
  1. explicit derivation of radial stress conservation (TOV equation) and the contracted Bianchi identity yielding the angular $(\theta,\theta)$ Einstein equation;
  2. explicit proof of the outer forbidden vacuum barrier $(R_1, r_{\mathrm{out}})$ enclosing the exterior Schwarzschild photon sphere $3M_\infty$ whenever $2M_\infty/R_1 > 2/3$, with exact closed-form root $r_{\mathrm{out}} = \frac{R_1}{2}(-1 + \sqrt{1 + 8M_\infty/(R_1 - 2M_\infty)})$;
  3. explicit asymptotic-flatness cutoff $E_{0,\epsilon} = \frac{a}{R_1}\sqrt{1 - 2M_\infty/R_1} \to 1/\sqrt{3}$;
  4. proof that $\Gamma_{\mathrm{shell}}(a, \epsilon)$ is attained strictly inside $(a, R_\epsilon)$ for small $\epsilon > 0$;
  5. explicit verification of the $\phi(t) = e^{-1/t}$ moment identity $Y_0'(G) = D_0(G)/2$ and transversality $G_0'(s_*) = -3(U-V)/V < 0$.

## 2. Discovery of the Universal Polytropic Photon-Sphere ODE & Open-Wedge Theorem
- Applied the rescaling to Andréasson's polytropic ansatz [2021, Eq. (2.9)] with $k = l = 2$ ($\phi(t) = t_+^2$, giving $f \in C^1$, moments $\in C^{4,1/2}$, metric $\in C^{5,1/2}$).
- Evaluated exact rational Beta constants $c_D = 256/10395$ and $c_Y = 256/135135 = c_D/13$.
- Discovered the exact scaling $u = V + \delta\hat{u}$, $G = \delta^{4/13}\hat{G}$, $\tau = \delta^{9/13} s$, $\lambda = \epsilon \delta^{-22/13}$ (where $\delta = U - V > 0$), in which every singular fractional power of $\delta$ cancels identically and the double limit $(a \downarrow 3M_0, \epsilon \downarrow 0)$ collapses to the symmetric parameter-free Hamiltonian ODE
  $$\frac{d\hat{u}}{d\tau} = -\frac{\sqrt{3}}{2}\, c_{D,0}\, \hat{G}_+^{11/2}, \qquad \frac{d\hat{G}}{d\tau} = 3\sqrt{3}\,(2\hat{u} - 1),$$
  with exact return time $\tau_* \approx 1.43345202947227$ and peak $\hat{G}_{\max} \approx 3.10637378955597$.
- Exploited the nonnegativity of the weights on $\Omega = \{x \in [-1,1],\, 0 \le y \le 1-x^2\}$ and $x^2 + y \in [0, 1]$ to obtain exact, zero-quadrature-error interval enclosures of $\widehat{D}$, $\widehat{Y}$, and all five partial derivatives via forward-mode interval AD over 25-digit `mpmath.iv`.

## 3. Interval-ODE Certification Iteration and Debugging
- Initial prototype (`proto.py`) had a typo in the half-integer exponent (`2*k+3` instead of `4*k+3`); fixed immediately and verified exact match to $\tau_* = 1.433452$ via RK4.
- Naive 2D QR orthonormalization (`proto2.py`) introduced Euclidean wrapping blowup across the elliptic Hamiltonian oscillator (eigenvalues $\pm 7.1i$ near peak); resolved by switching to a column-normalized parallelepiped + 1st-order parameter Taylor model $y \in y_c + P(\theta - \theta_c) + B \mathbf{r}$ with exact 5-variable interval AD (`proto_ad.py`).
- Partitioning $[0, 0.01] \times [0, 0.01]$ into four exact rational $\frac{1}{200} \times \frac{1}{200}$ sub-boxes certified the entire continuous open wedge ($3M_0 < a \le 3.0264377\,M_0$, $0 < \epsilon \le 0.01\,\delta(a)^{22/13}$) in `11.63 s` with $\tau_\epsilon \in [1.41244, 1.45294]$, $\hat{u}_{\min} \ge -0.01170$, $\hat{u}(\tau_\epsilon) \in [-0.01104, +0.01137] \ll 0.49783$.
- In Stage 3's independent unrescaled physical-coordinate RK4 cross-check, catastrophic float64 cancellation in $r^2 - a^2$ and $1 - E$ initially elevated the finite-difference TOV residual at $a/M_0 = 3.001$ ($\epsilon = 1.66 \times 10^{-8}$); resolved by tracking radial offset $\Delta r = r - a$ and using `expm1(-2*mu)` plus the exact rationalized identity $1 - E = (w_{\max}^2 - w^2)/(e^{-\mu}(e^{-\mu} + S))$, restoring $< 7.3 \times 10^{-16}$ trace error and $< 3.0 \times 10^{-5}$ TOV error across all five concrete shells down to $a/M_0 = 3.0001$ ($\epsilon = 3.38 \times 10^{-10}$).

## 4. Final Verification Run
- Executed `python3 -B -u verify_all.py` end-to-end offline: **all five stages (Stages 0–4) passed in `43.18 s` (exit code `0`)**, captured verbatim in `verification_output.txt`.
