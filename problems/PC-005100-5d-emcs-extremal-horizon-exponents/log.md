# Research and Verification Log — PC-005100

## 1. Source Extraction & Background Verification
- Opened and analyzed `arXiv:2606.26263` (Colling & Liu, Sec. 1–6 & App. A), `arXiv:2411.07295` (Horowitz & Santos), `arXiv:1509.03469` (Li & Lucietti), `arXiv:1210.6723` (Tomizawa & Mizoguchi), `arXiv:1106.3165` (Mizoguchi & Tomizawa), `arXiv:1006.5464` (Compère–de Buyl–Stotyn–Virmani), `arXiv:1104.2260`, `arXiv:0907.0410`, `arXiv:0806.2051` (Kunduri & Lucietti), and `hep-th/9505038` (Rasheed).
- Independently verified all 14 representative nonhomogeneous Sec. 4 backgrounds directly from raw 5D EMCS Einstein and Maxwell–Chern–Simons tensors using complex-step differentiation (`max|E| <= 5.4e-10`, `max|M| <= 1.3e-12`).
- Identified and documented a typographical print error in eq. (4.16) of `arXiv:2606.26263v3`: the denominator of $f_{22}(y)$ in minimal SUGRA Family 1 is $3\Gamma(y)$ (not $3\Gamma(y)^2$).

## 2. Linearized GNC Engine, Gauge Quotient & Complete Spectrum
- Formulated the full 14-field stationary, biaxisymmetric linearized 5D EMCS system in Gaussian-null-adapted coordinates $(v, \rho, y, \phi^1, \phi^2)$ with radial gauge $A_\rho = 0$ directly from raw 5D tensors (zero hand-derived linearized equations).
- Classified all residual gauge modes: none for $\gamma \notin \{-1, 0, 1\}$, 4 functions at $\gamma = 0$ (fixed by $u_{11}=u_{12}=u_{13}=0$ and $\partial_y(\gamma^{ab} h_{ab}) = 0$), and 1 Li–Lucietti residual diffeomorphism $f_v(y)$ at $\gamma = 1$ (fixed by $\partial_y(\gamma^{ab} h_{ab}) = 0$, isolating the MTS expansion $\Theta$).
- Validated against pure-gauge nullity (`0.00e+00` EM gauge, `1.01e-10` diffeomorphism), Horowitz–Santos analytic 5D extremal RN eigenvalues at $\lambda = 0.3$ (error `< 8e-15`), and their rotating $\lambda = 0$ benchmark (6/6 digit match: `gamma_0 = 0.37709498`, `gamma_1 = 0.47806906`).
- Verified Chebyshev spectral convergence ($N = 14, 18, 22$) to `< 2e-13` and mapped the complete 8-channel spectrum and exact $(\gamma=0, \gamma=1)$ multiplicities across all $\lambda = 0, 1, 0.3, 1.5$ branches.
- Proved analytically via the 3D $G_{2(+2)}/SO(4)$ sigma model that at $\lambda = 1$, $|\operatorname{ad}_N|$ on $\mathfrak{p}$ has eigenvalues $\{0,0,0,1,1,1,1,2\}$, forcing pure non-negative integer exponents with universal multiplicities $(5, 7, 8, 8, \dots)$.

## 3. Spacetime Completions & Concrete $\lambda = 1$ Six-Charge KK Test
- Identified and documented a typographical print error in eq. (11) of `arXiv:1210.6723` ($a s_d^2$ instead of $a s_d^3$ in $F_5$, verified against `arXiv:1006.5464` eq. (3.16) and raw 5D minimal SUGRA EOMs to `< 1e-10`).
- Derived the $SL(2,\mathbb{R})$-invariant 4D warp-factor obstruction $[x^4]\,\Omega_4^\pm(x)^2$ along primitive Hopf fibers $m_1 \pm m_2$:
  - Proved exact obstruction ($[x^4]\,\Omega_4^\pm < 0$ on both fibers) ruling out nonhomogeneous $\lambda = 1$ Family 1 from Tomizawa–Mizoguchi six-charge KK black holes (and $\Gamma'' > 0$ ruling out CCLP).
  - Derived the exact necessary and sufficient embedding window $P_{\text{TM}}(u, \kappa) > 0$ for $\lambda = 1$ Region V ($\kappa < -3$) and Region I ($\kappa > \sqrt{3}$), generalizing the vacuum Rasheed golden-ratio window.
- Reduced the 4D $SL(2,\mathbb{R})$ duality via Iwasawa factorization to compact $SO(2)$ gauge preserving $\rho_\infty = 1, A_{5,\infty} = 0$, constructed explicit matched Tomizawa–Mizoguchi six-charge KK black holes across both Region V and Region I (`7-function canonical match < 6e-8`, smooth $S^3$ axes $s_1 = s_2 = 1$, globally regular CTC-free exterior for $r > m$, six nonzero independent asymptotic charges), and verified the $SO(2)$-invariant binary-cubic Hessian-trace obstruction ruling out the constrained `arXiv:1106.3165` family.
