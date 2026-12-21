# Research Log — PC-003461

## 1. Problem & Literature Verification
- Checked Physics Commons entry `PC-003461` (*Classification of biaxial five-dimensional vacuum near-horizon geometries with locally spherical sections and nonzero cosmological constant*) and confirmed zero competing open or closed solution submissions on GitHub.
- Directly opened and verified all primary references:
  - Lucietti (2018), `arXiv:1808.02727v2` (*Class. Quantum Grav.* 35, 21LT01): confirmed Eqs. (4)–(9) and the concluding conjecture that linear $\Gamma(x)$ is the most general locally $S^3$ solution for $\Lambda \neq 0$.
  - Kunduri & Lucietti (2013), `arXiv:1306.2517v2` (*Living Rev. Relativity* 16, 8, Sec. 4.4): confirmed $\Lambda \neq 0$ locally $S^3$ classification is open.
  - Kunduri & Lucietti (2009), `arXiv:0806.2051v3` (*J. Math. Phys.* 50, 082502): baseline $\Lambda = 0$ reduction.
  - Hawking, Hunter & Taylor-Robinson (1999), `hep-th/9811056v2` (*Phys. Rev. D* 59, 064005): 5D Kerr–(A)dS$_5$ parameter dictionary.
  - Figueras & Tunyasuvunakool (2015), `arXiv:1412.5680v1` (*JHEP* 1503, 149): global AdS$_5$ black rings context.
  - Crandall & Rabinowitz (1971), *J. Funct. Anal.* 8, 321–340 (`DOI:10.1016/0022-1236(71)90015-2`): verified exact CrossRef metadata for bifurcation from simple eigenvalues.
- Verified via arXiv metadata search that neither the $\Lambda > 0$ complete classification nor the $\Lambda < 0$ non-Kerr-AdS$_5$ bifurcation branches appear in those references.

## 2. Reduction & Sign-Convention Audit
- Verified $\mathrm{Ric}(g) = \Lambda g$ on $\mathrm{AdS}_5$ ($\Lambda = -4/L^2$) and unit $S^5$ ($\Lambda = +4$).
- Derived and symbolically verified the exact unit-determinant 3D metric reduction, Hodge decomposition $h = -d\log\Gamma + \beta$ with $\operatorname{div}_\gamma(\Gamma\beta) = 0$, $Q'' = -2A - 6\Lambda\Gamma$, $P = Q\Gamma'' + Q'\Gamma' - Q(\Gamma')^2/\Gamma + 2\Gamma(A + \Lambda\Gamma)$, $w' = k/(\Gamma P^2)$, master ODE $(Q^3\Gamma'''/\Gamma)' = 10\Lambda Q^2\Gamma''$ (independent of $A$), and automatic constancy $d(k^2)/dx \equiv 0$.
- Verified all 15 components of the full 5D near-horizon Ricci tensor $\mathrm{Ric}(g_5) - \Lambda g_5 = 0$ symbolically (including the exact identity $E_{vv} - r^2 E_{\phi_1\phi_1} + A r^2 E_{vr} \equiv 0$) and the exact 1-parameter fixed-$\Lambda$ scale isometry $(x,\Gamma,Q,P,A,w,k) \mapsto (\mu x,\mu\Gamma,\mu^3 Q,\mu^2 P,\mu A,\mu^{-1}w,\mu^2 k)$.

## 3. $\Lambda > 0$ Complete Classification (Theorem 1)
- Discovered that multiplying the master ODE by $\Gamma''$ and integrating by parts over $[x_0, x_1]$ yields $\int_{x_0}^{x_1}[\frac{Q^3}{\Gamma}(\Gamma''')^2 + 10\Lambda Q^2(\Gamma'')^2]\,dx = 0$ with zero boundary terms for ALL $A \in \mathbb{R}$ and both Case A ($P > 0$) and Case B ($P$ vanishing at one pole), forcing $\Gamma'' \equiv 0$.
- Completed the exhaustive root classification for $\Gamma = x$, $Q = -\Lambda(x-x_0)(x-x_1)(x-x_2)$ ($0 < x_0 < x_1$, $x_2 < x_0$), ruling out all regimes $x_2 > -x_1$ and proving positivity of $P$ and $k^2$ for $x_2 < -x_1$ plus smooth orthogonal closing for the Case B singly-spinning rotating Nariai limit $x_2 = -x_1$ ($k = 0$).
- Derived and symbolically verified the closed-form global bijection from $(x_0, x_1, x_2)$ onto HHT degenerate 5D Kerr–dS$_5$ parameters $(r_0^2, a^2, b^2)$ (and $\xi = (A+\Lambda\Gamma_0)/(A+2\Lambda\Gamma_0)$ for equal spin), confirming exact extremality $f'(r_0^2)=0$, curvature sign $f''(r_0^2)/A = (x_0 x_1 + x_0 x_2 + x_1 x_2)/(2 x_0 x_1 x_2) > 0$, scale invariance, and full 15-component 5D Ricci vanishing on every branch (BH, ultracold, rotating Nariai, singly-spinning rotating Nariai, unequal-spin Kerr–AdS$_5$).

## 4. Coordinate-Free Invariant & $\Lambda < 0$ Infinite Bifurcations (Theorems 2–3)
- Derived the intrinsic Kerr–(A)dS$_5$ obstruction invariant $\mathcal{J} = \operatorname{div}_\gamma(h - d(h^2)/(2(h^2+\Lambda))) = -\frac{1}{2}\Delta_\gamma\log[\Gamma^2(h^2+\Lambda)]$ and proved $d[\Gamma^2(h^2+\Lambda)]/dx = \frac{1}{Q}d(Q^2\Gamma'')/dx$.
- Identified the linearization around equal-spin extremal Kerr–AdS$_5$ ($\Lambda = -1, \Gamma_0 = 1$) with the $SO(6)$-invariant zonal Laplacian $-\Delta_{S^6}$ on compact smooth $S^6$, yielding simple eigenvalues $\lambda_n = n(n+5)$, Jacobi eigenfunctions $\phi_n = P_n^{(2,2)}(x)$, and bifurcation points $C_n^2 = 3 + 10/(n(n+5))$ strictly inside $0 < g^2 r_+^2 < 1/2$, $0 < g^2 a^2 < 1$.
- Completed the rigorous Crandall–Rabinowitz (1971) proof on $C^{2,\beta}_{\mathrm{zonal}}(S^6) \to C^{0,\beta}_{\mathrm{zonal}}(S^6)$ using the Dirichlet Green's operator $\mathcal{G}_D$ and Hadamard's lemma, unconditional transversality $\langle\phi_n, \Delta_{S^6}\phi_n\rangle_{L^2(S^6)} = -\lambda_n\|\phi_n\|^2 < 0$, elliptic regularity, smooth $S^3$ and $L(p,q)$ closing, and all-$n$ local non-isometry via $\mathcal{J}_1^{(n)} = -\frac{\alpha_n^2}{2 U_0^{(n)}}\frac{d^2}{dx^2}[(1-x^2)^2 P_n^{(2,2)}(x)] \not\equiv 0$ (degree $n + 2 \ge 3$).
- Computed exact rational perturbative expansions for $n=1$ (pitchfork: $C^2(\varepsilon) = 14/3 + \frac{4417}{4633200}\varepsilon^2 + O(\varepsilon^3)$) and $n=2$ (transcritical: $C^2(\varepsilon) = 26/7 - \frac{415}{12012}\varepsilon + O(\varepsilon^2)$).

## 5. Independent Verification Fixes & Final Run
- Fixed one algebraic reduction assertion in Section 2 (`eq_P_from_E` with $h_x = -\Gamma'/\Gamma$), replaced the partial substitution in Section 3 with the exact identity $E_{vv} - r^2 E_{\phi_1\phi_1} + C^2 r^2 E_{vr} = 0$, corrected the sign of $-c_2/x$ in `P_p_fact` in Section 4, added strict symbolic verification of the HHT Kerr–dS$_5$ bijection and fixed-$\Lambda$ scale isometry, and replaced the mesh-dependent discrete $L^2$ projection in Section 7 with the exact endpoint pinning condition $y(1) = \mathrm{amp}$.
- Parallelized all 8 suites in `verify_all.py` with `ProcessPoolExecutor` and ran `python3 -W error -B verify_all.py`: all 8 suites passed in 22.00 s (exit code `0`), with full 5D Ricci residuals $\le 1.2\times 10^{-12}$ and $M = 48$ vs $M = 64$ relative agreement of $1.18\times 10^{-12}$ ($n=1$, `amp=+3.00`) and $2.27\times 10^{-13}$ ($n=2$, `amp=+1.50`).

Revision of #3829. Corrected the Dirichlet sign and both primitive axis periods, replaced interval derivative assumptions by spherical chart estimates and limited the global classification to the positive sign.
