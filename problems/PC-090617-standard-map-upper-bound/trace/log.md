# Derivation and Verification Log — PC-090617

## Problem & Target
- **Problem:** Physics Commons `PC-090617` (`#4982`) — Chirikov standard map $T_K(x, y) = (x + y', y')$, $y' = y - \frac{K}{2\pi}\sin(2\pi x)$ on $\mathbb{T} \times \mathbb{R}$.
- **Target:** Certify an explicit rational $U \le 0.971636$ with a complete rigorous proof that $T_K$ has no rotational invariant circle (RIC) for every $K \in [U, \infty)$, covering the full continuum (not sampled parameter values).

## Chronological Research & Methodological Breakthroughs

1. **Symmetry Reduction and Elementary Sturm Criterion (Theorem 1):**
   - Verified algebraically that $S(x,y) = (x, y+1)$ and $I(x,y) = (-x, -y)$ reduce existence of any RIC to existence of a RIC intersecting $\{x=0\} \times [0, 1/2]$, and that the reversing involution $R_0(x,y) = (-x, y - \frac{K}{2\pi}\sin(2\pi x))$ satisfies $R_0^2 = \mathrm{id}$, $R_0(0, y) = (0, y)$, and $R_0 \circ T_K \circ R_0 = T_K^{-1}$.
   - Derived the slope-free necessary condition along $\{x=0\}$: taking any limit slope $m_0$ of difference quotients of a Birkhoff graph at $x=0$ gives $\delta x_n = A_n + B_n m_0 \ge 0$ and $\delta x_{-n} = A_n + K B_n - B_n m_0 \ge 0$; adding both cancels $m_0$ identically and yields $\xi_n := A_n + \frac{K}{2} B_n > 0$ strictly for all $n \ge 1$ (since $\xi_n = 0$ forces $\xi_{n+1} = -\xi_{n-1} < 0$), with $\xi_0 = 1$, $\xi_1 = 1 - K/2$, $\xi_{n+1} = (2 - K\cos(2\pi x_n))\xi_n - \xi_{n-1}$.
   - Immediate 1-line analytic exclusion for all $K \ge 2$: $\xi_1 = 1 - K/2 \le 0$.

2. **Profiling the Critical Golden Peak at $K = 0.971636$:**
   - Scanned $\{x=0\} \times [0, 1/2]$ at $K = 0.971636$ ($\Delta K \approx 5.9 \times 10^{-7}$ above Greene's $K_c \approx 0.971635406$).
   - Found that outside $y_0 \in [0.404, 0.406]$, every orbit is killed within $n < 100$ steps; at the golden-cantorus peak $y_g \approx 0.405079103915658425$, the kill step reaches $N \approx 984{,}406$ with sensitivities $|\partial x_n/\partial y_0| \approx 3.69 \times 10^9$ and $|\partial x_n/\partial K| \approx 7.08 \times 10^7$.
   - Verified that a negative control below $K_c$ ($K = 0.9716$, where Figueras–Haro–Luque 2017 proves existence of the golden RIC, and $K = 0.971635$) stays strictly positive ($\xi_n > 0$) without false exclusion.

3. **Diagnosing & Eliminating Three Classical Obstructions:**
   - Tested and ruled out naive axis-aligned interval propagation (Fibonacci shear wrapping $\sim 2.6^n$), orthonormal QR/Lohner enclosures (multiplicative wrapping $\sim 1.0014^n$), scalar Sturm ratios (effective-$K$ downward bias), topological endpoint-crossing, and ascending transition chains (transit time $\sim (\Delta K)^{-3}$).
   - **Breakthrough 1 — Exact Dyadic Sheared Coordinates:** Computed the critical golden-manifold slope $s_g = 21104505495 / 2^{40}$ (exact 35-bit IEEE-754 dyadic) and set $U = 521643105 / 2^{29} = 0.97163599915802478790283203125 < 0.971636$. Setting $y_0(u, K) = u + s_g(K - U)$ reduces $K$-sensitivity along the golden manifold from $7.1 \times 10^7$ to $O(1)$–$O(10^2)$, while covering $[0, 1/2] \times [U, 2]$ strictly inside $[-1/32, 1/2] \times [U, 2]$.
   - **Breakthrough 2 — 2D Double-Double Abel-Wronskian Taylor Model:** Propagating degree-$D$ ($D \in \{2,4,6,8\}$) bivariate polynomials in double-double arithmetic with zero-`libm` octant-reduced degree-24/25 Taylor $\sin/\cos$, and bounding nonlinear remainders via discrete variation of parameters against the growing positive basis $\psi_n \approx B_n$ ($\psi_0 = 0, \psi_1 = 1$), causes the Wronskian series $\sum 1/(\psi_n \psi_{n+1})$ to converge with zero resets over $10^6$ iterations.
   - **Breakthrough 3 — $16 \times 16$ Exact Dyadic Subcell Zero-Wave Sweeper:** Partitioning $[-1, 1]^2$ into 256 exact subcells of side $2^{-3} = 0.125$ allows different corners of wide 2D boxes to be excluded at different steps $n$ as the zero wave of $\xi_n$ sweeps across the box.

4. **Formal Rigor Audit & Engineering Refinements:**
   - Audited every line of `pc090617_engine.hpp`: shifted `P.c[0]` integer wrapping to the end of step $n$ (eliminating any pre/post-wrap gap in $a_n$), added missing $|\hat p_{k-1}| \cdot \text{pow\_err}[1]$ and $B_\theta^{\text{true}}$ terms in `fast_sincos_poly`, raised `DD_EPS` to $1.6 \times 10^{-31}$ ($> 12.9 u_{\mathrm{m}}^2$) and `DD_SINCOS_ERR` to $1.0 \times 10^{-28}$, replaced `std::nextafter` calls with exact branch-light IEEE-754 `RND_UP`/`RND_DN` outward rounding (`1 ± 2^-51` + `1e-300`), and hoisted the $16 \times 16$ grid power tables.
   - Added exact $k_B$-conflict detection in the adaptive prover, achieving zero `psi` failures across the entire continuum.

5. **Progressive Verification Milestones:**
   - Continuum $[0.9718, 2.0]$: proved in 3.5s, verified 100% (21,867 leaves, 0 failed) in 1.2s.
   - Continuum $[0.97164, 2.0]$: proved in 84.3s, verified 100% (34,317 leaves, 0 failed, `maxN = 142,104`) in 14.1s.
   - **Full Grade-A Continuum $[U, 2.0]$ with $U = 521643105 / 2^{29} < 0.971636$:** proved in `1180.2s` (80 threads), generating a `78,383`-byte binary certificate (`78,295` nodes, `39,148` leaves: `T0=1296, T1=10097, T2=17441, T3=8203, T4=2111`, `maxN = 1,002,528`, `982,564,084` orbit steps), independently verified 100% (`0 / 39,148` failed, exact rational area residual `0/1`, `rel area diff = 0.000e+00`) in `230.6s` (`192.4s` standalone) on 80 threads, plus full 6-stage `verify_independent.py` audit including 70-digit constant/trig verification and negative controls at $K = 0.9716$ and $K = 0.971635$.
