# Research and Verification Log — PC-91002

## Problem Intake and Literature Review

- Inspected Physics Commons issue #8977 (PC-91002) and the proposers' pinned repository `DelicateNorman/rotating-saddle-threshold` at commit `054f0e18976f579bed6bcca615f38a10c3eade46` (`proof.tex`, `algebra.py`, `check.py`, `search.py`, `log.md`).
- Confirmed no competing complete solutions exist on Physics Commons.
- Independently audited the reduction from the Carathéodory ODE $z'' = k z - q(t)\bar z$ ($q \in L^2_{\mathrm{per}}$, $\langle q \rangle = 0$) via monodromy eigenvalues on $S^1$ and Bloch fibers to the global bilinear inequality $k\operatorname{Var}(u\bar v) \le E_\nu(u) E_\nu(v)$ for $0 < k < 1/4$, $0 \le \nu \le 1/2$, $u, v \in H^1_{\mathrm{per}}([0, 2\pi], \mathbb{C})$.

## Exploratory Screening

- Ran analytic-gradient L-BFGS-B optimization across Fourier truncations up to $n = 15$ over $(k, \nu) \in (0, 1/4] \times [0, 1/2]$ (and also tested larger $k \in (1/4, 50]$ and the $k$-independent stronger bound $\operatorname{Var}(u\bar v) \le (\|D_\nu u\|_2 \|v\|_2 + \|D_\nu v\|_2 \|u\|_2)^2$). No violation was observed; the global supremum of $k\operatorname{Var}(u\bar v)/(E_\nu(u) E_\nu(v))$ remained $1.000000000000$ to machine precision, attained uniquely at the rotating-saddle contact mode.
- Tested finite-dimensional biquadratic sum-of-squares (rank-1 SDP) feasibility for $\Phi(a, b) = E_\nu(a) E_\nu(b) - k\operatorname{Var}(a\bar b)$ modulo the rank-1 identities $X_{i_1, j_1} X_{i_2, j_2} = X_{i_1, j_2} X_{i_2, j_1}$ ($X_{i,j} = a_i b_j$). Found that $\Phi(a, b)$ is an exact biquadratic sum of squares across all tested $(k, \nu)$, even using only the diagonal-to-antidiagonal swaps (`i1 - j1 == i2 - j2`).

## Discovery of the Explicit Rational Rank-1 Sum-of-Squares Proof

- Minimum-norm sparse SOS optimization revealed that all higher diagonals $|r| \ge 2$ require zero swaps, and only three families of rank-1 swaps are needed:
  1. Swapping $(0, -1)$ out of $r = +1$ (fully with weight $k$ for $s \notin \{-1, 0\}$, and with damped rational weight $c_1 = \tau k$, $\tau = 1 - \frac{1}{5}(1 - \frac{k}{w_0 w_{-1}})$ for $s = 0$ so $(0, 0)$ does not over-drain $(1, -1)$ near $\nu = 0$);
  2. The exact mirror swap for $(-1, 0)$ out of $r = -1$;
  3. A single main-diagonal $r = 0$ swap $-2 c_0(X_{1,1} X_{-1,-1} - X_{1,-1} X_{-1,1})$ with $c_0 = c_1^2 / w_0^2$ to complete the square on $X_{0,0}$ and $X_{1,1}$.
- Bounding $w_{-1}^2 - c_0^2/w_1^2 \ge W_m := w_{-1}^2 - k^4/(w_0^4 w_1^2) > 0$ simplified the $(-1, -1)$ square dramatically while preserving a strictly nonnegative surplus $k^4(1 - \tau^4)/(w_0^4 w_1^2) X_{-1,-1}^2$.
- Absorbing the mutually disjoint cross-diagonal pairs with pure rational AM-GM weights $\beta_s = g_s \frac{k w_0}{w_{-1}}$ ($g_1 = 1/3$, $g_{-3} = 3$, $g_s = 1$ otherwise) decoupled the entire infinite-dimensional quadratic form into independent 1D Cauchy–Schwarz sums $S_r(k, \nu) < 1$ ($r \ge 1$, with $S_{-r} = S_r$).

## Exact Symbolic Certification and Verification

- Verified the full algebraic identity $\Phi(a, b) = \text{RHS}$ symbolically in SymPy on $[-5, 5]^2$ for arbitrary symbolic weights $w_i, \beta_s, \alpha, k, W_m$ and variables $a_i, b_j$ (`diff == 0`).
- Established elementary closed-form upper bounds for all $r \ge 4$ ($S_r < 27/64 < 1$) and $r = 3$ ($S_3 < 5107547/5417280 < 0.943 < 1$).
- Using the exact telescoping tail lemma $\sum_{m=0}^\infty (x_0 + m)^{-2}(x_0 + m + 1)^{-2} < (3 x_0^3)^{-1}$ and exact homogenized coordinates $\nu = X/(2 + 2X)$, $k = Y/(4 + 4Y)$ in $\mathbb{Q}[X, Y]$:
  - Certified $W_{1,0} > 0$, $W_{-1,-2} > 0$, and $1 - S_1^{\mathrm{upper}} > 0$ (degree $(26, 14)$, $384$ terms, zero negative coefficients).
  - Certified $w_0^2 w_1 w_{-1} - k^2 > 0$, $W_{0,-2} > 0$, $W_{2,0} > 0$, $W_{-1,-3} > 0$ (zero negative coefficients), $W_{1,-1} > 0$ ($1$ negative term absorbed by $1$ exact rational square with AM-GM margin $36$), and $1 - S_2^{\mathrm{upper}} > 0$ (degree $(48, 25)$, $1138$ terms, $4$ negative terms absorbed by $4$ exact rational squares with margins $4.45, 9.42, 189.05, 22.31$).
  - Verified strict positivity on every boundary slice ($\nu = 0$, $\nu = 1/2$, $k = 1/4$, and $(\nu, k) = (1/2, 1/4)$).
- Ran `python3 verify_all.py` end-to-end: all 5 verification parts (symbolic identity, exact $\mathbb{Q}[X, Y]$ certificates, rational tail/$r \ge 3$ bounds, exact rotating-saddle ODE orbit and DOP853 Floquet monodromy check, and 50 random + dense-grid numerical cross-checks) passed cleanly in `< 5s`.
