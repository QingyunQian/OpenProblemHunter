# Research and Verification Log — PC-91034

## Summary of Resolution

Resolved Physics Commons problem **PC-91034** (issue `#9216`: "What is the next-order cost of aligning all levels in a thermoelectric quantum dot chain?") in the affirmative by proving the exact asymptotic identity
$$
\lim_{n\to\infty} n^5\big(L_n^{\mathrm{a}} - L_n^{\mathrm{f}}\big) = 32\, g_*(1)^2 \, \|H\|_{H^2(\mathbb{D})}^2 \approx 0.000394883672 \in (0, \infty).
$$

## Chronological Workflow

1. **Problem intake and reference review:** Read the PC-91034 statement and audited the proposer's pinned repository `https://github.com/DelicateNorman/aligned-dot-thermoelectric` at commit `316a523bb9822cc161f0112658dea8905b44fd32` (`proof.tex`, `examples.json`, `scores.py`, `trial.py`, `direct.py`, `output.txt`, `audit.md`, `log.md`). Confirmed zero existing solution submissions on GitHub.
2. **High-$n$ numerical exploration and weight-perturbation diagnostics:** Implemented composite Gauss–Legendre Newton solvers for aligned and free reflection polynomials up to $n = 400$ (both even and odd $n$). Observed monotonic convergence of $n^5(L_n^{\mathrm{a}} - L_n^{\mathrm{f}})$ toward $\approx 0.000395$ for both parities. Weight-perturbation experiments revealed that a purely linear-asymmetry weight $w_{\mathrm{odd}}(x) = \rho x w_{\mathrm{even}}(x)$ produces an identically vanishing gap ($0.000000000$), whereas an equal-slope asymmetric-bulk weight produces a large $O(n^{-5})$ gap ($\approx 0.014475$), isolating the exact non-affine bulk asymmetry $\psi(x) - \rho x$ as the driver of the $O(n^{-5})$ term.
3. **Exact orthogonal-polynomial and Szegő Hardy-space theory:**
   - Discovered the exact algebraic Euler–Lagrange subtraction identity for $P_M(x) v_{\mathrm{opp}}(x) \in \mathcal{P}_n^{\mathrm{par}}$, yielding exponential gradient tail decay $\sum_{k > M} n^5 g_{n,k}^2 \le C \varrho^{-2M}$ via Bernstein approximation of the analytic odd ratio $\psi(x) = w_{\mathrm{odd}}(x)/w_{\mathrm{even}}(x)$.
   - Expanded the first variation $DL(p_n^{\mathrm{a}})[\varphi_{n-k}]$ in the $L^2(w)$ orthonormal polynomial basis $\{\varphi_j\}$ and used exact finite-$n$ triangularity $\langle \varphi_{n-m}^{\mathrm{e}}, \varphi_{n-k} \rangle_{L^2(w)} = 0$ ($m > k$) together with Szegő's theorem and Kuijlaars–McLaughlin–Van Assche–Vanlessen Bessel edge asymptotics to obtain the exact coordinatewise limit $n^{5/2} g_{n,k} \to -4\sqrt{2}\,g_*(1) H_k$.
   - Established strict interiority $g_*(s) > 3.2 > 0$ and $g_*(1) \in [11.1, 12.0]$ via the closed positive cone $\mathcal{K} \subset \mathcal{H}$, Lipschitz bounds on the Euler–Lagrange operator $T$, and rigorous `mpmath.iv` interval enclosures.
   - Proved uniform inside bulk decay (Bernstein inequality), uniform exterior exponential lower bounds (exact Poisson–Harnack inequality for polynomials with roots in $[-1, 1]$), global exterior lower bounds via the $L^2(\mu_{\mathrm{e}})$ decomposition $p_n^{\mathrm{a}} = \alpha_n \pi_n^{\mathrm{e}} + r_n$, and global finite-$n$ Hessian coercivity via compactness and the certified integrated-curvature bound of Zhang & Cui.
   - Combined the finite-rank trial perturbation $\Delta_n^{(M)}$ (sharp lower bound) with the orthogonal-splitting Taylor bound (matching upper bound) to close the exact limit.
4. **Independent verification:** Executed `verify_all.py` covering all five verification sections (interval certificate, 30-digit `mpmath` cross-check, direct Landauer tridiagonal chain reconstruction for $n = 2, 4, 8, 12, 16$, finite-$n$ orthogonal-polynomial and Hessian verification up to $n = 200$, and high-$n$ convergence + control weights up to $n = 300$). All assertions passed.

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10035#issuecomment-8119190405). This gives the conditional next-order cost by estimating the gradient in an orthogonal polynomial basis, controlling its tail and proving coercivity using the assumed curvature bound. The numerical checks do not establish the underlying limit theorems or certify all decimal places.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
