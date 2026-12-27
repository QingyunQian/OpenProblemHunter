# Research & Verification Log — PC-91103

## Problem
**PC-91103** (Physics Commons issue `#9716`): *How early does the no-jump aging law set in for the exponential random energy model?*

Determine whether the quenched no-jump persistence probability $P_n(t, s)$ on $\{0,1\}^n$ with i.i.d. $\mathrm{Exp}(1)$ depths and $\alpha \in (1/2, 1)$ converges in probability to
$$
\frac{\mathbb{E}[C^{1-\alpha} H_\alpha(s S / (t C))]}{\mathbb{E}[C^{1-\alpha}]}
$$
for every deterministic sequence $T_n \to \infty$ with $2^n / (n T_n^\alpha) \to \infty$ (removing the restriction $\log T_n / (\log n)^2 \to \infty$ from the proposer's note).

## Key Discoveries & Proof Strategy

1. **Exact diagnosis of the early-time obstruction:**
   - Audited the proposer's 19-page note (`DelicateNorman/aging-returns`, commit `5f55d3512bca343603aa73f0f592696850da3127`). Sections 3–7 (local tree convergence) and Sections 15–17 (Laplace inversion and deterministic-age recovery) use only $T_n \to \infty$ and $M_n = 2^n / (n T_n^\alpha) \to \infty$.
   - The extra condition $\log T_n / (\log n)^2 \to \infty$ entered exclusively in Section 10 to obtain pairwise disjoint radius-$(r+l)$ balls ($l = \lceil K_0 \log_2 n \rceil$).
   - Testing a half-cube indicator $f_H(x) = \mathbf{1}_{\{x_1 = 1\}}$ revealed a genuine structural phenomenon at small $T_n$: $\mathcal{E}(f_H)/M_n \asymp n^{1-1/\alpha} T_n^\alpha \to 0$ when $T_n = \log n$. Consequently, global comparison to $\bar f$ via $\sum_x |m_x - \bar f|^2 \le o(1) \mathcal{E}(f)$ **fails** at $T_n = \log n$ because the walk takes only $O(n^{2-1/\alpha} T_n^\alpha) \ll n$ jumps and does not globally mix across all coordinates.
   - However, the aging law **still holds (`YES`)** because $f_n$ equilibrates mesoscopically: the local distribution of anchors is identical across mesoscopic regions, so the convex quadratic $\Phi(h(y))$ still drives the global average $\bar f_n \to b_\lambda$ by Jensen's inequality.

2. **Four technical breakthroughs closing the full range (1):**
   - **Tree-isolated upper bound:** Modifying the test function only on the finite retained internal trees $T_{r-1}(x)$ gives isolation failure probability $\sum_{L=1}^{2r-1} n^L (b_*^{-\alpha}/n)^{L-1} (\eta^{-\alpha}/(n T_n^\alpha)) = O(T_n^{-\alpha}) \to 0$ for all $T_n \to \infty$, with explicit $O(1/n)$ $L^1$ control on inward omitted edges using $2\alpha > 1$.
   - **Double-exponential descent flows:** Choosing $\beta = \frac{1}{2(1-\alpha)} \in (1, \frac{\alpha}{1-\alpha})$ and thresholds $a_m = b^{\beta^m}$ down to $a_J = n^{-1/\alpha}$ reduces flow depth from $O(\log n)$ to $J = O(\log\log n)$, preserves full hypercube automorphism symmetry by testing all allowed coordinates with Chernoff-controlled branching $[\frac{1}{4} a_m^{-\alpha}, 2 a_m^{-\alpha}]$, achieves endpoint spread $N_J^- \gtrsim n^{1+1/\beta} \gg n^{1/\alpha}$, and adds finite energy controlled by $\sum_{m \ge 1} b^{(\alpha - 1/2)\beta^m} < \infty$.
   - **Schur-test overlap bound & load pruning (Regime 1, $\log T_n \le (\log n)^2$):** A first-meeting decomposition (vertex-first-meeting + head-on edge-meeting) cancels all powers of $n$ and $N_i^-$ exactly, bounding expected off-diagonal flow overlap and excess edge-load by $O(T_n^{-\alpha}) \to 0$, and excess endpoint-load above $W_{\max} = n^{1 - 1/\alpha - 2\delta}$ by $o(1)$ via second-moment + Markov pruning.
   - **Mesoscopic heat-semigroup smoothing (Regime 1):** Comparing $m_x$ against $\tilde f = P_{\tau_n} f$ at $\tau_n = n^{\delta - 1}$ ($\delta = \frac{2\alpha - 1}{4\alpha}$) via Walsh–Fourier smoothing, exact Efron–Stein variance control for the product measure $P_{\tau_n/2}(x, \cdot)$, and hypercube-coloring Bernstein concentration (with $C_{\mathrm{loc}} \le \exp(O(\log n \log\log n))$ crushed by $W_n \le e^{-\frac{1}{4} n^\delta}$) establishes both $J(f_n) \ge \Phi(\bar f_n) - o_{\Pr}(1)$ and the uniform reference-voltage bound $|\bar f|^2 \le K(\mathcal{E}(f) + \sum u_x f(x)^2)/M$ for all $f : \{0,1\}^n \to \mathbb{R}$.
   - **Regime 2 ($\log T_n > (\log n)^2$):** The same depth-$O(\log\log n)$ descent flows live in pairwise disjoint balls since $|B(0, 2d+2)| M_n / 2^n = \exp(O(\log n \log\log n) - \alpha(\log n)^2) \to 0$.

## Verification Summary
Executed `verify_all.py` (5 independent verification suites, 0 failures, ~3 s runtime):
1. **Exponents & double-exponential series:** Verified exact identities $\alpha - \beta(1-\alpha) = \alpha - 1/2 > 0$, $1 + 1/\beta - 1/\alpha = (2\alpha-1)(1-\alpha)/\alpha > 0$, $2 - 1/\alpha - 2\delta > 0$, and absolute convergence across $\alpha \in \{0.51, 0.55, 0.60, 2/3, 0.75, 0.85, 0.95, 0.99\}$.
2. **Finite-cube identities ($n = 4, 6, 8, 10$):** Walsh–Fourier Dirichlet identity to $3.5 \times 10^{-16}$, exact Efron–Stein bound (max ratio $1.000000$), overlapping-flow Gram Schur bound across 200 random functions, resolvent variational duality, and half-cube smoothing diagnostic.
3. **Large-$n$ schedule ($n = 10^6, 10^9, 10^{12}, 10^{48}$):** Confirmed $J = O(\log\log n)$, forbidden-coordinate fraction $\le 0.25$, $N_J^- \gg n^{1/\alpha}$, Term I & II decay, and Regime 1 / Regime 2 crossover.
4. **45-digit Laplace inversion & Poisson-tree MC:** Verified resolvent-to-age transform to $< 10^{-40}$ across four $(\alpha, \lambda, s)$ triples and confirmed $0 < C_r \downarrow C < S$ and $F_\alpha(1) < H_\alpha(1)$ over 400 sampled trees.
5. **Finite-cube Metropolis dynamics at $T_n = \log n$ ($n = 6, 8, 9$):** Confirmed exact generator/Laplacian match, $0 < P_n(t, s) < P_n^{\mathrm{end}}(t, s) < 1$, and tree-isolated test-function upper bound $J(f_n) \le J(f_{\mathrm{test}})$.
