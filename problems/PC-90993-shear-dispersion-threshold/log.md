# Research & Verification Log — PC-90993

## Problem Summary
Physics Commons problem **PC-90993** (GitHub Issue `#8937`) asks whether, for every $m \in (0, 1)$, the 1D Jacobi elliptic stripe $U_*(x) = (\operatorname{dn}^2(x \mid m) - R(m))/\sqrt{S(m)}$ globally optimizes the periodic Taylor-dispersion large-deviation eigenvalue all the way down to its exact transverse instability threshold $c_*(m) = 2 - m + 2\sqrt{1 - m + m^2}$. Equivalently, prove or disprove for all $m \in (0, 1)$ and $f \in H^1_{\mathrm{per}}(\mathbb{T}_{2K} \times \mathbb{T}_{2\pi})$:
$$
\langle f_x^2 + c_*(m) f_y^2 + \lambda(m) f^2 \rangle \ge 2\sqrt{S(m)}\sqrt{\langle f^4 \rangle - \langle f^2 \rangle^2}.
$$

## Chronological Derivation Summary

1. **Counterexample screening & aliasing check.**
   - Read the problem statement and the proposer's pinned materials (`proof.tex`, `fourier.py`, `scan.py`, `algebra.py`, `log.md`).
   - Ran multi-seed 2D Fourier optimizations across $m \in (0, 1)$ (2D localized spots, checkerboards, oblique stripes, neutral-mode continuations). An initial unpadded FFT check produced spurious $10^{-8}$ gains at $m = 0.99$ due to $f^4$ aliasing; switching to exact $4M$-padded dealiasing confirmed zero violations everywhere and pointed decisively to **YES**.

2. **Exact 2D-to-1D $y$-RMS reduction.**
   - Factored $f(x, y) = g(x) u(x, y)$ with $g(x) = \sqrt{\langle f(x, \cdot)^2 \rangle_y}$ and $\langle u(x, \cdot)^2 \rangle_y \equiv 1$, eliminating the mixed $g_x u_x$ term identically via $\langle u u_x \rangle_y \equiv 0$.
   - Decomposed $\langle f^4 \rangle - \langle f^2 \rangle^2 = B_1(g) + \langle g^4(\langle u^4 \rangle_y - 1) \rangle_x$ and sought a sharp 1D Circle Lemma on $\mathbb{T}_{2\pi}$: $\langle h^4 \rangle_y - \langle h^2 \rangle_y^2 \le \langle h^2 \rangle_y[(4 - \gamma)(\langle h^2 \rangle_y - \langle h \rangle_y^2) + \gamma \langle h_y^2 \rangle_y]$ with $\gamma < 8/3$ (matching $c_*(1) = 3$ so $\beta(m) = \frac{4 + 3\gamma}{4 c_*(m)} < 1$ for all $m \in (0, 1)$).

3. **Theorem 1 (1D Circle Lemma at $\gamma = 53/20 = 2.65 < 8/3$).**
   - Derived the exact quartic expansion around the 0th and 1st harmonics $a + \sqrt{2s}\cos y + w$ ($w \in H^1_{\ge 2}$), discovering that $Q - 6su = \frac{7}{2}s^2 + 4su + 5u^2 > 0$ absorbs the $6su/T$ coupling cleanly and removes the $u \to 0^+$ singularity.
   - Certified the off-diagonal Toeplitz forms $c_1 \le 11237/100000$ and $c_2 \le 7773/100000$ via exact 24-term rational AM-GM diagonal scaling, and $2 S_{\max} < 1.0428$ via symmetric weighted Fourier Cauchy–Schwarz + `mpmath.iv` with analytic tail $n \ge 20$.
   - Certified the global bound $\text{LHS}/T < 2.65$ rigorously via a small-$u$ `mpmath.iv` patch plus forward-mode interval automatic differentiation (`IVJet`, Mean-Value Theorem + monotonicity pruning) across 16,979 boxes.

4. **Theorem 2 (Higher modes $k \ge 2$ — Pure-Analytic Exact Bogomolny Breakthrough).**
   - Initially explored numerical Bogomolny + Wirtinger enclosures; multiplying the Bogomolny inequality by $K$ revealed an exact algebraic cancellation of $-E^2/K$ and led to the standalone **Exact Bogomolny 1D Stripe Inequality**: for every $m \in (0, 1)$ and $\|g\|_\infty = 1$, $A_1(g) - B_1(g) \ge S(m)$ with unique equality at $g = \pm\operatorname{dn}(x - x_0 \mid m)$.
   - Proved $\Phi_m(t) \ge \Phi_m(h) = 0$ purely analytically in 15 lines using $\frac{d}{dt} I_{\mathrm{ell}}(\sqrt{t}) = -(K(1-t) - E(1-t))$, $\frac{d^2}{dt^2} I_{\mathrm{ell}}(\sqrt{t}) = E(1-t)/(2t)$ (strictly decreasing), and the 1-line inequality $\Phi_m'(1 - \lambda) = \lambda K(m) - (K(\lambda) - E(\lambda)) > \lambda(K(m) - K(\lambda)) > 0$.
   - This simultaneously proves 1D optimality $A_1(g) \ge 2\sqrt{S B_1(g)}$ (by AM-GM) and closes all $k \ge 2$ modes for every $m \in (0, 1)$ and every $\gamma < 8/3$ with zero computer assistance.

5. **Theorem 3 (First mode $k = 1$ — Exact Hamiltonian Wronskian Rigidity).**
   - Abandoned fixed-$\omega$ 2D Bakry–Émery PDE rigidity after confirming the pure-$L^4$ inequality breaks symmetry for $m < 0.67$; switched to the variance-constrained 1D Euler–Lagrange system (EL1)–(EL2).
   - Established compactness (zero $L^4$ mass escape on $\{g \le \varepsilon\}$), corner-smoothing exclusion of $g(a) = 0$, $C^\infty$ regularity, and strict positivity $g > 0, v > 0$.
   - Proved $N \le R(m)$ self-containedly from fixed-$L^2$-norm minimization (using the 1-line trigonometric proof of $E(m') > \sqrt{1 - m'}\,K(m')$ for $\frac{d}{dm'}(K E) > 0$).
   - Discovered the exact $N^2$-cancellation in $6\Gamma = c^2 - 2\tilde\omega c - 3\tilde\omega^2 - 24 H$, yielding $6\Gamma > 24 c N_v > 0$, and the exact Neutral-Mode Wronskian identity for $z = v/\phi$, $\phi = (A + g^2)/g$.
   - Closed Case 1 ($A \ge 0$) purely algebraically in 3 lines via $k = 3 - 12 A/c$.
   - For Case 2 ($A < 0$), caught an early subtlety where a bump-counting energy bound could fail on shallow oscillations above $\sqrt{r_-}$; resolved it completely by discovering the 4-line **zero-bump-counting global bound** $L < \frac{4r_+ - \tilde c}{8r_+} K_{\max}(\tilde c)\tilde\Gamma$ coupled with exact closed-form antiderivatives (`1/12` on $[\sqrt{X_0}, \sqrt{r_-}]$ and `1/60` on $[\sqrt{r_-}, g_c]$) and exact $P_7(X) = 12(-X^2 + (1-A)X + \frac{2}{3}A\tilde c)$ (catching and fixing a factor-of-6 typo in $P_7$ via SymPy). Certified all $(\tilde c, \tau) \in (2, 3) \times (0, 1)$ via analytic edge bounds on $(2, 2.02]$ and $[2.98, 3)$ plus 233 `mpmath.iv` boxes (0.17 s) on $[2.02, 2.98] \times [0, 1]$.

6. **Final verification.**
   - Executed `verify_all.py` end-to-end: all 5 parts (SymPy exact algebra, rational & `mpmath.iv` Circle Lemma, pure-analytic Theorem 2 identity checks, analytic + `mpmath.iv` Case 2 rigidity, and 3,600 randomized stress tests) passed in ~10 s with zero errors.

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9868#issuecomment-8114310429). The revised Step 5.1 gives the finite-energy extension, excludes a purely radial limit by a spectral gap, and treats all zeros without any bound on angular jumps. The algebra and interval checks in the other steps are retained.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
