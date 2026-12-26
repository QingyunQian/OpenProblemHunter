# Research & Verification Log — PC-91016

## Problem
Determine the exact critical impedance contrast $h_{\mathrm{crit}} = \inf\{h > 0 : \text{some finite cell has } W > B(h)\}$ for simultaneous two-tone acoustic attenuation ($\omega_n = n\pi$, $n = 1, 2$), where $B(h) = 1 + \frac{3}{2}h$ is achieved by the $(1/3, 2/3)$ bilayer, and settle whether $h_{\mathrm{crit}} = h_4 = \frac{3 + \sqrt{73}}{8}$.

## Summary of Investigation and Proof Discovery
1. **Reference review & diagnostic search:**
   - Reviewed the proposer's note (`proof.tex`, commit `3ef91402491d567b550652c80b64dee1206b3cb1`) establishing $\frac{1}{400} \le h_{\mathrm{crit}} \le h_4$, the one-tone exclusion $D_1 \le B(h)$ on $(0, h_4]$, and the exact four-layer obstruction.
   - Multi-start continuous-control Pontryagin ascent and exact alternating-layer searches across $K \in \{6, 8, 10, 12\}$ layers in both open sign sectors $(-D_1, +D_2)$ and $(-D_1, -D_2)$ found no improvement below $h_4$.
   - Examining the Pareto frontier in attenuation coordinates revealed that the scalar functional $\mu_1 + \frac{1}{2}\mu_2 = \operatorname{arcosh}(\max(1, -D_1)) + \frac{1}{2}\operatorname{arcosh}(\max(1, |D_2|))$ is globally maximized at $\frac{3}{2}\operatorname{arcosh}(B(h))$ by the $(1/3, 2/3)$ bilayer across all tested contrasts $h \le h_4$ (and numerically even beyond $h_4$ in the one-turn branch $k_1 = 1$).
2. **Exact Prüfer-angle reduction on $\mathbb{T}^2$:**
   - Passing to growing Floquet eigensolutions $\mathbf{v}_n(\theta) = r_n(\theta)(\cos\alpha_n, \sin\alpha_n)^\top$ with $\phi_n = -2\alpha_n$ reduces the relaxed control problem to the 2-torus ODE $\phi_1' = c - s u\cos\phi_1$, $\phi_2' = 2(c - s u\cos\phi_2)$ with identical prefactor $-\frac{s}{2}$ in $\mu_1 + \frac{1}{2}\mu_2 = -\frac{s}{2}\int_0^{2\pi} u(\sin\phi_1 + \sin\phi_2)\,d\theta$.
   - Speed and sign bounds force $k_1 = 1$ on all $h \in (0, h_4]$ and $k_2 = 2$ on all $h \in (0, 1/3]$.
3. **Exclusion of $k_2 \ge 3$ (Lemma A):**
   - Dividing the 2-torus HJB inequality by $c(h) > 0$ makes it affine in $\tau(h) = \sqrt{h/(1+h)}$; maximizing over $u \in \{-1, +1\}$ yields an upper bound increasing in $\tau$.
   - Regularized linear programs generated 13 explicit rational degree-$8$/$10$ trigonometric polynomials covering $[1/3, 14431/10000] \supset [1/3, h_4]$, certified rigorously in `verify_all.py` via 40-digit `mpmath.iv` dyadic trigonometric tables and outward-rounded 2nd-order Taylor enclosures.
4. **Free-time Pontryagin Zero-Count Theorem ($k_2 \in \{1, 2\}$):**
   - Relaxing $T = 2\pi$ to free terminal time $T > 0$ yields a compact affine control problem in $\tau = \theta/T \in [0, 1]$ with vanishing autonomous Hamiltonian $\tilde{\mathcal{H}} \equiv 0$.
   - Solving $\tilde{\mathcal{H}} = 0$ for $p_1$ cancels all $u$-dependence in the switching numerator, giving $S = -\sin\frac{\phi_1+\phi_2}{2}[p_0\cos\delta + 4p_2\sin\delta]$.
   - Abnormal extremals ($p_0 = 0$) are ruled out for $k_2 = 2$ and have at most $2$ switches for $k_2 = 1$.
   - For $p_0 = 1$, setting $\chi = \arctan(4p_2) - \delta$ yields the exact identity $\chi' = +\frac{1}{2}\phi_1' \ge \frac{1}{2}(c-s) > 0$ at every zero of $\cos\chi$, excluding singular arcs and bounding total switches by $(k_2+1)+(k_2-1) = 2k_2$ with every layer length $l_j \in (0, 1)$.
5. **Exact closure of $k_2 = 1$ and arbitrary-length 4-layer $k_2 = 2$ (Lemma B):**
   - Both bilayer cases ($k_2 = 1$ and the $a = 0$ boundary of $k_2 = 2$) factor cleanly into $(1+h)x(3-4x)$ and $hw(3-4w)$, proving exact global maxima $\frac{3}{2}\operatorname{arcosh}(\frac{1+3h}{2})$ and $\frac{3}{2}\operatorname{arcosh}(B(h))$ for all $h > 0$.
   - Arbitrary-length 4-layer cells in $(0,1)^4$ reduce by convexity/AM-GM to two 3-variable subcases (B1: $l_2 = l_4$ with pointwise bilayer dominance whenever $u_A + a \le 0$; B2: $u_A < 0, u_B < 0$).
   - Rescaling via $\sin\alpha = \tau\xi$, $s = \sqrt{h}$, and $\psi(z; h) = 2\operatorname{arsinh}(\sqrt{hz})/\sqrt{h}$ removes the $h \to 0^+$ singularity. The unique equality point $(0, -\pi/6, 0)$ is certified with zero slack via exact kernel-adapted Taylor expansion and completing the square; the global complement of B1 and all of B2 are certified strictly negative by outward-rounded interval branch-and-bound.

## Verification
- Executed `verify_all.py` (single-threaded BLAS) covering all 5 suites: symbolic SymPy verification, randomized 40-digit `mpmath.iv` interval primitive self-test, Lemma A (13 rational certificates), Lemma B (Local Box 1 + Global B1 + Subcase B2), and 50-digit witness + 50,000-cell Monte Carlo spot check. All suites passed; output archived in `verification_output.txt`.
