# Research and Verification Log — PC-90990

## Problem

OpenRSI Physics Commons PC-90990 (GitHub Issue #8903): Does there exist a single admissible parameter vector $(\mu, n, \epsilon, \theta, q)$ ($\mu > 0$, $0 < n, \epsilon, \theta, q < 1$) for the stationary temporal magnitude-dependent ETAS model and three finite cutoffs $0 \le d_1 < d_2 < d_3$ with strict signs $C(d_1) < 0$, $C(d_2) > 0$, $C(d_3) < 0$?

## Mathematical Development

1. **Inspection of proposer materials:** Reviewed Issue #8903 and the pinned proposer repository `DelicateNorman/quake-ranks` (`b78aa072ea80df5c4104776f1cd75bc50edfd899`), including the exact retained-event Palm representation, the Rao–Blackwell identity $C_p(d)/(\theta c) = E_{d,\theta}[A_d(X_0) W_\theta(H_1)]$, the fixed-cut $\epsilon \downarrow 0$ limit (Theorem A, yielding $+, -$), and the high-cutoff limit $d \to \infty$ (Theorem B, yielding eventual $+$).
2. **Analysis of candidate mechanisms:**
   - Checked fixed-$\mu$ scaling regimes, small-$n$ expansions (where unsaturated direct-child replacement $D_1(d) > 0$ is everywhere positive), and $\theta \to 1^-$ scaling of $W_\theta(H) = H/[1 + \theta(1-r)H]$.
   - Focused on the exact $\theta \downarrow 0$ right derivative $C'_p(d) = \lim_{\theta \downarrow 0} C_p(d)/(\theta c) = E_{d,0}[A_d(X_0) H_1]$, which removes the positive ancestor-correlation term $O(\theta)$ and reduces the problem to pure replacement competition at $\theta = 0$ (i.i.d. exponential marks).
3. **Key discovery (multi-scale $\mu(\epsilon) = e^{\alpha_*/\epsilon}$ regime at $\theta \downarrow 0$, $\epsilon \downarrow 0$):**
   - For $\mu = e^{\alpha_*/\epsilon}$ with $\alpha_* \in (0, \log 2)$, pruning the stationary background at $x_{\mathrm{cut}} = \alpha_*/\epsilon + \tfrac{1}{2}\log(1/\epsilon)$ yields exact concentration of the background birth intensity $\Lambda_{\mathrm{bg}}(0)/\mu \xrightarrow{P} \lambda_* = [1 - n(1-\eta_*)]^{-1}$ and a strictly negative background parent score $H_{\mathrm{bg}} = -n\eta_*(1-\eta_*) < 0$ (Lemma 2, with cluster variance $O(\epsilon^{1/2})$ and excess-tree Markov bound $o(1)$).
   - At $d_1 = 0$ and $d_2 = \alpha_2/\epsilon$ ($0 < \alpha_2 < \alpha_*$), $\mu r \to \infty$ suppresses generation $\ge 2$ cascades, while direct-child saturation cuts off at $x_{\mathrm{sat}} \approx \alpha_*/\epsilon$. The scaled limit is proportional to $(\eta - \eta_*)(1 - H_{\mathrm{bg}} - \eta - \eta_*)$ (Proposition 1), which is strictly negative at $\alpha = 0$ ($\eta = 1$) and strictly positive at $\alpha = \alpha_2$ whenever $\eta_2 + \eta_* < 1 - H_{\mathrm{bg}}$.
   - At $d_3 = \alpha_3/\epsilon$ ($\alpha_* < \alpha_3 < \log 2$), $\mu r_3 \to 0$ lets hidden cascades run to completion. Compound-Poisson first-passage bounds (Lemma 3) and a singleton-vs-multi-event cluster decomposition using the elementary convolution inequality $g^{*j}(s) \le j g(s/j)$ (Lemma 4) yield $E[H_b] \to -n\eta_3(1-\eta_3)$. This produces an exact algebraic cancellation $M(x) - E[H_b] N(x) = r_3 k(x) h(x)$ between $X_0$'s hidden-parent descendants and the background singleton score, leaving purely the direct-child score $h(d_3) = 1 - 2\eta_3 < 0$ (Proposition 2).
   - Combining Proposition 1, Proposition 2, and the uniform finite-history Radon–Nikodym continuity at $\theta = 0$ (Lemma 1) yields Theorem 1: for any $n, q, p \in (0, 1)$, fixing sufficiently small $\epsilon > 0$ and then sufficiently small $\theta \in (0, 1)$ produces a single admissible model with strict signs $C_p(d_1) < 0$, $C_p(d_2) > 0$, $C_p(d_3) < 0$.

## Verification Summary

Executed `python3 verify_all.py` (runtime < 1s):
- Exact rational arithmetic verified for the primary instance ($n = 4/5$, $q = 1/2$, $p = 1/5$, $\eta_2 = 3/5$, $\eta_* = 11/20$, $\eta_3 = 21/40$: $L_1 = -792/78125 < 0$, $L_2 = +12/78125 > 0$, $L_3 = -21/3875 < 0$) and four additional rational instances including $n = q = 1/2$.
- 60-digit `mpmath` quadrature confirmed all mark/score normalizations, the Rao–Blackwell factor $c = r p(1-p)$, integrals $I_1, I_2$, and the hidden-cascade cancellation identity to $< 10^{-48}$.
- Suite 3 evaluates asymptotic proxies. The first two cuts replace the random background by deterministic pruned parameters. At the third cut the hit calculation uses a limiting singleton score and omits the race with the background. The printed signs apply only to these proxies. The exact stationary Palm signs at any specified finite epsilon are not certified by the script.
- Verified $g^{*j}(s) \le j g(s/j)$ numerically for $j = 2, 3$ and $q \in \{0.25, 0.5, 0.8\}$, plus seeded Monte Carlo branching-tree cross-checks for Lemma 2 and Lemma 3.

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9589#issuecomment-8119216396). The existence argument uses strict analytic limits. Fix the same sufficiently small positive epsilon for all three scaled derivatives, then take one sufficiently small positive theta for all three cutoffs. No quantitative interval of admissible epsilon or theta is inferred from the diagnostic grid.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
