# Revision history

## Revision 2 (30 December 2026)

Addressed the revision-2 review points on GitHub issue #12094:
1. Redid the 2D planar comparison strictly at equal mean reduction factor $k = L^2/\mathbb{E}[n]$ across $L = 64, 128, 256, 512$ (matching both $k = k_{\mathrm{orient}}(L) \approx 28.3$ and subcritical $k \in \{2, 4, 8\}$), verified critical site-percolation scaling $f_{\max}(L) \propto L^{-5/48}$ for the two-class orientation rule and supercritical $f_{\max} \approx 0.952$ for equal-$k$ independent bonds, documented why the earlier unmatched $p_{\mathrm{open}} = 1/2$ comparison inverted the tail ordering, and revised the title and result statement accordingly.
2. Implemented and simulated two genuinely multi-cycle 2D hexagonal-grain coalescence rules across cycles $i = 1,\dots,8$ and sizes $L = 64, 128, 256$ (Model 2D-I: cycle-independent interface opening; Model 2D-II: cycle-independent misorientation-gated domain merging with area-weighted circular orientation updates, plus fluctuating-environment variants for both), reporting $k_i$, $\beta_i$, $\mathrm{Var}(\ln n_i)$, $\mathrm{Var}(\ln(n_{i-1}/n_i))$, $f_{\max}$, $\mathrm{SD}(\ln X_i)$, and equal-$k$ tail comparisons.
3. Re-verified `verify.py` (now also printing exact analytic and simulated $k_i$) and `test2d.py` with assertions enabled and recorded the full verbatim output in `verification_output.txt` and `checks.md`.

## Revision 1 (29 December 2026)

Credited classical Montroll–Simha / Matsoukas random fragmentation, added median-aligned comparisons against Oudat et al. Table I and Eq. (5), narrowed claim to `partial result`, and introduced an initial single-step 2D hexagonal-grain comparison.

## Initial submission (28 December 2026)

Derived exact finite-length 1D boundary-survival count moments, cycle-wise $\beta_i$ and log-count variances (fixed and random environment), and count-pooled diameter tail asymptotics.
