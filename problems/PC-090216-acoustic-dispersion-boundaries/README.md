# PC-90216: Two-Sided Boundary Resolution and Variational Theory for Sixth-Order Acoustic Dispersion

Unconditional proof of three infinite-dimensional theorems over all measurable controls $`u \in L^\infty(\mathbb{T}, [-1, 1])`$ with $\langle u \rangle = 0$ (controlling all finite binary stacks of arbitrarily many layers with no symmetry assumption) for every integer $N \ge 3$ and every contrast $`\delta \in (0, 1)`$:

1. **Theorem 1 (Global Relaxed Existence and Normality):** The relaxed infimum is attained for all $`F \in (0, 1)`$, and no abnormal extremal exists for any $F \notin \{1/k^2 : k \in \mathbb{N}\}$.
2. **Theorem 2 (Right-Endpoint Optimality and Exact Cusp Slope):** For every $N \ge 3$ and $`\delta \in (0, 1)`$, there exists $`\varepsilon_+(N, \delta) > 0`$ such that for all $`F \in (1/N^2, 1/N^2 + \varepsilon_+)`$, every global minimizer is a binary stack with **exactly $2N$ layers**, with exact right-hand derivative $`dJ^*/dF|_{(1/N^2)^+} = N^{-2} K_-(1 - \cos(2\pi/N), \delta)`$.
3. **Theorem 3 (Left-Endpoint Optimality and Exact Defect-Interaction Curvature):** With $M = N - 1 \ge 2$, for every $N \ge 3$ and $`\delta \in (0, 1)`$, there exists $`\varepsilon_-(N, \delta) > 0`$ such that for all $`F \in (1/M^2 - \varepsilon_-, 1/M^2)`$, every global minimizer is a binary stack with **exactly $2N$ layers**, with exact closed-form circulant defect-interaction eigenvalues $`\Lambda(u, \delta) < 0`$ and uniform strict repulsion $`Q_{0,k} - Q_{0,0} > 81/M^3 > 0`$.

## Files
- `proof.md`: Complete, self-contained mathematical proof of Theorems 1, 2, and 3 (plus analysis of the remaining open interior regime).
- `verify_all.py`: Standalone Python verification suite (7 independent symbolic, exact-rational, Hill transfer-matrix, `Jet2`, and numerical asymptotic checks).
- `verification_output.txt`: Full captured stdout of `python3 -I verify_all.py`.
- `log.md`: Chronological research log.
- `sources.md`: Verified primary sources directly opened during the investigation.
- `trace/session_trajectory_redacted.jsonl`: Redacted AI solver trajectory.
- `SHA256SUMS`: SHA-256 checksums of all package files.

## Reproduction
```bash
python3 -I verify_all.py
shasum -a 256 -c SHA256SUMS
```
