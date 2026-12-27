# PC-014487: Nonexistence of Smooth Toric Ricci-Flat ALE Instantons with End $L(5,2)$

## Problem Statement

Does there exist a smooth, complete, connected, orientable toric Ricci-flat asymptotically locally Euclidean (ALE) gravitational instanton $(M,g)$ whose end is diffeomorphic to the lens space $L(5,2)$? Equivalently, is every smooth toric ALE instanton whose group at infinity $\Gamma \subset \mathrm{O}(4)$ has order $5$ a multi-Eguchi–Hanson metric with $5$ collinear centres?

## Answer

**No.** No smooth toric Ricci-flat ALE instanton has end $L(5,2)$. Equivalently, every smooth toric ALE instanton with $|\Gamma| = 5$ is a $5$-centre collinear multi-Eguchi–Hanson metric (hyperkähler for one of its orientations, with end $L(5,1)$), confirming the toric Bando–Kasue–Nakajima conjecture for all groups at infinity of order $|\Gamma| \le 6$.

## Summary of the Proof

1. **Reduction to ternary diamond $L(5,2)$ chains $\mathcal{D}$:** Any smooth toric ALE instanton with end $L(5,2)$ is hyperkähler for neither orientation; by [ADN26a, ADN26b, ADN26c, LS26], its rod chain $\kappa \in \mathcal{D}_n$ satisfies $\kappa_j \in \{-1, 0, 1\}$, $v_n \in \{(\pm 5, \pm 3), (\pm 5, \pm 2)\}$, $v_1, \dots, v_{n-1} \in D(v_0, v_n)$ (an $8$-point lattice set), $\kappa_1, \kappa_{n-1} \ne 0$, and $1 \le r \le n - 2$, and smoothness requires all logarithmic cone errors $b_j(\xi)$ of the direction-matched homogeneous ALE model to vanish simultaneously.
2. **Convexity of the homogeneous ALE cone potential:** We give a self-contained proof that the ALE direction map $L_w \colon \mathbb{R}^n_{>0}/\mathbb{R}_{>0} \to C_r$ is a global real-analytic diffeomorphism and that $\Psi_\kappa(\xi) = \sum_{j=1}^{n-1} \xi_j b_j(\xi)$ is convex and homogeneous of degree $1$ on $\mathbb{R}^{n-1}_{>0}$ with $\nabla \Psi_\kappa = b$. Thus a balanced metric can exist only if $\mu(\kappa) := \inf_{\sum \xi_j = 1} \Psi_\kappa(\xi) = 0$.
3. **Analytic deletion monotonicity ($\pm 1$-deletion and Single-Zero deletion):** Using Hankel-determinant limits, Christoffel's identity, the discrete Wronskian identity, particle-hole duality, and the implicit function theorem, we prove $\mu(C) \le \mu(C')$ whenever $C'$ is obtained from $C$ by deleting any $\kappa_i = \pm 1$ (`R2`) or any interior $\kappa_i = 0$ (unifying zero-pair deletion `R1` and alternating single-zero deletion `R3`).
4. **Finite reduction via a $300$-state DAG:** Across all $8$ admissible end vectors, the $300$-state transition automaton avoiding safe reductions (`R1`, `R2`, `R3`) is $100\%$ acyclic with maximum directed path length $4$ edges. Across all $n \ge 1$ to infinity, only $2$ canonical irreducible chains exist ($n=5$ and $n=7$). Hence every $\kappa \in \mathcal{D}_n$ ($n \ge 8$) safely reduces into $\mathcal{D}_{n-1} \cup \mathcal{D}_{n-2}$, and all $47$ canonical chains in $\mathcal{D}_{10}$ safely reduce into certified negative chains in $\mathcal{D}_8 \cup \mathcal{D}_9$.
5. **Rigorous $55$-digit Krawczyk interval-arithmetic certification ($n \le 9$):** All $38$ canonical chains in $\mathcal{D}_5 \cup \dots \cup \mathcal{D}_9$ are rigorously certified via Krawczyk contraction ($M_\infty < 10^{-22}$) in outward-rounded `mpmath.iv` arithmetic at exact dyadic turning points $w_k = W_k / 2^{17}$: $12$ chains satisfy $\min_j b_j > 0$ ($\mu > 0$), and $26$ chains — including all $23$ chains of $\mathcal{D}_9$ — satisfy $\Psi(\xi) < 0$ ($\mu < 0$). Strong induction from $n = 9, 10$ gives $\mu(\kappa) < 0$ for all $n \ge 9$, proving $\mu(\kappa) \ne 0$ for every $\kappa \in \mathcal{D}$.

## Files

- `proof.md` — Complete, self-contained mathematical proof (Sections 1–7).
- `verify_all.py` — Standalone verification script (Python 3 standard library + `mpmath`) replaying all 7 checks: end/diamond classification, $300$-state DAG acyclicity, exhaustive enumeration up to $n = 10$, $55$-digit Krawczyk certification of all $38$ chains, independent Hankel-matrix determinant cross-check, all $47$ reductions at $n = 10$, and verification of the core analytic identities.
- `certificates.json` — Exact dyadic turning points ($D = 2^{17} = 131072$) and $45$-digit midpoints for all $38$ canonical chains ($n \le 9$).
- `verification_output.txt` — Complete captured output of `python3 verify_all.py`.
- `log.md` — Research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted session trajectory.
- `SHA256SUMS` — SHA-256 checksums for all tracked files in this directory.

## Reproducing the Verification

```bash
python3 verify_all.py
```

Requires Python 3 and `mpmath` (no `numpy` or `scipy` required).
