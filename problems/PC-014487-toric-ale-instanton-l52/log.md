# Research and Verification Log — PC-014487

## Problem
- **ID:** `PC-014487` (short ID `PC-14487`)
- **Question:** Can a smooth toric Ricci-flat ALE instanton have an $L(5,2)$ end?
- **Result:** **No** (complete proof combining analytic convexity, exact deletion monotonicity, a $300$-state DAG finite reduction to $n \le 9$, and $55$-digit Krawczyk interval-arithmetic certification of all $38$ canonical chains for $n \le 9$).

## Timeline of Key Findings

1. **Primary source analysis:**
   - Read Andersson–Dahl–Nilsson (`arXiv:2611.21430`), Araneda–Lucietti (`arXiv:2510.09291`), Andersson–Dahl–Nilsson (`arXiv:2611.05333`, *Toric gravitational instantons with four fixed points*), Andersson–Dahl–Nilsson (`arXiv:2610.41875`, *On the Geroch conjecture for toric gravitational instantons*), Li–Sun (`arXiv:2610.10425`, *Compact toric Einstein four-manifolds*), and Aksteiner (`arXiv:2611.03750`).
   - Extracted the exact soliton/Hankel representation for toric ALE instantons ($\gamma = 0$), the self-intersection bound $\kappa_j \in \{-1, 0, 1\}$, the diamond inequality confining interior rod vectors to the $8$-point lattice set $D(v_0, v_n) \setminus \{0\}$, and the homogeneous ALE cone potential framework.

2. **Self-contained convexity & global diffeomorphism proof:**
   - Derived the complete $8$-line matrix proof of the ALE homogeneous first law $\sum \xi_j \delta b_j = -\operatorname{tr}(Z S) = 0$ and positive-semidefinite Hessian $-\operatorname{tr}(\delta Z \, S) = \sum_{i>j}(w_i - w_j) K_{ij}^2 \ge 0$ using $P_r Z (I - P_{r+1}) = 0$, $S = A + A^T$ with $A = P_r S (I - P_{r+1})$, and coupled triangular transport through singular principal blocks.
   - Proved local invertibility of the ALE direction map $L_w$ for all $1 \le r \le n-2$ using Vandermonde irreducibility of $P_r$, upgrading properness of degree $\pm 1$ (`arXiv:2610.41875`, Props. 9.2–9.3) to a global real-analytic diffeomorphism onto $C_r$.

3. **Discovery of Single-Zero Deletion Monotonicity (`R3`) and the $300$-state DAG:**
   - Observed that ternary diamond chains avoiding `(0,0)` and safe $\pm 1$ deletions still admit the periodic cycle `(0, -1, 1, 0, -1, 1, ...)` inside the $8$-point $L(5,2)$ diamond.
   - Proved a general **Single-Zero Deletion Monotonicity Theorem** (unifying `R1` and `R3`) via an exact $2$-node interior insertion at $c \pm \varepsilon$ with weights $\varepsilon^{-1} \pm \alpha$ and scaled old weights $S \tilde{a}_k/(w'_k - c)^2$: Christoffel's identity yields the unique positive matching scale $S_* = 2 H_{r-1}((t-c)\tilde{\omega}_{(a)}) / H_r((t-c)\omega_{0,(a)}) > 0$, the discrete Wronskian identity guarantees $\det(\tilde{V}^{\mathrm{old}}_a, \tilde{B}_0) < 0$ (hence unique $\alpha_*$ with positive ray multiplier $\lambda > 0$), and the implicit function theorem lifts to exact positive solutions with $2\varepsilon \log(\varepsilon\lambda/2) \to 0$, giving $\mu(C) \le \mu(C')$.
   - Including safe single-zero deletion `(1,0,-1) -> (0)` and `(-1,0,1) -> (0)` renders the $300$-state transition automaton $100\%$ acyclic across all $8$ admissible end vectors (longest directed path = $4$ edges), leaving only $2$ canonical irreducible chains across all $n \ge 1$ (`n=5` and `n=7`).

4. **Exhaustive enumeration and $55$-digit Krawczyk certification:**
   - Enumerated all canonical chains in $\mathcal{D}_n$ for $n \le 10$: counts are $0, 0, 0, 0, 1, 1, 5, 8, 23, 47$ for $n = 1, \dots, 10$.
   - Certified all $38$ canonical chains for $n \le 9$ in outward-rounded `mpmath.iv` ($55$ digits) at exact dyadic turning points ($D = 2^{17} = 131072$) with Krawczyk contraction norm $M_\infty \le 7.5 \times 10^{-23}$: $12$ strictly positive (`POS`, $\min_j b_j \ge +0.0016683$) and $26$ strictly negative (`NEG`, $\Psi \le -0.0071225$), including all $23$ chains of $\mathcal{D}_9$.
   - Verified that all $47$ canonical chains in $\mathcal{D}_{10}$ safely reduce via `R1`/`R2`/`R3` into the $26$ certified negative chains in $\mathcal{D}_8 \cup \mathcal{D}_9$, closing the strong induction for all $n \ge 9$.
   - Replayed all $7$ independent checks in `verify_all.py` (including direct $s \times s$ Hankel-matrix determinant cross-checks agreeing to $< 10^{-40}$).
