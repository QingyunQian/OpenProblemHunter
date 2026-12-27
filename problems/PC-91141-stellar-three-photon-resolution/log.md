# Research Log — PC-91141

## 1. Problem Intake and Analysis of Proposer Materials

- Checked Physics Commons issue `#10113` (accepted as **PC-91141**) and confirmed no prior solution existed.
- Read the proposer's pinned materials (`DelicateNorman/stellar-triples` at commit `8133885c2d6afa6d1bca75c1ee9d5db45bd7fda9`: `README.md`, `proof.md`, `triples.py`, `gap.json`, `walks.py`, `enumerate_pairs.py`).
- Key structural takeaways from `proof.md`:
  - The 2D sky problem reduces to 1D centered homometric pairs $\mu * \mu^- = \nu * \nu^-$ on $[-1, 1]$, where $E \asymp H_1 H_2$ (§§4–7).
  - Any fixed pair with first differing moment orders $p, q$ satisfying $p + q > 2n$ refutes $d^{2n} \le C_n E$ via common contraction by $h \downarrow 0$ (§12).
  - The small-factor proof (§9) requires $r + s \le n + 1$ for $\mu = A * B$, $\nu = A * B^-$; `gap.json` (§13) illustrates how signed factors with $r + s = n + 2$ can create interior zeros while keeping both products positive, though `gap.json` itself only has $p + q = 6 \le 8$.
  - Every homometric pair of finite atomic measures on $\mathbb{R}$ factors as $\mu = A * B$, $\nu = A * B^-$ in the UFD of multivariate Laurent polynomials in a $\mathbb{Z}$-basis of the combined support, with $q$ the first nonzero odd moment of $A$ and $p$ the first nonzero odd moment of $B$.

## 2. Initial Explorations and Dead Ends

1. **Minimal-degree signed $A$ with $B$ of length $s = 2$ ($p = 3$):**
   - For $r = 4, s = 2$ ($p + q = 10 > 8$ if one zero in each gives $n = 4$), scanning the Lagrange family $a_j(x_0) \propto \big[x_j \prod_{l \neq j}(x_j^2 - x_l^2)\big]^{-1}$ found signed factors with $a_0 > 0, a_1 < 0, a_2 > 0, a_3 > 0$, but the outer weight $a_0$ was too small relative to $|a_1|$ to keep both $A * B$ and $A * B^-$ nonnegative.
   - Similarly, optimizing explicit single-negative-coefficient families $A * (1 + t z)$ for $n = 4, 5$ ran to degenerate boundaries ($a_j \to 0$ or $t \to \infty$).
2. **Exhaustive 4-point homometric support classification:**
   - Enumerating all linear coincidence systems between the 6 positive differences of two 4-point supports on $\mathbb{R}$ (using exact rational RREF) yielded 11 realizable support subspaces, of which only two have distinct supports: $\{0, 1, 2, 4\}$ vs. $\{0, 1, 3, 4\}$ (the `gap.json` family) and $\{0, 1, 2, 5\}$ vs. $\{0, 1, 3, 5\}$ (a 1-parameter homometric family).
   - Numerical scans of $d^8/(H_1 H_2)$ across both distinct-support 4-point families stayed uniformly bounded ($\le 0.017$), suggesting $n = 4$ resists simple fixed-shape violations.
3. **Signed $(r, s) = (3, 3)$ ($p = q = 5$):**
   - For $r = 3$, placing all three points on the negative half-line ($x_0 = -(s+1), x_1 = -s, x_2 = -(s-1)$ with $s > 1$) gives signed weights $(+, -, +)$ with strictly negative discriminant $a_1^2 - 4 a_0 a_2 < 0$, hence no positive real root in the generating polynomial $A(z)$ and complex root angles approaching $90^\circ$ as $s \to 1^+$.
   - However, for $r = 3$ and $s \to 1^+$, $|a_1|/a_0 = 4(s+1)/(2s-1)$ approaches $8$ (and exceeds $4$ for all $s > 1$, with $b_1/b_0$ of the positive $3$-point factor $B_3$ bounded by $4$), so $(3, 3)$ never yielded nonnegative $A * B$ and $A * B^-$.

## 3. Breakthrough: Asymmetric Weight Ratios at $m \ge 4$ and Dual Cancellation

- Computing the tail weight ratio of the positive $m$-point Lagrange factor $B_m(\tau)$ gave the closed telescoping formula
  $$
  R_m(\tau) = \frac{b_{m-2}(\tau)}{b_{m-1}(\tau)} = \frac{(m - 1)(m - 1 - 2\tau)}{1 + 2\tau},
  $$
  which ranges from $(m-1)^2$ at $\tau = 0$ down to $(m-1)(m-2)/2$ at $\tau = 1/2$.
- At $m = 4$, $R_4(0) = 9 > 8$, immediately allowing $A(s) * B_4(\tau) \ge 0$ and $A(s) * B_4(\tau)^- \ge 0$ on a 2D feasible region in $(s, \tau)$-space!
- Searching the corners of the feasible region $\{A * B \ge 0, A * B^- \ge 0\}$ where one interior entry of $A * B$ and one interior entry of $A * B^-$ vanish simultaneously immediately produced strict interior counterexamples for $(r, m) = (3, 4)$ ($n = 5$), $(3, 5)$ ($n = 6$), $(3, 6)$ ($n = 7$), $(4, 5)$ ($n = 7$), $(4, 6)$ ($n = 8$), $(5, 6)$ ($n = 9$), and $(6, 6)$ ($n = 10$).

## 4. Exact Algebraic Derivation and Independent Verification

- For $n = 5$ ($r = 3, m = 4$), the equation $(A * B_4^-)_1 = 0$ factored linearly in $s$, giving $s = (13 + 2\tau)/(14 - 20\tau)$. Substituting into $(A * B_4)_2 = 0$ yielded the irreducible cubic
  $$
  P_5(\tau) = 40\tau^3 - 92\tau^2 - 290\tau + 27 = 0, \qquad \tau \in (9/100, 91/1000).
  $$
- For $n = 6$ ($r = 3, m = 5$), $(A * B_5^-)_1 = 0$ gave $s = 5/(7 - 6\tau)$, and $(A * B_5)_2 = 0$ yielded the irreducible cubic
  $$
  P_6(\tau) = 54\tau^3 - 195\tau^2 - 653\tau + 254 = 0, \qquad \tau \in (35503/100000, 2219/6250).
  $$
- Derived a completely self-contained elementary proof of $E_h \le K_n h^{2n+2}$ using the complex identity $(X - Y)(X - \overline{Y}) = 2 X (\Re X - \Re Y)$ (when $|X| = |Y|$), Lagrange Taylor remainders for $\sin$, telescoping bounds, and $|X| \ge \cos^3(1)$, together with single-interval $1$-Lipschitz ramp lower bounds on $W_1$ in $\mathbb{R}^2$.
- Built `verify_all.py` using Python 3 standard library only (`fractions`, `decimal`, `math`) to certify all exact identities in $\mathbb{Q}[\tau]/(P_5(\tau))$ and $\mathbb{Q}[\tau]/(P_6(\tau))$, exact rational interval positivity, exact moment vanishing, exact triple moment $L_{p+q}$, exact $W_1$ lower bounds, elementary upper bound constants $K_5, K_6$, and 80-digit direct evaluations of $P$ and $T$ across shrinking scales $h = 1, 1/2, \dots, 1/32$. All assertions passed in `< 1s`.
