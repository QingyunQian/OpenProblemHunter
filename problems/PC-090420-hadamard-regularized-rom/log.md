# Research Log — PC-90420 (Regularized Robustness of Magic of the Hadamard Magic State)

## 1. Initial Reformulation and Baseline Check
- Inspected Physics Commons issue `#3509` (`PC-90420`) and the proposer baseline (`verify.py`), confirming $0$ existing solutions.
- Baseline rigorous bracket (2017–2026):
  $$\frac{1 + \sqrt{2}}{2} \approx 1.2071067812 \;\le\; \mathcal{R}_{\mathrm{reg}}(H) \;\le\; (r_{24}^H)^{1/24} \approx 1.2860855834$$
  (width $0.078979$), with empirical Bell-product fit $1.2829 \pm 0.0017$ from Heinrich–Gross (2019).
- Reformulated the $H$-projected stabilizer polytope via the scaled partial signed weight-enumerator polynomial
  $$P_\sigma(z) := \sum_{r=0}^n \frac{B_r^\pm(\sigma)}{2^{r/2}} z^r = \operatorname{Tr}\!\left((I + z U_H)^{\otimes n}\,\sigma\right),$$
  which is strictly multiplicative under tensor products ($P_{\sigma_1 \otimes \sigma_2} = P_{\sigma_1} P_{\sigma_2}$), satisfies $P_{H^{\otimes n}}(z) = (1 + z)^n$, and immediately turns any complex evaluation point $z \in \mathbb{C}$ into a dual lower bound $\mathcal{R}(H^{\otimes n}) \ge |1 + z|^n / \max_{\sigma \in \mathcal{S}_n} |P_\sigma(z)|$.

## 2. Frontier A — Discovery and Proof of the Universal Lower Bound $\frac{1 + 2\sqrt{2}}{3}$
- Evaluated $\max_{\sigma \in \mathcal{S}_n} |P_\sigma(z)|$ along the real axis $z = \sqrt{2}\,u$:
  - At $z = 1$, recovers stabilizer fidelity / extent $\xi(H) = 4 - 2\sqrt{2} \approx 1.17157$.
  - At $z = \sqrt{2}$ ($u = 1$), recovers Howard–Campbell's Pauli $\ell_1$-norm bound $(1+\sqrt{2})/2 \approx 1.20711$.
  - At $z = 2\sqrt{2}$ ($u = 2$, $M_2 = I + 2X + 2Z$), single-qubit $|0\rangle, |+\rangle$ and Bell $|\Phi^+\rangle$ cross at $3^n$, yielding ratio $\frac{1 + 2\sqrt{2}}{3} \approx 1.2761423749$.
- Exhaustive numerical scans over all stabilizer states up to $n = 6$ ($315{,}057{,}600$ states via Dehaene–De Moor affine-subspace + FWHT factorization), plus Clifford simulated annealing ($n \le 12$) and CSS codes (Extended Hamming $[8,4,4]$, Reed–Muller up to $n=32$, Extended Golay $[24,12,8]$), showed zero violations of $|P_\sigma(2\sqrt{2})| \le 3^n$ and revealed that the extremizers at $u = 2$ are exclusively products of $\{|0\rangle, |+\rangle, |\Phi^+\rangle, (I \otimes U_H)|\Phi^+\rangle\}$.
- First attempted naive single-qubit stabilizer-state induction on $M_2 \otimes A$ using $|0\rangle, |1\rangle, |+\rangle, |-\rangle$ projective measurements; this gave factor $2u = 4 > 3$ because the four post-measurement states are coupled rather than independent.
- **Key breakthrough:** Switched from pure stabilizer states ($k = 0$) to the normalized second-moment functional across *all* $[[n, k]]$ stabilizer codes $\mathcal{C}$ ($0 \le k \le n$):
  $$\Phi_u(\mathcal{C}) := \frac{1}{2^k} \operatorname{Tr}\!\left((\Pi_{\mathcal{C}} M_u^{\otimes n} \Pi_{\mathcal{C}})^2\right).$$
  Splitting the stabilizer group $S$ by its first-qubit projection $\pi_1(S) \le \{I, X, Y, Z\}$ into four cases ($|\pi_1(S)| = 1$, product $|\pi_1(S)| = 2$, entangled $|\pi_1(S)| = 2$, and Bell-entangled $|\pi_1(S)| = 4$) closed the induction in one page for *all* real $u \ge 0$ with bound $\max((1+u)^2, 1+2u^2)^n$:
  - Case 1 & Case 3 give factor $1 + 2u^2$ (via Frobenius Cauchy–Schwarz on $A_I + u A_X + u A_Z$);
  - Case 2a gives factor $(1+u)^2$;
  - Case 2b gives strictly smaller factors ($\frac{1}{2} + u + u^2$ for $P_1 \in \{X,Z\}$, $2u^2$ for $P_1 = Y$).
- Verified that $u = 2$ is the exact simultaneous equilibrium where $k = 0, 1, \dots, n$ all tie at $9^n$, and numerically checked that over all 2-qubit and 3-qubit $H$-symmetric Hermitian blocks $W_b$, $M_2^{\otimes b}$ is the unique global optimum of the Hermitian code-second-moment hierarchy.
- Checked whether combining the real-axis bound (Theorem 1) with the imaginary-axis unitarity bound $|P_\sigma(i y)| \le (1 + y^2)^{n/2}$ via Phragmén–Lindelöf in the first quadrant could improve $1.27614237$; numerical evaluation of the Poisson integral confirmed the harmonic majorant rises above $\log d_Q$ near the convex corner $z = 2\sqrt{2}$ and gives $< 1.27614237$ in the interior.

## 3. Frontier B — Exact Asymptotic Solution of $Q_n^H$ and All $k \le 7$ Block Subpolytopes
- Maximizing the complex evaluation ratio $\alpha_Q(z) = |1+z| / \max(|1\pm z/\sqrt{2}|, \sqrt{|1\pm z^2|})$ over $z \in \mathbb{C}$ revealed a unique conjugate pair of global maxima at $z^* = a^*(1 \pm i)$ where $a^* \approx 1.9034875108$ is the positive root of $3a^3 - 2\sqrt{2}a^2 - 4a - 2\sqrt{2} = 0$ (minimal polynomial $9a^6 - 32a^4 - 8 = 0$, pure Cardano cubic in $(a^*)^2$), giving
  $$\alpha^* = 1.28364072694619797810\dots,$$
  with $(\alpha^*)^2$ satisfying the palindromic sextic $9u^6 - 30u^5 + 535u^4 - 1156u^3 + 535u^2 - 30u + 9 = 0$.
- **Exact global optimality certificate:** Solving the KKT stationarity system at $(a^*, a^*)$ in the exact degree-6 number field $\mathbb{Q}(a^*)$ produced positive multipliers $\lambda_1, \lambda_+, \lambda_- \in \mathbb{Q}(a^*)$ ($\sum \lambda = 1$) whose quartic certificate $H(x, y)$ factored with **zero residual** as an exact **sum of two squares**:
  $$H(x, y) \equiv A(x^2 + y^2 + \beta_1 x + \beta_0)^2 + q_0 (x - a^*)^2 \ge 0.$$
- **Exact asymptotic limit proof:** Formulating $Q_n^H$ via the graded quotient Banach algebra $\mathcal{B} = \ell_1(\mathbb{Z}_{\ge 0}^4)/\overline{\ker\phi}$ (using the convex identity $p_+ p_- = \frac{1}{4} b_+ + \frac{3}{4} b_-$ and continuity of the norm-1 degree-$n$ homogeneous projection $\Pi_n$) and applying Gelfand's spectral radius formula proved $\lim_{n\to\infty} (r_n^H)^{1/n} = \alpha^*$ exactly — immediately yielding the rigorous upper bound $\mathcal{R}_{\mathrm{reg}}(H) \le \alpha^* \approx 1.2836407269$ and settling Heinrich–Gross's empirical fit $1.2829 \pm 0.0017$.
- Independently solved $Q_n^H$ in exact $\mathbb{Q}(\sqrt{2})$ arithmetic through $n = 46$, obtaining zero-residual primal certificates $(r_{32}^H)^{1/32} \approx 1.285142$, $(r_{40}^H)^{1/40} \approx 1.284468$, and $(r_{46}^H)^{1/46} \approx 1.284266$ with $r_n^H / (\alpha^*)^n$ decreasing monotonically from $1.054$ ($n=4$) to $1.0226$ ($n=46$).
- Generalized Gelfand's master formula to any finite block family $\mathcal{F}$ and exhaustively certified $|P_\sigma(z^*)| \le (d^*)^k$ across all pure stabilizer states for $k = 1..6$ (up to all $315{,}057{,}600$ states = $2{,}766$ exact integer orbits, verified in exact rational interval arithmetic and $\mathbb{Q}(a^*)$) and $k = 7$ (all $81{,}284{,}860{,}800$ states in strict IEEE-754 arithmetic with spectral gap $29.535 \gg 10^{-8}$ rounding bound and exact integer recovery of all $10$ extremizer orbits = $65{,}536$ states). This proves $\lim_{n\to\infty} (r_n^{(k)})^{1/n} = \alpha^*$ for all $k \in \{2, \dots, 7\}$.
- Tested $n = 8, 10, 12$ entangled graph-state local-Clifford orbits (cube $Q_3$, $K_{4,4}$, $C_8$, $K_8$, Petersen, icosahedron, random graphs) and large CSS codes (Extended Golay $[24,12,8]$, RM up to $n=32$) at $z^*$; none exceeded $(d^*)^n$ (max ratio $0.9817$ at $n = 8$).

## 4. Exact Closed-Form $\mathcal{R}(H^{\otimes 5})$ and $\mathcal{R}(H^{\otimes 6})$
- From the complete exact integer orbit tables for $n = 5$ ($441$ orbits) and $n = 6$ ($2{,}766$ orbits), extracted concrete Pauli stabilizer generator sets for every optimal primal basis state and proved exact zero-residual primal–dual certificates in $\mathbb{Q}(\sqrt{2})$:
  - $\mathcal{R}(H^{\otimes 5}) = \frac{1075 + 1701\sqrt{2}}{944} \approx 3.687052192369316$,
  - $\mathcal{R}(H^{\otimes 6}) = \frac{21804 + 26107\sqrt{2}}{12392} \approx 4.738934269922079$.
- Identified the physical non-Bell-product optimal basis states as $|\mathrm{GHZ}_3\rangle \otimes |\Psi^-\rangle$ ($n=5,6$) and $|\mathrm{GHZ}_4\rangle \otimes |\Psi^-\rangle$ ($n=6$).

## 5. Verification Summary
- Pure-Python verification suite (`python3 -B -IS -W error verify_all.py`) ran in ~5.1 s with zero external dependencies and passed all 8 sections (`ALL CHECKS PASSED`).
- Proposer's standalone checker (`verify.py --check-json`) returned `"valid": true` on all 4 exported certificates (`dual_thm1_n3.json`, `primal_qh_n32.json`, `primal_qh_n40.json`, `primal_qh_n46.json`).
- C++17 + OpenMP exhaustive verifier (`cpp/verify_exhaustive_n6_n7.cpp`, compiled strictly without `-ffast-math`) independently regenerated the exact $n=5$ ($441$) and $n=6$ ($2{,}766$) orbit tables with zero remainder error and exact set equality against `data/certificates_data.json`, and completed the strict IEEE-754 + exact-integer $n=7$ scan over all $81{,}284{,}860{,}800$ states.

## Revision following the first review

The general dictionary statement now distinguishes the physical and projected spans, with a projective maximum and an affine supremum. The all-block result also records why the complete two-site dictionary gives the same projected cost.

The rounding estimate for the original floating-point seven-site scan omitted butterfly additions. We withdraw that estimate. The old scan remains part of the historical record only. In the revision we used recursive vertex extension and local complementations for graph coverage. The smaller tables matched the independent original integer tables. The new Walsh transform packs signed coefficients in radix 1024. A separate exact test isolates the cubic root and compares squared moduli. This worked through eight sites. No state multiplicity from the original numerical screen is needed. The revision command log covers the final tests. The earlier native trajectory is unchanged.
