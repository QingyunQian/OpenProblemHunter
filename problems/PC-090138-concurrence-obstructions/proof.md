# PC-90138 Complementary Partial Result: Exact Structural Obstructions, Endpoint Asymptotics, Single-Excitation and Rank-$\le 3$ Bounds, and Multi-Edge Equality Families

**Problem**: OpenRSI Physics Commons **PC-90138** ([Issue #1730](https://github.com/OpenRSI-Foundation/physics-commons/issues/1730)) — Conjecture 1 of D.-D. Dong, W.-H. Zhang, X.-K. Song, L. Ye, and D. Wang, [`arXiv:2612.20358v1`](https://arxiv.org/abs/2612.20358) (13 Dec 2026).

**Relation to Earlier Submissions (Zero Overlap with #2011)**:
This submission explicitly builds on and complements [Submission #2011](https://github.com/OpenRSI-Foundation/physics-commons/issues/2011), which proved the sharp bound $y \le U_m(P)$ under a block-diagonal marginal condition and for an arbitrary star plus a vertex-disjoint matching (as well as the four-vertex three-edge path necessity on $2\mid 3$). **None of the four theorems proved here overlap with #2011.** Here we establish:
1. **Theorem 1 (Five Exact Structural No-Go Obstructions & Exact $2\mid 4$ Hadamard–Werner State)** — ruling out spectrum-preserving $2\mid n \to 2\mid 2$ reductions, row-wise bipartite concurrence / tangle bounds, $B$-side projective measurement induction, and $2\mid 2$ three/four-edge gap bounds at $2\mid 3$.
2. **Theorem 2 (Exact $y \le 2(1-P)$ Bound for All $2\mid 2$ Pure States of Schmidt Rank $\le 3$)** — a direct $L = \det M_A = 0$ proof sharpening $y \le U_2(P)$ to $y \le 2(1-P)$ with no continuity perturbation.
3. **Theorem 3 (Exact Endpoint Asymptotics of $U_m(P)$ and All-$(m,n)$ Single-Excitation Bound)** — exact expansions of $U_m(P)$ at both endpoints $P \to 1^-$ and $P \to (2^{-m})^+$ for all $m \ge 2$, together with the exact non-asymptotic chain $y \le 2(1-P) \le 2m(1 - P^{1/m}) \le U_m(P)$ for all $A$- or $B$-single-excitation pure states of arbitrary size $2 \le m \le n$ (saturated on its intermediate bound by the Hadamard–Werner state of Theorem 1B).
4. **Theorem 4 (Exact Multi-Edge Disjoint-Star Equality Family)** — an explicit W-isometry construction attaining $y = U_m(P)$ identically at every $P \in [2^{-m}, 1]$ with up to $n$ strictly positive cross-cut edges for all $2 \le m < n$.

**Status**: `partial result`. The unrestricted all-pairs conjecture with coherent marginals and shared-$B$ edges remains open; our obstructions pinpoint why standard reductions fail and isolate a concrete surviving functional-inequality route (Section 6).

---

## 1. Setup and Notation

For a normalized pure state $|\Psi\rangle$ on $m + n$ qubits ($2 \le m \le n$) across the bipartition $A_1 \cdots A_m \mid B_1 \cdots B_n$, let $\rho_A = \operatorname{tr}_B |\Psi\rangle\langle\Psi|$,
$$
P = \operatorname{tr}(\rho_A^2) \in [2^{-m}, 1], \qquad \delta = 1 - P, \qquad y = \sum_{i=1}^m \sum_{j=1}^n C(\rho_{A_i B_j})^2,
$$
where $C(\omega) = \max(0, \lambda_1 - \lambda_2 - \lambda_3 - \lambda_4)$ is Wootters's two-qubit concurrence [Wootters, `quant-ph/9709029`], with $\lambda_1 \ge \lambda_2 \ge \lambda_3 \ge \lambda_4 \ge 0$ the square roots of the eigenvalues of $\omega \tilde{\omega}$ ($\tilde{\omega} = (\sigma_y \otimes \sigma_y)\omega^*(\sigma_y \otimes \sigma_y)$). The symmetric-paired benchmark is
$$
U_m(P) = \max_{a_0, \dots, a_m \ge 0} 4m \left(\sum_{k=0}^{m-1} \binom{m-1}{k} a_k a_{k+1}\right)^2 \quad \text{subject to} \quad \sum_{k=0}^m \binom{m}{k} a_k^2 = 1,\;\; \sum_{k=0}^m \binom{m}{k} a_k^4 = P.
$$
For $m = 2$, Dong et al. (`arXiv:2612.20358v1`, Theorem 2, Eq. (14)) give the exact parametrization for $\gamma \in [0, 1]$:
$$
P(\gamma) = \frac{1}{4} + \frac{(1-\gamma)(6 - 2\gamma - \gamma^2)}{2(2+\gamma^2)^2}, \qquad U_2(P(\gamma)) = \frac{2\gamma(2+\gamma)^2}{(2+\gamma^2)^2}.
$$
Conjecture 1 of Dong et al. (`arXiv:2612.20358v1`) asks whether $y \le U_m(P)$ holds for every pure state of $m + n$ qubits ($2 \le m \le n$).

---

## 2. Theorem 1: Five Exact Structural No-Go Obstructions & Exact $2\mid 4$ Hadamard–Werner State

The five exact results below rule out the natural candidate strategies for extending $2\mid 2$ and CKW techniques to $2\mid n$ ($n \ge 3$) and $m\mid n$ ($m \ge 3$) in the presence of shared-$B$ edges.

### Theorem 1A (Row-Wise Bipartite Concurrence and Tangle Bounds Fail)

**Statement.** On the two-qubit Werner family $\rho_A(p) = p|\Phi^+\rangle\langle\Phi^+| + \frac{1-p}{4}I_4$ ($p \in [-1/3, 1]$, purity $P = \frac{1+3p^2}{4}$), every purification $|\Psi\rangle_{A_1 A_2 B}$ satisfies
$$
C(\rho_{A_1 B})^2 = \tau(\rho_{A_1 B}) = C(\rho_{A_2 B})^2 = \tau(\rho_{A_2 B}) = 1 - p^2 = \frac{4}{3}(1 - P),
$$
where $C(\rho_{A_i B}) = \inf_{\{q_x,\phi_x\}} \sum_x q_x C(|\phi_x\rangle_{A_i B})$ and $\tau(\rho_{A_i B}) = \inf_{\{q_x,\phi_x\}} \sum_x q_x C(|\phi_x\rangle_{A_i B})^2$ are the mixed-state bipartite $I$-concurrence and tangle across $A_i \mid B$. Consequently,
$$
K_2(\rho_A(p)) \triangleq C(\rho_{A_1 B})^2 + C(\rho_{A_2 B})^2 = 2(1 - p^2) = \frac{8}{3}(1 - P) > U_2(P)
$$
for **every** $p \in [-1/3, 0) \cup (0, 1)$ (including the separable Werner states $p \in [-1/3, 0) \cup (0, 1/3]$).

**Proof.** Fix any purification $|\Psi\rangle_{A_1 A_2 B}$ of $\rho_A(p)$ and consider $\rho_{A_1 B} = \operatorname{tr}_{A_2}|\Psi\rangle\langle\Psi|$. Since $A_2$ is a qubit, $\operatorname{rank}(\rho_{A_1 B}) \le 2$, and every pure state $|\phi\rangle_{A_1 B}$ in $\operatorname{supp}(\rho_{A_1 B})$ is obtained by projecting $A_2$ onto a unit vector $|\alpha\rangle \in \mathbb{C}^2$:
$$
|\phi(\alpha)\rangle_{A_1 B} = \frac{\langle \alpha |_{A_2} |\Psi\rangle}{\|\langle \alpha |_{A_2} |\Psi\rangle\|}.
$$
Tracing out $B$ gives the unnormalized $A_1$-marginal
$$
\langle\alpha|_{A_2} \rho_A(p) |\alpha\rangle_{A_2} = \frac{p}{2}|\bar{\alpha}\rangle\langle\bar{\alpha}| + \frac{1-p}{4} I_{A_1},
$$
which has trace $\frac{1}{2}$ independent of $|\alpha\rangle$, and normalized eigenvalues $\frac{1+p}{2}$ and $\frac{1-p}{2}$. Hence **every** pure state in $\operatorname{supp}(\rho_{A_1 B})$ has identical bipartite $I$-concurrence
$$
C(|\phi(\alpha)\rangle_{A_1 B}) = 2\sqrt{\det \rho_{A_1}(\alpha)} = 2\sqrt{\frac{1+p}{2}\cdot\frac{1-p}{2}} = \sqrt{1 - p^2}.
$$
Therefore every pure-state decomposition of $\rho_{A_1 B}$ is a convex combination of pure states with the exact same concurrence $\sqrt{1-p^2}$, proving $C(\rho_{A_1 B})^2 = \tau(\rho_{A_1 B}) = 1 - p^2$. By symmetry $A_1 \leftrightarrow A_2$, the same holds for $\rho_{A_2 B}$, giving $K_2(\rho_A(p)) = 2(1-p^2) = \frac{8}{3}(1-P)$ since $1-P = \frac{3}{4}(1-p^2)$.

To prove strict inequality $\frac{8}{3}(1-P) > U_2(P)$ for all $P \in (1/4, 1)$, substitute Dong et al.'s exact parametrization $P(\gamma), U_2(P(\gamma))$ for $\gamma \in (0, 1)$:
$$
\frac{8}{3}\bigl(1 - P(\gamma)\bigr) - U_2\bigl(P(\gamma)\bigr) = \frac{2\gamma(1-\gamma)(4 + 2\gamma - 3\gamma^2)}{3(2+\gamma^2)^2} > 0,
$$
since on $(0, 1)$ the concave quadratic $4 + 2\gamma - 3\gamma^2$ is minimized at the endpoint $\gamma = 1$ with value $3 > 0$. Since $P(p) = (1+3p^2)/4 \in (1/4, 1)$ precisely for $p \in [-1/3, 0) \cup (0, 1)$, this establishes $K_2(\rho_A(p)) > U_2(P)$ everywhere except the two endpoints $p = 0$ ($P = 1/4$) and $p = 1$ ($P = 1$). Hence no proof can bound $y$ via $\sum_i C(\rho_{A_i B})^2$, via $\sum_i \tau(\rho_{A_i B})$, or via $A$-side measurement induction alone. $\square$

---

### Theorem 1B (No Spectrum-Preserving $2\mid n \to 2\mid 2$ Reduction; Exact $2\mid 4$ Hadamard–Werner State)

**Statement.** For any $p \in [-1/3, 1]$, set $a = \sqrt{\frac{1+3p}{4}}$, $b = \sqrt{\frac{1-p}{4}}$ (so $a^2 + 3b^2 = 1$, $p = a^2 - b^2$, and $P = a^4 + 3b^4$), and let $\omega = e^{2\pi i/3} = -\frac{1}{2} + i\frac{\sqrt{3}}{2}$. Define the 6-qubit ($2\mid 4$) pure state purifying $\rho_A(p) = a^2|\Phi^+\rangle\langle\Phi^+| + b^2(|\Phi^-\rangle\langle\Phi^-| + |\Psi^+\rangle\langle\Psi^+| + |\Psi^-\rangle\langle\Psi^-|)$ by
$$
|\Psi_{\mathrm{HW}}(p)\rangle = a|\Phi^+\rangle_A |0000\rangle_B + b\Bigl(|\Phi^-\rangle_A |v_2\rangle_B + |\Psi^+\rangle_A |v_3\rangle_B + |\Psi^-\rangle_A |v_4\rangle_B\Bigr),
$$
where $|v_2\rangle, |v_3\rangle, |v_4\rangle$ are orthonormal single-excitation $B$-states on $\{|1000\rangle, |0100\rangle, |0010\rangle, |0001\rangle\}$ with coefficient matrix
$$
V = \begin{pmatrix} v_2 \\ v_3 \\ v_4 \end{pmatrix} = \frac{1}{2}\begin{pmatrix}
1 & 1 & 1 & 1 \\
\omega & \omega & -\omega & -\omega \\
-i\omega^2 & i\omega^2 & -i\omega^2 & i\omega^2
\end{pmatrix}.
$$
Then:
1. **Exact spin-flip spectrum on all 8 pairs.** Every cross-cut reduced state $\rho_{A_i B_j}$ ($i \in \{1,2\}$, $j \in \{1,2,3,4\}$) has the exact spin-flip characteristic polynomial
   $$
   \det\!\bigl(x I_4 - \rho_{A_i B_j}\tilde{\rho}_{A_i B_j}\bigr) = x^2\left(x^2 - \left(\frac{3}{2}a^2 b^2 + \frac{9}{4}b^4\right)x + \frac{81}{64}b^8\right),
   $$
   giving $C(\rho_{A_i B_j})^2 = \frac{3}{2}a^2 b^2$ identically for all $8$ pairs, and
   $$
   y\bigl(|\Psi_{\mathrm{HW}}(p)\rangle\bigr) = 12 a^2 b^2 = \frac{3(1-p)(1+3p)}{4} \qquad \forall\, p \in [-1/3, 1].
   $$
2. **Strict beating of the $2\mid 2$ matched-pair maximum at the identical $\rho_A$ spectrum.** The maximum matched-pair value over all $2\mid 2$ states sharing the spectrum $\operatorname{spec}(\rho_A) = (a^2, b^2, b^2, b^2)$ is $y_{2\mid 2}^{\mathrm{spec}}(p) = 8(ab + b^2)^2$ (attained by the computational-basis paired state $a|00\rangle|00\rangle + b(|01\rangle|01\rangle + |10\rangle|10\rangle + |11\rangle|11\rangle)$). We have the strict inequality
   $$
   y\bigl(|\Psi_{\mathrm{HW}}(p)\rangle\bigr) = 12 a^2 b^2 > 8(ab + b^2)^2 = y_{2\mid 2}^{\mathrm{spec}}(p) \qquad \Longleftrightarrow \qquad p \in \left(\frac{21 + 16\sqrt{6}}{73},\, 1\right) \approx (0.824546,\, 1).
   $$
   In particular, at $p = 9/10$ ($a^2 = 37/40$, $b^2 = 1/40$, $P = 343/400$):
   $$
   y_{2\mid 2}^{\mathrm{spec}}(9/10) = \frac{19 + \sqrt{37}}{100} \approx 0.250828 \;<\; y\bigl(|\Psi_{\mathrm{HW}}(9/10)\rangle\bigr) = \frac{111}{400} = 0.277500 \;<\; 2(1-P) = \frac{57}{200} = 0.285 \;<\; U_2(343/400) \approx 0.299900 \;<\; K_2 = \frac{19}{50} = 0.38.
   $$
   Consequently, **no proof can reduce general $2\mid n$ states to $2\mid 2$ states while preserving the spectrum of $\rho_A$** (unlike unitary compression arguments that only increase purity while changing the spectrum).

**Proof.**
1. *Orthonormality and null-cone geometry.* Direct calculation shows $V V^\dagger = I_3$, so $|0000\rangle, |v_2\rangle, |v_3\rangle, |v_4\rangle$ are orthonormal and $\operatorname{tr}_B |\Psi_{\mathrm{HW}}\rangle\langle\Psi_{\mathrm{HW}}| = \rho_A(p)$. For any state $|\chi\rangle = c_1|\Phi^-\rangle + c_2|\Psi^+\rangle + c_3|\Psi^-\rangle = \frac{1}{\sqrt{2}}\bigl(c_1|00\rangle + (c_2+c_3)|01\rangle + (c_2-c_3)|10\rangle - c_1|11\rangle\bigr)$, the determinant of its $2\times 2$ amplitude matrix is $-\frac{1}{2}(c_1^2 + c_2^2 - c_3^2)$. Each column $w^{(j)} = (w_1^{(j)}, w_2^{(j)}, w_3^{(j)})^T$ of the $3\times 4$ Parseval tight frame $V$ has squared Euclidean norm $\|w^{(j)}\|^2 = \frac{3}{4}$ and satisfies the complex null-cone equation
   $$
   (w_1^{(j)})^2 + (w_2^{(j)})^2 - (w_3^{(j)})^2 = \frac{1}{4}\bigl(1 + \omega^2 - (-\omega)\bigr) = \frac{1}{4}\bigl(1 + \omega + \omega^2\bigr) = 0.
   $$
   Hence every conditional $A$-state $|u_j\rangle_A = b\bigl(w_1^{(j)}|\Phi^-\rangle + w_2^{(j)}|\Psi^+\rangle + w_3^{(j)}|\Psi^-\rangle\bigr)$ is a **product state** on $A_1 A_2$ orthogonal to $|\Phi^+\rangle$, enabling maximal single-excitation bipartite entanglement across $A_i \mid B_j$ on all 8 pairs simultaneously.
2. *Exact SymPy verification of all 8 spin-flip polynomials.* Direct symbolic computation (`verify_all.py`, Check 1) confirms that for every $(i, j) \in \{1,2\} \times \{1,2,3,4\}$, $\det(x I_4 - \rho_{A_i B_j}\tilde{\rho}_{A_i B_j}) = x^2\bigl(x^2 - (\frac{3}{2}a^2 b^2 + \frac{9}{4}b^4)x + \frac{81}{64}b^8\bigr)$. Let $\lambda_1 \ge \lambda_2 > 0 = \lambda_3 = \lambda_4$ be the Wootters roots. By Vieta's formulas, $\lambda_1^2 + \lambda_2^2 = \frac{3}{2}a^2 b^2 + \frac{9}{4}b^4$ and $\lambda_1 \lambda_2 = \sqrt{\frac{81}{64}b^8} = \frac{9}{8}b^4$. Hence the $b^4$ terms cancel identically:
   $$
   C(\rho_{A_i B_j})^2 = (\lambda_1 - \lambda_2)^2 = (\lambda_1^2 + \lambda_2^2) - 2\lambda_1\lambda_2 = \frac{3}{2}a^2 b^2,
   $$
   and summing over all 8 pairs gives $y(|\Psi_{\mathrm{HW}}(p)\rangle) = 8 \cdot \frac{3}{2}a^2 b^2 = 12 a^2 b^2$.
3. *Exact threshold for beating $y_{2\mid 2}^{\mathrm{spec}}(p)$.* For any $2\mid 2$ state with $\operatorname{spec}(\rho_A) = (a^2, b^2, b^2, b^2)$ ($a \ge b > 0$), by Dong et al. (`arXiv:2612.20358v1`, Appendix A.1), the matched-pair maximum at fixed ordered eigenvalues $(p_0^2, p_1^2, p_2^2, p_3^2) = (a^2, b^2, b^2, b^2)$ is $y_{2\mid 2}^{\mathrm{spec}} = 4(p_0 p_1 + p_2 p_3)^2 + 4(p_0 p_2 + p_1 p_3)^2 = 8(ab + b^2)^2$ (all three pairings of $\{a, b, b, b\}$ give the same value $8(ab+b^2)^2$). Comparing:
   $$
   12 a^2 b^2 > 8(ab + b^2)^2 \iff 3 a^2 > 2(a+b)^2 \iff \left(\frac{a}{b}\right)^2 - 4\frac{a}{b} - 2 > 0 \iff \frac{a}{b} > 2 + \sqrt{6}.
   $$
   Since $a^2/b^2 = (1+3p)/(1-p)$ and $(2+\sqrt{6})^2 = 10 + 4\sqrt{6}$, solving $(1+3p)/(1-p) > 10 + 4\sqrt{6}$ yields
   $$
   p > \frac{9 + 4\sqrt{6}}{13 + 4\sqrt{6}} = \frac{21 + 16\sqrt{6}}{73} \approx 0.824546.
   $$
   Evaluating at $p = 9/10$ gives the exact chain of inequalities stated above. $\square$

*(Remark on Theorem 3B saturation.)* Note that $|\Psi_{\mathrm{HW}}(p)\rangle$ is a $B$-single-excitation state with $|u_0\rangle = a|\Phi^+\rangle$ orthogonal to $|u_1\rangle, \dots, |u_4\rangle$ ($\sum_{j=1}^4 \|u_j\|^2 = 3b^2$). Theorem 3B below gives the upper bound $y \le 4\sum_{j=1}^4 \|u_0\|^2\|u_j\|^2 = 12a^2 b^2$, which $|\Psi_{\mathrm{HW}}(p)\rangle$ **saturates identically for all $p \in [-1/3, 1]$**!

---

### Theorem 1C (Single-Row Irreducible Monogamy Deficit on Werner States)

**Statement.** Define the single-row qubit-purification supremum $f_1(\rho_A) \triangleq \sup_{n,\, |\Psi\rangle \text{ purifies } \rho_A} \sum_{j=1}^n C(\rho_{A_1 B_j})^2$. On $\rho_A(p) = \mathrm{Werner}(p)$, the Hadamard–Werner state $|\Psi_{\mathrm{HW}}(p)\rangle$ attains
$$
\sum_{j=1}^4 C(\rho_{A_1 B_j})^2 = 6 a^2 b^2 = \frac{3(1-p)(1+3p)}{8} \;\sim\; \frac{3}{2}(1 - p) \qquad (p \to 1^-),
$$
whereas the mixed-state bipartite concurrence across $A_1 \mid B$ is $C(\rho_{A_1 B})^2 = 1 - p^2 \sim 2(1 - p)$ — a **25% irreducible deficit** below $C(\rho_{A_1 B})^2$ for qubit-factorized $B$ purifications (while $f_1(\rho_A(p)) + f_2(\rho_A(p)) \ge 12a^2 b^2$ remains strictly below $U_2(P) \sim 2(1-P) \sim 3(1-p)$).

**Proof.** Immediate from Theorem 1A ($C(\rho_{A_1 B})^2 = 1 - p^2 = 2(1-p) - (1-p)^2$) and Theorem 1B (each of the 4 pairs $(A_1, B_j)$ has $C(\rho_{A_1 B_j})^2 = \frac{3}{2}a^2 b^2$, summing to $6 a^2 b^2 = \frac{3}{2}(1-p) - \frac{9}{8}(1-p)^2$). $\square$

---

### Theorem 1D ($B$-Side Projective Measurement Induction Fails)

**Statement.** Consider the $2\mid 3$ disjoint-star equality state at $P = 1/4$ (Theorem 4 with $a_0 = a_1 = a_2 = 1/2$, $k_1 = 1$, $k_2 = 2$, $c^{(2)} = (1/\sqrt{2}, 1/\sqrt{2})$):
$$
|\Psi_{\mathrm{star}}\rangle = \frac{1}{2}|00\rangle_A |000\rangle_B + \frac{1}{2}|10\rangle_A |100\rangle_B + \frac{1}{2\sqrt{2}}|01\rangle_A\bigl(|010\rangle + |001\rangle\bigr)_B + \frac{1}{2\sqrt{2}}|11\rangle_A\bigl(|110\rangle + |101\rangle\bigr)_B.
$$
It satisfies $P = 1/4$ and $y = U_2(1/4) = 2$. Measuring $B_3$ in the computational basis $\{|0\rangle, |1\rangle\}$ yields outcome probabilities $p_0 = 3/4$, $p_1 = 1/4$, exact post-measurement $2\mid 2$ cross-cut totals $y^{(0)} = 17/9$, $y^{(1)} = 1$, and $B_3$-column sum $y_{B_3} = C(\rho_{A_1 B_3})^2 + C(\rho_{A_2 B_3})^2 = 1/2$. Consequently, the standard Minkowski-convexity inductive upper bound exceeds $U_2(1/4) = 2$:
$$
\Bigl(p_0\sqrt{y^{(0)}} + p_1\sqrt{y^{(1)}}\Bigr)^2 + y_{B_3} = \left(\frac{3}{4}\sqrt{\frac{17}{9}} + \frac{1}{4}\right)^2 + \frac{1}{2} = \frac{13 + \sqrt{17}}{8} \approx 2.140388 \;>\; 2 = U_2(1/4).
$$

**Proof.** Conditioning $|\Psi_{\mathrm{star}}\rangle$ on $B_3 = 1$ gives unnormalized vector $\frac{1}{2\sqrt{2}}(|0100\rangle + |1110\rangle)_{A_1 A_2 B_1 B_2}$ of squared norm $p_1 = 1/4$, whose normalized state is $|\Phi^+\rangle_{A_1 B_1}|1\rangle_{A_2}|0\rangle_{B_2}$ with $y^{(1)} = 1$. Conditioning on $B_3 = 0$ gives unnormalized vector $\frac{1}{2}(|0000\rangle + |1010\rangle) + \frac{1}{2\sqrt{2}}(|0101\rangle + |1111\rangle)$ of squared norm $p_0 = 3/4$, whose normalized state factorizes as
$$
|\Psi^{(0)}\rangle_{A_1 A_2 B_1 B_2} = \frac{|00\rangle + |11\rangle}{\sqrt{2}}_{A_1 B_1} \otimes \left(\sqrt{\frac{2}{3}}|00\rangle + \sqrt{\frac{1}{3}}|11\rangle\right)_{A_2 B_2},
$$
with $C_{A_1 B_1}^2 = 1$, $C_{A_2 B_2}^2 = 4 \cdot \frac{2}{3} \cdot \frac{1}{3} = \frac{8}{9}$, and zero off-diagonal concurrences, so $y^{(0)} = 1 + 8/9 = 17/9$. Meanwhile, before measurement, $C(\rho_{A_1 B_3})^2 = 0$ and $C(\rho_{A_2 B_3})^2 = 1/2$ by Theorem 4, giving $y_{B_3} = 1/2$. Direct algebra yields $(p_0\sqrt{y^{(0)}} + p_1\sqrt{y^{(1)}})^2 + y_{B_3} = \frac{13 + \sqrt{17}}{8} > 2$. $\square$

---

### Theorem 1E (Dong et al. Appendix A Eq. (A10) 3/4-Edge Gap Bound Fails at $2\mid 3$)

**Statement.** On $2\mid 2$, Dong et al. (`arXiv:2612.20358v1`, Appendix A, Eq. (A10)) show that every pure state with 3 or 4 positive cross-cut concurrences obeys the strict gap bound $y \le 2\delta + \frac{15 - 7\sqrt{3}}{4}\delta^2$ (giving $\approx 1.904387 < 2$ at $P = 1/4$). On $2\mid 3$, this gap collapses completely: applying the $B$-local XY-exchange unitary
$$
U_B(\theta) = \exp\!\Bigl(i\theta\bigl(H_{B_1 B_2} + H_{B_1 B_3}\bigr)\Bigr), \qquad H_{ab} = \frac{1}{2}\bigl(X_a X_b + Y_a Y_b\bigr),
$$
to $|\Psi_0\rangle = |\Phi^+\rangle_{A_1 B_2} |\Phi^+\rangle_{A_2 B_3} |0\rangle_{B_1}$ yields a smooth 1-parameter family $|\Psi(\theta)\rangle = (I_A \otimes U_B(\theta))|\Psi_0\rangle$ with exact purity $P = 1/4$ identically for all $\theta$, four strictly positive cross-cut concurrences with **$B_1$ shared by both $A_1$ and $A_2$** for small $\theta > 0$, and $\lim_{\theta \to 0^+} y(|\Psi(\theta)\rangle) = 2 = U_2(1/4)$. At $\theta = 0.01$:
$$
C_{A_1 B_1} = C_{A_2 B_1} \approx 0.002930, \qquad C_{A_1 B_2} = C_{A_2 B_3} \approx 0.999950, \qquad y \approx 1.999816 \;>\; 1.904387.
$$

**Proof.** Because $U_B(\theta)$ acts purely on $B$, $\rho_A = I_4/4$ and $P = 1/4$ are invariant for all $\theta$. By excitation-number conservation on $B$, the pairs $(A_1, B_3)$ and $(A_2, B_2)$ remain unentangled while $U_B(\theta)$ transfers amplitude symmetrically from $B_2, B_3$ into $B_1$, simultaneously activating both edges incident to $B_1$. Direct evaluation (`verify_all.py`, Check 2) confirms at $\theta = 0.01$ strictly positive $C_{A_1 B_1} = C_{A_2 B_1} = 0.002930 > 0$ and $C_{A_1 B_2} = C_{A_2 B_3} = 0.999950$, with $C_{A_1 B_3} = C_{A_2 B_2} = 0$ and $y = 1.999816 > \frac{3}{2} + \frac{9(15 - 7\sqrt{3})}{64} \approx 1.904387$. By continuity of Wootters concurrence as $\theta \to 0^+$, $y(|\Psi(\theta)\rangle) \to y(|\Psi_0\rangle) = 2 = U_2(1/4)$. $\square$

---

## 3. Theorem 2: Exact Bound $y \le 2(1-P)$ for All $2\mid 2$ Pure States of Schmidt Rank $\le 3$

**Statement.** Every pure state $|\Psi\rangle$ on $A_1 A_2 \mid B_1 B_2$ with $\operatorname{rank}(\rho_A) \le 3$ (equivalently $L = \det M_A = 0$, where $M_A \in \mathbb{C}^{4\times 4}$ is the $A\mid B$ amplitude matrix) satisfies
$$
y \;\le\; 2(1 - P) = 2\delta \;\le\; U_2(P),
$$
with strict inequality $2\delta < U_2(P)$ for all $P < 1$.

**Proof.** We use Dong et al.'s quartic $\mathrm{SL}(2)^{\otimes 4}$ invariants (`arXiv:2612.20358v1`, Appendix A, Eqs. (A2), (A3), (A5), (A6), (A7)) directly at $L = 0$, avoiding the $\ell = |L| > 0$ normalization of Appendix A.3:
- By Eq. (A2) at $L = 0$: $L_Z = L_X$, $e_A = h^2/4 - 4L_X$, $e_X = e_Z = h^2/4 + 2L_X$, and $|e_A| \le \delta/2$.
- By Eq. (A3): $\sum_{i=1}^4 n_i = 2\delta + |h|^2$ where $n_i = C_i^2 + d_i$, so $y - 2\delta = |h|^2 - \sum_{i=1}^4 d_i$; also for any zero edge ($C_i = 0$), $d_i = n_i \ge |h^2 - 2e_I| = |h^2/2 - 4L_X|$.
- For any positive edge ($C_i > 0$), Eqs. (A6)–(A7) give $d_i \ge |e_I| = |h^2/4 + 2L_X|$ and $d_i \ge 4\sqrt{3}\,|L_X|$; furthermore, whenever $m_0 = |L_X| > 0$, $C_i^2 \le f_{m_0}(d_i - |e_I|)$ where
  $$
  f_{m_0}(v) = m_0 f_1(v/m_0) = \frac{v^2\bigl(v + \sqrt{v^2 + 108m_0^2}\bigr)}{54 m_0^2}
  $$
  is strictly increasing, convex on $[0, \infty)$, and satisfies $f_{m_0}(0) = 0$ (hence superadditive: $\sum_i f_{m_0}(v_i) \le f_{m_0}(\sum_i v_i)$ for all $v_i \ge 0$).

We inspect the five possible numbers of positive cross-cut edges:
- **0 positive edges**: $y = 0 \le 2\delta$.
- **1 positive edge**: Let $s_1 \ge s_2 \ge s_3 \ge s_4 = 0$ be the singular values of $M_A$. By Eq. (A5), $C_1 \le 2(s_1 s_2 + s_3 s_4) = 2 s_1 s_2$, so
  $$
  y = C_1^2 \le 4 s_1^2 s_2^2 \le 4(s_1^2 s_2^2 + s_1^2 s_3^2 + s_2^2 s_3^2) = 2\bigl((s_1^2+s_2^2+s_3^2)^2 - (s_1^4+s_2^4+s_3^4)\bigr) = 2(1 - P) = 2\delta.
  $$
- **2 positive edges** (both single stars and disjoint matchings):
  $$
  \sum_{i=1}^4 d_i \ge 2\left|\frac{h^2}{4} + 2L_X\right| + 2\left|\frac{h^2}{2} - 4L_X\right| \ge \left|\frac{h^2}{2} + 4L_X\right| + \left|\frac{h^2}{2} - 4L_X\right| \ge |h^2| = |h|^2 \implies y \le 2\delta.
  $$
- **3 positive edges**:
  $$
  \sum_{i=1}^4 d_i \ge 3\left|\frac{h^2}{4} + 2L_X\right| + \left|\frac{h^2}{2} - 4L_X\right| \ge \left|\frac{h^2}{2} + 4L_X\right| + \left|\frac{h^2}{2} - 4L_X\right| \ge |h^2| = |h|^2 \implies y \le 2\delta.
  $$
- **4 positive edges**: Suppose for contradiction that $y > 2\delta$, i.e., $\sum_{i=1}^4 d_i < |h|^2$. If $L_X = 0$, then $d_i \ge |e_I| = |h|^2/4$ for all four edges, giving $\sum_{i=1}^4 d_i \ge |h|^2$, contradiction; hence $m_0 = |L_X| > 0$. Then:
  1. $d_i \ge 4\sqrt{3}\,m_0$ for all $i \in \{1,2,3,4\} \implies \sum_{i=1}^4 d_i \ge 16\sqrt{3}\,m_0$.
  2. From Eq. (A2), $e_X + e_Z = \frac{3}{4}h^2 - e_A$ with $|e_A| \le \delta/2$, so
     $$
     \sum_{i=1}^4 d_i \ge 2|e_X| + 2|e_Z| \ge 2|e_X + e_Z| \ge \frac{3}{2}|h|^2 - 2|e_A| \ge \frac{3}{2}|h|^2 - \delta.
     $$
     Combining with $\sum_{i=1}^4 d_i < |h|^2$ gives $\frac{1}{2}|h|^2 < \delta$, i.e., $|h|^2 < 2\delta$.
  3. Setting $R_i = d_i - |e_I| \ge 0$, since $|e_X| = |e_Z| = |h^2/4 + 2L_X|$, we have
     $$
     \sum_{i=1}^4 R_i = \sum_{i=1}^4 d_i - |h^2 + 8L_X| < |h|^2 - |h^2 + 8L_X| \le 8|L_X| = 8 m_0.
     $$
  4. By monotonicity and superadditivity of $f_{m_0}$,
     $$
     y = \sum_{i=1}^4 C_i^2 \le \sum_{i=1}^4 f_{m_0}(R_i) \le f_{m_0}\!\left(\sum_{i=1}^4 R_i\right) < f_{m_0}(8 m_0) = \frac{64\bigl(8 + \sqrt{172}\bigr)}{54}\, m_0.
     $$
  Chaining (1)–(4) yields
  $$
  16\sqrt{3}\,m_0 \;\le\; \sum_{i=1}^4 d_i \;<\; |h|^2 \;<\; 2\delta \;<\; y \;<\; \frac{64\bigl(8 + \sqrt{172}\bigr)}{54}\,m_0,
  $$
  contradicting $16\sqrt{3} \approx 27.712813 > 25.025039 \approx \frac{64(8 + \sqrt{172})}{54}$. Thus $y \le 2\delta$. Finally, $2\delta \le 4(1 - \sqrt{P}) \le U_2(P)$ with strict inequality $2\delta < 4(1-\sqrt{P}) \le U_2(P)$ whenever $P < 1$. $\square$

---

## 4. Theorem 3: Exact Endpoint Asymptotics of $U_m(P)$ and All-$(m, n)$ Single-Excitation Bound

### Theorem 3A (Exact Endpoint Asymptotics of $U_m(P)$ for All $m \ge 2$)

**Statement.** For every integer $m \ge 2$:
1. **High-purity endpoint** ($\delta = 1 - P \to 0^+$):
   $$
   U_m(1 - \delta) = 2\delta + \frac{3(m-1)}{2m}\delta^2 + O(\delta^3).
   $$
2. **Low-purity endpoint** ($\epsilon = P - 2^{-m} \to 0^+$):
   $$
   U_m(2^{-m} + \epsilon) = m - 2^m \epsilon + O(\epsilon^{3/2}).
   $$

**Proof.**
1. *Near $P = 1$.* Let $p_k = \binom{m}{k} a_k^2 \ge 0$ ($\sum_{k=0}^m p_k = 1$). Since $P = \sum_{k=0}^m \binom{m}{k}^{-1} p_k^2 = 1 - \delta$, any near-maximizer concentrates on $k = 0$ (up to bit-flip $k \leftrightarrow m - k$): write $p_0 = 1 - s$ with $s = O(\delta)$, and $p_1 = s - r$ where $r = \sum_{k=2}^m p_k = O(s^2)$ (indeed $s - p_1 = r$ contributes $-4r$ at order $s$ to the objective while raising the $k=1 \leftrightarrow 2$ link only by $O(\sqrt{s r})$, forcing $r = O(s^2)$ at the optimum). Setting $p_2 = c^2 s^2$ ($c \ge 0$) and $p_k = O(s^3)$ for $k \ge 3$ (higher $k \ge 3$ links enter only at $O(s^{5/2})$ in the amplitude sum, hence $O(s^3)$ in $U_m$):
   $$
   \delta = 1 - \left((1-s)^2 + \frac{(s - c^2 s^2)^2}{m} + O(s^4)\right) = 2s - \frac{m+1}{m} s^2 + O(s^3),
   $$
   so inverting gives
   $$
   4s = 2\delta + \frac{m+1}{2m}\delta^2 + O(\delta^3).
   $$
   Meanwhile, using $\binom{m-1}{0}/\sqrt{\binom{m}{0}\binom{m}{1}} = m^{-1/2}$ and $\binom{m-1}{1}/\sqrt{\binom{m}{1}\binom{m}{2}} = \sqrt{\frac{2(m-1)}{m^2}}$,
   $$
   \sqrt{U_m} = 2\sqrt{m}\sum_{k=0}^{m-1} \binom{m-1}{k} a_k a_{k+1} = 2\sqrt{p_0 p_1} + 2\sqrt{\frac{2(m-1)}{m}\,p_1 p_2} + O(s^{5/2}).
   $$
   Expanding $\sqrt{p_0 p_1} = \sqrt{(1-s)(s - c^2 s^2 + O(s^3))} = \sqrt{s}\bigl(1 - \frac{1+c^2}{2}s + O(s^2)\bigr)$ and $\sqrt{p_1 p_2} = c s^{3/2} + O(s^{5/2})$ gives
   $$
   U_m = 4s\left(1 + \left(c\sqrt{\frac{2(m-1)}{m}} - \frac{1+c^2}{2}\right)s + O(s^2)\right)^2 = 4s + 4\left(2c\sqrt{\frac{2(m-1)}{m}} - 1 - c^2\right)s^2 + O(s^3).
   $$
   Maximizing over $c \ge 0$ uniquely sets $c^* = \sqrt{2(m-1)/m}$ (where $2c^*\sqrt{2(m-1)/m} - (c^*)^2 = 2(m-1)/m$) and $p_k = O(s^3)$ for $k \ge 3$ is optimal. Substituting $4s = 2\delta + \frac{m+1}{2m}\delta^2 + O(\delta^3)$ and $s^2 = \delta^2/4 + O(\delta^3)$ yields
   $$
   U_m(1 - \delta) = 2\delta + \left(\frac{m+1}{2m} - 1 + \frac{2(m-1)}{m}\right)\delta^2 + O(\delta^3) = 2\delta + \frac{3(m-1)}{2m}\delta^2 + O(\delta^3).
   $$
2. *Near $P = 2^{-m}$.* Write $a_k = 2^{-m/2}(1 + u_k)$ and let $\mathbb{E}$ denote expectation over $K \sim \mathrm{Binomial}(m, 1/2)$ (equivalently uniform over $z \in \{0,1\}^m$ for the symmetric function $u(z) = u_{|z|}$). Normalization $\mathbb{E}[(1+u)^2] = 1$ gives $\mathbb{E}[u] = -\frac{1}{2}\mathbb{E}[u^2]$, and hence
   $$
   2^m \epsilon = 2^m(P - 2^{-m}) = \mathbb{E}\bigl[(1+u)^4 - 1\bigr] = 4\mathbb{E}[u] + 6\mathbb{E}[u^2] + 4\mathbb{E}[u^3] + \mathbb{E}[u^4] = 4\mathbb{E}[u^2] + O(\|u\|_\infty^3).
   $$
   (Note $\|u\|_\infty = O(\sqrt{\epsilon})$ since $\mathbb{E}[u^2] = \Theta(\epsilon)$ and $m$ is fixed.) Therefore $\mathbb{E}[u^2] = 2^{m-2}\epsilon + O(\epsilon^{3/2})$. On the Boolean hypercube $\{0,1\}^m$, the objective equals
   $$
   \frac{U_m}{m} = \left(\frac{1}{m}\sum_{i=1}^m \mathbb{E}\bigl[(1+u(z))(1+u(z \oplus e_i))\bigr]\right)^2 = \left(1 - \frac{1}{2m}\sum_{i=1}^m \mathbb{E}\bigl[(u(z) - u(z \oplus e_i))^2\bigr]\right)^2.
   $$
   Expanding $u$ in the Walsh–Fourier basis $\{ \chi_S \}_{S \subseteq [m]}$, the hypercube Dirichlet form is $\frac{1}{2m}\sum_{i=1}^m \mathbb{E}[(u(z) - u(z \oplus e_i))^2] = \frac{1}{m}\sum_{S \ne \varnothing} 2|S|\,\hat{u}(S)^2$, while $\mathbb{E}[u^2] = \sum_{S \ne \varnothing} \hat{u}(S)^2 + \hat{u}(\varnothing)^2 = \sum_{S \ne \varnothing} \hat{u}(S)^2 + O(\epsilon^2)$ since $\hat{u}(\varnothing) = \mathbb{E}[u] = -\frac{1}{2}\mathbb{E}[u^2] = O(\epsilon)$. Because the hypercube spectral gap is $\lambda_1 = 2/m$ (attained precisely on the first Walsh shell $|S| = 1$, which contains the symmetric linear mode $u_k \propto m - 2k$), the Dirichlet form is minimized at fixed $\mathbb{E}[u^2]$ by $\frac{2}{m}\mathbb{E}[u^2] + O(\epsilon^{3/2})$. Thus
   $$
   U_m(2^{-m} + \epsilon) = m\left(1 - \frac{2}{m}\mathbb{E}[u^2] + O(\epsilon^{3/2})\right)^2 = m - 4\mathbb{E}[u^2] + O(\epsilon^{3/2}) = m - 2^m\epsilon + O(\epsilon^{3/2}). \quad \square
   $$

---

### Theorem 3B (Exact Non-Asymptotic Bound for All $A$- or $B$-Single-Excitation Pure States, All $2 \le m \le n$)

**Statement.** Let $|\Psi\rangle$ be any normalized pure state of $m + n$ qubits ($2 \le m \le n$) locally unitarily equivalent to a Hamming-weight-$\le 1$ state on $B$:
$$
|\Psi\rangle = |u_0\rangle_A |0^n\rangle_B + \sum_{j=1}^n |u_j\rangle_A |e_j\rangle_B,
$$
where $|u_0\rangle, |u_1\rangle, \dots, |u_n\rangle \in (\mathbb{C}^2)^{\otimes m}$ are **arbitrary** (not necessarily orthogonal or product) unnormalized vectors satisfying $\sum_{\alpha=0}^n \|u_\alpha\|^2 = 1$. Then
$$
y = \sum_{i=1}^m \sum_{j=1}^n C(\rho_{A_i B_j})^2 \;\le\; 4\sum_{j=1}^n \Bigl(\|u_0\|^2 \|u_j\|^2 - |\langle u_0 | u_j \rangle|^2\Bigr) \;\le\; 2(1 - P) \;\le\; 2m(1 - P^{1/m}) \;\le\; U_m(P).
$$
By $A \leftrightarrow B$ symmetry (noting $P = \operatorname{tr}(\rho_A^2) = \operatorname{tr}(\rho_B^2)$ for pure states), the exact same chain $y \le 2(1-P) \le 2m(1 - P^{1/m}) \le U_m(P)$ holds for every state locally unitarily equivalent to an $A$-single-excitation state $|0^m\rangle_A |v_0\rangle_B + \sum_{i=1}^m |e_i\rangle_A |v_i\rangle_B$ (in particular, every $2\mid n$ pure state whose $A$-support lies in a 3-dimensional subspace orthogonal to a product vector, for every $n \ge 2$).

**Proof.**
1. *Exact Gram-matrix purity decomposition.* Form the $(n+1)\times(n+1)$ positive semidefinite Gram matrix $G_{\alpha\beta} = \langle u_\alpha | u_\beta \rangle$ ($\alpha,\beta \in \{0,\dots,n\}$). Since $\rho_A = \sum_{\alpha=0}^n |u_\alpha\rangle\langle u_\alpha|$, $G$ and $\rho_A$ share the same nonzero eigenvalues, so $\operatorname{tr}(G) = 1$ and $\operatorname{tr}(G^2) = \operatorname{tr}(\rho_A^2) = P$. Expanding $(\operatorname{tr} G)^2 - \operatorname{tr}(G^2)$ yields
   $$
   1 - P = \sum_{\alpha,\beta=0}^n \bigl(\|u_\alpha\|^2\|u_\beta\|^2 - |\langle u_\alpha | u_\beta \rangle|^2\bigr) = 2\sum_{0 \le \alpha < \beta \le n} \bigl(\|u_\alpha\|^2\|u_\beta\|^2 - |\langle u_\alpha | u_\beta \rangle|^2\bigr) \;\ge\; 2\sum_{j=1}^n \bigl(\|u_0\|^2\|u_j\|^2 - |\langle u_0 | u_j \rangle|^2\bigr),
   $$
   because every dropped pair $1 \le \alpha < \beta \le n$ is nonnegative by Cauchy–Schwarz.
2. *Column-wise monogamy via Osborne–Verstraete.* Fix $j \in \{1,\dots,n\}$ and trace out $B_{\setminus j}$:
   $$
   \rho_{A B_j} = |\chi_j\rangle\langle\chi_j| + \sum_{k \ne j} |u_k\rangle\langle u_k| \otimes |0\rangle\langle 0|_{B_j}, \qquad |\chi_j\rangle = |u_0\rangle_A |0\rangle_{B_j} + |u_j\rangle_A |1\rangle_{B_j}.
   $$
   Put $q_j = \langle \chi_j | \chi_j \rangle = \|u_0\|^2 + \|u_j\|^2$. If $q_j = 0$, then $\rho_{A B_j}$ is product across $A \mid B_j$ and $C(\rho_{A_i B_j}) = 0$ for all $i$. Otherwise set $|\hat{\chi}_j\rangle = |\chi_j\rangle / \sqrt{q_j}$. For each $i \in \{1,\dots,m\}$, tracing out $A_{\setminus i}$ expresses $\rho_{A_i B_j}$ as a convex combination of $\operatorname{tr}_{A_{\setminus i}}|\hat{\chi}_j\rangle\langle\hat{\chi}_j|$ (with weight $q_j$) and the product state $\bigl(\sum_{k\ne j} \operatorname{tr}_{A_{\setminus i}}|u_k\rangle\langle u_k|\bigr) \otimes |0\rangle\langle 0|_{B_j}$ (which has zero concurrence). By convexity of Wootters concurrence, $C(\rho_{A_i B_j}) \le q_j C(\operatorname{tr}_{A_{\setminus i}}|\hat{\chi}_j\rangle\langle\hat{\chi}_j|)$. Applying Osborne–Verstraete monogamy (`quant-ph/0502176`, Theorem 1) to focus qubit $B_j$ of the pure $(m+1)$-qubit state $|\hat{\chi}_j\rangle$,
   $$
   \sum_{i=1}^m C(\rho_{A_i B_j})^2 \;\le\; q_j^2 \cdot 4\det\!\bigl(\operatorname{tr}_A |\hat{\chi}_j\rangle\langle\hat{\chi}_j|\bigr) = 4\det\begin{pmatrix} \|u_0\|^2 & \langle u_j | u_0 \rangle \\ \langle u_0 | u_j \rangle & \|u_j\|^2 \end{pmatrix} = 4\bigl(\|u_0\|^2\|u_j\|^2 - |\langle u_0|u_j\rangle|^2\bigr).
   $$
3. *Summing and benchmarking against $U_m(P)$.* Summing over $j = 1,\dots,n$ and applying Step 1 gives
   $$
   y \le 4\sum_{j=1}^n \bigl(\|u_0\|^2\|u_j\|^2 - |\langle u_0|u_j\rangle|^2\bigr) \le 2(1 - P).
   $$
   Finally, for $x = P^{1/m} \in [1/2, 1]$, the function $g(x) = m - 1 + x^m - m x$ satisfies $g(1) = 0$ and $g'(x) = m(x^{m-1} - 1) \le 0$ on $[0, 1]$, so $2(1 - P) = 2(1 - x^m) \le 2m(1 - x) = 2m(1 - P^{1/m})$. Moreover, $m$ identical pure two-qubit pairs $\bigl(\sqrt{\lambda}|00\rangle + \sqrt{1-\lambda}|11\rangle\bigr)^{\otimes m}$ with single-pair purity $\lambda^2 + (1-\lambda)^2 = P^{1/m}$ have symmetric-paired amplitudes $a_k = \lambda^{(m-k)/2}(1-\lambda)^{k/2}$ and total squared concurrence $4m\lambda(1-\lambda) = 2m(1 - P^{1/m})$, proving $2m(1 - P^{1/m}) \le U_m(P)$. $\square$

---

## 5. Theorem 4: Exact Multi-Edge Disjoint-Star Equality Family Attaining $y = U_m(P)$ (All $2 \le m < n$)

**Statement.** For every $2 \le m < n$, every $P \in [2^{-m}, 1]$, every integer $n'$ with $m \le n' \le n$, every partition of $n'$ $B$-qubits into $m$ nonempty disjoint blocks $B^{(1)} \sqcup \cdots \sqcup B^{(m)}$ of sizes $k_1, \dots, k_m \ge 1$ ($\sum_{i=1}^m k_i = n'$), and any unit vectors $c^{(i)} = (c^{(i)}_1, \dots, c^{(i)}_{k_i}) \in \mathbb{C}^{k_i}$ ($\|c^{(i)}\|_2 = 1$), there is an explicit pure state on $A_1 \cdots A_m \mid B_1 \cdots B_n$ with $\sum_{i=1}^m |\operatorname{supp}(c^{(i)})| \le n'$ positive cross-cut concurrences (up to $n$ strictly positive edges when $n' = n$ and all $c^{(i)}_r \ne 0$) that **strictly attains $y = U_m(P)$**.

**Proof.** Let $|\Psi_m^*(P)\rangle = \sum_{z \in \{0,1\}^m} a_{|z|}|z\rangle_A |z\rangle_{B'}$ be an $m\mid m$ symmetric-paired optimizer attaining $U_m(P)$ (with $a_k \ge 0$, $\sum_k \binom{m}{k}a_k^2 = 1$, $\sum_k \binom{m}{k}a_k^4 = P$, single-edge concurrence $C_m^* = 2\sum_{k=0}^{m-1}\binom{m-1}{k}a_k a_{k+1}$, and $m(C_m^*)^2 = U_m(P)$). Define the tensor-product W-isometry $V = \bigotimes_{i=1}^m V_i$ from $B'_1 \cdots B'_m$ to $B^{(1)} \cdots B^{(m)}$ by
$$
V_i|0\rangle_{B'_i} = |0^{k_i}\rangle_{B^{(i)}}, \qquad V_i|1\rangle_{B'_i} = \sum_{r=1}^{k_i} c^{(i)}_r |e_r\rangle_{B^{(i)}},
$$
and set $|\Psi\rangle = (I_A \otimes V)|\Psi_m^*(P)\rangle \otimes |0^{n - n'}\rangle_{B_{\mathrm{pad}}}$.
1. *Exact purity preservation.* Because $V$ is a $B$-side isometry, $\rho_A = \operatorname{tr}_B |\Psi\rangle\langle\Psi| = \operatorname{tr}_{B'} |\Psi_m^*(P)\rangle\langle\Psi_m^*(P)|$, so $P$ is preserved identically.
2. *Zero off-block concurrences.* For $i \ne i'$ and any $j \in B^{(i')}$ (or any padded qubit $j \in B_{\mathrm{pad}}$), tracing out all qubits other than $A_i, B_j$ leaves $\rho_{A_i B_j}$ diagonal in the computational basis (since any $|0\rangle\langle 1|$ coherence on $A_i$ flips $B'_i$, which is orthogonal after tracing out $B^{(i)}$). Hence $C(\rho_{A_i B_j}) = 0$.
3. *Exact in-block concurrences.* Fix $i \in \{1,\dots,m\}$ and the $r$-th qubit $j_r \in B^{(i)}$. Since $V_i|0\rangle = |0^{k_i}\rangle$ never excites $j_r$ to $|1\rangle$, the $|01\rangle\langle 01|$ population of $\rho_{A_i B_{j_r}}$ vanishes identically, as do all coherences involving $|01\rangle$ or $|10\rangle$ (the $|10\rangle$ component comes solely from $z_i = 1$ with another qubit $r' \ne r$ in $B^{(i)}$ excited, which is orthogonal to the $|0^{k_i-1}\rangle$ environment of $|00\rangle$ and $|11\rangle$). Thus $\rho_{A_i B_{j_r}}$ is block-diagonal on $\operatorname{span}\{|00\rangle, |11\rangle\} \oplus \operatorname{span}\{|10\rangle\}$ with $|00\rangle\langle 11|$ coherence
   $$
   \langle 00 | \rho_{A_i B_{j_r}} | 11 \rangle = c^{(i)*}_r \sum_{z \in \{0,1\}^m:\, z_i = 0} a_{|z|} a_{|z|+1} = \frac{1}{2} c^{(i)*}_r C_m^*.
   $$
   Because $\rho_{01,01} = 0$, the exact two-qubit concurrence of this X-state is $C(\rho_{A_i B_{j_r}}) = 2|\langle 00 | \rho_{A_i B_{j_r}} | 11 \rangle| = |c^{(i)}_r| C_m^*$.
4. *Exact attainment.* Summing over all $i, j$ gives
   $$
   y = \sum_{i=1}^m \sum_{r=1}^{k_i} |c^{(i)}_r|^2 (C_m^*)^2 = m(C_m^*)^2 = U_m(P). \quad \square
   $$

---

## 6. Surviving Proof Path & Exact Open Blocker

Combining #2011 (star + disjoint matching and block-diagonal marginals) with Theorems 1–4 above pins down the exact remaining barrier to Conjecture 1 even at $2\mid 3$: **shared-$B_1$ configurations with coherent $\rho_A$** (at least 3 positive edges forming a 3-edge path on 4 vertices, as proved necessary in #2011). Theorems 1A–1E rule out:
- $A$-side row-wise bipartite concurrence/tangle upper bounds $\sum_i C(\rho_{A_i B})^2$ (Theorem 1A),
- spectrum-preserving reductions $2\mid n \to 2\mid 2$ (Theorem 1B),
- $B$-side projective measurement induction (Theorem 1D), and
- direct generalization of Dong et al.'s $2\mid 2$ three/four-edge gap bound Eq. (A10) (Theorem 1E).

A concrete stronger functional-inequality conjecture compatible with all five obstructions (and passing all numerical tests in our exploration across $(2,2), (2,3), (2,4), (3,3)$) is **Row-Decoupling**: define $f_i(\rho_A) = \sup_{n, |\Psi\rangle \text{ purifies } \rho_A} \sum_{j=1}^n C(\rho_{A_i B_j})^2$ (which incorporates the 25% Werner monogamy deficit of Theorem 1C missed by $C(\rho_{A_i B})^2$), and ask whether $\sum_{i=1}^m f_i(\rho_A) \le U_m(\operatorname{tr}\rho_A^2)$ holds for all $m$-qubit density matrices $\rho_A$.

---

## 7. Verification Summary

The standalone verification script `verify_all.py` independently verifies every symbolic identity, algebraic threshold, quantum state construction, and numerical check across Theorems 1–4 (6 self-contained test suites, exit code `0`, full stdout archived in `verification_output.txt`):
1. **Check 1 (Theorems 1A, 1B, 1C)**: Symbolic SymPy verification of the exact factorization $\frac{8}{3}(1-P(\gamma)) - U_2(P(\gamma)) = \frac{2\gamma(1-\gamma)(4+2\gamma-3\gamma^2)}{3(2+\gamma^2)^2} > 0$, exact spin-flip characteristic polynomial on all 8 pairs of $|\Psi_{\mathrm{HW}}(p)\rangle$ yielding $y = 12a^2 b^2$, exact complex null-cone condition $(w_1^{(j)})^2 + (w_2^{(j)})^2 - (w_3^{(j)})^2 = 0$, exact threshold $p_* = \frac{21 + 16\sqrt{6}}{73} \approx 0.824546$, and the full $p = 9/10$ separation chain.
2. **Check 2 (Theorems 1D, 1E)**: Direct construction of $|\Psi_{\mathrm{star}}\rangle$ in SymPy verifying $p_0 = 3/4, p_1 = 1/4, y^{(0)} = 17/9, y^{(1)} = 1, y_{B_3} = 1/2$ and Minkowski bound $\frac{13+\sqrt{17}}{8} > 2$; direct construction of the $2\mid 3$ XY-exchange family $|\Psi(\theta)\rangle$ verifying $P = 1/4$, 4 positive shared-$B_1$ edges, and $y(0.01) = 1.999816 > 1.904387$.
3. **Check 3 (Theorem 2)**: Symbolic check of $16\sqrt{3} > f_1(8) = \frac{64(8+\sqrt{172})}{54}$ plus numerical verification on 2,000 random Schmidt-rank-$\le 3$ $2\mid 2$ states.
4. **Check 4 (Theorem 3A)**: High-precision verification of both endpoint expansions $U_m(1-\delta) = 2\delta + \frac{3(m-1)}{2m}\delta^2 + O(\delta^3)$ ($m = 2, 3, 4$) and $U_m(2^{-m}+\epsilon) = m - 2^m\epsilon + O(\epsilon^{3/2})$ ($m = 2, 3$).
5. **Check 5 (Theorem 3B)**: Verification of the exact chain $y \le 4\sum_j (\|u_0\|^2\|u_j\|^2 - |\langle u_0|u_j\rangle|^2) \le 2(1-P) \le 2m(1-P^{1/m}) \le U_m(P)$ on 400 random non-orthogonal $A$- and $B$-single-excitation pure states at $(m, n) \in \{(2, 4), (3, 4)\}$, plus verification that $|\Psi_{\mathrm{HW}}(p)\rangle$ saturates the intermediate bound identically.
6. **Check 6 (Theorem 4)**: Symbolic SymPy verification of the $2\mid 3$ disjoint-star equality family for arbitrary $(a_0, a_1, a_2, c_1, c_2)$ plus exact numerical verification of a 4-positive-edge $2\mid 4$ two-star equality state attaining $|y - U_2(P)| < 10^{-14}$.
