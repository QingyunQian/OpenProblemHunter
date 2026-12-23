# Canonical Weakest-Edge Obstructions to Three-Qubit Bell Nonlocality Transitivity

**Problem:** Physics Commons `PC-090321` (`#3036`), building directly on the prior accepted solution `#3170`.  
**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

---

## 1. Setup, Context, and Main Results

We study the unrestricted three-qubit Bell-nonlocality transitivity problem (`PC-090321`, `#3036`): do there exist compatible, single-copy Bell-nonlocal two-qubit marginals $(\rho_{AB}, \rho_{BC})$ such that **every** three-qubit completion $\sigma_{ABC} \in \mathfrak{C}(\rho_{AB}, \rho_{BC})$ yields a Bell-nonlocal end marginal $\sigma_{AC} = \operatorname{Tr}_B(\sigma_{ABC})$ under arbitrary finite local POVMs?

Building directly on the prior accepted solution `#3170`, which proved that:
1. **Pure-state equivalence (`#3170`, Theorem 1):** An unrestricted three-qubit Bell-nonlocality transitive pair exists if and only if there exists a **pure** three-qubit state $|\psi\rangle_{ABC} \in (\mathbb{C}^2)^{\otimes 3}$ whose three two-qubit marginals $\rho_{AB}, \rho_{BC}, \rho_{AC}$ are all Bell-nonlocal (with a generic pure state uniquely determined by any two marginals); and
2. **Three-setting binary obstruction (`#3170`, Theorem 4):** Every three-qubit state has at least one edge satisfying $\|T\|_F^2 \le 1$, and any two-qubit state with $\|T\|_F^2 \le 1$ is Bell-local in the entire $3\times 3$ binary-outcome POVM scenario (positivity, CHSH, and all $I_{3322}$ facets);

the prior solution `#3170` explicitly identified the next frontiers for any putative positive witness on the weakest edge: **(i) nonbinary-outcome POVM menus**, **(ii) binary menus with at least four settings on one side and three on the other ($4322 / 3422$)**, and **(iii) arbitrary $m\times n$ measurement scenarios**.

In this work we establish four rigorous theorems that substantially advance all three frontiers on a **single canonical weakest edge** $e^*$ of every three-qubit pure state:

- **Theorem 1 (Canonical Weakest-Edge Identity and All $2\times\infty$ / $\infty\times 2$ Arbitrary-Outcome POVMs):** For every three-qubit pure state $|\psi\rangle_{ABC}$, the edge $e^* = \{A, B\}$ opposite the most mixed qubit $C = \arg\min_{X\in\{A,B,C\}} \operatorname{Tr}(\rho_X^2)$ **simultaneously** achieves $\|T_{AB}\|_F^2 = \min_{e} \|T_e\|_F^2 \le 1$ **and** is **two-sided $2$-symmetric extendible** (admitting both $\rho_{AB_1B_2}$ and $\rho_{A_1A_2B}$). Consequently, $\rho_{e^*}$ admits an exact LHV model for **all $(2, m, d_A, d_B)$ and $(m, 2, d_A, d_B)$ arbitrary finite-outcome POVM Bell tests** ($m \ge 2$, arbitrary outcome counts $d_A, d_B \ge 2$), completely closing `#3170`'s nonbinary-outcome frontier whenever either party uses at most two settings (including Vértesi–Bene's $I_{CH3}$ and all CGLMP tests). Moreover, $k = 2$ is sharp: the symmetric $|W_3\rangle$ marginal $\tau_3$ admits no $k$-symmetric extension for any $k \ge 3$.
- **Theorem 2A (Complete $I_{4322}^3$ Binary POVM Obstruction — All 4,608 Facets):** Every two-qubit state $\rho$ with $\|T(\rho)\|_F^2 \le 1$ satisfies $I_{4322}^3 \le 0$ across **all** $4,608$ facet orientations and **all** binary-outcome POVM measurements (both $4\times 3$ and $3\times 4$). This completely eliminates the largest and strongest facet orbit of the $4322$ local polytope (Tsirelson violation $Q(I_{4322}^3) = \frac{\sqrt{15}-3}{2} \approx 0.43649$, also re-proved in two lines as a corollary). The proof combines a new four-line **Minkowski Positivity Lemma**, an explicit polynomial weight triple, exact $2\times 2$ reduction, four-line sum-of-squares identities on $\alpha \ge d$, and a **zero-subdivision, depth-$0$, exact integer Bernstein polynomial certificate** on the split subregions $\alpha \in [-d, d]$ and $\alpha \in [-1, -d]$.
- **Theorem 2B (Centered-Setting Obstructions for $I_{4322}^1$ and $I_{4322}^2$):** Whenever $\|T(\rho)\|_F^2 \le 1$, we prove purely analytically that $I_{4322}^1 \le 0$ for all measurements with center-of-mass norm $c = \frac{1}{4}\|u_0+u_1+u_2+u_3\|_2 \le \frac{1}{2}$ (eliminating all tetrahedral / Elegant-Bell optimal settings where $c = 0$), and $I_{4322}^2 \le 0$ for all measurements with $d = \frac{1}{3}\|v_0+v_1+v_2\|_2 \le \frac{1}{3}$ via a five-line **Triangle Perimeter Lemma** $\sum_{i<j}\|T(v_i - v_j)\|_2 \le 4\|T\|_F$.
- **Theorem 3 (All-$m\times n$ Correlation Bell Inequality Obstruction and Rank-$2$ Shrinking Barrier):** Every two-qubit state whose correlation singular values $t_1 \ge t_2 \ge t_3 \ge 0$ lie in the explicit three-vertex polytope $\mathcal{P}(v_W)$ defined by
  $$t_1 + (\sqrt{2}-1) t_2 + \left(\frac{1}{v_W} - \sqrt{2}\right) t_3 \le 1$$
  (with $v_W = 0.6829$ analytic from Hirsch et al. 2017, or $v_W = \frac{11}{16} = 0.6875$ exact rational from Designolle et al. 2023) satisfies **every** $m\times n$ correlation Bell inequality for arbitrary finite $m, n \ge 2$. In particular, the $|W_3\rangle$ marginal $\tau_3$ has exact gauge $\frac{16}{33} + \frac{\sqrt{2}}{3} \approx 0.95625 < 1$ (strictly inside $\mathcal{P}(\frac{11}{16})$), proving $\tau_3$ violates no correlation Bell inequality of any size and its Bell-diagonal symmetrization $\bar{\tau}_3$ admits an all-projective LHV model. Over $92.7\%$ of Haar-random three-qubit pure states have their canonical edge $e^*$ strictly inside $\mathcal{P}(\frac{11}{16})$. We also prove a five-line spherical-integral upper bound $\|T\|_{\mathrm{Groth}} \le g_{\mathrm{NV}}(T) = \frac{1}{2\pi}\int_{S^2}\|T u\|_2\, d\Omega(u)$, and prove rigorously why standard finite-polyhedron shrinking breaks positivity on every rank-$2$ boundary state via a kernel product-state obstruction.

---

### Notation

Every two-qubit density matrix $\rho \in \mathcal{D}(\mathbb{C}^2 \otimes \mathbb{C}^2)$ is written in the Pauli basis $\vec{\sigma} = (\sigma_x, \sigma_y, \sigma_z)$ as
$$\rho = \frac{1}{4}\left(I_4 + \sum_{i=1}^3 a_i\, \sigma_i\otimes I_2 + \sum_{j=1}^3 b_j\, I_2\otimes \sigma_j + \sum_{i,j=1}^3 T_{ij}\, \sigma_i\otimes \sigma_j\right),$$
where $a, b \in \mathbb{R}^3$ are the local Bloch vectors ($\|a\|_2, \|b\|_2 \le 1$) and $T \in \mathbb{R}^{3\times 3}$ is the uncentered correlation matrix with Frobenius norm $\|T\|_F^2 = \sum_{i,j=1}^3 T_{ij}^2$. Its purity is $\operatorname{Tr}(\rho^2) = \frac{1}{4}(1 + \|a\|_2^2 + \|b\|_2^2 + \|T\|_F^2)$, and the single-qubit purities are $\operatorname{Tr}(\rho_A^2) = \frac{1 + \|a\|_2^2}{2}$ and $\operatorname{Tr}(\rho_B^2) = \frac{1 + \|b\|_2^2}{2}$.

---

## 2. Theorem 1: Canonical Weakest-Edge Identity and All $2\times\infty$ / $\infty\times 2$ Arbitrary-Outcome POVMs

**Theorem 1.** Let $|\psi\rangle_{ABC} \in (\mathbb{C}^2)^{\otimes 3}$ be any pure three-qubit state with single-qubit Bloch vectors $a, b, c \in \mathbb{R}^3$ and two-qubit correlation matrices $T_{AB}, T_{BC}, T_{AC} \in \mathbb{R}^{3\times 3}$.
1. *(Exact Weakest-Edge Identity)* For each pair,
   $$\|T_{AB}\|_F^2 = 1 + 2\|c\|_2^2 - \|a\|_2^2 - \|b\|_2^2,$$
   and analogously for $\|T_{BC}\|_F^2$ and $\|T_{AC}\|_F^2$ by cyclic permutation.
2. *(Canonical Edge Unification & Two-Sided $2$-Symmetric Extendibility)* Relabel the qubits so that $\|c\|_2 \le \min(\|a\|_2, \|b\|_2)$, equivalently $\operatorname{Tr}(\rho_C^2) = \min_{X\in\{A,B,C\}} \operatorname{Tr}(\rho_X^2)$, and set $e^* = \{A, B\}$. Then $\rho_{AB}$ **simultaneously** satisfies:
   - $\|T_{AB}\|_F^2 = \min_{e} \|T_e\|_F^2 \le 1$;
   - $\operatorname{rank}(\rho_{AB}) \le 2$ and $\operatorname{Tr}(\rho_{AB}^2) = \operatorname{Tr}(\rho_C^2) \le \min(\operatorname{Tr}(\rho_A^2), \operatorname{Tr}(\rho_B^2))$;
   - $\rho_{AB}$ is **two-sided $2$-symmetric extendible**: there exist three-qubit density matrices $\rho_{A B_1 B_2}$ (symmetric under $B_1 \leftrightarrow B_2$ with $\operatorname{Tr}_{B_2}(\rho_{A B_1 B_2}) = \rho_{AB}$) and $\rho_{A_1 A_2 B}$ (symmetric under $A_1 \leftrightarrow A_2$ with $\operatorname{Tr}_{A_2}(\rho_{A_1 A_2 B}) = \rho_{AB}$).
3. *(All $2\times\infty$ and $\infty\times 2$ Arbitrary-Outcome POVM Obstruction)* The canonical marginal $\rho_{e^*}$ admits an exact local hidden variable (LHV) model for every bipartite Bell test with at most $2$ arbitrary finite-outcome POVMs on one side and arbitrarily many finite-outcome POVMs on the other side: all $(2, m, d_A, d_B)$ and $(m, 2, d_A, d_B)$ scenarios ($m \ge 2$, $d_A, d_B \ge 2$). In particular, by `#3170` Theorem 1, no three-qubit Bell-nonlocality transitivity witness can use a $2\times m$ or $m\times 2$ arbitrary-outcome POVM test on the canonical edge $e^*$ (ruling out Vértesi–Bene's $I_{CH3}$ and all CGLMP inequalities on $e^*$).
4. *(Sharpness at $k = 2$)* The symmetric $|W_3\rangle$ marginal $\tau_3 = \frac{2}{3}|\Psi^+\rangle\langle\Psi^+| + \frac{1}{3}|00\rangle\langle 00|$ admits no $k$-symmetric extension on either side for any integer $k \ge 3$.

### Proof of Theorem 1

**Part 1 (Exact purity identity).** Because $|\psi\rangle_{ABC}$ is pure, the Schmidt decomposition across $AB \mid C$ implies $\operatorname{spec}(\rho_{AB}) = \operatorname{spec}(\rho_C)$ (up to zero eigenvalues), so $\operatorname{rank}(\rho_{AB}) \le 2$ and $\operatorname{Tr}(\rho_{AB}^2) = \operatorname{Tr}(\rho_C^2)$. Expanding both sides in the Pauli basis gives
$$\frac{1 + \|a\|_2^2 + \|b\|_2^2 + \|T_{AB}\|_F^2}{4} = \frac{1 + \|c\|_2^2}{2},$$
which rearranges directly to $\|T_{AB}\|_F^2 = 1 + 2\|c\|_2^2 - \|a\|_2^2 - \|b\|_2^2$.

**Part 2 (Canonical edge unification & self-contained proof of two-sided $2$-symmetric extendibility).** Choose $C$ minimizing $\|c\|_2^2$. Since $\|c\|_2^2 \le \|a\|_2^2$ and $\|c\|_2^2 \le \|b\|_2^2$:
- $\|T_{AB}\|_F^2 = 1 + (\|c\|_2^2 - \|a\|_2^2) + (\|c\|_2^2 - \|b\|_2^2) \le 1$;
- $\|T_{AB}\|_F^2 - \|T_{AC}\|_F^2 = 3(\|c\|_2^2 - \|b\|_2^2) \le 0$ and $\|T_{AB}\|_F^2 - \|T_{BC}\|_F^2 = 3(\|c\|_2^2 - \|a\|_2^2) \le 0$, so $e^* = \{A, B\}$ achieves $\min_e \|T_e\|_F^2$;
- $\operatorname{Tr}(\rho_{AB}^2) = \operatorname{Tr}(\rho_C^2) \le \min(\operatorname{Tr}(\rho_A^2), \operatorname{Tr}(\rho_B^2))$.

We now give a **completely self-contained constructive proof** that any rank-$\le 2$ two-qubit state $\rho_{AB}$ satisfying $\operatorname{Tr}(\rho_{AB}^2) \le \operatorname{Tr}(\rho_B^2)$ admits a $2$-symmetric extension $\rho_{AB_1B_2}$ on Bob's side (this recovers the rank-$2$ case of Chen–Ji–Kribs–Lütkenhaus–Zeng, arXiv:1310.3530, Theorem 1, and Myhr–Lütkenhaus, arXiv:0812.3667, Theorem 2; applying the same argument with $A \leftrightarrow B$ yields $\rho_{A_1A_2B}$):

- *Case 2a ($\operatorname{rank}(\rho_{AB}) = 1$):* Then $1 = \operatorname{Tr}(\rho_{AB}^2) \le \operatorname{Tr}(\rho_B^2) \le 1$, so $\rho_B$ is pure and $\rho_{AB} = |\alpha\rangle\langle\alpha| \otimes |\beta\rangle\langle\beta|$ is a pure product state with trivial symmetric extension $|\alpha\rangle\langle\alpha| \otimes |\beta\rangle\langle\beta|^{\otimes 2}$.
- *Case 2b ($\operatorname{rank}(\rho_{AB}) = 2$ and $\operatorname{Tr}(\rho_{AB}^2) = \operatorname{Tr}(\rho_B^2)$):* Since both $\rho_{AB}$ and $\rho_B$ have rank $\le 2$ and equal trace $1$ and equal purity, their two nonzero eigenvalues coincide: $\operatorname{spec}(\rho_{AB}) = \operatorname{spec}(\rho_B) = \{\lambda_0, \lambda_1\}$ (with $\lambda_0 + \lambda_1 = 1$, $\lambda_0 \ge \lambda_1 > 0$). By Myhr–Lütkenhaus (arXiv:0812.3667, Theorem 2), a two-qubit state of rank $\le 2$ admits a **pure** symmetric extension $|\Phi\rangle_{AB_1B_2}$ if and only if $\operatorname{spec}(\rho_{AB}) = \operatorname{spec}(\rho_B)$. Explicitly, writing $\rho_{AB} = \sum_{k=0}^1 \lambda_k |e_k\rangle\langle e_k|$ and $\rho_B = \sum_{k=0}^1 \lambda_k |b_k\rangle\langle b_k|$, every purification $|\Phi\rangle = \sqrt{\lambda_0}|e_0\rangle_{AB_1}|w_0\rangle_{B_2} + \sqrt{\lambda_1}|e_1\rangle_{AB_1}|w_1\rangle_{B_2}$ with orthonormal $\{|w_0\rangle, |w_1\rangle\}$ satisfies $\operatorname{Tr}_{B_2}(|\Phi\rangle\langle\Phi|) = \rho_{AB}$. Because $\operatorname{spec}(\rho_{AB}) = \operatorname{spec}(\rho_B)$, the condition $\operatorname{Tr}_{AB_1}(|\Phi\rangle\langle\Phi|) = \rho_B$ fixes $|w_k\rangle = e^{i\theta_k}|b_k\rangle$ (for $\lambda_0 > \lambda_1$, and up to a $U(2)$ rotation for $\lambda_0 = \lambda_1$), and the relative phase is chosen so that $(I_A \otimes \langle\Psi^-|_{B_1B_2})|\Phi\rangle = 0$ (verified directly to machine precision $10^{-15}$ in `verify_all.py`).
- *Case 2c ($\operatorname{rank}(\rho_{AB}) = 2$ and $\operatorname{Tr}(\rho_{AB}^2) < \operatorname{Tr}(\rho_B^2)$):* Let $S = \operatorname{supp}(\rho_{AB}) = \operatorname{span}\{|e_0\rangle, |e_1\rangle\} \subset \mathbb{C}^2 \otimes \mathbb{C}^2$. Viewing any ket $|\phi\rangle = z|e_0\rangle + |e_1\rangle$ as a $2\times 2$ matrix $z M_0 + M_1$, the homogeneous quadratic equation $\det(z M_0 + M_1) = 0$ has at least one root $z \in \mathbb{C}\cup\{\infty\}$ by the fundamental theorem of algebra; hence $S$ contains a unit **product** ket $|\phi\rangle = |\alpha\rangle \otimes |\beta\rangle$. Set $t_{\max} := \langle\phi|\rho_{AB}^+|\phi\rangle^{-1} \in (0, 1)$, where $\rho_{AB}^+$ is the Moore–Penrose pseudoinverse on $S$. For $t \in [0, t_{\max}]$, the operator
  $$\sigma(t) := \frac{\rho_{AB} - t|\phi\rangle\langle\phi|}{1 - t}$$
  is a valid density matrix supported in $S$: at $t = 0$, $\sigma(0) = \rho_{AB}$ satisfies $f(0) := \operatorname{Tr}(\sigma(0)^2) - \operatorname{Tr}(\sigma_B(0)^2) < 0$; at $t = t_{\max}$, $\sigma(t_{\max}) = |\psi'\rangle\langle\psi'|$ is pure, so $f(t_{\max}) = 1 - \operatorname{Tr}(\sigma_B(t_{\max})^2) \ge 0$. By the Intermediate Value Theorem on the continuous function $f(t)$, there exists $t^* \in (0, t_{\max}]$ with $\operatorname{Tr}(\sigma(t^*)^2) = \operatorname{Tr}(\sigma_B(t^*)^2)$. By Cases 2a–2b, $\sigma(t^*)$ admits a pure $2$-symmetric extension $|\Phi_{\sigma^*}\rangle\langle\Phi_{\sigma^*}|$, and therefore
  $$\rho_{A B_1 B_2} := t^*\, |\alpha\rangle\langle\alpha|_A \otimes |\beta\rangle\langle\beta|_{B_1} \otimes |\beta\rangle\langle\beta|_{B_2} + (1 - t^*)\, |\Phi_{\sigma^*}\rangle\langle\Phi_{\sigma^*}|$$
  is an explicit rank-$\le 2$ $2$-symmetric extension of $\rho_{AB}$ on Bob's side.

**Part 3 (LHV model for all $2\times\infty$ and $\infty\times 2$ arbitrary finite-outcome POVMs).** By Terhal–Doherty–Schwab (arXiv:quant-ph/0210053), if $\rho_{AB}$ admits a $2$-symmetric extension $\rho_{AB_1B_2}$ on Bob's side, then for any $2$ POVMs $\{M_{b|0}\}, \{M_{b|1}\}$ on Bob and any finite collection $\{N_{a|x}\}_{x=1}^m$ of POVMs on Alice, measuring $\{M_{b_0|0}\}$ on $B_1$ and $\{M_{b_1|1}\}$ on $B_2$ simultaneously on $\rho_{AB_1B_2}$ produces a joint probability distribution $p(b_0, b_1) = \operatorname{Tr}\big(\rho_{AB_1B_2}(I_A \otimes M_{b_0|0} \otimes M_{b_1|1})\big)$ and conditional post-measurement states $\rho_A^{(b_0, b_1)}$ on Alice. Taking $\lambda = (b_0, b_1)$ as the shared hidden variable with Bob outputting $b_y$ deterministically for $y \in \{0, 1\}$ and Alice sampling outcome $a$ from $\operatorname{Tr}(\rho_A^{(b_0,b_1)} N_{a|x})$ reproduces all joint probabilities $P(a, b \mid x, y) = \operatorname{Tr}(\rho_{AB}(N_{a|x} \otimes M_{b|y}))$ identically because $\operatorname{Tr}_{B_2}(\rho_{AB_1B_2}) = \operatorname{Tr}_{B_1}(\rho_{AB_1B_2}) = \rho_{AB}$. Applying the same argument to $\rho_{A_1A_2B}$ yields all $(2, m, d_A, d_B)$ tests as well.

**Part 4 (Sharpness at $k = 2$ on $|W_3\rangle$).** Consider the $|W_3\rangle$ marginal $\tau_3 = \frac{2}{3}|\Psi^+\rangle\langle\Psi^+| + \frac{1}{3}|00\rangle\langle 00|$, which satisfies $\langle 11|\tau_3|11\rangle = 0$ and $\operatorname{Tr}\big(\tau_3(\sigma_x\otimes\sigma_x + \sigma_y\otimes\sigma_y)\big) = \frac{4}{3}$. Suppose $\rho_{A B_1 \dots B_k}$ is a $k$-symmetric extension of $\tau_3$. Define
$$M_k := \sum_{j=1}^k \big(\sigma_x^{(A)}\sigma_x^{(B_j)} + \sigma_y^{(A)}\sigma_y^{(B_j)}\big) = 2\sum_{j=1}^k \Big(|0\rangle\langle 1|_A \otimes |1\rangle\langle 0|_{B_j} + |1\rangle\langle 0|_A \otimes |0\rangle\langle 1|_{B_j}\Big).$$
On the one hand, marginal consistency requires $\operatorname{Tr}(\rho_{AB_1\dots B_k} M_k) = \frac{4k}{3}$. On the other hand, since $\operatorname{Tr}(\rho_{AB_j} |11\rangle\langle 11|) = \langle 11|\tau_3|11\rangle = 0$ for every $j = 1, \dots, k$, every pure state $|\Phi\rangle \in \operatorname{supp}(\rho_{AB_1\dots B_k})$ is orthogonal to $|1_A 1_{B_j}\rangle$ for all $j$, and thus has the form
$$|\Phi\rangle = \alpha |1\rangle_A \otimes |0^{\otimes k}\rangle_B + \beta |0\rangle_A \otimes |\chi\rangle_B, \qquad |\alpha|^2 + |\beta|^2 = 1,\; \|\chi\| = 1.$$
Since $\sum_{j=1}^k |1\rangle\langle 0|_{B_j} |0^{\otimes k}\rangle_B = \sqrt{k}\, |W_k\rangle_B$ has norm $\sqrt{k}$, Cauchy–Schwarz gives
$$\langle\Phi|M_k|\Phi\rangle = 4\sqrt{k}\operatorname{Re}\big(\alpha\beta^* \langle\chi|W_k\rangle\big) \le 4\sqrt{k}\,|\alpha||\beta| \le 2\sqrt{k}.$$
By convexity, $\operatorname{Tr}(\rho_{AB_1\dots B_k} M_k) \le 2\sqrt{k}$. Therefore $\frac{4k}{3} \le 2\sqrt{k}$, which holds if and only if $k \le \frac{9}{4}$, i.e., $k \le 2$. Hence $\tau_3$ admits no $k$-symmetric extension for any $k \ge 3$. $\square$

---

## 3. Binary $4\times 3$ POVM Obstructions Whenever $\|T\|_F^2 \le 1$

By Collins–Gisin (arXiv:quant-ph/0306129, §3.3 and Appendix A) and Brunner–Gisin (arXiv:0711.3362), the $4322$ local polytope has $12,480$ facets comprising positivity facets, lifted CHSH facets, lifted $I_{3322}$ facets, and exactly **three** new inequivalent facet classes: $I_{4322}^1$ ($2,304$ versions), $I_{4322}^2$, and $I_{4322}^3$ ($4,608$ versions). In Collins–Gisin probability notation (with local bound $0$, verbatim from Brunner–Gisin arXiv:0711.3362):
$$I_{4322}^1 = \begin{array}{r|rrr} & -1 & 0 & 0 \\ \hline -2 & 1 & 1 & 1 \\ -1 & 1 & -1 & 1 \\ -1 & 1 & 1 & -1 \\ 0 & 1 & -1 & -1 \end{array} \le 0, \qquad
I_{4322}^2 = \begin{array}{r|rrr} & -2 & -1 & 0 \\ \hline -1 & 1 & 1 & 1 \\ 0 & 0 & 1 & -1 \\ 0 & 1 & -1 & 0 \\ 0 & 1 & 0 & -1 \end{array} \le 0, \qquad
I_{4322}^3 = \begin{array}{r|rrr} & -1 & -1 & 0 \\ \hline -2 & 2 & 1 & 1 \\ -1 & -1 & 1 & 1 \\ 0 & 0 & 1 & -1 \\ 0 & 1 & -1 & -1 \end{array} \le 0.$$

### 3.1 Two Elementary Structural Lemmas

**Lemma 2.1 (Minkowski Positivity Lemma).** For every two-qubit density matrix $\rho \in \mathcal{D}(\mathbb{C}^2 \otimes \mathbb{C}^2)$ with Bloch parameters $(a, b, T)$ and every pair of orthonormal vectors $z_A \perp x_A$ in $\mathbb{R}^3$,
$$a_z^2 + \|T^T x_A\|_2^2 \le 1 \qquad (a_z := a\cdot z_A),$$
and symmetrically $b_z^2 + \|T x_B\|_2^2 \le 1$ for every orthonormal pair $z_B \perp x_B$.

*Proof.* Let $q_x := T^T x_A \in \mathbb{R}^3$. If $q_x = 0$, then $a_z^2 \le \|a\|_2^2 \le 1$. Otherwise set $w := q_x / \|q_x\|_2 \in S^2$, so $x_A^T T w = \|q_x\|_2$. For any two-qubit state $\rho \succeq 0$, conditioning on Bob's projective outcome $\frac{1}{2}(I_2 \pm w\cdot\vec{\sigma})$ yields unnormalized positive Alice states $\frac{1}{2}\big((1 \pm b\cdot w) I_2 + (a \pm T w)\cdot\vec{\sigma}\big) \succeq 0$, hence $\|a \pm T w\|_2 \le 1 \pm b\cdot w$. Projecting onto the $2$-dimensional plane $\operatorname{span}(z_A, x_A)$ gives two vectors
$$p_+ := (a_z + z_A^T T w,\; a_x + \|q_x\|_2), \qquad p_- := (a_z - z_A^T T w,\; -a_x + \|q_x\|_2)$$
satisfying $\|p_+\|_2 \le 1 + b\cdot w$ and $\|p_-\|_2 \le 1 - b\cdot w$ (since reversing the sign of the second coordinate of $a - Tw$ preserves its Euclidean norm). By the triangle inequality in $\mathbb{R}^2$,
$$2\sqrt{a_z^2 + \|q_x\|_2^2} = \|p_+ + p_-\|_2 \le \|p_+\|_2 + \|p_-\|_2 \le (1 + b\cdot w) + (1 - b\cdot w) = 2,$$
whence $a_z^2 + \|T^T x_A\|_2^2 \le 1$. Swapping $A \leftrightarrow B$ yields $b_z^2 + \|T x_B\|_2^2 \le 1$. $\square$

**Lemma 2.2 (Degenerate Binary POVM Reduction).** Let $\rho$ be a two-qubit state with $\|T(\rho)\|_F^2 \le 1$. To prove that $\rho$ is local for a given $4\times 3$ (or $3\times 4$) binary Bell facet inequality under arbitrary binary-outcome POVMs, it suffices to prove the inequality for rank-$1$ projective observables $A_x = u_x\cdot\vec{\sigma}$ ($u_x \in S^2$) and $B_y = v_y\cdot\vec{\sigma}$ ($v_y \in S^2$).

*Proof.* Every binary qubit POVM $\{E, I_2 - E\}$ ($0 \preceq E \preceq I_2$) is a convex combination of rank-$1$ projective measurements and the two degenerate (deterministic) observables $\pm I_2$ (diagonalize $E = \lambda_1|0\rangle\langle 0| + \lambda_2|1\rangle\langle 1|$ and decompose into $\{0, I_2, |0\rangle\langle 0|, |1\rangle\langle 1|\}$). Since any linear Bell functional is multilinear in the settings, its maximum over binary POVMs is attained at extreme binary POVMs (each either rank-$1$ projective or $\pm I_2$). If any of Alice's $4$ settings is deterministic ($\pm I_2$), deleting it leaves a $3\times 3$ binary table, which is Bell-local by `#3170` §7 (since $\|T\|_F^2 \le 1$). If any of Bob's $3$ settings is deterministic, deleting it leaves a $4\times 2$ binary table, which is Bell-local by the $2\times\infty$ binary gluing theorem (`#3170` §7, since CHSH $\le 2\|T\|_F \le 2$). Reinstating a deterministic setting preserves locality. Thus only rank-$1$ projective measurements remain. $\square$

---

### 3.2 Theorem 2A: Complete Proof of $I_{4322}^3 \le 0$ Whenever $\|T\|_F^2 \le 1$

**Theorem 2A.** Every two-qubit density matrix $\rho \in \mathcal{D}(\mathbb{C}^2 \otimes \mathbb{C}^2)$ with $\|T(\rho)\|_F^2 \le 1$ satisfies $I_{4322}^3 \le 0$ across all $4,608$ facet orientations (including party swap and all input/output relabelings) and all binary-outcome local POVMs.

*Remark (Exact Tsirelson Bound Corollary).* The same pairing below immediately recovers the exact quantum maximum $Q(I_{4322}^3) = \frac{\sqrt{15}-3}{2} \approx 0.43649167$ (attained on $|\Phi^+\rangle$): for $a = 0$ and $\|T\|_{\mathrm{op}} \le 1$, $2 I_{4322}^3 + 3 \le \|v_0 + d z_B\| + \|2 d z_B - v_0\| + t = \sqrt{1+d^2+2d\alpha} + \sqrt{1+4d^2-4d\alpha} + \sqrt{1-d^2}$, which at fixed $d$ is maximized at $d\alpha = -\frac{1}{4}$ with value $3\sqrt{\frac{1}{2}+d^2} + \sqrt{1-d^2} \le \sqrt{(9+1)(\frac{3}{2})} = \sqrt{15}$ by Cauchy–Schwarz, saturated at $d^2 = \frac{17}{20}$, $t^2 = \frac{3}{20}$, $\alpha = -\frac{1}{4d}$.

### Proof of Theorem 2A

By Lemma 2.2 (and symmetry of $\|T\|_F^2 \le 1$ under party swap $T \mapsto T^T$, local reflections, and relabelings), it suffices to prove $I_{4322}^3 \le 0$ for rank-$1$ projective observables $A_i = u_i\cdot\vec{\sigma}$ ($u_i \in S^2$, $i=0,1,2,3$) and $B_j = v_j\cdot\vec{\sigma}$ ($v_j \in S^2$, $j=0,1,2$).

**Step 1 (Correlator expansion and elimination of $(a, b)$ via Lemma 2.1).** Substituting $P(A_i = 0) = \frac{1 + a\cdot u_i}{2}$, $P(B_j = 0) = \frac{1 + b\cdot v_j}{2}$, and $P(A_i = 0, B_j = 0) = \frac{1 + a\cdot u_i + b\cdot v_j + u_i^T T v_j}{4}$ into $I_{4322}^3$ cancels all Bob marginals and yields
$$4 I_{4322}^3 = -a\cdot(u_1 + u_3) + u_0^T T(2 v_0 + v_1 + v_2) + (u_1 - u_3)^T T(v_1 + v_2 - v_0) + u_2^T T(v_1 - v_2) - 6.$$
Write the orthogonal sum-and-difference decompositions
$$u_1 + u_3 = 2 c z_A, \quad u_1 - u_3 = 2 s x_A \qquad (c, s \ge 0,\; c^2 + s^2 = 1,\; z_A \perp x_A),$$
$$v_1 + v_2 = 2 d z_B, \quad v_1 - v_2 = 2 t x_B \qquad (d, t \ge 0,\; d^2 + t^2 = 1,\; z_B \perp x_B),$$
choosing arbitrary orthogonal unit vectors in any degenerate zero-length case. Setting $u_1^* := 2 d z_B - v_0$ and $u_2^* := v_0 + d z_B$, dividing by $2$ and maximizing over the unconstrained unit vectors $u_0, u_2 \in S^2$ gives
$$2 I_{4322}^3 \le -c\, a_z + s\, x_A^T T u_1^* + \|T u_2^*\|_2 + t\|T x_B\|_2 - 3.$$
Let $q_x := T^T x_A \in \mathbb{R}^3$ and $\rho := \|q_x\|_2 \in [0, 1]$. By Lemma 2.1, $|a_z| \le \sqrt{1 - \rho^2}$. Applying Cauchy–Schwarz in $(c, s)$ with $c^2 + s^2 = 1$ eliminates $(a, b)$ completely:
$$-c\, a_z + s\, (q_x \cdot u_1^*) \le \sqrt{a_z^2 + (q_x\cdot u_1^*)^2} \le \sqrt{1 - \rho^2 + (q_x\cdot u_1^*)^2}.$$
Decompose $T = x_A q_x^T + T_\perp$, where $T_\perp := (I_3 - x_A x_A^T) T$ satisfies $\|T_\perp\|_F^2 = \|T\|_F^2 - \rho^2 \le 1 - \rho^2 =: \sigma^2$. Setting $\hat{q} := q_x / \rho \in S^2$ (arbitrary unit vector if $\rho = 0$) and writing $T_\perp = \sigma S$ with $\|S\|_F \le 1$, we obtain $2 I_{4322}^3 \le A + B + C - 3$, where
$$A := \sqrt{\sigma^2 + \rho^2(\hat{q}\cdot u_1^*)^2}, \qquad B := \sqrt{\rho^2(\hat{q}\cdot u_2^*)^2 + \sigma^2\|S u_2^*\|_2^2}, \qquad C := t\sqrt{\rho^2(\hat{q}\cdot x_B)^2 + \sigma^2\|S x_B\|_2^2}.$$
It therefore suffices to prove $A + B + C \le 3$ for all $d \in [0, 1]$ ($t = \sqrt{1 - d^2}$), $v_0 \in S^2$, $\hat{q} \in S^2$, $\rho^2 \in [0, 1]$ ($\sigma^2 = 1 - \rho^2$), and $S \in \mathbb{R}^{3\times 3}$ with $\|S\|_F \le 1$.

**Step 2 (Weighted Cauchy–Schwarz reduction to spectral bounds).** Write $v_0 = \alpha z_B + \beta x_B + \gamma y_B$ in a right-handed orthonormal frame $(z_B, x_B, y_B)$, with $\alpha^2 + \beta^2 + \gamma^2 = 1$. For any positive weights $w_1, w_2, w_3 > 0$ with $w_1 + w_2 + w_3 = 3$, Cauchy–Schwarz gives
$$(A + B + C)^2 \le (w_1 + w_2 + w_3)\left(\frac{A^2}{w_1} + \frac{B^2}{w_2} + \frac{C^2}{w_3}\right) = 3\left(\frac{\sigma^2}{w_1} + \rho^2\, \hat{q}^T M_q \hat{q} + \sigma^2 \operatorname{Tr}(S^T S M_p)\right),$$
where the two positive semidefinite $3\times 3$ matrices are
$$M_p := \frac{u_2^* (u_2^*)^T}{w_2} + \frac{t^2}{w_3} x_B x_B^T, \qquad M_q := \frac{u_1^* (u_1^*)^T}{w_1} + M_p.$$
Since $\|\hat{q}\|_2 = 1$ and $\operatorname{Tr}(S^T S) = \|S\|_F^2 \le 1$, we have $\hat{q}^T M_q \hat{q} \le \lambda_{\max}(M_q)$ and $\operatorname{Tr}(S^T S M_p) \le \lambda_{\max}(M_p)$. Hence $A + B + C \le 3$ follows immediately from
$$F(d, \alpha, \beta, \rho^2) := \frac{1 - \rho^2}{w_1} + \rho^2 \lambda_{\max}(M_q) + (1 - \rho^2) \lambda_{\max}(M_p) \le 3.$$

**Step 3 (Monotonicity in $\beta^2$ reduces both $M_p$ and $M_q$ to $2\times 2$ matrices).** For any fixed $(d, \alpha, \rho^2)$ and any positive weights $(w_1, w_2, w_3)$ independent of $\beta$, we claim that both $\lambda_{\max}(M_p)$ and $\lambda_{\max}(M_q)$ are monotonically nondecreasing in $\beta^2 \in [0, 1 - \alpha^2]$:
- *For $M_p$:* $M_p$ has rank at most $2$ (supported on $\operatorname{span}(u_2^*, x_B)$) with trace $\operatorname{Tr}(M_p) = \frac{\|u_2^*\|_2^2}{w_2} + \frac{t^2}{w_3}$ independent of $\beta$, and nonzero $2\times 2$ determinant $\det_2(M_p) = \frac{(\|u_2^*\|_2^2 - \beta^2) t^2}{w_2 w_3}$, which is nonincreasing in $\beta^2$. Thus $\lambda_{\max}(M_p) = \frac{1}{2}\big(\operatorname{Tr}(M_p) + \sqrt{\operatorname{Tr}(M_p)^2 - 4\det_2(M_p)}\big)$ is nondecreasing in $\beta^2$.
- *For $M_q$:* Let $\eta := \sqrt{1 - \alpha^2}$. In the orthonormal frame $(z_B, \hat{w}, \hat{w}_\perp)$ where $\beta x_B + \gamma y_B = \eta \hat{w}$, the vectors $u_1^* = (2d-\alpha, -\eta, 0)$ and $u_2^* = (d+\alpha, \eta, 0)$ lie in the fixed $2$-plane $\operatorname{span}(z_B, \hat{w})$, while $x_B = (0, \cos\phi, \sin\phi)$ with $\cos^2\phi = \beta^2 / \eta^2$. Write $A := \frac{u_1^*(u_1^*)^T}{w_1} + \frac{u_2^*(u_2^*)^T}{w_2}$ (supported on the upper-left $2\times 2$ block $A_{2\times 2} \succeq 0$) and $c := t^2/w_3 \ge 0$. Direct expansion of the $3\times 3$ characteristic polynomial $p_\phi(\lambda) := \det(\lambda I_3 - A - c\, x_B x_B^T)$ yields
  $$p_\phi(\lambda) = (\lambda - c)\det(\lambda I_2 - A_{2\times 2}) - c\cos^2\phi\, \big(\lambda A_{22} - \det(A_{2\times 2})\big).$$
  For every $\lambda \ge \lambda_{\max}(A_{2\times 2}) = \lambda_1$, since $\det(A_{2\times 2}) = \lambda_1\lambda_2 \le \lambda_1 A_{22} \le \lambda A_{22}$, the coefficient of $-c\cos^2\phi$ is nonnegative. Hence $p_\phi(\lambda)$ is nonincreasing in $\cos^2\phi = \beta^2 / (1-\alpha^2)$ for all $\lambda \ge \lambda_{\max}(A_{2\times 2})$, so its largest root $\lambda_{\max}(M_q)$ is nondecreasing in $\beta^2$.

Therefore it suffices to prove $F \le 3$ at $\gamma = 0$ ($\beta^2 = 1 - \alpha^2$), where $u_1^*, u_2^*, x_B$ all lie in the $2$-plane $\operatorname{span}(z_B, x_B)$ and both $M_p$ and $M_q$ are **$2\times 2$ matrices** with explicit traces and determinants:
$$\operatorname{Tr}(M_p) = \frac{n_2}{w_2} + \frac{t^2}{w_3}, \qquad \det(M_p) = \frac{t^2(d + \alpha)^2}{w_2 w_3},$$
$$\operatorname{Tr}(M_q) = \frac{n_1}{w_1} + \frac{n_2}{w_2} + \frac{t^2}{w_3}, \qquad \det(M_q) = \frac{9 d^2(1 - \alpha^2)}{w_1 w_2} + \frac{t^2}{w_3}\left(\frac{(2d - \alpha)^2}{w_1} + \frac{(d + \alpha)^2}{w_2}\right),$$
where $n_1 := \|u_1^*\|_2^2 = 1 + 4d^2 - 4d\alpha$, $n_2 := \|u_2^*\|_2^2 = 1 + d^2 + 2d\alpha$, and $t^2 = 1 - d^2$ (using the cancellation $(2d-\alpha)\beta - (-\beta)(d+\alpha) = 3d\beta$).

**Step 4 (Explicit polynomial weight triple).** Define the polynomial weights summing identically to $3$:
$$w_1 := 1 + d^2 - d\alpha - \delta, \qquad w_2 := 1 + d\alpha, \qquad w_3 := 1 - d^2 + \delta, \qquad \delta := \frac{1 - \rho^2}{4}\max\!\big(d(d - \alpha),\; 0\big).$$
Note that $w_1 + w_2 + w_3 = 3$ identically, $w_1 \ge \frac{3}{4} > 0$ everywhere on $[0,1]\times[-1,1]\times[0,1]$, and $w_2, w_3 > 0$ on the entire open domain $d \in (0, 1)$, $\alpha \in (-1, 1)$, $\rho^2 \in (0, 1)$ (boundary cases $d \in \{0, 1\}$ and $\alpha = \pm 1$ follow by continuity of $A + B + C$). We split into Region 1 ($\alpha \ge d$) and Region 2 ($\alpha \le d$).

**Step 5 (Region 1: $\alpha \in [d, 1]$ — 4-line purely analytic sum-of-squares proof).** Here $\delta = 0$, so $w_1 = 1 + d^2 - d\alpha$, $w_2 = 1 + d\alpha$, $w_3 = 1 - d^2 = t^2$ are independent of $\rho^2$, and $F$ is **affine** in $\rho^2 \in [0, 1]$. Thus $F \le 3$ holds for all $\rho^2 \in [0, 1]$ iff it holds at $\rho^2 = 1$ and $\rho^2 = 0$:
1. *Endpoint $\rho^2 = 1$ ($\lambda_{\max}(M_q) \le 3$, valid in fact for all $\alpha \in [-1, 1]$):* Since $t^2/w_3 = 1$, direct algebraic simplification of $3 I_2 - M_q$ yields (even in full $3\times 3$ form for arbitrary $\beta^2 \le 1 - \alpha^2$):
   $$w_1 w_2\big(3 - (M_q)_{00}\big) = (1 - d^2)\big((d+\alpha)^2 + 3(1-\alpha^2)\big) \ge 0,$$
   $$w_1 w_2\det(3 I_2 - M_q)\big|_{\gamma=0} = 2(1 - d^2)(d + \alpha)^2 \ge 0.$$
   (In full $3\times 3$ form, $w_1 w_2\det(3 I_3 - M_q) = 6(1 - d^2)\big((d+\alpha)^2 + 1 - \alpha^2 - \beta^2\big) \ge 0$.) By Sylvester's criterion, $3 I_2 - M_q \succeq 0$, so $\lambda_{\max}(M_q) \le 3$.
2. *Endpoint $\rho^2 = 0$ ($\frac{1}{w_1} + \lambda_{\max}(M_p) \le 3$):* Let $\mu := 3 - \frac{1}{w_1}$. Since $w_1 \ge \frac{3}{4}$, $\mu \ge \frac{5}{3} > 1 = \frac{t^2}{w_3}$, and direct expansion gives the exact polynomial identity
   $$w_1^2 w_2 \det(\mu I_2 - M_p) = (\alpha - d)^2\Big((1 - \alpha d)^2 + 2 d^3(\alpha - d)\Big) \ge 0 \qquad (\forall\, 0 \le d \le \alpha \le 1).$$
   Hence $\mu I_2 - M_p \succeq 0$ and $\frac{1}{w_1} + \lambda_{\max}(M_p) \le 3$.

**Step 6 (Region 2: $\alpha \in [-1, d]$ — exact integer depth-$0$ Bernstein certificate).** Let $r := \rho^2 \in [0, 1]$ and $s := 1 - r$. Clear all denominators with integer scaling $w_{1,4} := 4 w_1$, $w_2 := 1 + d\alpha$, $w_{3,4} := 4 w_3$, and $W_{16} := w_{1,4} w_2 w_{3,4} = 16 w_1 w_2 w_3 > 0$ (on the open interior). Define the exact integer polynomials
$$T_{q,W} := 4 n_1 w_2 w_{3,4} + n_2 w_{1,4} w_{3,4} + 4 t^2 w_{1,4} w_2 = W_{16}\operatorname{Tr}(M_q),$$
$$T_{p,W} := n_2 w_{1,4} w_{3,4} + 4 t^2 w_{1,4} w_2 = W_{16}\operatorname{Tr}(M_p),$$
$$D_{q,W^2} := T_{q,W}^2 - 4 W_{16}^2 \det(M_q) \ge 0, \qquad D_{p,W^2} := T_{p,W}^2 - 4 W_{16}^2 \det(M_p) \ge 0,$$
$$S_W := 6 W_{16} - 8 s w_2 w_{3,4} - r T_{q,W} - s T_{p,W},$$
$$R_{W^2} := S_W^2 - r^2 D_{q,W^2} - s^2 D_{p,W^2}, \qquad P := R_{W^2}^2 - 4 r^2 s^2 D_{q,W^2} D_{p,W^2}.$$
Multiplying $F \le 3$ by $2 W_{16} > 0$ rewrites it equivalently as $r\sqrt{D_{q,W^2}} + s\sqrt{D_{p,W^2}} \le S_W$. If $S_W \ge 0$, $R_{W^2} \ge 0$, and $P \ge 0$, then $R_{W^2} \ge 2 r s\sqrt{D_{q,W^2} D_{p,W^2}}$, whence $S_W^2 \ge \big(r\sqrt{D_{q,W^2}} + s\sqrt{D_{p,W^2}}\big)^2$, and taking square roots yields $F \le 3$.

Split the triangle $-1 \le \alpha \le d$ ($d \in [0, 1]$) along the line $\alpha = -d$ (where the boundary zero curve at $r = 1$ lies) into two unit cubes $(d, u, r) \in [0, 1]^3$:
- **Subregion 2A ($\alpha \in [-d, d]$):** $\alpha = d(2u - 1)$, $u \in [0, 1]$.
- **Subregion 2B ($\alpha \in [-1, -d]$):** $\alpha = -1 + (1 - d)u$, $u \in [0, 1]$.

On each unit cube $[0, 1]^3$, any polynomial $Q(d, u, r) = \sum_{a,b,c} q_{abc} d^a u^b r^c$ with integer coefficients admits the exact Bernstein representation
$$Q(d, u, r) = \frac{1}{L_0 L_1 L_2}\sum_{i=0}^{n_0}\sum_{j=0}^{n_1}\sum_{k=0}^{n_2} B_{ijk}\, \binom{n_0}{i} d^i(1-d)^{n_0-i}\, \binom{n_1}{j} u^j(1-u)^{n_1-j}\, \binom{n_2}{k} r^k(1-r)^{n_2-k},$$
where $L_m = \operatorname{lcm}_{0\le t\le n_m}\binom{n_m}{t} > 0$ and every scaled Bernstein coefficient
$$B_{ijk} = \sum_{a\le i}\sum_{b\le j}\sum_{c\le k} \frac{L_0}{\binom{n_0}{i}}\binom{n_0-a}{i-a} \frac{L_1}{\binom{n_1}{j}}\binom{n_1-b}{j-b} \frac{L_2}{\binom{n_2}{k}}\binom{n_2-c}{k-c}\, q_{abc}$$
is an **exact integer**. Exact arbitrary-precision integer computation in `verify_all.py` establishes that **all six** polynomials $S_W$ (shape $7\times 4\times 4$), $R_{W^2}$ (shape $13\times 7\times 7$), and $P$ (shape $25\times 13\times 13$) on **both** Subregion 2A and Subregion 2B satisfy
$$\min_{i,j,k} B_{ijk} = 0 \ge 0$$
at **depth $0$ (zero subdivisions, zero floating-point operations, zero rounding error)**, with exact rational `Fraction` identity checks confirming residual $0/1$. Therefore $S_W \ge 0$, $R_{W^2} \ge 0$, and $P \ge 0$ everywhere on both subregions, completing the proof of $F \le 3$ and hence $I_{4322}^3 \le 0$. $\square$

---

### 3.3 Theorem 2B: Centered-Setting Obstructions for $I_{4322}^1$ and $I_{4322}^2$

**Lemma 2.3 (Triangle Perimeter Lemma).** For every matrix $T \in \mathbb{R}^{3\times 3}$ and every triple of unit vectors $v_0, v_1, v_2 \in S^2$,
$$\|T(v_1 - v_2)\|_2 + \|T(v_0 - v_1)\|_2 + \|T(v_0 - v_2)\|_2 \le 4\|T\|_F.$$

*Proof.* Set $e_1 = v_1 - v_2$, $e_2 = v_2 - v_0$, $e_3 = v_0 - v_1$ (so $e_1 + e_2 + e_3 = 0$), and $L_k = \|e_k\|_2$. If any $L_k = 0$ (say $v_0 = v_1$), then $\sum_{k=1}^3 \|T e_k\|_2 = 2\|T(v_0 - v_2)\|_2 \le 2\|T\|_{\mathrm{op}}\|v_0 - v_2\|_2 \le 4\|T\|_F$. Otherwise the three points $v_0, v_1, v_2 \in S^2$ form a nondegenerate triangle in their affine $2$-plane, inscribed in a circle of radius $R \le 1$, with angles $A, B, C$ opposite $L_1, L_2, L_3$ satisfying $L_1 = 2R\sin A$, $L_2 = 2R\sin B$, $L_3 = 2R\sin C$. Set $S_2 := L_1^2 + L_2^2 + L_3^2$ and positive weights $w_k := 4 L_k^2 / S_2$ summing to $4$. By Cauchy–Schwarz,
$$\left(\sum_{k=1}^3 \|T e_k\|_2\right)^2 \le 4\sum_{k=1}^3 \frac{\|T e_k\|_2^2}{w_k} = 4\operatorname{Tr}\!\left(T^T T \cdot \frac{S_2}{4}\sum_{k=1}^3 \hat{e}_k \hat{e}_k^T\right) \le 4\|T\|_F^2 \cdot \frac{S_2}{4}\,\lambda_{\max}(N),$$
where $N := \sum_{k=1}^3 \hat{e}_k \hat{e}_k^T$ acts on the $2$-plane of the triangle. By Cauchy–Binet, $\operatorname{Tr}(N) = 3$ and $\det(N) = \sin^2 A + \sin^2 B + \sin^2 C = \frac{S_2}{4 R^2} =: x \in (0, \frac{9}{4}]$. Setting $t := \sqrt{9 - 4x} \in [0, 3]$ so $x = \frac{9 - t^2}{4}$, we obtain
$$\frac{S_2}{4}\,\lambda_{\max}(N) = R^2 x \cdot \frac{3 + \sqrt{9 - 4x}}{2} \le \frac{(9 - t^2)(3 + t)}{8} = \frac{(3 - t)(3 + t)^2}{8} = 4 - \frac{(t - 1)^2(t + 5)}{8} \le 4.$$
Taking square roots yields $\sum_{k=1}^3 \|T e_k\|_2 \le 4\|T\|_F$. (Equality holds at right-angled or collinear triangles, $t = 1 \iff x = 2$.) $\square$

**Theorem 2B (Centered-Setting Obstructions for $I_{4322}^1$ and $I_{4322}^2$).** Let $\rho$ be any two-qubit state with $\|T(\rho)\|_F^2 \le 1$, and let $u_0, u_1, u_2, u_3 \in S^2$ and $v_0, v_1, v_2 \in S^2$ be rank-$1$ projective Bloch directions.
1. *(Centered $I_{4322}^1$)* If $c := \frac{1}{4}\|u_0 + u_1 + u_2 + u_3\|_2 \le \frac{1}{2}$, then $I_{4322}^1 \le 0$. In particular, all tetrahedral / Elegant-Bell optimal settings ($c = 0$, Zambrini Cruzeiro–Gisin arXiv:1811.11820) satisfy $I_{4322}^1 \le 0$.
2. *(Centered $I_{4322}^2$)* If $d := \frac{1}{3}\|v_0 + v_1 + v_2\|_2 \le \frac{1}{3}$, then $I_{4322}^2 \le 0$.

*Proof.*
1. Writing $S_0 = u_0 + u_1 + u_2 + u_3 = 4c z_A$, $S_1 = u_0 - u_1 + u_2 - u_3$, and $S_2 = u_0 + u_1 - u_2 - u_3$, the correlator expansion of $I_{4322}^1$ reads
   $$4 I_{4322}^1 = 2\big(b\cdot v_0 + 2c(z_A^T T v_0 - a_z)\big) + S_1^T T v_1 + S_2^T T v_2 - 6.$$
   Since $\|b \pm T^T z_A\|_2 \le 1 \pm a_z$ (positivity of Bob's conditional states given $A = \pm z_A$) and $2c \in [0, 1]$, writing $b + 2c T^T z_A = (\frac{1}{2} + c)(b + T^T z_A) + (\frac{1}{2} - c)(b - T^T z_A)$ gives by the triangle inequality
   $$b\cdot v_0 + 2c(z_A^T T v_0 - a_z) \le \|b + 2c T^T z_A\|_2 - 2c a_z \le \left(\frac{1}{2}+c\right)(1+a_z) + \left(\frac{1}{2}-c\right)(1-a_z) - 2c a_z = 1.$$
   For the remaining two terms, set $v_\pm := \frac{v_1 \pm v_2}{2}$ (so $v_+ \perp v_-$ and $\|v_+\|_2^2 + \|v_-\|_2^2 = 1$). Then $S_1 v_1^T + S_2 v_2^T = (S_1 + S_2) v_+^T + (S_1 - S_2) v_-^T = 2(u_0 - u_3) v_+^T + 2(u_2 - u_1) v_-^T$, so
   $$S_1^T T v_1 + S_2^T T v_2 \le \|T\|_F\, \|S_1 v_1^T + S_2 v_2^T\|_F = \|T\|_F \sqrt{4\|u_0-u_3\|_2^2 \|v_+\|_2^2 + 4\|u_2-u_1\|_2^2 \|v_-\|_2^2} \le 4\|T\|_F \le 4.$$
   Combining both bounds gives $4 I_{4322}^1 \le 2 + 4 - 6 = 0$.
2. Writing $v_0 + v_1 + v_2 = 3 d z_B$, the correlator expansion of $I_{4322}^2$ reads
   $$4 I_{4322}^2 = \big(a\cdot u_0 + 3d(u_0^T T z_B - b_z)\big) + u_1^T T(v_1 - v_2) + u_2^T T(v_0 - v_1) + u_3^T T(v_0 - v_2) - 5.$$
   For $3d \in [0, 1]$, the exact same convex combination $a + 3d T z_B = \frac{1+3d}{2}(a + T z_B) + \frac{1-3d}{2}(a - T z_B)$ together with $\|a \pm T z_B\|_2 \le 1 \pm b_z$ gives $a\cdot u_0 + 3d(u_0^T T z_B - b_z) \le 1$. By Lemma 2.3, the remaining three terms are bounded by $\sum_{i<j}\|T(v_i - v_j)\|_2 \le 4\|T\|_F \le 4$. Thus $4 I_{4322}^2 \le 1 + 4 - 5 = 0$. $\square$

*Scope note on off-center $I_{4322}^1$ ($c > \frac{1}{2}$) and $I_{4322}^2$ ($d > \frac{1}{3}$).* Extensive adversarial numerical optimization over all $16$-parameter general two-qubit density matrices $\rho \succeq 0$ with $\|T(\rho)\|_F^2 \le 1$ yields maximal value $0.0000000000$ across all orientations of $I_{4322}^1$ and $I_{4322}^2$ (as well as Collins–Gisin's $I_{4422}$), strongly indicating that the full $4322$ local polytope is obstructed whenever $\|T\|_F^2 \le 1$. Rigorously certifying the off-center regimes $c > \frac{1}{2}$ for $I_{4322}^1$ and $d > \frac{1}{3}$ for $I_{4322}^2$ remains a crisp remaining step to eliminate all $12,480$ facets of $4322$.

---

## 4. Theorem 3: All-$m\times n$ Correlation Bell Inequalities and the Rank-$2$ Shrinking Barrier

For any $T \in \mathbb{R}^{3\times 3}$, define its Grothendieck (correlation-nonlocality) norm
$$\|T\|_{\mathrm{Groth}} := \sup_{m, n \ge 2}\; \sup_{M \in \mathbb{R}^{m\times n} \setminus \{0\}}\; \sup_{u_i, v_j \in S^2} \frac{\sum_{i=1}^m \sum_{j=1}^n M_{ij}\, u_i^T T v_j}{\max_{a_i, b_j \in \{\pm 1\}} \sum_{i,j} M_{ij}\, a_i b_j}.$$
A two-qubit state $\rho$ with correlation matrix $T$ satisfies **every** finite $m\times n$ correlation Bell inequality (with zero marginals) if and only if $\|T\|_{\mathrm{Groth}} \le 1$. Note that $\|\cdot\|_{\mathrm{Groth}}$ is a norm on $\mathbb{R}^{3\times 3}$ invariant under $O(3)\times O(3)$ rotations $T \mapsto R_1 T R_2^T$, hence depends only on the singular values $t_1 \ge t_2 \ge t_3 \ge 0$ of $T$.

**Theorem 3A (Exact All-$m\times n$ Correlation-LHV Polytope $\mathcal{P}(v_W)$).** Let $v_W \in (0, 1)$ be any visibility for which the two-qubit Werner state $\rho_W(v_W) = v_W |\Psi^-\rangle\langle\Psi^-| + (1-v_W)\frac{I_4}{4}$ admits an LHV model for all projective measurements (in particular, $v_W = 0.6829$ analytically by Hirsch–Quintino–Vértesi–Navascués–Brunner arXiv:1609.06114, or $v_W = \frac{11}{16} = 0.6875$ exact rational by Designolle et al. arXiv:2302.04721). Then every two-qubit state whose correlation singular values $t_1 \ge t_2 \ge t_3 \ge 0$ satisfy
$$g_{v_W}(T) := t_1 + (\sqrt{2} - 1) t_2 + \left(\frac{1}{v_W} - \sqrt{2}\right) t_3 \le 1$$
satisfies $\|T\|_{\mathrm{Groth}} \le 1$ and therefore violates **no** $m\times n$ correlation Bell inequality for any finite $m, n \ge 2$.

*Proof.* By $O(3)\times O(3)$ invariance, we may take $T = \operatorname{diag}(t_1, t_2, t_3)$ with $t_1 \ge t_2 \ge t_3 \ge 0$. Observe the three extreme correlation matrices in the unit ball of $\|\cdot\|_{\mathrm{Groth}}$:
1. $E_1 := \operatorname{diag}(1, 0, 0)$ satisfies $\|E_1\|_{\mathrm{Groth}} = 1$ (classical product correlations $u_{i1} v_{j1}$).
2. $E_2 := \operatorname{diag}(\frac{1}{\sqrt{2}}, \frac{1}{\sqrt{2}}, 0)$ satisfies $\|E_2\|_{\mathrm{Groth}} = \frac{1}{\sqrt{2}} K_G(2) = 1$, since Krivine's exact two-dimensional Grothendieck constant is $K_G(2) = \sqrt{2}$ (Acín–Gisin–Toner arXiv:quant-ph/0606138; Pisier arXiv:1101.4195).
3. $E_3 := \operatorname{diag}(v_W, v_W, v_W)$ satisfies $\|E_3\|_{\mathrm{Groth}} \le 1$, since $-E_3$ is the correlation matrix of $\rho_W(v_W)$ which admits an all-projective LHV model.

Now decompose $(t_1, t_2, t_3)$ uniquely as
$$(t_1, t_2, t_3) = \lambda_1 (1, 0, 0) + \lambda_2 \left(\frac{1}{\sqrt{2}}, \frac{1}{\sqrt{2}}, 0\right) + \lambda_3 (v_W, v_W, v_W),$$
where $\lambda_3 = \frac{t_3}{v_W} \ge 0$, $\lambda_2 = \sqrt{2}(t_2 - t_3) \ge 0$, and $\lambda_1 = t_1 - t_2 \ge 0$. By the triangle inequality for $\|\cdot\|_{\mathrm{Groth}}$,
$$\|T\|_{\mathrm{Groth}} \le \lambda_1 + \lambda_2 + \lambda_3 = (t_1 - t_2) + \sqrt{2}(t_2 - t_3) + \frac{t_3}{v_W} = t_1 + (\sqrt{2}-1) t_2 + \left(\frac{1}{v_W} - \sqrt{2}\right) t_3 = g_{v_W}(T) \le 1. \quad \square$$

**Corollary 3B ($|W_3\rangle$ Marginal $\tau_3$ and Its Bell-Diagonal Symmetrization $\bar{\tau}_3$).** The symmetric $|W_3\rangle$ marginal $\tau_3 = \frac{2}{3}|\Psi^+\rangle\langle\Psi^+| + \frac{1}{3}|00\rangle\langle 00|$ has correlation singular values $(t_1, t_2, t_3) = (\frac{2}{3}, \frac{2}{3}, \frac{1}{3})$. With $v_W = \frac{11}{16}$,
$$g_{11/16}(\tau_3) = \frac{2}{3} + (\sqrt{2}-1)\frac{2}{3} + \left(\frac{16}{11} - \sqrt{2}\right)\frac{1}{3} = \frac{16}{33} + \frac{\sqrt{2}}{3} \approx 0.956253 < 1$$
(exact rational certificate: $\frac{16}{33} + \frac{\sqrt{2}}{3} < 1 \iff \sqrt{2} < \frac{17}{11} \iff 2 < \frac{289}{121}$; even with the purely analytic $v_W = 0.6829$, $g_{0.6829}(\tau_3) \approx 0.959519 < 1$). Consequently:
1. $\tau_3$ violates **no** $m\times n$ correlation Bell inequality of any size ($m, n \ge 2$); and
2. its spin-flip Bell-diagonal symmetrization $\bar{\tau}_3 := \frac{1}{2}\big(\tau_3 + (\sigma_y\otimes\sigma_y)\tau_3^*(\sigma_y\otimes\sigma_y)\big)$ (which has $a = b = 0$ and the exact same $T$) is a convex mixture of symmetric LHV states (since each $E_k$ corresponds to a Bell-diagonal all-projective LHV model with zero marginals) and thus admits an **exact all-projective LHV model**.

*(Monte Carlo note from `verify_all.py`: among $10,000$ Haar-random three-qubit pure states, $92.79\%$ have their canonical weakest edge $e^*$ strictly inside $\mathcal{P}(\frac{11}{16})$.)*

**Proposition 3C (Spherical-Integral Grothendieck Upper Bound).** For every $T \in \mathbb{R}^{3\times 3}$,
$$\|T\|_{\mathrm{Groth}} \le g_{\mathrm{NV}}(T) := \frac{1}{2\pi}\int_{S^2} \|T u\|_2\, d\Omega(u) = 2\,\mathbb{E}_{u\sim \mathrm{Unif}(S^2)}[\|T u\|_2].$$

*Proof.* If $T = 0$ the claim is trivial. Otherwise let $g := g_{\mathrm{NV}}(T) = g_{\mathrm{NV}}(T^T) > 0$ (equality follows from $O(3)$-invariance of the uniform measure on $S^2$ and the singular value decomposition of $T$). Define a probability density on $S^2$ by $d\mu(\lambda) := \frac{\|T^T \lambda\|_2}{2\pi g}\, d\Omega(\lambda)$ ($\int_{S^2} d\mu(\lambda) = 1$). Given shared hidden variable $\lambda \sim \mu$, let Alice output deterministically $A(u, \lambda) = \operatorname{sgn}(u\cdot\lambda) \in \{\pm 1\}$ and Bob output a locally randomized $\pm 1$ bit with conditional mean $B(v, \lambda) = v \cdot \frac{T^T\lambda}{\|T^T\lambda\|_2} \in [-1, 1]$. Using the elementary spherical identity $\int_{S^2} \operatorname{sgn}(u\cdot\lambda)\,\lambda\, d\Omega(\lambda) = 2\pi u$, the denominator $\|T^T\lambda\|_2$ cancels identically:
$$\mathbb{E}_{\lambda\sim\mu}[A(u,\lambda) B(v,\lambda)] = \frac{1}{2\pi g}\int_{S^2} \operatorname{sgn}(u\cdot\lambda)\, (v\cdot T^T\lambda)\, d\Omega(\lambda) = \frac{1}{2\pi g}\,(T v)\cdot\left(\int_{S^2} \operatorname{sgn}(u\cdot\lambda)\,\lambda\, d\Omega(\lambda)\right) = \frac{u^T T v}{g}.$$
Since every local correlation matrix $\mathbb{E}_\lambda[A(u_i,\lambda)B(v_j,\lambda)]$ has Grothendieck norm at most $1$, we obtain $\|T/g\|_{\mathrm{Groth}} \le 1$, i.e., $\|T\|_{\mathrm{Groth}} \le g_{\mathrm{NV}}(T)$. $\square$

**Theorem 3D (Rank-$2$ Kernel Product-State Obstruction to Finite-Polyhedron Shrinking).** Every rank-$2$ two-qubit density matrix $\rho \in \mathcal{D}(\mathbb{C}^2 \otimes \mathbb{C}^2)$ possesses at least one unit product state $|\phi_A\rangle\otimes|\phi_B\rangle \in \ker(\rho)$. Consequently, standard finite-polyhedron shrinking channels (Hirsch et al. arXiv:1512.00262, Lemma 3) of the form $\Lambda_\eta(\sigma) = \eta\sigma + (1-\eta)\xi_A\otimes\sigma_B$ ($\eta < 1$) cannot lift a finite-measurement LHV model to an all-projective LHV model on $\rho$ whenever $\langle\phi_A|\xi_A|\phi_A\rangle > 0$ (in particular for isotropic noise $\xi_A = I_2/2$), because $\Lambda_\eta^{-1}(\rho)$ is strictly indefinite for every $\eta < 1$. On the $|W_3\rangle$ marginal $\tau_3$, even the pure-state bias $\xi_A = |0\rangle\langle 0|$ satisfying $\langle 1|\xi_A|1\rangle = 0$ yields strictly negative determinant $-\frac{1-\eta}{9\eta^2} < 0$ on the $\{|01\rangle, |10\rangle\}$ block of $\Lambda_\eta^{-1}(\tau_3)$ for every $\eta < 1$.

*Proof.* Because $\operatorname{rank}(\rho) = 2$, its kernel $\ker(\rho) \subset \mathbb{C}^2 \otimes \mathbb{C}^2$ is a $2$-dimensional subspace, which contains a unit product ket $|\phi_A\rangle\otimes|\phi_B\rangle$ by the quadratic determinant argument already used in Theorem 1 (Case 2c). Let $\sigma = \Lambda_\eta^{-1}(\rho) = \frac{1}{\eta}\big(\rho - (1-\eta)\xi_A\otimes\rho_B\big)$ (using $\operatorname{Tr}_A\Lambda_\eta(\sigma) = \sigma_B = \rho_B$). Evaluating on $|\phi_A\rangle\otimes|\phi_B\rangle \in \ker(\rho)$ gives
$$\langle\phi_A\phi_B|\sigma|\phi_A\phi_B\rangle = -\frac{1-\eta}{\eta}\,\langle\phi_A|\xi_A|\phi_A\rangle\,\langle\phi_B|\rho_B|\phi_B\rangle.$$
If $\langle\phi_A|\xi_A|\phi_A\rangle > 0$ and $\rho_B$ has full rank (which holds for every entangled rank-$2$ state; if $\rho_B$ had rank $1$ then $\rho$ would be a product state), this expectation is strictly negative for all $\eta < 1$. For $\tau_3 = \frac{2}{3}|\Psi^+\rangle\langle\Psi^+| + \frac{1}{3}|00\rangle\langle 00|$ with $\tau_{3,B} = \frac{2}{3}|0\rangle\langle 0| + \frac{1}{3}|1\rangle\langle 1|$ and pure bias $\xi_A = |0\rangle\langle 0|$, the $\{|01\rangle, |10\rangle\}$ principal submatrix of $\sigma = \frac{1}{\eta}(\tau_3 - (1-\eta)|0\rangle\langle 0|\otimes\tau_{3,B})$ is
$$\sigma_{\{|01\rangle, |10\rangle\}} = \begin{pmatrix} \frac{1}{3} & \frac{1}{3\eta} \\ \frac{1}{3\eta} & \frac{1}{3\eta} \end{pmatrix}, \qquad \det\big(\sigma_{\{|01\rangle, |10\rangle\}}\big) = \frac{1}{9\eta} - \frac{1}{9\eta^2} = -\frac{1-\eta}{9\eta^2} < 0 \qquad (\forall\,\eta \in (0, 1)).$$
Thus $\sigma \not\succeq 0$ for every $\eta < 1$. $\square$

---

## 5. Verification Summary

The standalone deterministic verification script `verify_all.py` independently verifies every theorem, identity, and certificate with zero errors (see `verification_output.txt`):
1. **Theorem 1:** Purity identity $\|T_{AB}\|_F^2 = 1 + 2\|c\|_2^2 - \|a\|_2^2 - \|b\|_2^2$ verified across $10,000$ Haar-random three-qubit pure states (`max_err = 1.998e-15`); explicit IVT two-sided $2$-symmetric extensions constructed and verified on $200$ Haar-random states ($400$ sides, `max_sym_err = 1.803e-15`, `max_marg_err = 9.992e-16`); sharpness on $\tau_3$ verified ($2\sqrt{3} < 4$).
2. **Lemma 2.1 & Controls:** Minkowski Positivity Lemma verified on $10,000$ random two-qubit states across ranks $1$–$4$; exact deterministic local bound $= 0$ verified over all $128$ strategies for $I_{4322}^1, I_{4322}^2, I_{4322}^3$; exact correlator expansions checked against Born probabilities (`max_err = 6.661e-16`); positive quantum controls verified on $|\Phi^+\rangle$ including exact Tsirelson saturation $Q(I_{4322}^3) = \frac{\sqrt{15}-3}{2} = 0.4364916731$.
3. **Theorem 2A ($I_{4322}^3 \le 0$):** Exact `Fraction` verification of Region 1 SOS identities (`residual = 0/1`); **exact arbitrary-precision integer Bernstein certification** of all six polynomials (`SW`, `RW2`, `P` on Subregions 2A and 2B) with `min(B_int) = 0 >= 0` at **depth $0$ (1 box, zero subdivisions)** and exact `Fraction` identity residual `0/1`; plus $5,000$-state stress test in both `AB` and `BA` orientations.
4. **Theorem 2B:** Exact `Fraction` check of $4 - \frac{(3-t)(3+t)^2}{8} = \frac{(t-1)^2(t+5)}{8} \ge 0$ and $20,000$-trial stress test of Lemma 2.3; $5,000$-state stress tests of centered $I_{4322}^1$ ($c \le \frac{1}{2}$) and $I_{4322}^2$ ($d \le \frac{1}{3}$).
5. **Theorem 3:** Exact rational certificate $g_{11/16}(\tau_3) = \frac{16}{33} + \frac{\sqrt{2}}{3} < 1 \iff 2 < (\frac{17}{11})^2 = \frac{289}{121}$; $10,000$-state Haar estimate showing $92.79\%$ of three-qubit pure states have canonical edge $e^*$ inside $\mathcal{P}(\frac{11}{16})$; quadrature check of $g_{\mathrm{NV}}$; exact verification of the rank-$2$ shrinking barrier on $\tau_3$.

---

## References

1. Physics Commons Problem `PC-090321` (`#3036`), https://github.com/OpenRSI-Foundation/physics-commons/issues/3036
2. Prior accepted solution `#3170` (*No three-qubit Bell transitivity with three binary settings per side; pure-state reduction for arbitrary POVMs*), https://github.com/OpenRSI-Foundation/physics-commons/issues/3170
3. Barbara M. Terhal, Andrew C. Doherty, and David Schwab, *"Local Hidden Variable Theories for Quantum States"*, https://arxiv.org/abs/quant-ph/0210053
4. Daniel Collins and Nicolas Gisin, *"A Relevant Two Qubit Bell Inequality Inequivalent to the CHSH Inequality"*, https://arxiv.org/abs/quant-ph/0306129
5. Antonio Acín, Nicolas Gisin, and Benjamin Toner, *"Grothendieck's constant and local models for noisy entangled quantum states"*, https://arxiv.org/abs/quant-ph/0606138
6. Nicolas Brunner and Nicolas Gisin, *"Partial list of bipartite Bell inequalities with four binary settings"*, https://arxiv.org/abs/0711.3362
7. Geir Ove Myhr and Norbert Lütkenhaus, *"Spectrum conditions for symmetric extendible states"*, https://arxiv.org/abs/0812.3667
8. T. Vértesi and E. Bene, *"A two-qubit Bell inequality for which POVM measurements are relevant"*, https://arxiv.org/abs/1007.2578
9. Gilles Pisier, *"Grothendieck's Theorem, past and present"*, https://arxiv.org/abs/1101.4195
10. Jianxin Chen, Zhengfeng Ji, David Kribs, Norbert Lütkenhaus, and Bei Zeng, *"Symmetric Extension of Two-Qubit States"*, https://arxiv.org/abs/1310.3530
11. Flavien Hirsch, Marco Túlio Quintino, Tamás Vértesi, Matthew F. Pusey, and Nicolas Brunner, *"Algorithmic construction of local hidden variable models for entangled quantum states"*, https://arxiv.org/abs/1512.00262
12. H. Chau Nguyen and Thanh Vu, *"Necessary and sufficient condition for steerability of two-qubit states by the geometry of steering outcomes"*, https://arxiv.org/abs/1604.03815
13. Flavien Hirsch, Marco Túlio Quintino, Tamás Vértesi, Miguel Navascués, and Nicolas Brunner, *"Better local hidden variable models for two-qubit Werner states and an upper bound on the Grothendieck constant $K_G(3)$"*, https://arxiv.org/abs/1609.06114
14. E. Zambrini Cruzeiro and N. Gisin, *"Complete list of Bell inequalities with four binary settings"*, https://arxiv.org/abs/1811.11820
15. Sébastien Designolle, Gabriele Iommazzo, Mathieu Besançon, Sebastian Knebel, Patrick Gelß, and Sebastian Pokutta, *"Improved local models and new Bell inequalities via Frank-Wolfe algorithms"*, https://arxiv.org/abs/2302.04721
