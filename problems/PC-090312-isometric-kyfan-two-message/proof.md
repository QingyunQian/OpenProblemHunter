# Anisotropic Isometric Frames and Ky Fan Spectral-Gap Elimination Cut the Two-Message LOCC Dimension Threshold for Three Maximally Entangled States to 75

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))  
**Problem:** [PC-90312](https://openrsi-foundation.github.io/openrsi-physics/#commons/p/PC-90312) (GitHub issue [#2889](https://github.com/OpenRSI-Foundation/physics-commons/issues/2889))  
**Prior submissions built on:** [#5192](https://github.com/OpenRSI-Foundation/physics-commons/issues/5192) ($d \ge 88$), [#3997](https://github.com/OpenRSI-Foundation/physics-commons/issues/3997) ($d \ge 104$), and [#3127](https://github.com/OpenRSI-Foundation/physics-commons/issues/3127) ($d \ge 140$).

---

## 1. Main Theorem and Scope

Let $\{|\psi_1\rangle, |\psi_2\rangle, |\psi_3\rangle\} \subset \mathbb{C}^d \otimes \mathbb{C}^d$ be three mutually orthogonal maximally entangled pure states, written as $|\psi_i\rangle = (I_d \otimes U_i)|\Phi_d\rangle$ where $|\Phi_d\rangle = d^{-1/2}\sum_{k=0}^{d-1}|k\rangle \otimes |k\rangle$ and $U_1, U_2, U_3 \in \mathrm{U}(d)$ satisfy $\operatorname{tr}(U_i^* U_j) = d\,\delta_{ij}$. Let $m \in \{1, \dots, 6\}$ be the real dimension of the subspace spanned by the six Hermitian matrices
$$\frac{U_i^* U_k + U_k^* U_i}{2}, \qquad \frac{U_i^* U_k - U_k^* U_i}{2\mathrm{i}} \qquad (1 \le i < k \le 3).$$

**Theorem 1 (Improved Two-Message LOCC Thresholds with Exact Isometric Branches).** *Every orthogonal maximally entangled triple in $\mathbb{C}^d \otimes \mathbb{C}^d$ is perfectly distinguishable on a single copy by an exact finite two-message ($A \to B \to A$) LOCC protocol—without auxiliary shared entanglement, with Alice's initial measurement consisting of at most $d^2$ scaled partial-isometry Kraus operators $K_a = \sqrt{d p_a / r}\, X_a^{\mathsf{T}}$ ($X_a \in \mathrm{St}(d, r)$, $X_a^* X_a = I_r$)—whenever $d$ satisfies the corresponding bound below:*

| Relative Hermitian span | Rank $r$ | #3127 | #3997 | #5192 | **This work** | Drop vs. #5192 |
|---|---:|---:|---:|---:|---:|---:|
| **All triples ($m \le 6$)** | 4 | 140 | 104 | 88 | **$d \ge 75$** | **$-13$** |
| **$m \le 5$** | 4 | 135 | 100 | 86 | **$d \ge 73$** | **$-13$** |
| **$m \le 4$** | 3 | 74 | 54 | 46 | **$d \ge 44$** | **$-2$** |
| **$m \le 3$** | 3 | 70 | 50 | 44 | **$d \ge 42$** | **$-2$** |

*Scope note.* This is a partial-range improvement tightening the universal two-message cutoff from $d \ge 88$ (#5192) to $d \ge 75$ (and all three restricted-span cutoffs to $73, 44, 42$). The remaining intermediate finite gap $5 \le d \le 74$ (and two-message tightness at $d = 4$) remains open.

### Overview of the Four New Ingredients

Previous stationary-Gram arguments (#3127, #3997, #5192) minimized the isotropic Frobenius energy $\frac{1}{3}\|Z_X - I_{3r}\|_F^2 + l\sum_{j=1}^p \ell_j(X)^2$, which leaves the diagonal block $G = X^* X$ distorted away from scalarity ($b = r/(3r-2) = 2/5$ at $r = 4$) and bounds the tangent replacement cost $q(D)$ independently of the dual witness $Y$ separating $Z_X$ from the pair-supported Gram cone $\mathcal{K}_{\mathrm{pair}}(r)$. We introduce four self-contained refinements:

1. **Grassmannian Balanced-Isometry Existence (Lemma 1):** A six-line second-variation proof on $\mathrm{Gr}(r, d)$ shows that whenever $p < 2r$ and $d \ge r(1 + \lfloor p/2 \rfloor)$, there exists an exact isometry $X_0 \in \mathrm{St}(d, r)$ satisfying all $p$ traceless constraints $\operatorname{tr}(B_j X_0 X_0^*) = 0$.
2. **Anisotropic Penalized Frame Energy $\Phi_{\alpha, l}$ and Isometric Limit ($\alpha \to \infty$):** Weighting the diagonal isometry defect by $\alpha > 2r$ yields uniform energy bounds $\Phi_{\alpha, l}(X_{\alpha, l}) \le 2r < \alpha$, automatically forcing full rank $r$ and driving $X_\alpha^* X_\alpha \to I_r$ as $\alpha \to \infty$.
3. **Ky Fan Spectral-Gap Elimination (Lemma 2):** Evaluating the second-variation trace on the bottom-$k$ eigenbundle $\mathcal{V}_k$ of $H_{\alpha, l, y}$ for $k \in \{1, r-1, r\}$ eliminates the $O(\alpha)$ spectral spread terms $e_{1,\alpha} = \alpha(\frac{t_\alpha}{r} - \lambda_{\min}(G_\alpha))$ and $e_{r-1,\alpha} = \alpha(\lambda_{\max}(G_\alpha) - \frac{t_\alpha}{r})$ *identically at every finite $\alpha > 2r$* before passing to $\alpha \to \infty$, producing the exact closed-form isometric master inequality
   $$d\, c^2 \le 2r^2 + \frac{p(d-r)}{2(d-r)-p}\big(1 + M_{\mathrm{off}}(Z)\big).$$
4. **Joint $(Y, Y_0)$ Separation Coupling, Exterior-Square $(Q, \Gamma)$ Refinement, and Golden Weighted AM–GM Bound (Lemmas 3–5):** Rather than bounding $M_{\mathrm{off}}(Z)$ and the $\mathcal{K}_{\mathrm{pair}}(r)$-separation witness $Y \in \mathcal{K}_{\mathrm{pair}}(r)^*$ separately, we bound their mutual inner product $|\langle -Y_{\mathrm{off}}, (Y_0)_{\mathrm{off}}\rangle|$ using the exact weights $w_i = (4 - 3 t_i)/(6 t_i + 1)$ (satisfying $w_i t_i = \frac{1}{3} - \frac{(3t_i-1)^2}{3(6t_i+1)} \le \frac{1}{3}$) and Weyl's inequality on the $3r \times 3r$ Gram-like block matrix $(\widetilde{A}_i^{1/2}\widetilde{A}_j^{1/2})$. Combined with exact closed-form maximization over $c^2$, this reduces each cutoff to a two-variable elementary bound on $[0, 1/6] \times [0, 1/\sqrt{3}]$, rigorously certified by outward-rounded interval arithmetic (`mpmath.iv`, 30-digit precision) in `verify.py`.

---

## 2. Preliminaries and Balanced-Isometry Existence

Fix $r \in \{3, 4\}$ and an arbitrary traceless Hermitian separator $H \in \mathbb{C}^{d \times d}$. Let $B_1, \dots, B_p$ ($p \le m + 1 < 2r$) be a real-orthonormal basis (under $\operatorname{tr}(AB)$) of the real span of $H$ and the six Hermitian parts of $U_i^* U_k$ ($i < k$). Every $B_j$ is Hermitian and traceless.

For $X \in \mathbb{C}^{d \times r}$, define
$$W_X := [U_1 X,\ U_2 X,\ U_3 X] \in \mathbb{C}^{d \times 3r}, \qquad Z_X := W_X^* W_X \in \mathrm{PSD}_{3r}, \qquad P_X := W_X W_X^*,$$
and $\ell_j(X) := \operatorname{tr}(B_j X X^*) \in \mathbb{R}$ ($j = 1, \dots, p$). Denote the $r \times r$ blocks of $Z_X$ by $G := X^* X = (Z_X)_{ii}$ and $C_{ij} := X^* U_i^* U_j X = (Z_X)_{ij}$ ($i \ne j$). When $\ell_1(X) = \dots = \ell_p(X) = 0$, every off-diagonal block $C_{ij}$ is traceless ($\operatorname{tr} C_{ij} = 0$) and $\operatorname{tr}(H X X^*) = 0$.

Let $\mathcal{L} \subset \mathrm{Herm}_{3r}$ be the real subspace of $3 \times 3$ block matrices with equal diagonal $r \times r$ blocks and traceless off-diagonal blocks. Let $\mathcal{K}_{\mathrm{pair}}(r) \subset \mathrm{PSD}_{3r}$ be the closed convex cone of sums of positive semidefinite matrices supported on block pairs $\{1, 2\}, \{1, 3\}, \{2, 3\}$ (as in #3127, §2). Its dual cone is
$$\mathcal{K}_{\mathrm{pair}}(r)^* = \left\{ Y = (Y_{ij})_{i,j=1}^3 \in \mathrm{Herm}_{3r} : \begin{pmatrix} Y_{ii} & Y_{ij} \\ Y_{ij}^* & Y_{jj} \end{pmatrix} \succeq 0 \text{ for all } 1 \le i < j \le 3 \right\}.$$

**Lemma 1 (Grassmannian Balanced-Isometry Existence).** *Let $B_1, \dots, B_p$ be traceless Hermitian $d \times d$ matrices with $p < 2r$ and $d \ge r(1 + \lfloor p/2 \rfloor)$. Then there exists an isometry $X_0 \in \mathrm{St}(d, r)$ ($X_0^* X_0 = I_r$) such that $\operatorname{tr}(B_j X_0 X_0^*) = 0$ for all $j = 1, \dots, p$.*

*Proof.* Minimize the smooth function
$$F(P) := \frac{1}{2}\sum_{j=1}^p \big(\operatorname{tr}(B_j P)\big)^2$$
over the compact Grassmannian $\mathrm{Gr}(r, d) = \{P \in \mathrm{Herm}_d : P^2 = P,\ \operatorname{tr}(P) = r\}$. Let $P$ be a global minimizer, set $c_j := \operatorname{tr}(B_j P)$, and define the traceless Hermitian matrix $H := \sum_{j=1}^p c_j B_j$. Assume for contradiction that $F(P) > 0$; then $\operatorname{tr}(H P) = \sum_j c_j^2 = 2 F(P) > 0$.

For any skew-Hermitian $A \in \mathfrak{u}(d)$, the smooth curve $P(t) = e^{tA} P e^{-tA}$ in $\mathrm{Gr}(r, d)$ satisfies
$$0 = \left.\frac{d}{dt}\right|_{t=0} F(P(t)) = \sum_{j=1}^p c_j \operatorname{tr}(B_j [A, P]) = \operatorname{tr}([P, H] A).$$
Hence $[P, H] = 0$. Write $P_\perp := I_d - P$, $H_P := P H P$, and $H_\perp := P_\perp H P_\perp$. Diagonalize $H$ compatibly with $P$: let $\mu_1 \le \dots \le \mu_r$ be its eigenvalues on $\operatorname{ran}(P)$ (with orthonormal eigenvectors $u_1, \dots, u_r$) and $\nu_1 \le \dots \le \nu_{d-r}$ its eigenvalues on $\operatorname{ran}(P)^\perp$ (with orthonormal eigenvectors $w_1, \dots, w_{d-r}$). Since $\sum_{a=1}^r \mu_a = 2F(P) > 0$ and $\sum_{b=1}^{d-r} \nu_b = \operatorname{tr}(H) - 2F(P) = -2F(P) < 0$, we have $\mu_r > 0$ and $\nu_1 < 0$.

For any off-diagonal operator $K \in \mathbb{C}^{d \times d}$ satisfying $K = P_\perp K P$, set $A := K - K^* \in \mathfrak{u}(d)$. Using $K P = K$, $P K = 0$, and $K^2 = 0$, direct expansion gives $[A, P] = K + K^*$ and $[A, [A, P]] = 2(K K^* - K^* K)$, so
$$P(t) = P + t(K + K^*) + t^2(K K^* - K^* K) + O(t^3).$$
On the real tangent subspace $\mathcal{T}_{\mathrm{Gr}} := \{K = P_\perp K P : \Re\operatorname{tr}(B_j K) = 0\ \forall j = 1, \dots, p\}$ (of real codimension at most $p$), the first-order terms $\dot{\operatorname{tr}}(B_j P)(0) = 2\Re\operatorname{tr}(B_j K)$ vanish identically, so global minimality gives
$$0 \le \frac{1}{2}\left.\frac{d^2}{dt^2}\right|_{t=0} F(P(t)) = \operatorname{tr}(H_\perp K K^*) - \operatorname{tr}(H_P K^* K) =: Q_{\mathrm{Gr}}(K) \qquad (\forall K \in \mathcal{T}_{\mathrm{Gr}}).$$

We extract two consequences:
- Since $\dim_{\mathbb{R}}\operatorname{ran}(P) = 2r > p$, there exists a unit vector $v \in \operatorname{ran}(P)$ solving the $p$ homogeneous real linear equations $\Re(v^* B_j w_1) = 0$ ($j = 1, \dots, p$). Then $K = w_1 v^* \in \mathcal{T}_{\mathrm{Gr}}$, so $0 \le Q_{\mathrm{Gr}}(w_1 v^*) = \nu_1 - v^* H_P v \le \nu_1 - \mu_1$, yielding $\mu_1 \le \nu_1 < 0$.
- Put $k_- := |\{b \in \{1, \dots, d-r\} : \nu_b < \mu_r\}|$. Since $\nu_1 < 0 < \mu_r$, we have $k_- \ge 1$. On the $2k_-$-dimensional real subspace $\{(\sum_{b=1}^{k_-} \beta_b w_b) u_r^* : \beta_b \in \mathbb{C}\}$, every nonzero $K$ satisfies $Q_{\mathrm{Gr}}(K) = \sum_{b=1}^{k_-} |\beta_b|^2 (\nu_b - \mu_r) < 0$. Since $Q_{\mathrm{Gr}} \succeq 0$ on $\mathcal{T}_{\mathrm{Gr}}$ of codimension at most $p$, necessarily $2k_- \le p$, i.e., $k_- \le \lfloor p/2 \rfloor$.

Summing the eigenvalues of $H_\perp$ and combining with $\mu_1 \le \nu_1$ gives
$$0 > \sum_{b=1}^{d-r} \nu_b \ge k_- \nu_1 + (d - r - k_-)\mu_r \implies \nu_1 < -\frac{d - r - k_-}{k_-}\mu_r,$$
and therefore
$$0 < \sum_{a=1}^r \mu_a \le \mu_1 + (r - 1)\mu_r \le \nu_1 + (r - 1)\mu_r < \frac{r(k_- + 1) - d}{k_-}\mu_r \le 0,$$
using $d \ge r(1 + \lfloor p/2 \rfloor) \ge r(k_- + 1)$ and $\mu_r > 0$. This contradiction proves $F(P) = 0$. Any $X_0 \in \mathbb{C}^{d \times r}$ with $X_0 X_0^* = P$ satisfies $X_0^* X_0 = I_r$ and $\operatorname{tr}(B_j X_0 X_0^*) = 0$ for all $j = 1, \dots, p$. $\square$

---

## 3. Anisotropic Frame Energy and Ky Fan Spectral-Gap Elimination

Assume $p < 2r$, $d \ge r(1 + \lfloor p/2 \rfloor)$, and $d > r + p$ (all satisfied by the four rows of Theorem 1). For any real parameter $\alpha > 2r$ and integer penalty $l \ge 1$, define the anisotropic penalized frame energy on $\mathbb{C}^{d \times r}$:
$$\Phi_{\alpha, l}(X) := \alpha \|X^* X - I_r\|_F^2 + \frac{1}{3}\sum_{i \ne j} \|X^* U_i^* U_j X\|_F^2 + l\sum_{j=1}^p \ell_j(X)^2 = (\alpha - 1)\|X^* X - I_r\|_F^2 + \frac{1}{3}\|Z_X - I_{3r}\|_F^2 + l\sum_{j=1}^p \ell_j(X)^2.$$

Since $\Phi_{\alpha, l}(X) \ge \alpha(\|X\|_F^2/\sqrt{r} - \sqrt{r})^2$ is coercive, it attains a global minimum at some $X_{\alpha, l} \in \mathbb{C}^{d \times r}$.

**Uniform energy bound and full rank.** Comparing with the balanced isometry $X_0 \in \mathrm{St}(d, r)$ from Lemma 1 (for which $X_0^* X_0 = I_r$, $\ell_j(X_0) = 0$, and $\|X_0^* U_i^* U_j X_0\|_F^2 \le \|X_0^*\|_F^2 \|U_i^* U_j X_0\|_{\mathrm{op}}^2 \le r$) gives
$$\Phi_{\alpha, l}(X_{\alpha, l}) \le \Phi_{\alpha, l}(X_0) = \frac{1}{3}\sum_{i \ne j} \|X_0^* U_i^* U_j X_0\|_F^2 \le 2r.$$
In particular, $\alpha \|G_{\alpha, l} - I_r\|_F^2 \le 2r$, so
$$\|G_{\alpha, l} - I_r\|_F \le \sqrt{\frac{2r}{\alpha}} < 1, \qquad \lambda_{\min}(G_{\alpha, l}) \ge 1 - \sqrt{\frac{2r}{\alpha}} > 0.$$
Hence $X_{\alpha, l}$ automatically has full rank $r$ for every $\alpha > 2r$ and $l \ge 1$.

**First variation and scaling identity.** Write $X = X_{\alpha, l}$, $G = X^* X$, $t = \operatorname{tr}(G) = \|X\|_F^2$, $c^2 = \frac{1}{3}\sum_{i \ne j}\|C_{ij}\|_F^2$. Differentiating $\Phi_{\alpha, l}$ yields $\nabla \Phi_{\alpha, l}(X) = 4 M_{\alpha, l} X = 0$, where
$$M_{\alpha, l} := -\alpha I_d + (\alpha - 1) X X^* + \frac{1}{3}\sum_{i=1}^3 U_i^* P_X U_i + l\sum_{j=1}^p \ell_j(X) B_j.$$
Taking the trace (using $\operatorname{tr}(P_X) = 3t$ and $\operatorname{tr}(B_j) = 0$) gives
$$\operatorname{tr}(M_{\alpha, l}) = (\alpha + 2) t - \alpha d.$$
Since $M_{\alpha, l} X = 0$, the Hermitian matrix $M_{\alpha, l}$ vanishes on $\operatorname{ran}(X)$, so for every orthonormal basis $\{y_1, \dots, y_{d-r}\}$ of $\operatorname{ran}(X)^\perp$,
$$\sum_{j=1}^{d-r} y_j^* M_{\alpha, l} y_j = \operatorname{tr}(M_{\alpha, l}) = (\alpha + 2) t - \alpha d.$$
Furthermore, $0 = \Re\operatorname{tr}(X^* M_{\alpha, l} X) = -\alpha t + \alpha\|G\|_F^2 + c^2 + l\sum_j \ell_j^2$, so
$$s_{\alpha, l} := \Phi_{\alpha, l}(X_{\alpha, l}) = \alpha(\|G\|_F^2 - 2t + r) + c^2 + l\sum_j \ell_j^2 = \alpha(r - t) \in [0, 2r],$$
and clearly $c^2 \le s_{\alpha, l}$ and $r - t = s_{\alpha, l}/\alpha \le 2r/\alpha$.

**Second variation on $\operatorname{ran}(X)^\perp$.** Consider directions $D \in \mathbb{C}^{d \times r}$ with columns in $\operatorname{ran}(X)^\perp$ (so $X^* D = 0$). Then $(X + \varepsilon D)^*(X + \varepsilon D) - I_r = (G - I_r) + \varepsilon^2 D^* D$, so the coefficient of $\varepsilon^2$ in $(\alpha - 1)\|(X+\varepsilon D)^*(X+\varepsilon D) - I_r\|_F^2$ is $2(\alpha - 1)\operatorname{tr}((G - I_r) D^* D)$. Combining with the standard second variation of $\frac{1}{3}\|Z_X - I_{3r}\|_F^2 + l\sum_j \ell_j^2$ (as in #3127, §3 and #5192), dividing $\frac{d^2}{d\varepsilon^2}\Phi_{\alpha, l}(X + \varepsilon D)|_{\varepsilon=0}$ by $4$ gives the real quadratic form
$$Q_{\alpha, l}(D) := \operatorname{tr}(M_{\alpha, l} D D^*) + (\alpha - 1)\operatorname{tr}(G D^* D) + q_1(D), \qquad q_1(D) := \frac{1}{6}\|W_X W_D^* + W_D W_X^*\|_F^2,$$
which satisfies $Q_{\alpha, l}(D) \ge 0$ for all $D \in \mathcal{T} := \{D : \Re\operatorname{tr}(D^* B_j X) = 0\ \forall j = 1, \dots, p\}$ with $X^* D = 0$. (Note that the term $-(\alpha - 1)\|D\|_F^2$ from $\operatorname{tr}((G-I_r)D^*D)$ is already contained in $-\alpha I_d$ inside $M_{\alpha, l}$, while $\operatorname{tr}(X X^* D D^*) = \|X^* D\|_F^2 = 0$.)

For any unit vector $y \in \operatorname{ran}(X)^\perp$, set $g_{ij}(y) := y^* U_i^* U_j y$ and define the $r \times r$ Hermitian matrix
$$H_{\alpha, l, y} := \alpha G + \frac{1}{3}\sum_{i \ne j} \overline{g_{ij}(y)}\, C_{ij}.$$
For any unit vector $v \in \mathbb{C}^r$ and $D = y v^*$:
1. **Phase average (all $v \in \mathbb{C}^r$):** In $q_1(D) = \frac{1}{3}\operatorname{tr}(Z_X Z_D) + \frac{1}{3}\Re\operatorname{tr}((W_X W_D^*)^2)$, replacing $D \mapsto \mathrm{i} D$ leaves $\operatorname{tr}(Z_X Z_D) = 3 v^* H_{1, l, y} v$ unchanged and flips the sign of $\Re\operatorname{tr}((W_X W_D^*)^2)$. Hence
   $$\frac{1}{2}\big(Q_{\alpha, l}(y v^*) + Q_{\alpha, l}(\mathrm{i} y v^*)\big) = y^* M_{\alpha, l} y + v^* H_{\alpha, l, y} v.$$
2. **Skew-compressed tangent replacement (as in #5192):** Since $p < 2r$, for every unit $y \perp \operatorname{ran}(X)$ there exists a unit $v \in \mathbb{C}^r$ with $D = y v^* \in \mathcal{T}$. The $3 \times 3$ matrix $C^{\mathrm{sk}}_{ik} := y^* U_i^* U_k X v$ has zero diagonal (as $y \perp \operatorname{ran}(X)$) and satisfies $C^{\mathrm{sk}}_{ik} + \overline{C^{\mathrm{sk}}_{ki}} = 0$ (by testing the real and imaginary Hermitian parts of $U_i^* U_k$ in $\operatorname{span}\{B_j\}$), so $(C^{\mathrm{sk}})^* = -C^{\mathrm{sk}}$ and $\Re\operatorname{tr}((C^{\mathrm{sk}})^2) = -\|C^{\mathrm{sk}}\|_F^2 \le 0$. Thus $q_1(y v^*) = \langle Z_X, Z_D/3 \rangle - \|C^{\mathrm{sk}}\|_F^2/3 \le v^* H_{1, l, y} v$, whence
   $$0 \le Q_{\alpha, l}(y v^*) \le y^* M_{\alpha, l} y + v^* H_{\alpha, l, y} v \implies y^* M_{\alpha, l} y \ge -\max_{\|y\|=1,\,\|v\|=1} v^* H_{\alpha, l, y} v.$$

**Lemma 2 (Ky Fan Spectral-Gap Elimination and Isometric Master Inequality).** *Let $r \in \{3, 4\}$, $p < 2r$, $d \ge r(1 + \lfloor p/2 \rfloor)$, and $d > r + p$. Then there exists an exact balanced isometry $X \in \mathrm{St}(d, r)$ ($X^* X = I_r$, $\ell_1(X) = \dots = \ell_p(X) = 0$) whose Gram matrix $Z = Z_X = I_{3r} + Z_{\mathrm{off}} \in \mathcal{L} \cap \mathrm{PSD}_{3r}$ satisfies*
$$d\, c^2 \le 2 r^2 + \frac{p(d - r)}{2(d - r) - p}\,\big(1 + M_{\mathrm{off}}(Z)\big), \tag{1}$$
*where $c^2 := \frac{1}{3}\|Z_{\mathrm{off}}\|_F^2$ and*
$$M_{\mathrm{off}}(Z) := \max_{\|y\|=1,\,\|v\|=1} \frac{1}{3}\sum_{i \ne j} \overline{g_{ij}(y)}\, v^* C_{ij} v = \max_{\|y\|=1,\,\|v\|=1} \big\langle (Y_0(y, v))_{\mathrm{off}},\ Z_{\mathrm{off}} \big\rangle,$$
*with $Y_0(y, v) := \frac{1}{3} G_y \otimes v v^*$ and $(G_y)_{ij} := g_{ij}(y) = y^* U_i^* U_j y$.*

*Proof.* Fix $\alpha > 2r$ and $l \ge 1$, and write $X = X_{\alpha, l}$, $G = G_{\alpha, l}$, $t = t_{\alpha, l}$, $s = s_{\alpha, l}$. For any $r \times r$ Hermitian matrix $A$ with eigenvalues $\lambda_1(A) \le \dots \le \lambda_r(A)$ and any $k \in \{1, \dots, r\}$, define the $k$-th Ky Fan spectral gap
$$\delta_k(A) := \frac{k}{r}\operatorname{tr}(A) - \sum_{a=1}^k \lambda_a(A) \ge 0.$$
Note that $\delta_r(A) = 0$, $\delta_1(A) = \frac{\operatorname{tr}(A)}{r} - \lambda_{\min}(A)$, $\delta_{r-1}(A) = \lambda_{\max}(A) - \frac{\operatorname{tr}(A)}{r}$, and $A \mapsto \delta_k(A)$ is convex and positively homogeneous (hence subadditive: $\delta_k(A + B) \le \delta_k(A) + \delta_k(B)$). Moreover, for any Hermitian $B$ with eigenvalues $\beta_1 \le \dots \le \beta_r$ and $\bar\beta = \operatorname{tr}(B)/r$, Cauchy–Schwarz yields
$$\delta_k(B) = \sum_{a=1}^k (\bar\beta - \beta_a) = \sum_{a=1}^r \theta_a (\beta_a - \bar\beta) \le \|\theta\|_2 \|B - \bar\beta I_r\|_F \le \sqrt{\frac{k(r - k)}{r}}\,\|B\|_F,$$
where $\theta_a = -\frac{r-k}{r}$ for $a \le k$ and $\theta_a = \frac{k}{r}$ for $a > k$ (so $\|\theta\|_2^2 = \frac{k(r-k)}{r}$).

Let $\{y_1, \dots, y_{d-r}\}$ be an orthonormal basis of $\operatorname{ran}(X)^\perp$. For each $j$ and fixed $k \in \{1, \dots, r\}$, let $v_{j,1}, \dots, v_{j,k}$ be orthonormal eigenvectors of $H_{\alpha, l, y_j}$ for its $k$ smallest eigenvalues $\mu_1(y_j) \le \dots \le \mu_k(y_j)$. Define the $2k(d-r)$-dimensional real subspace
$$\mathcal{V}_k := \operatorname{span}_{\mathbb{R}}\big\{y_j v_{j,a}^*,\ \mathrm{i} y_j v_{j,a}^* : 1 \le j \le d-r,\ 1 \le a \le k\big\}.$$
Using the phase-average identity, the real trace of $Q_{\alpha, l}$ on $\mathcal{V}_k$ is
$$\begin{aligned}
\frac{1}{2}\operatorname{Tr}_{\mathbb{R}}(Q_{\alpha, l}|_{\mathcal{V}_k})
&= k\sum_{j=1}^{d-r} y_j^* M_{\alpha, l} y_j + \sum_{j=1}^{d-r}\sum_{a=1}^k \mu_a(y_j) \\
&= k\big((\alpha + 2) t - \alpha d\big) + \frac{k}{r}(d - r)\alpha t + \frac{k}{r}\sum_{j=1}^{d-r}\big(\operatorname{tr}(H_{\alpha, l, y_j}) - \alpha t\big) - \sum_{j=1}^{d-r} \delta_k(H_{\alpha, l, y_j}) \\
&= \frac{k}{r}(2 r t - d s) + \frac{k}{r}\sum_{j=1}^{d-r}\big(\operatorname{tr}(H_{\alpha, l, y_j}) - \alpha t\big) - \sum_{j=1}^{d-r} \delta_k(H_{\alpha, l, y_j}),
\end{aligned}$$
where we simplified $k((\alpha + 2)t - \alpha d) + \frac{k}{r}(d - r)\alpha t = k(2t - \alpha d(1 - t/r)) = \frac{k}{r}(2rt - ds)$.

On $\mathcal{V}_k \cap \mathcal{T}$, $Q_{\alpha, l} \succeq 0$. Completing an orthonormal basis of $\mathcal{V}_k \cap \mathcal{T}$ to $\mathcal{V}_k$ introduces at most $p$ unit lost directions $N_1, \dots, N_m \in \mathcal{V}_k$ ($m \le p$), each satisfying $X^* N_\beta = 0$ and $\|N_\beta\|_F = 1$. Since $\alpha > 1$ and $q_1(N_\beta) \ge 0$, spectral decomposition of $N_\beta N_\beta^*$ on $\operatorname{ran}(X)^\perp$ and the tangent replacement lower bound give
$$\begin{aligned}
-Q_{\alpha, l}(N_\beta)
&= -\operatorname{tr}(M_{\alpha, l} N_\beta N_\beta^*) - (\alpha - 1)\operatorname{tr}(G N_\beta^* N_\beta) - q_1(N_\beta) \\
&\le \max_{\|y\|=1,\,\|v\|=1} v^* H_{\alpha, l, y} v - (\alpha - 1)\lambda_{\min}(G) \\
&\le \alpha\lambda_{\max}(G) - (\alpha - 1)\lambda_{\min}(G) + M_{\mathrm{off}}(Z_{\alpha, l}) \\
&= \frac{t}{r} + \alpha\delta_{r-1}(G) + (\alpha - 1)\delta_1(G) + M_{\mathrm{off}}(Z_{\alpha, l}) \\
&\le \frac{t}{r} + e_{1, \alpha, l} + e_{r-1, \alpha, l} + M_{\mathrm{off}}(Z_{\alpha, l}) =: \Lambda_{\alpha, l},
\end{aligned}$$
where $e_{k, \alpha, l} := \alpha\delta_k(G_{\alpha, l}) \ge 0$. Hence $\operatorname{Tr}_{\mathbb{R}}(Q_{\alpha, l}|_{\mathcal{V}_k}) \ge -p \Lambda_{\alpha, l}$, giving
$$d s + \frac{r}{k}\sum_{j=1}^{d-r} \delta_k(H_{\alpha, l, y_j}) \le 2 r t + \frac{p r}{2 k}\Lambda_{\alpha, l} + \sum_{j=1}^{d-r}\big(\operatorname{tr}(H_{\alpha, l, y_j}) - \alpha t\big).$$

Next, by subadditivity of $\delta_k$,
$$\sum_{j=1}^{d-r} \delta_k(H_{\alpha, l, y_j}) \ge \delta_k\!\left(\sum_{j=1}^{d-r} H_{\alpha, l, y_j}\right) = \delta_k\big((d - r)\alpha G + \Delta_{\mathrm{rem}}\big) \ge (d - r) e_{k, \alpha, l} - \sqrt{\frac{k(r - k)}{r}}\|\Delta_{\mathrm{rem}}\|_F,$$
where, using $\operatorname{tr}(U_j^* U_i) = 0$ ($i \ne j$) and $P_\perp = I_d - X G^{-1} X^*$,
$$\Delta_{\mathrm{rem}} := \frac{1}{3}\sum_{i \ne j} \operatorname{tr}(P_\perp U_j^* U_i) C_{ij} = -\frac{1}{3}\sum_{i \ne j} \Big(\operatorname{tr}\big((G^{-1} - I_r) C_{ji}\big) + \operatorname{tr}(C_{ji})\Big) C_{ij}.$$

Now fix $\alpha > 2r$ and pass to a convergent subsequence $X_{\alpha, l} \to X_\alpha$ as $l \to \infty$ (possible since $\|X_{\alpha, l}\|_F^2 = t_{\alpha, l} \le r$). In this limit all $\ell_j(X_\alpha) = 0$, hence $\operatorname{tr}(C_{ij, \alpha}) = 0$ and $\operatorname{tr}(H_{\alpha, l, y_j}) - \alpha t_{\alpha, l} \to 0$ uniformly, while $s_{\alpha, l} \to s_\alpha \in [c_\alpha^2, 2r]$, $t_{\alpha, l} \to t_\alpha \in [r - 2r/\alpha, r]$, $\|G_\alpha - I_r\|_F \le \sqrt{2r/\alpha}$, and
$$\|\Delta_{\mathrm{rem}}(\alpha)\|_F \le \frac{1}{3}\sum_{i \ne j} \|G_\alpha^{-1} - I_r\|_F \|C_{ij, \alpha}\|_F^2 = \|G_\alpha^{-1} - I_r\|_F\, c_\alpha^2 \le \frac{\sqrt{2r/\alpha}}{1 - \sqrt{2r/\alpha}}\, 2r =: \eta(\alpha) \xrightarrow{\alpha \to \infty} 0.$$
Thus at every finite $\alpha > 2r$, setting $L_\alpha := \frac{t_\alpha}{r} + M_{\mathrm{off}}(Z_\alpha)$ and $\epsilon_k(\alpha) := \sqrt{\frac{k(r-k)}{r}}\,\eta(\alpha)$, we obtain three simultaneous linear inequalities in $(e_{1, \alpha}, e_{r-1, \alpha})$:
$$\begin{aligned}
(k = r):\quad & d s_\alpha \le 2 r t_\alpha + \frac{p}{2}\big(L_\alpha + e_{1, \alpha} + e_{r-1, \alpha}\big), \\
(k = 1):\quad & d s_\alpha + r(d - r) e_{1, \alpha} - r\epsilon_1(\alpha) \le 2 r t_\alpha + \frac{p r}{2}\big(L_\alpha + e_{1, \alpha} + e_{r-1, \alpha}\big), \\
(k = r-1):\quad & d s_\alpha + \frac{r}{r - 1}(d - r) e_{r-1, \alpha} - \frac{r}{r - 1}\epsilon_{r-1}(\alpha) \le 2 r t_\alpha + \frac{p r}{2(r - 1)}\big(L_\alpha + e_{1, \alpha} + e_{r-1, \alpha}\big).
\end{aligned}$$
Since $d > r + p$, set $S := \frac{p(d - r)}{2(d - r - p)} > 0$, $\theta_1 := \frac{S}{r(d - r)} > 0$, and $\theta_{r-1} := \frac{(r - 1) S}{r(d - r)} > 0$. Taking the nonnegative combination $1 \cdot (k=r) + \theta_1 \cdot (k=1) + \theta_{r-1} \cdot (k=r-1)$, the total coefficient on the right multiplying $(L_\alpha + e_{1,\alpha} + e_{r-1,\alpha})$ is
$$\frac{p}{2}\left(1 + r\theta_1 + \frac{r}{r - 1}\theta_{r-1}\right) = \frac{p}{2}\left(1 + \frac{2 S}{d - r}\right) = S,$$
which matches $r(d - r)\theta_1 = S$ and $\frac{r}{r-1}(d - r)\theta_{r-1} = S$ on the left. Thus $e_{1, \alpha}$ and $e_{r-1, \alpha}$ cancel identically at every finite $\alpha > 2r$! Since $1 + \theta_1 + \theta_{r-1} = 1 + \frac{S}{d-r} = \frac{2(d-r)-p}{2(d-r-p)}$, dividing by $1 + \theta_1 + \theta_{r-1}$ gives
$$d s_\alpha \le 2 r t_\alpha + \frac{p(d - r)}{2(d - r) - p}\left(\frac{t_\alpha}{r} + M_{\mathrm{off}}(Z_\alpha)\right) + \frac{r\theta_1\epsilon_1(\alpha) + \frac{r}{r-1}\theta_{r-1}\epsilon_{r-1}(\alpha)}{1 + \theta_1 + \theta_{r-1}}.$$

Finally, pass to a convergent subsequence $X_\alpha \to X$ as $\alpha \to \infty$. Since $\|G_\alpha - I_r\|_F \le \sqrt{2r/\alpha} \to 0$, $t_\alpha \to r$, $\epsilon_k(\alpha) \to 0$, and $c_\alpha^2 \le s_\alpha$, the limit $X$ is an exact balanced isometry ($X^* X = I_r$, $\ell_j(X) = 0$) satisfying (1). $\square$

---

## 4. Joint $(Y, Y_0)$ Separation Coupling and Exact Two-Variable Reduction

Suppose the limiting isometric Gram matrix $Z = I_{3r} + Z_{\mathrm{off}} \in \mathcal{L} \cap \mathrm{PSD}_{3r}$ from Lemma 2 satisfies $Z \notin \mathcal{K}_{\mathrm{pair}}(r)$. We derive an explicit upper bound on $\big(2 r^2 + c_p(1 + M_{\mathrm{off}}(Z))\big)/c^2$, where $c_p := \frac{p(d - r)}{2(d - r) - p}$.

By closed-cone Hahn–Banach separation, there exists $Y = (Y_{ij})_{i,j=1}^3 \in \mathcal{K}_{\mathrm{pair}}(r)^*$ with $\operatorname{tr}(Y) = 1$ such that $\langle Y, Z \rangle < 0$. Set $A_i := Y_{ii} \succeq 0$, $t_i := \operatorname{tr}(A_i) \ge 0$ ($\sum_{i=1}^3 t_i = 1$; by permuting the three labels, assume $t_1 \ge t_2 \ge t_3 \ge 0$), $B_{ij} := Y_{ij}$, and $B_{ij}^\circ := B_{ij} - \frac{\operatorname{tr}(B_{ij})}{r} I_r$ ($i \ne j$). Let $Y_{\mathrm{off}}$ denote the off-diagonal block matrix with $(i, j)$ block $B_{ij}^\circ$. Because $Z = I_{3r} + Z_{\mathrm{off}} \in \mathcal{L}$ has scalar diagonal blocks $I_r$ and traceless off-diagonal blocks, $\langle Y, Z \rangle < 0$ is equivalent to
$$\langle -Y_{\mathrm{off}},\ Z_{\mathrm{off}} \rangle > 1. \tag{2}$$

Define the five nonnegative invariants of $Y$:
$$P := t_1 t_2 + t_1 t_3 + t_2 t_3 \in [0, \tfrac{1}{3}], \qquad q_{ij} := \operatorname{tr}(A_i A_j), \qquad Q := \sum_{i < j} q_{ij}, \qquad \gamma_{ij} := |\operatorname{tr}(B_{ij})|, \qquad \Gamma := \sum_{i < j} \gamma_{ij}^2.$$

**Lemma 3 (Refined Exterior-Square $(Q, \Gamma)$ Norm Bound).** *For $Y \in \mathcal{K}_{\mathrm{pair}}(r)^*$ with $\operatorname{tr}(Y) = 1$, we have $Q \le P$, $\Gamma \le \min(P, r Q)$, and setting $q := \max(Q, \Gamma) \in [0, P]$,*
$$A^2 := \|Y_{\mathrm{off}}\|_F^2 \le 2 P - \frac{2}{r}\, q. \tag{3}$$

*Proof.* For each pair $1 \le i < j \le 3$, the $2r \times 2r$ block $\begin{pmatrix} A_i & B_{ij} \\ B_{ij}^* & A_j \end{pmatrix} \succeq 0$ admits both a contraction representation $B_{ij} = A_i^{1/2} K_{ij} A_j^{1/2}$ ($\|K_{ij}\|_{\mathrm{op}} \le 1$) and a factorization $\binom{U}{V}(U^*\ V^*)$.
- From $B_{ij} = A_i^{1/2} K_{ij} A_j^{1/2}$, von Neumann's trace inequality and Cauchy–Schwarz give $\gamma_{ij} = |\operatorname{tr}(A_i^{1/2} K_{ij} A_j^{1/2})| \le \|A_i^{1/2} A_j^{1/2}\|_1 \le \sqrt{r}\,\|A_i^{1/2} A_j^{1/2}\|_F = \sqrt{r q_{ij}}$, and also $\gamma_{ij} \le \|A_i^{1/2}\|_F \|A_j^{1/2}\|_F = \sqrt{t_i t_j}$. Squaring and summing over $i < j$ gives $\Gamma \le \min(P, r Q)$, while $q_{ij} = \operatorname{tr}(A_i A_j) \le t_i t_j$ gives $Q \le P$.
- Let $u_a, v_b$ be the columns of $U^*, V^*$ and $h_{ab} := u_a \wedge v_b$. As in #3127 (Lemma 1), expanding the Gram determinants gives
  $$\sum_{a,b} \langle h_{ab}, h_{ba} \rangle = \operatorname{tr}(A_i A_j) - |\operatorname{tr} B_{ij}|^2 \le \sum_{a,b} \|h_{ab}\|^2 = t_i t_j - \|B_{ij}\|_F^2, \qquad \sum_{a,b} \|h_{ab}\|^2 \ge 0.$$
  Since $\|B_{ij}^\circ\|_F^2 = \|B_{ij}\|_F^2 - \gamma_{ij}^2 / r$, these two inequalities read
  $$\|B_{ij}^\circ\|_F^2 \le t_i t_j - \frac{\gamma_{ij}^2}{r}, \qquad \|B_{ij}^\circ\|_F^2 \le t_i t_j - q_{ij} + \left(1 - \frac{1}{r}\right)\gamma_{ij}^2.$$
  Summing over $i < j$ and doubling gives $A^2 \le 2 P - \frac{2}{r}\Gamma$ and $A^2 \le 2 P - 2 Q + 2(1 - \frac{1}{r})\Gamma$. If $\Gamma \le Q$, the second bound gives $A^2 \le 2 P - 2 Q + 2(1 - \frac{1}{r}) Q = 2 P - \frac{2}{r} Q = 2 P - \frac{2}{r} q$; if $\Gamma \ge Q$, the first bound gives $A^2 \le 2 P - \frac{2}{r}\Gamma = 2 P - \frac{2}{r} q$. $\square$

**Lemma 4 (Golden Weighted AM–GM and Weyl Coupling Bound).** *For every unit $y \in \mathbb{C}^d$ and unit $v \in \mathbb{C}^r$, put $Y_0 := \frac{1}{3} G_y \otimes v v^*$. Then $\|(Y_0)_{\mathrm{off}}\|_F \le B := \sqrt{\frac{2}{3}(1 - \frac{1}{r})}$. Moreover, putting $\delta := \frac{1}{3} - P \in [0, \frac{1}{3}]$ and $s := \sqrt{\delta / 3}$, whenever $s \le \frac{1}{6}$ (i.e., $\delta \le \frac{1}{12}$),*
$$\big|\langle -Y_{\mathrm{off}},\ (Y_0)_{\mathrm{off}} \rangle\big| \le K(s, q) := \frac{2}{3}\left(\min\!\left(1,\ \frac{1}{3} + \frac{2}{\sqrt{3}}\,\frac{1 + s}{1 - 2 s}\,\sqrt{q}\right) + \frac{\sqrt{3 q}}{r}\right). \tag{4}$$

*Proof.* The $(i, j)$ block ($i \ne j$) of $(Y_0)_{\mathrm{off}}$ is $\frac{1}{3} g_{ij}(y)(v v^* - \frac{1}{r} I_r)$, with $|g_{ij}(y)| \le 1$ and $\|v v^* - \frac{1}{r} I_r\|_F^2 = 1 - \frac{1}{r}$, so $\|(Y_0)_{\mathrm{off}}\|_F^2 = \frac{2}{9}\sum_{i < j} |g_{ij}(y)|^2(1 - \frac{1}{r}) \le \frac{2}{3}(1 - \frac{1}{r}) = B^2$.

Next, writing $a_i := \langle v | A_i | v \rangle \ge 0$ and using $|\langle v | B_{ji} | v \rangle| \le \sqrt{a_i a_j}$ (from $2 \times 2$ block positivity) and Cauchy–Schwarz on $\sum_{i<j}\gamma_{ij} \le \sqrt{3\Gamma} \le \sqrt{3 q}$,
$$\big|\langle -Y_{\mathrm{off}},\ (Y_0)_{\mathrm{off}} \rangle\big| = \left|\frac{2}{3}\Re\sum_{i < j} g_{ij}(y)\!\left(\langle v | B_{ji} | v \rangle - \frac{\operatorname{tr} B_{ji}}{r}\right)\right| \le \frac{2}{3}\left(\sum_{i < j} \sqrt{a_i a_j} + \frac{\sqrt{3 q}}{r}\right).$$
Clearly $\sum_{i < j}\sqrt{a_i a_j} \le \sum_{i=1}^3 a_i = \langle v | A_1 + A_2 + A_3 | v \rangle \le \operatorname{tr}(A_1 + A_2 + A_3) = 1$.

To sharpen this when $s \le \frac{1}{6}$, define the positive weights
$$\alpha_i := \frac{6 t_i + 1}{9} > 0 \quad \left(\sum_{i=1}^3 \alpha_i = 1\right), \qquad w_i := \frac{1 - \alpha_i}{2\alpha_i} = \frac{4 - 3 t_i}{6 t_i + 1} > 0.$$
By Cauchy–Schwarz, $\big(\sum_{i=1}^3 \sqrt{a_i}\big)^2 \le \big(\sum_{i=1}^3 \alpha_i\big)\big(\sum_{i=1}^3 a_i / \alpha_i\big) = \sum_{i=1}^3 a_i + 2\sum_{i=1}^3 w_i a_i$, whence
$$\sum_{i < j} \sqrt{a_i a_j} \le \sum_{i=1}^3 w_i a_i = \langle v | \widetilde{A}_1 + \widetilde{A}_2 + \widetilde{A}_3 | v \rangle \le \|\widetilde{A}_1 + \widetilde{A}_2 + \widetilde{A}_3\|_{\mathrm{op}},$$
where $\widetilde{A}_i := w_i A_i \succeq 0$. Notice the exact rational identity
$$\|\widetilde{A}_i\|_{\mathrm{op}} \le \operatorname{tr}(\widetilde{A}_i) = w_i t_i = \frac{t_i(4 - 3 t_i)}{6 t_i + 1} = \frac{1}{3} - \frac{(3 t_i - 1)^2}{3(6 t_i + 1)} \le \frac{1}{3} \qquad (\forall\, t_i \in [0, 1]).$$
The positive matrix $\widetilde{A}_1 + \widetilde{A}_2 + \widetilde{A}_3 = [\widetilde{A}_1^{1/2}, \widetilde{A}_2^{1/2}, \widetilde{A}_3^{1/2}][\widetilde{A}_1^{1/2}, \widetilde{A}_2^{1/2}, \widetilde{A}_3^{1/2}]^*$ shares all nonzero eigenvalues with the $3r \times 3r$ block matrix $M_{\widetilde{A}} := (\widetilde{A}_i^{1/2} \widetilde{A}_j^{1/2})_{i,j=1}^3 = \operatorname{diag}(\widetilde{A}_1, \widetilde{A}_2, \widetilde{A}_3) + M_{\widetilde{A}, \mathrm{off}}$. For any unit $z = (z_1, z_2, z_3) \in (\mathbb{C}^r)^3$ with $x_i := \|z_i\|$ ($\sum x_i^2 = 1$), using $\sum_{i < j} x_i^2 x_j^2 \le \frac{1}{3}(\sum x_i^2)^2 = \frac{1}{3}$ and $w_1 \le w_2 \le w_3$ (since $t_1 \ge t_2 \ge t_3$):
$$|z^* M_{\widetilde{A}, \mathrm{off}} z| \le 2\sum_{i < j} \|\widetilde{A}_i^{1/2} \widetilde{A}_j^{1/2}\|_F\, x_i x_j \le 2\sqrt{\sum_{i < j} w_i w_j q_{ij}}\,\sqrt{\sum_{i < j} x_i^2 x_j^2} \le \frac{2}{\sqrt{3}}\sqrt{w_2 w_3 Q}.$$
Hence Weyl's inequality yields
$$\|\widetilde{A}_1 + \widetilde{A}_2 + \widetilde{A}_3\|_{\mathrm{op}} \le \max_i \|\widetilde{A}_i\|_{\mathrm{op}} + \|M_{\widetilde{A}, \mathrm{off}}\|_{\mathrm{op}} \le \frac{1}{3} + \frac{2}{\sqrt{3}}\sqrt{w_2 w_3 q}.$$

Finally, write $\epsilon_i := t_i - \frac{1}{3}$ so $\epsilon_1 \ge \epsilon_2 \ge \epsilon_3$, $\epsilon_1 + \epsilon_2 + \epsilon_3 = 0$, and $\epsilon_1^2 + \epsilon_2^2 + \epsilon_3^2 = 2\delta = 6 s^2$. Putting $u := \epsilon_1$, we have $\epsilon_2 + \epsilon_3 = -u$ and $\epsilon_2 \epsilon_3 = u^2 - 3 s^2$. Since $-\frac{u}{2} \le \epsilon_2 \le u$, $6 s^2 = 2 u^2 + 2 u \epsilon_2 + 2 \epsilon_2^2 \in [\frac{3}{2} u^2, 6 u^2]$, so $u \in [s, 2 s] \subseteq [0, \frac{1}{3}]$. Now $w_i = \frac{1 - \epsilon_i}{1 + 2\epsilon_i}$, so
$$w_2 w_3 = \frac{1 - (\epsilon_2 + \epsilon_3) + \epsilon_2 \epsilon_3}{1 + 2(\epsilon_2 + \epsilon_3) + 4\epsilon_2\epsilon_3} = \frac{1 + u + u^2 - 3 s^2}{1 - 2 u + 4 u^2 - 12 s^2} =: g(u).$$
Its denominator equals $(1 + 2\epsilon_2)(1 + 2\epsilon_3) = (2 t_2 + \frac{1}{3})(2 t_3 + \frac{1}{3}) \ge \frac{1}{9} > 0$, and the numerator of $g'(u)$ simplifies (with exact cancellation of $8 u^3$ and $-24 s^2 u$) to
$$\mathrm{num}(g'(u)) = 3 - 6 u - 2 u^2 - 18 s^2 \ge 3 - 6\left(\frac{1}{3}\right) - 2\left(\frac{1}{9}\right) - 18\left(\frac{1}{36}\right) = \frac{5}{18} > 0$$
for all $s \in [0, \frac{1}{6}]$ and $u \in [s, 2s]$. Therefore $g(u) \le g(2s) = \frac{(1 + s)^2}{(1 - 2s)^2}$, so $\sqrt{w_2 w_3} \le \frac{1 + s}{1 - 2s}$, proving (4). $\square$

**Lemma 5 (2D Joint Cauchy–Schwarz Bound and Exact $c^2$ Maximization).** *Suppose $Z = I_{3r} + Z_{\mathrm{off}} \notin \mathcal{K}_{\mathrm{pair}}(r)$ satisfies (1)–(4), and let $c_p := \frac{p(d-r)}{2(d-r)-p}$, $B := \sqrt{\frac{2}{3}(1 - \frac{1}{r})}$.*
1. *(Outer region $s \ge \frac{1}{6}$): If $\delta = \frac{1}{3} - P \ge \frac{1}{12}$, then*
   $$d < 3 r^2 + \frac{3}{2} c_p (1 + B\sqrt{2}). \tag{5}$$
2. *(Inner region $s \in [0, \frac{1}{6}]$): Let $x := \sqrt{q} \in [0, \sqrt{1/3 - 3 s^2}]$, $A_{\max}^2(s, x) := \frac{2}{3} - 6 s^2 - \frac{2}{r} x^2 > 0$, $z_{\mathrm{lo}} := 1/A_{\max}^2(s, x)$, and $K := K(s, x^2)$ from (4). Then $d < \Psi_{r, p, d}(s, x)$, where*
   $$\Psi_{r, p, d}(s, x) := \begin{cases} \min\!\left(\dfrac{3\big(2 r^2 + c_p(1 + B\sqrt{z_{\mathrm{lo}}})\big)}{z_{\mathrm{lo}}},\ \dfrac{3\big(C_0 + \sqrt{C_0^2 + C_1^2 z_{\mathrm{lo}}}\big)}{2 z_{\mathrm{lo}}}\right) & \text{if } K^2 z_{\mathrm{lo}} < B^2, \\[10pt] \dfrac{3\big(2 r^2 + c_p(1 + B\sqrt{z_{\mathrm{lo}}})\big)}{z_{\mathrm{lo}}} & \text{if } K^2 z_{\mathrm{lo}} \ge B^2, \end{cases} \tag{6}$$
   *with $C_0 := 2 r^2 + c_p(1 + K z_{\mathrm{lo}})$ and $C_1 := c_p \sqrt{B^2 - K^2 z_{\mathrm{lo}}}$.*

*Proof.* Put $a_{\mathrm{vec}} := -Y_{\mathrm{off}}$ (norm $A \in (0, A_{\max}]$), $x_{\mathrm{vec}} := Z_{\mathrm{off}}$ (norm $\sqrt{3}\, c$), and $b_{\mathrm{vec}} := (Y_0(y, v))_{\mathrm{off}}$ (norm $B_0 \le B$). By (2), $m := \langle a_{\mathrm{vec}}, x_{\mathrm{vec}} \rangle > 1$, so $A \sqrt{3}\, c > 1$, hence $c^2 > \frac{1}{3 A^2} \ge \frac{1}{3 A_{\max}^2} = \frac{z_{\mathrm{lo}}}{3}$.

In the outer region $\delta \ge \frac{1}{12}$, we have $P \le \frac{1}{4}$, $A_{\max}^2 \le 2 P \le \frac{1}{2}$, and $c^2 > \frac{2}{3}$. By Cauchy–Schwarz, $M_{\mathrm{off}}(Z) \le B\sqrt{3 c^2}$, and since $c \mapsto (2 r^2 + c_p)/c^2 + c_p B\sqrt{3}/c$ is strictly decreasing on $c > 0$, (1) gives (5).

In the inner region $s \le \frac{1}{6}$, decompose $x_{\mathrm{vec}}$ and $b_{\mathrm{vec}}$ orthogonally along $a_{\mathrm{vec}}$:
$$\langle b_{\mathrm{vec}}, x_{\mathrm{vec}} \rangle \le \frac{\kappa m}{A^2} + \sqrt{B_0^2 - \frac{\kappa^2}{A^2}}\sqrt{3 c^2 - \frac{m^2}{A^2}} \le \frac{\kappa m}{A^2} + \sqrt{B^2 - \frac{\kappa^2}{A^2}}\sqrt{3 c^2 - \frac{m^2}{A^2}},$$
where $\kappa := \langle a_{\mathrm{vec}}, b_{\mathrm{vec}} \rangle \in [-K, K]$ and we used $B_0 \le B$. Writing $\kappa = A B \cos\phi$ ($\phi \in [\phi_{\min}, \pi - \phi_{\min}]$, $\cos\phi_{\min} = \min(1, K/(AB))$) and $m = A\sqrt{3} c \cos\theta$ ($\theta \in [0, \theta_{\max}]$, $\cos\theta_{\max} = \frac{1}{A\sqrt{3} c}$), the right-hand side equals $B\sqrt{3} c \cos(\phi - \theta)$.
- If $K\sqrt{3} c \ge B$, this gives $\langle b_{\mathrm{vec}}, x_{\mathrm{vec}} \rangle \le B\sqrt{3} c$.
- If $K\sqrt{3} c < B$, then $\phi_{\min} > \theta_{\max}$, so $\cos(\phi - \theta)$ is maximized at $(\phi_{\min}, \theta_{\max})$, yielding
  $$\langle b_{\mathrm{vec}}, x_{\mathrm{vec}} \rangle \le K z + \sqrt{B^2 - K^2 z}\sqrt{3 c^2 - z} =: f(z), \qquad z := \frac{1}{A^2} \in [z_{\mathrm{lo}}, 3 c^2).$$
  On $(0, 3 c^2)$ when $K^2 (3 c^2) < B^2$, putting $u_1 := B^2 - K^2 z > K^2(3 c^2 - z) =: v_1 > 0$, strict AM–GM ($2\sqrt{u_1 v_1} < u_1 + v_1$) implies $f'(z) = K - \frac{u_1 + v_1}{2 K \sqrt{(u_1/K^2)(v_1/K^2)}} = K\left(1 - \frac{u_1 + v_1}{2\sqrt{u_1 v_1}}\right) < 0$. Hence $f(z) \le f(z_{\mathrm{lo}})$.

Now maximize $\frac{2 r^2 + c_p(1 + M_{\mathrm{off}}(Z))}{c^2}$ over all $c^2 > z_{\mathrm{lo}}/3$:
- The crude bound $M_{\mathrm{off}}(Z) \le B\sqrt{3 c^2}$ is strictly decreasing in $c^2$, giving the bound $\frac{3(2r^2 + c_p(1 + B\sqrt{z_{\mathrm{lo}}}))}{z_{\mathrm{lo}}}$ for all $c^2 > z_{\mathrm{lo}}/3$.
- When $K^2 z_{\mathrm{lo}} < B^2$, put $y := \sqrt{3 c^2 - z_{\mathrm{lo}}} > 0$ and $y_{\max} := \sqrt{B^2/K^2 - z_{\mathrm{lo}}} > 0$. On $y \in (0, y_{\max}]$, substituting $f(z_{\mathrm{lo}})$ gives
  $$\frac{2 r^2 + c_p(1 + f(z_{\mathrm{lo}}))}{c^2} = 3\frac{C_0 + C_1 y}{z_{\mathrm{lo}} + y^2} \le \max_{y \ge 0} 3\frac{C_0 + C_1 y}{z_{\mathrm{lo}} + y^2} = \frac{3\big(C_0 + \sqrt{C_0^2 + C_1^2 z_{\mathrm{lo}}}\big)}{2 z_{\mathrm{lo}}},$$
  where the maximum over $y \ge 0$ is achieved at the unique positive root $y_* = \frac{C_1 z_{\mathrm{lo}}}{C_0 + \sqrt{C_0^2 + C_1^2 z_{\mathrm{lo}}}}$. On $y > y_{\max}$, the crude bound is strictly decreasing in $y$ and therefore bounded above by its value at $y = y_{\max}$, where $K z_{\mathrm{lo}} + \sqrt{B^2 - K^2 z_{\mathrm{lo}}}\, y_{\max} = B\sqrt{z_{\mathrm{lo}} + y_{\max}^2}$, which equals $3\frac{C_0 + C_1 y_{\max}}{z_{\mathrm{lo}} + y_{\max}^2} \le \frac{3(C_0 + \sqrt{C_0^2 + C_1^2 z_{\mathrm{lo}}})}{2 z_{\mathrm{lo}}}$. Combining both regimes gives (6). $\square$

---

## 5. Rigorous Certification of the Four Cutoffs and Protocol Assembly

**Exact monotonicity on axis-aligned boxes.** By construction of the constrained maximization in Lemma 5, increasing $A_{\max}^2$ (decreasing $z_{\mathrm{lo}}$) or increasing $K$ only enlarges the feasible set of $(c^2, A, \cos\phi)$, so $\Psi_{r,p,d}$ is monotonically increasing in $A_{\max}^2$ and in $K$. On any box $[s_{\mathrm{lo}}, s_{\mathrm{hi}}] \times [x_{\mathrm{lo}}, x_{\mathrm{hi}}] \subseteq [0, \frac{1}{6}] \times [0, \frac{1}{\sqrt{3}}]$:
- $A_{\max}^2(s, x) \le \frac{2}{3} - 6 s_{\mathrm{lo}}^2 - \frac{2}{r} x_{\mathrm{lo}}^2$, and
- $K(s, x^2) \le K\big(s_{\mathrm{hi}},\ \min(x_{\mathrm{hi}}^2,\ \frac{1}{3} - 3 s_{\mathrm{lo}}^2)\big)$.

Evaluating (5) and running outward-rounded interval-arithmetic branch-and-bound (`mpmath.iv`, 30 decimal digits) over $[0, \frac{1}{6}] \times [0, \frac{1}{\sqrt{3}}]$ in `verify.py` (Pillar 1) rigorously certifies $\sup \Psi_{r,p,d} < d$ for all four rows of Theorem 1:

| Case | $(r, p)$ | Cutoff $d$ | Outer bound (5) | Certified global UB (6) | Interval boxes | Runtime |
|---|---:|---:|---:|---:|---:|---:|
| All triples ($m \le 6$) | $(4, 7)$ | **$75$** | $59.044 < 75$ | **$74.9724 < 75$** (true max $\approx 74.547$) | 33 | $0.02\text{ s}$ |
| $m \le 5$ | $(4, 6)$ | **$73$** | $57.409 < 73$ | **$72.9963 < 73$** (true max $\approx 72.905$) | 95 | $0.05\text{ s}$ |
| $m \le 4$ | $(3, 5)$ | **$44$** | $34.759 < 44$ | **$43.9937 < 44$** (true max $\approx 43.679$) | 31 | $0.02\text{ s}$ |
| $m \le 3$ | $(3, 4)$ | **$42$** | $33.143 < 42$ | **$41.9999999 < 42$** (true max $\approx 41.9990$) | 5,637 | $3.06\text{ s}$ |

Thus in every row of Theorem 1, the assumption $Z_X \notin \mathcal{K}_{\mathrm{pair}}(r)$ yields the contradiction $d < d$. Consequently, for every traceless Hermitian separator $H$, Lemma 2 produces an exact balanced isometry $X \in \mathrm{St}(d, r)$ satisfying $\operatorname{tr}(H X X^*) = 0$ and $Z_X \in \mathcal{L} \cap \mathcal{K}_{\mathrm{pair}}(r)$.

**Exact two-message ($A \to B \to A$) protocol assembly.** Define
$$\mathcal{E} := \Big\{\frac{1}{r} X X^* : X \in \mathrm{St}(d, r),\ Z_X \in \mathcal{L} \cap \mathcal{K}_{\mathrm{pair}}(r)\Big\}.$$
Because $\mathrm{St}(d, r)$ is compact, $\mathcal{L}$ is a closed subspace, and $\mathcal{K}_{\mathrm{pair}}(r)$ is a closed convex cone (#3127, §2), $\mathcal{E}$ is compact. Every traceless Hermitian $H$ vanishes on some $E \in \mathcal{E}$; hence strict hyperplane separation in the trace-one affine space implies $I_d/d \in \operatorname{conv}(\mathcal{E})$. By Carathéodory's theorem in the $(d^2 - 1)$-dimensional affine hyperplane of trace-one Hermitian matrices,
$$\frac{I_d}{d} = \sum_{a=1}^N p_a \frac{X_a X_a^*}{r}, \qquad N \le d^2,\quad p_a > 0,\quad \sum_{a=1}^N p_a = 1,\quad X_a \in \mathrm{St}(d, r).$$

1. **Message 1 ($A \to B$):** Alice implements the POVM with scaled partial-isometry Kraus operators $K_a := \sqrt{d p_a / r}\, X_a^{\mathsf{T}} : \mathbb{C}^d \to \mathbb{C}^r$, satisfying $\sum_a K_a^* K_a = \frac{d}{r}\sum_a p_a (X_a X_a^*)^{\mathsf{T}} = I_d$. Outcome $a$ occurs with probability $p_a$ independently of $i$, leaving the conditional pure state $\operatorname{vec}(U_i X_a)/\sqrt{r}$ (with $\operatorname{vec}(V) := \sum_{b=0}^{r-1} |b\rangle_A \otimes V|b\rangle_B$). Alice sends $a$ to Bob.
2. **Message 2 ($B \to A$):** Setting $W := W_{X_a} = [U_1 X_a, U_2 X_a, U_3 X_a]$, since $Z = W^* W \in \mathcal{K}_{\mathrm{pair}}(r)$, decompose $Z = R_{12} + R_{13} + R_{23}$ where each $R_e \succeq 0$ is supported on pair $e = \{i, j\}$; hence the $(i, j)$ block of $R_e$ equals the traceless $(i, j)$ block of $Z$. Using the Moore–Penrose pseudoinverse $W^+$, Bob defines positive effects $F_e := (W^+)^* R_e W^+$ and $F_\perp := I_d - W W^+$, satisfying $\sum_e F_e + F_\perp = I_d$ and $W^* F_e W = R_e$ (since $0 \preceq R_e \preceq W^* W \implies \ker W \subseteq \ker R_e$). On outcome $e = \{i, j\}$ (the null outcome $F_\perp$ has zero probability on all three inputs), Bob applies $\sqrt{F_e}$, eliminating the third state and leaving $V_i = \sqrt{F_e} U_i X_a$, $V_j = \sqrt{F_e} U_j X_a$ with $\operatorname{tr}(V_j V_i^*) = \operatorname{tr}(X_a^* U_i^* F_e U_j X_a) = \operatorname{tr}((R_e)_{ij}) = 0$.
3. **Zero-diagonal refinement and local readout:** Because $\operatorname{tr}(V_j V_i^*) = 0$, convexity of the numerical range (proved directly by $2 \times 2$ Bloch-sphere reduction, #3127 §4) guarantees an orthonormal basis $\{u_x\}_{x=1}^d$ of $\mathbb{C}^d$ with $u_x^* V_j V_i^* u_x = 0$ for every $x$. Bob measures in $\{u_x\}$ (combining $e$ and $x$ into a single classical message $(e, x)$ sent to Alice). Alice's two surviving conditional vectors $\overline{V_i^* u_x}$ and $\overline{V_j^* u_x}$ in $\mathbb{C}^r$ have inner product $u_x^* V_j V_i^* u_x = 0$ and are therefore perfectly distinguishable by a local projective measurement on $\mathbb{C}^r$. This completes the proof of Theorem 1. $\square$

---

## 6. Reproducibility and Verification

Run `python3 verify.py` (without `-O`) to execute all six verification pillars (`~9 s`):
1. Exact rational verification of the Golden Weighted AM–GM identity and $g'(u) > 0$, plus outward-rounded `mpmath.iv` (`dps=30`) certification of all four cutoffs ($75, 73, 44, 42$) and sharpness checks at $d - 1$.
2. Explicit construction of exact balanced isometries $X_0 \in \mathrm{St}(d, r)$ (Lemma 1) to $< 10^{-14}$ on concrete Nathanson and Haar-random orthogonal unitary triples across $d \in \{16, 20, 42, 44, 73, 75\}$.
3. High-precision verification of all $\Phi_{\alpha, l}$ stationarity, scaling, skew-compression ($C^* = -C$), bottom-$k$ eigenbundle $\mathcal{V}_k$ trace, Ky Fan concavity, and exact $e_1, e_{r-1}$ cancellation identities on actual converged minimizers for real orthogonal unitary triples.
4. Adversarial Monte Carlo verification (5,000 structured and random instances at $r = 3, 4$) of Lemmas 3–5 with zero violations.
5. Complete end-to-end two-message ($A \to B \to A$) separable POVM assembly and verification to $< 10^{-14}$ on concrete orthogonal maximally entangled triples (a $d = 8$ singular-support quaternionic triple with rank-2 exact isometries and a $d = 6$ Haar-conjugated non-Bell triple with Fillmore/Walgate zero-diagonal basis refinement, also verified as `Candidate ACCEPTED` by the official PC-90312 checker), plus 3 negative controls.
6. Reference calibration checks against the PC-90312 (#2889) Nathanson (2005, 2013) benchmarks.

---

## Sources

1. Q. Qian, *PC-90312: Can every three orthogonal maximally entangled states in intermediate dimensions $d \ge 5$ be distinguished by two-way LOCC?*, Physics Commons issue [#2889](https://github.com/OpenRSI-Foundation/physics-commons/issues/2889).
2. X. Zhang and Z. Cui, *Two messages suffice for three maximally entangled states in every dimension at least 140*, Physics Commons issue [#3127](https://github.com/OpenRSI-Foundation/physics-commons/issues/3127).
3. Physics Commons accepted solution [#3997](https://github.com/OpenRSI-Foundation/physics-commons/issues/3997) ($d \ge 104$).
4. Physics Commons accepted solution [#5192](https://github.com/OpenRSI-Foundation/physics-commons/issues/5192) ($d \ge 88$).
5. Y. Lim, *Polynomial Separation between One-Way and Two-Way LOCC in Discrimination of Maximally Entangled States*, [arXiv:2610.04288](https://arxiv.org/abs/2610.04288) (2026).
6. M. Nathanson, *Distinguishing Bipartite Orthogonal States Using LOCC: Best and Worst Cases*, J. Math. Phys. **46**, 062103 (2005), [arXiv:quant-ph/0411110](https://arxiv.org/abs/quant-ph/0411110).
7. M. Nathanson, *Three Maximally Entangled States Can Require Two-Way Local Operations and Classical Communication for Local Discrimination*, Phys. Rev. A **88**, 062316 (2013), [arXiv:1310.4220](https://arxiv.org/abs/1310.4220).
8. J. Walgate, A. J. Short, L. Hardy, and V. Vedral, *Local Distinguishability of Multipartite Orthogonal Quantum States*, Phys. Rev. Lett. **85**, 4972 (2000), [arXiv:quant-ph/0007098](https://arxiv.org/abs/quant-ph/0007098).
