# Complete Solution of OpenRSI Physics Commons Problem PC-90141

**Problem:** *Which parity-odd third-order metric field equations exist in higher dimensions?* (OpenRSI Physics Commons [Issue #1773](https://github.com/OpenRSI-Foundation/physics-commons/issues/1773), extending A. Navarro and J. Navarro, *Lovelock's theorem at third order*, `arXiv:2612.24992v1`, 15 Dec 2026).

---

## 1. Main Theorem

For each integer $`n \ge 3`$ and fixed pseudo-Riemannian signature $`(r, s)`$ with $`r + s = n`$, let $`\mathcal{V}_{n, (r, s)}^{\mathrm{odd}}`$ denote the real vector space of all local rules $`E(g, o)`$ assigning a symmetric covariant $`2`$-tensor on every oriented pseudo-Riemannian $`n`$-manifold of signature $`(r, s)`$, smoothly depending on the **whole** $`3`$-jet bundle $`J^3 \operatorname{Met}_{(r, s)}`$ (including flat jets, with **no** a priori assumptions of polynomiality, scaling homogeneity, or variationality), satisfying

$$
E(\varphi^* g, \varphi^* o) = \varphi^* E(g, o), \qquad \nabla^a E_{ab}(g, o) = 0, \qquad E(g, -o) = -E(g, o)
$$

identically for every local diffeomorphism $`\varphi`$ and every metric $`g`$.

**Theorem (Complete Classification for All $`n \ge 3`$ and Every Signature $`(r, s)`$).**
*The space $`\mathcal{V}_{n, (r, s)}^{\mathrm{odd}}`$ is finite-dimensional, and its real dimension is independent of the signature $`(r, s)`$:*

$$
\dim_{\mathbb{R}} \mathcal{V}_{n, (r, s)}^{\mathrm{odd}} \;=\; \begin{cases}
0 & \text{if } n \equiv 1 \pmod 4 \quad (n = 5, 9, 13, \dots), \\[4pt]
0 & \text{if } n \equiv 2 \pmod 4 \quad (n = 6, 10, 14, \dots), \\[4pt]
p(k) & \text{if } n = 4k - 1 \quad (n = 3, 7, 11, \dots), \\[4pt]
k & \text{if } n = 4k \quad (n = 4, 8, 12, \dots),
\end{cases}
$$

*where $`p(k)`$ is the number of integer partitions of $`k`$. Explicit bases valid in every signature $`(r, s)`$ are:*

1. **Dimensions $`n = 4k - 1`$ ($`k \ge 1`$):** The $`p(k)`$ generalized Cotton tensors

   ```math
   \big\{ C_{P_\lambda} \;:\; \lambda = (\lambda_1, \dots, \lambda_\ell) \vdash k \big\},
   ```

   associated with the $`\mathrm{Ad}`$-invariant polynomials $`P_\lambda(\Omega) = \prod_{j=1}^\ell \operatorname{tr}(\Omega^{2\lambda_j}) \in I^{2k}(\mathfrak{so}(r, s))`$ (i.e., the Euler–Lagrange tensors of the gravitational Chern–Simons $`(4k-1)`$-forms $`\operatorname{CS}_{P_\lambda}(\Gamma)`$). Each $`C_{P_\lambda}`$ is homogeneous of derivative weight $`w = 4k - 1`$ and linear in the $`3`$-jet $`g_3`$ ($`m = 1, d = 2k - 2`$).

2. **Dimensions $`n = 4k`$ ($`k \ge 1`$):** The $`k`$ third-order Euler–Lagrange tensors

   ```math
   \big\{ H_{4k, K} := \mathrm{E}(\mathcal{C}_{4k, K}) \;:\; K = 2k + 1, 2k + 2, \dots, 3k \big\},
   ```

   of the $`k`$ explicit parity-odd curvature scalar Lagrangians of degrees $`K = 2k + j`$ ($`j = 1, \dots, k`$):

   ```math
   \mathcal{C}_{4k, 2k+j}(g, o) \;:=\; \operatorname{tr}_{\Lambda^{2k}}\!\Big( (\star \widehat{T}^{(j)}) (\star \widehat{T}^{(k)})^2 \Big), \qquad T^{(p)} := R^{\wedge p} \wedge g^{\wedge (2k - 2p)},
   ```

   where $`R`$ is the Riemann tensor viewed as a symmetric $`(2, 2)`$ double form, $`\wedge`$ is the Kulkarni–Nomizu double-form product, and $`\star : \Lambda^{2k} T^*M \to \Lambda^{2k} T^*M`$ is the Hodge star operator of $`(g, o)`$. Every $`H_{4k, K}`$ has exact order $`3`$ (all fourth-order $`\nabla^2 R`$ terms cancel identically), is homogeneous of derivative weight $`w = 2K \in \{4k + 2, 4k + 4, \dots, 6k\}`$, and is quadratic in $`g_3`$ ($`m = 2, d = K - 3`$). For $`k = 1`$ ($`n = 4`$), $`\mathcal{C}_{4, 3} = \operatorname{tr}_{\Lambda^2}((\star R)^3)`$ recovers the unique curvature-cubic tensor of Navarro–Navarro Theorem B.

3. **Dimensions $`n \equiv 1 \pmod 4`$ and $`n \equiv 2 \pmod 4`$:** $`\mathcal{V}_{n, (r, s)}^{\mathrm{odd}} = \{0\}`$.

---

## 2. Structural Reduction from Smoothness on the Full 3-Jet Bundle

Fix a point $`0 \in \mathbb{R}^n`$, let $`V = T_0^* \mathbb{R}^n \cong \mathbb{R}^{r, s}`$, and write $`g_q \in U_q := \operatorname{Sym}^2 V \otimes \operatorname{Sym}^q V`$ ($`q = 0, 1, 2, 3`$) for the Taylor coefficients of $`g`$ at $`0`$. Raise both indices to work with $`E^{ab} = g^{ac} g^{bd} E_{cd}`$.

### 2.1 Polynomiality in $`g_3`$, Parity Selection, and Reduction to Top Symbols

Let $`E \in \mathcal{V}_{n, (r, s)}^{\mathrm{odd}}`$ be any smooth natural divergence-free parity-odd symmetric $`(0, 2)`$-tensor.

1. **Normal-coordinate reduction** (Navarro–Navarro §2.2, eq. (normal)): Passing to normal coordinates at $`0`$ via the orientation-preserving diffeomorphism $`\phi^a(z) = z^a - \frac{1}{2}\Gamma^a_{ij}(0) z^i z^j`$ yields

   ```math
   E(g_0, g_1, g_2, g_3, o) = E\big(g_0, 0, g_2 + F_2(g_0, g_1), g_3 + F_3(g_0, g_1, g_2), o\big),
   ```

   so $`E`$ is uniquely determined by its restriction to $`g_1 = 0`$.

2. **Polynomiality in $`g_3`$** (Anderson–Pohjanpelto Lemma 9; Navarro–Navarro Lemma 2.1): Varying $`g_4`$ in $`\nabla_a E^{ab} = 0`$ gives $`D_3 E[h \otimes p^3](p, \cdot) = 0`$ for all $`h \in \operatorname{Sym}^2 V, p \in V`$. Differentiating $`n`$ times in $`g_3`$ yields $`D_3^n E \equiv 0`$, so for fixed $`(g_0, g_1, g_2)`$, $`E`$ is a polynomial in $`g_3`$ of degree $`m \le n - 1`$ with coefficients smooth in $`(g_0, g_1, g_2)`$.

3. **Parity selection under coordinate inversion $`z \mapsto -z`$:** The linear map $`\tau(z) = -z`$ preserves $`g_0, g_2, E^{ab}`$ at $`0`$, negates $`g_3`$, and changes the orientation by $`\tau^* o = (-1)^n o`$. Naturality and $`E(g, -o) = -E(g, o)`$ give

   ```math
   E(g_0, 0, g_2, -g_3, o) = (-1)^n E(g_0, 0, g_2, g_3, o).
   ```

   Hence every nonzero homogeneous $`g_3`$-degree term $`\nu`$ of $`E(g_0, 0, g_2, g_3, o)`$ satisfies $`\nu \equiv n \pmod 2`$.

4. **Order $`\le 2`$ vanishes** (Navarro–Navarro Proposition 2.3): If $`m = 0`$ (order $`\le 2`$), then in every dimension and signature $`E`$ is a linear combination of the Lovelock tensors $`L_j`$ ($`0 \le 2j < n`$), all of which are parity-even; hence $`E \equiv 0`$.

5. **Top $`g_3`$-symbol polynomiality and divergence identities** (Navarro–Navarro Lemmas 4.2 & 4.3): Let $`m \ge 1`$ be the top degree of $`E`$ in $`g_3`$, and set $`A^{ab}(g_0, g_2) := D_3^m E^{ab}(g_0, 0, g_2)`$ and

   ```math
   P(g_0, g_2;\; u_0, u_1, \dots, u_m;\; p_1, \dots, p_m) := A^{ab}(g_0, g_2)[u_1^2 \otimes p_1^3, \dots, u_m^2 \otimes p_m^3] \, u_{0a} u_{0b}.
   ```

   By Navarro–Navarro Lemma 4.3, $`A`$ is a **polynomial** in $`g_2`$ of degree at most $`(N_m - m - 1)/2`$ (where $`N_m = \frac{1}{2}(n-m)(n-m+1)`$). For each $`d \ge 0`$, define the $`d`$-th Taylor polynomial at $`g_2 = 0`$:

   ```math
   \Psi_d(a_1, b_1, \dots, a_d, b_d;\; u_0, u_1, \dots, u_m;\; p_1, \dots, p_m) := D_2^d P[a_1^2 \otimes b_1^2, \dots, a_d^2 \otimes b_d^2]\Big|_{g_1 = g_2 = 0}.
   ```

   Fix a reference metric $`g_0`$ of signature $`(r, s)`$ and orientation $`o`$. Then $`\Psi_d`$ is a real $`\mathrm{SO}(r, s)`$-invariant, parity-odd polynomial on $`V^{2d + 2m + 1}`$ satisfying:
   - **(S0) Curvature & symmetry**: Homogeneous of degree $`2`$ in each $`a_i, b_i`$, invariant under $`a_i \mapsto a_i + t b_i`$ (Navarro–Navarro eq. (shift), hence a function of $`w_i = a_i \wedge b_i \in \Lambda^2 V`$ lying in $`\mathbb{S}_{(2, 2)}(V^*)`$ and even under $`a_i \leftrightarrow b_i`$), and symmetric under permuting $`(w_1, \dots, w_d)`$.
   - **(S1) Unipotent shift & alternation** (Navarro–Navarro Lemma 4.2): Homogeneous of degree $`2`$ in each $`u_0, \dots, u_m`$, **alternating** under $`S_{m+1}`$ permuting $`(u_0, \dots, u_m)`$, and **invariant** under $`u_r \mapsto u_r + t p_i`$ for all $`0 \le r \le m`$, $`1 \le i \le m`$.
   - **(S2) $`SL(m)`$-invariance** (Navarro–Navarro Lemma 4.2): Homogeneous of degree $`3`$ in each $`p_1, \dots, p_m`$, and **invariant** under $`p_i \mapsto p_i + t p_j`$ for all $`i \neq j`$.
   - **(S3) Lower-derivative vanishing** (Navarro–Navarro Lemma 4.3): $`\Psi_d = 0`$ whenever any $`u_r`$ equals any $`a_i`$ or $`b_i`$ (modulo $`L = \operatorname{span}(p_1, \dots, p_m)`$).
   - **(S4) Uncontracted divergence identity** (Navarro–Navarro eq. (881)): Taking the degree-$`(m+1)`$ part in $`B = g_3`$ of $`\nabla_a E^{ab} = 0`$ at $`g_1 = g_4 = 0`$ gives

     ```math
     \sum_a (D_2 A^{ab})[\iota_{e_a} B][B, \dots, B] = 0
     ```

     identically in $`g_2`$ and $`B`$. Polarizing $`B = \sum_{i=0}^m t_i B_i`$ with $`B_0 = x^2 \otimes y^3`$ and $`B_i = u_i^2 \otimes p_i^3`$ ($`i = 1, \dots, m`$), contracting the free index $`b`$ with an **arbitrary** covector $`u_0`$ (rather than $`y`$), and differentiating $`d - 1`$ times in $`g_2`$ at $`g_2 = 0`$ yields, for every $`d \ge 1`$:

     ```math
     \Psi_d\big(x \wedge y, w_2, \dots, w_d;\; \{y, u_0\}, u_1, \dots, u_m;\; p_1, \dots, p_m\big) + \sum_{i=1}^m \Psi_d\big(u_i \wedge p_i, w_2, \dots, w_d;\; \{p_i, u_0\}, u_1, \dots, \underbrace{x}_i, \dots, u_m;\; p_1, \dots, \underbrace{y}_i, \dots, p_m\big) = 0, \tag{1}
     ```

     where $`\Psi_d(\dots;\; \{v, u_0\}, \dots) := \frac{1}{2}\big(\Psi_d(\dots;\; v + u_0, \dots) - \Psi_d(\dots;\; v, \dots) - \Psi_d(\dots;\; u_0, \dots)\big)`$ is the symmetric bilinearization of the quadratic slot $`u_0`$.

6. **Complexification and Signature Independence:** Since $`V = \mathbb{R}^{r, s}`$ is Zariski-dense in $`V_{\mathbb{C}} = \mathbb{C}^n`$, every real polynomial $`\Psi_d`$ extends uniquely to a complex polynomial on $`V_{\mathbb{C}}^{2d + 2m + 1}`$. Invariance under the identity component $`\mathrm{SO}^+(r, s)`$ implies annihilation by $`\mathfrak{so}(r, s)`$, hence by $`\mathfrak{so}(r, s) \otimes \mathbb{C} = \mathfrak{so}(n, \mathbb{C})`$, hence invariance under the connected group $`\mathrm{SO}(n, \mathbb{C})`$. Parity-oddness implies sign flip under $`O(n, \mathbb{C}) \setminus \mathrm{SO}(n, \mathbb{C})`$. Since complexification $`\mathbb{R} \hookrightarrow \mathbb{C}`$ is injective, the real dimension of the space of solutions to (S0)–(S4) for signature $`(r, s)`$ is bounded above by (and for polynomial spaces equals) the complex dimension of the $`\mathrm{SO}(n, \mathbb{C})`$-invariant parity-odd solution space over $`\mathbb{C}`$, independent of $`(r, s)`$.

---

## 3. Universal Degree Bound $`m \le 2`$ (All Dimensions, Both Parities)

**Theorem 1 (Universal $`g_3`$-Degree Bound).**
*Let $`V_{\mathbb{C}} = \mathbb{C}^n`$ ($`n \ge 1`$) and $`m \ge 1`$. Let $`M_m(V_{\mathbb{C}})`$ denote the $`\mathrm{GL}(V_{\mathbb{C}})`$-module of polynomials $`F(p_1, \dots, p_m;\; u_0, \dots, u_m)`$ on $`V_{\mathbb{C}}^{2m+1}`$ satisfying (S1) and (S2). Then*

$$
M_m(V_{\mathbb{C}}) \;=\; \begin{cases}
\mathbb{S}_{(3, 3, 1)}(V_{\mathbb{C}}^*) & \text{if } m = 1, \\
\mathbb{S}_{(3, 3, 3, 3)}(V_{\mathbb{C}}^*) & \text{if } m = 2, \\
0 & \text{if } m \ge 3.
\end{cases}
$$

*In particular, in every dimension $`n \ge 1`$ and every signature $`(r, s)`$ (whether parity-even or parity-odd), every smooth natural divergence-free symmetric $`(0, 2)`$-tensor of order $`\le 3`$ has degree $`m \le 2`$ in $`g_3`$ ($`D_3^3 E \equiv 0`$).*

*Proof.* Identify $`X := V_{\mathbb{C}}^{2m+1} \cong \operatorname{Hom}(\mathbb{C}^{2m+1}, V_{\mathbb{C}})`$ via the $`n \times (2m+1)`$ matrix $`[p_1, \dots, p_m, u_0, \dots, u_m]`$. Right multiplication $`X \mapsto X g`$ defines a left action $`(g \cdot f)(X) = f(X g)`$ of $`\mathrm{GL}(2m+1)`$ on $`\mathbb{C}[X]`$ commuting with $`\mathrm{GL}(V_{\mathbb{C}})`$. By Cauchy's identity (Howe duality):

$$
\mathbb{C}[X] = \operatorname{Sym}^\bullet(\mathbb{C}^{2m+1} \otimes V_{\mathbb{C}}^*) = \bigoplus_{\ell(\nu) \le \min(n, 2m+1)} \mathbb{S}_\nu(\mathbb{C}^{2m+1}) \otimes \mathbb{S}_\nu(V_{\mathbb{C}}^*).
$$

Condition (S1) invariance under $`u_r \mapsto u_r + t p_i`$ is precisely invariance under the upper-triangular unipotent radical

$$
U^+_{m, m+1} := \left\{ \begin{pmatrix} I_m & C \\ 0 & I_{m+1} \end{pmatrix} : C \in M_{m \times (m+1)}(\mathbb{C}) \right\} \subset \mathrm{GL}(2m+1)
$$

of the standard parabolic $`P_{m, m+1} = L \ltimes U^+_{m, m+1}`$ with Levi subgroup $`L = \mathrm{GL}(m) \times \mathrm{GL}(m+1)`$. Let $`U^+_m \subset \mathrm{GL}(m)`$ and $`U^+_{m+1} \subset \mathrm{GL}(m+1)`$ be the upper-triangular unipotent subgroups; then $`U^+_{2m+1} = (U^+_m \times U^+_{m+1}) \ltimes U^+_{m, m+1}`$ is the maximal unipotent subgroup of $`\mathrm{GL}(2m+1)`$.

Because $`L`$ is reductive and normalizes $`U^+_{m, m+1}`$, the invariant subspace $`(\mathbb{S}_\nu(\mathbb{C}^{2m+1}))^{U^+_{m, m+1}}`$ is a direct sum of irreducible $`L`$-modules. Every irreducible $`L`$-summand contains a nonzero $`(U^+_m \times U^+_{m+1})`$-invariant highest-weight vector, which is then $`U^+_{2m+1}`$-invariant in the irreducible $`\mathrm{GL}(2m+1)`$-module $`\mathbb{S}_\nu(\mathbb{C}^{2m+1})`$. Since the $`U^+_{2m+1}`$-invariant space of $`\mathbb{S}_\nu(\mathbb{C}^{2m+1})`$ is $`1`$-dimensional of weight $`\nu = (\nu_1, \dots, \nu_m;\; \nu_{m+1}, \dots, \nu_{2m+1})`$, we obtain the exact $`L`$-module isomorphism

$$
\big(\mathbb{S}_\nu(\mathbb{C}^{2m+1})\big)^{U^+_{m, m+1}} \;\cong\; \mathbb{S}_{(\nu_1, \dots, \nu_m)}(\mathbb{C}^m) \;\otimes\; \mathbb{S}_{(\nu_{m+1}, \dots, \nu_{2m+1})}(\mathbb{C}^{m+1}).
$$

Now impose the remaining conditions of (S2) and (S1):
- By (S2), the $`\mathrm{GL}(m)`$-factor must contain a nonzero $`\mathrm{SL}(m)`$-invariant of $`\mathrm{GL}(m)`$-weight $`(3, \dots, 3)`$, which occurs if and only if $`\nu_1 = \nu_2 = \dots = \nu_m = 3`$ (with multiplicity $`1`$).
- Put $`\beta := (\nu_{m+1}, \dots, \nu_{2m+1})`$. Since $`\nu`$ is a partition, $`\beta_1 = \nu_{m+1} \le \nu_m = 3`$.
- By (S1), the $`\mathrm{GL}(m+1)`$-factor $`\mathbb{S}_\beta(\mathbb{C}^{m+1})`$ must contain a nonzero vector of weight $`(2, \dots, 2)`$ that is **alternating** under $`S_{m+1}`$. By Cauchy's identity for $`\operatorname{Sym}^\bullet(\mathbb{C}^{m+1} \otimes W^*)`$ ($`\dim W \ge m+1`$), the dimension of the $`(2, \dots, 2)`$-weight $`S_{m+1}`$-alternating subspace of $`\mathbb{S}_\beta(\mathbb{C}^{m+1})`$ equals the multiplicity of $`\mathbb{S}_\beta(W^*)`$ in $`\Lambda^{m+1}(\operatorname{Sym}^2 W^*)`$. By the classical Littlewood–Macdonald plethysm identity (*Symmetric Functions and Hall Polynomials*, Ch. I, §8, Ex. 6),

  ```math
  \Lambda^{m+1}(\operatorname{Sym}^2 W^*) = \bigoplus_{\substack{b_1 > \dots > b_s \ge 1 \\ b_1 + \dots + b_s = m + 1}} \mathbb{S}_{(b_1, \dots, b_s \mid b_1 - 1, \dots, b_s - 1)}(W^*),
  ```

  where in Frobenius notation $`(b_1, \dots, b_s \mid b_1 - 1, \dots, b_s - 1)`$ the first row has length $`\beta_1 = b_1 + 1`$.

Therefore $`\beta_1 \le 3 \iff b_1 \le 2`$. Since $`b_1 > \dots > b_s \ge 1`$ are strictly decreasing positive integers with $`\sum b_i = m + 1`$:
- $`m = 1`$: $`b = (2) \implies \beta = (3, 1) \implies \nu = (3, 3, 1)`$, multiplicity $`1`$.
- $`m = 2`$: $`b = (2, 1) \implies \beta = (3, 3) \implies \nu = (3, 3, 3, 3)`$, multiplicity $`1`$.
- $`m \ge 3`$: $`m + 1 \ge 4 > 2 + 1`$, impossible $`\implies M_m(V_{\mathbb{C}}) = 0`$.

Explicitly, $`M_1(V_{\mathbb{C}})`$ and $`M_2(V_{\mathbb{C}})`$ are generated as $`\mathrm{GL}(V_{\mathbb{C}})`$-modules by the unique (up to scalar) tensors

$$
\Omega_1(u_0, u_1; p_1) = (u_0 \wedge u_1 \wedge p_1) \otimes (u_0 \wedge p_1) \odot (u_1 \wedge p_1) \in \mathbb{S}_{(3, 3, 1)}(V_{\mathbb{C}}^*),
$$

$$
\Omega_2(u_0, u_1, u_2; p_1, p_2) = (u_0 \wedge u_1 \wedge P) \odot (u_1 \wedge u_2 \wedge P) \odot (u_2 \wedge u_0 \wedge P) \in \mathbb{S}_{(3, 3, 3, 3)}(V_{\mathbb{C}}^*), \quad P = p_1 \wedge p_2. \qquad \blacksquare
$$

**Corollary (Injectivity of the Symbol Map).**
*For every $`n \ge 3`$ and every signature $`(r, s)`$:*
- *If $`n`$ is even, every nonzero $`E \in \mathcal{V}_{n, (r, s)}^{\mathrm{odd}}`$ has exact $`g_3`$-degree $`m = 2`$, and the map $`E \mapsto (\Psi_d)_{d \ge 0}`$ into $`\bigoplus_{d \ge 0} (\mathrm{Div}^{d, 2})^{\mathrm{odd}}`$ is injective.*
- *If $`n`$ is odd, every nonzero $`E \in \mathcal{V}_{n, (r, s)}^{\mathrm{odd}}`$ has exact $`g_3`$-degree $`m = 1`$, and the map $`E \mapsto (\Psi_d)_{d \ge 0}`$ into $`\bigoplus_{d \ge 0} (\widetilde{\mathrm{Div}}^{d, 1})^{\mathrm{odd}}`$ is injective.*

*Proof.* By §2.1(3) and Theorem 1, $`m \equiv n \pmod 2`$ and $`m \le 2`$. If the top $`g_3`$-symbol vanishes ($`m = 2`$ for $`n`$ even; $`m = 1`$ for $`n`$ odd), then the parity rule forces $`D_3 E \equiv 0`$, i.e., $`m = 0`$, whence $`E \equiv 0`$ by §2.1(4). $`\blacksquare`$

---

## 4. Complete Classification in All Even Dimensions ($`n = 2r \ge 4`$)

For $`n = 2r`$ even, $`m = 2`$, and every $`\Psi_d`$ is a parity-odd $`\mathrm{SO}(2r, \mathbb{C})`$-invariant linear functional on the $`\mathrm{GL}(V_{\mathbb{C}})`$-quotient

$$
\widehat{Q}_{d, 2}(V_{\mathbb{C}}) \;:=\; \frac{\operatorname{Sym}^d\!\big(\mathbb{S}_{(2, 2)}(V_{\mathbb{C}})\big) \otimes \mathbb{S}_{(3, 3, 3, 3)}(V_{\mathbb{C}})}{\big\langle (a_1 \wedge b_1)^{\otimes 2} \odot \dots \odot (a_d \wedge b_d)^{\otimes 2} \otimes \Omega_2(a_1, u_1, u_2; p_1, p_2) \big\rangle},
$$

where the denominator is the $`\mathrm{GL}(V_{\mathbb{C}})`$-submodule encoding (S3) ($`u_0 = a_i \implies \Psi_d = 0`$).

### 4.1 Exact Determination of $`\widehat{Q}_{1, 2}`$ and Universal $`\lambda_1 \le 3`$ Bound for All $`d \ge 1`$

**Lemma 2.** *For every vector space $`V_{\mathbb{C}}`$:*

$$
\widehat{Q}_{1, 2}(V_{\mathbb{C}}) \;=\; \mathbb{S}_{(3, 3, 3, 3, 2, 2)}(V_{\mathbb{C}}).
$$

*Proof.* By the Littlewood–Richardson rule,

$$
\mathbb{S}_{(2, 2)}(V_{\mathbb{C}}) \otimes \mathbb{S}_{(3, 3, 3, 3)}(V_{\mathbb{C}}) \;=\; \mathbb{S}_{(3,3,3,3,2,2)} \oplus \mathbb{S}_{(4,3,3,3,2,1)} \oplus \mathbb{S}_{(4,4,3,3,1,1)} \oplus \mathbb{S}_{(5,3,3,3,2)} \oplus \mathbb{S}_{(5,4,3,3,1)} \oplus \mathbb{S}_{(5,5,3,3)},
$$

with every summand having **multiplicity $`1`$**. Writing $`X_1 = u_0 \wedge u_1 \wedge p_1 \wedge p_2`$, $`X_2 = u_1 \wedge u_2 \wedge p_1 \wedge p_2`$, $`X_3 = u_2 \wedge u_0 \wedge p_1 \wedge p_2`$, and $`w = a_1 \wedge b_1`$, each multiplicity-$`1`$ summand $`\mathbb{S}_\nu`$ has a unique (up to scalar) $`U^-(\mathrm{GL}(6))`$-invariant highest-weight functional $`F_\nu`$ given explicitly by leading principal minors $`\Delta_k`$ (columns of length $`\nu'_1, \nu'_2, \dots`$):
- $`F_{(3,3,3,3,2,2)} = \sum_{S_3(X)} \Delta_6(X_i, w) \Delta_6(X_j, w) \Delta_4(X_k)`$,
- $`F_{(4,3,3,3,2,1)} = \sum_{S_3(X)} \Delta_6(X_i, w) \big[\Delta_5(X_j, a_1)\Delta_1(b_1) - \Delta_5(X_j, b_1)\Delta_1(a_1)\big] \Delta_4(X_k)`$,
- $`F_{(4,4,3,3,1,1)} = \sum_{S_3(X)} \Delta_6(X_i, w) \Delta_4(X_j) \Delta_4(X_k) \Delta_2(w)`$,
- $`F_{(5,3,3,3,2)} = \sum_{S_3(X)} \sum_{\text{alt } (a_1, b_1)^{\otimes 2}} \Delta_5(X_i, x_1)\Delta_5(X_j, x_2)\Delta_4(X_k)\Delta_1(y_1)\Delta_1(y_2)`$,
- $`F_{(5,4,3,3,1)} = \sum_{S_3(X)} \big[\Delta_5(X_i, a_1)\Delta_1(b_1) - \Delta_5(X_i, b_1)\Delta_1(a_1)\big] \Delta_4(X_j)\Delta_4(X_k)\Delta_2(w)`$,
- $`F_{(5,5,3,3)} = \sum_{S_3(X)} \Delta_4(X_i)\Delta_4(X_j)\Delta_4(X_k)\Delta_2(w)^2`$.

At $`u_0 = a_1`$, both $`X_1 \wedge w = 0`$ and $`X_3 \wedge w = 0`$, so in every permutation $`(i, j, k)`$ of $`(1, 2, 3)`$ at least one of $`X_i \wedge w, X_j \wedge w`$ vanishes, proving $`F_{(3,3,3,3,2,2)}|_{u_0 = a_1} \equiv 0`$. Conversely, evaluating the remaining five functionals at the explicit integer tuple $`a_1=(1,2,-1,0,1,-2)`$, $`b_1=(2,-1,1,3,-1,1)`$, $`u_0=a_1`$, $`u_1=(1,-2,0,1,3,-1)`$, $`u_2=(0,1,-2,2,-1,3)`$, $`p_1=(2,1,-1,-2,0,1)`$, $`p_2=(-1,0,3,1,-2,2)`$ yields exact nonzero integers for all five (verified deterministically in `verify_all.py`). Since the $`\{u_0 = a_1\}`$-relation submodule is $`\mathrm{GL}(V_{\mathbb{C}})`$-invariant and each $`\mathbb{S}_\nu`$ has multiplicity $`1`$, all five summands with $`\nu_1 \ge 4`$ vanish in $`\widehat{Q}_{1, 2}(V_{\mathbb{C}})`$, leaving $`\widehat{Q}_{1, 2}(V_{\mathbb{C}}) = \mathbb{S}_{(3, 3, 3, 3, 2, 2)}(V_{\mathbb{C}})`$. $`\blacksquare`$

**Lemma 3 (Universal $`\lambda_1 \le 3`$ Bound for $`\widehat{Q}_{d, 2}`$).**
*For every $`d \ge 0`$ and every $`V_{\mathbb{C}}`$, every irreducible $`\mathrm{GL}(V_{\mathbb{C}})`$-summand $`\mathbb{S}_\lambda(V_{\mathbb{C}})`$ of $`\widehat{Q}_{d, 2}(V_{\mathbb{C}})`$ satisfies $`\lambda_1 \le 3`$.*

*Proof.* For $`d = 0`$, $`\widehat{Q}_{0, 2} = \mathbb{S}_{(3,3,3,3)}`$ has $`\lambda_1 = 3`$. Fix a decomposition $`V_{\mathbb{C}} = \mathbb{C} e_1 \oplus H`$, so $`W := \mathbb{S}_{(2, 2)}(V_{\mathbb{C}}) = W_0 \oplus W_1 \oplus W_2`$ and $`M := \mathbb{S}_{(3, 3, 3, 3)}(V_{\mathbb{C}}) = M^{(0)} \oplus M^{(1)} \oplus M^{(2)} \oplus M^{(3)}`$ graded by $`\deg_{e_1}`$. Since $`\widehat{Q}_{1, 2}(V_{\mathbb{C}}) = \mathbb{S}_{(3, 3, 3, 3, 2, 2)}(V_{\mathbb{C}})`$ has $`\deg_{e_1} \le 3`$, we have $`W_a \cdot M^{(b)} = 0`$ in $`\widehat{Q}_{1, 2}(V_{\mathbb{C}})`$ whenever $`a + b \ge 4`$. Moreover, by the Pieri branching rule $`\mathrm{GL}(V_{\mathbb{C}}) \downarrow \mathrm{GL}(H)`$, the $`\deg_{e_1} = r`$ pieces of $`\mathbb{S}_{(3, 3, 3, 3, 2, 2)}(\mathbb{C} e_1 \oplus H)`$ for $`r = 1, 2, 3`$ are multiplicity-free:
- $`r = 3`$: $`\mathbb{S}_{(3,3,3,2,2)}(H)`$,
- $`r = 2`$: $`\mathbb{S}_{(3,3,3,3,2)}(H) \oplus \mathbb{S}_{(3,3,3,2,2,1)}(H)`$,
- $`r = 1`$: $`\mathbb{S}_{(3,3,3,2,2,2)}(H) \oplus \mathbb{S}_{(3,3,3,3,2,1)}(H)`$.

For each of these five $`\mathrm{GL}(H)`$-irreps, taking $`a_1, b_1 \in H`$ (so $`w \in W_0`$) and evaluating the corresponding $`\mathrm{GL}(H)`$-highest-weight projection of $`\sum_{S_3(X)} (X_i \wedge w) \odot (X_j \wedge w) \otimes X_k`$ yields a nonzero integer (verified in `verify_all.py`; e.g., at $`r = 3`$, taking $`p_1 = e_1`$ puts $`e_1`$ into all three $`X_i`$ while $`w \in W_0`$). Hence the map $`W_0 \otimes M^{(r)} \to \widehat{Q}_{1, 2}(V_{\mathbb{C}})_{\deg_{e_1} = r}`$ is **surjective** for every $`r \in \{1, 2, 3\}`$, which implies

$$
W_a \cdot M^{(b)} \;\subset\; W_0 \cdot M^{(a + b)} \quad \text{in } \widehat{Q}_{1, 2}(V_{\mathbb{C}}) \qquad \text{whenever } a + b \le 3.
$$

Now take any $`d \ge 1`$ and any monomial $`x_1 \odot \dots \odot x_d \otimes y \in \widehat{Q}_{d, 2}(V_{\mathbb{C}})`$ with $`x_i \in W_{a_i}`$, $`y \in M^{(b)}`$, and total $`e_1`$-degree $`\sum_{i=1}^d a_i + b \ge 4`$. Choose an index $`i`$ with $`a_i > 0`$. If $`a_i + b \ge 4`$, then $`x_i \otimes y = 0`$ already in $`\widehat{Q}_{1, 2}(V_{\mathbb{C}})`$, so the monomial vanishes. If $`a_i + b \le 3`$, replacing $`x_i \otimes y \in W_{a_i} \cdot M^{(b)}`$ by a sum of elements in $`W_0 \cdot M^{(a_i + b)}`$ strictly decreases $`\sum a_j`$ while keeping $`\sum a_j + b \ge 4`$ fixed. Since $`b \le 3 < \sum a_j + b`$, iterating at most $`d`$ times must hit $`a_i + b \ge 4`$ and annihilate the monomial. Thus $`(\widehat{Q}_{d, 2}(V_{\mathbb{C}}))_{\deg_{e_1} \ge 4} = 0`$, proving $`\lambda_1 \le 3`$ for every irreducible summand $`\mathbb{S}_\lambda(V_{\mathbb{C}})`$ of $`\widehat{Q}_{d, 2}(V_{\mathbb{C}})`$. $`\blacksquare`$

### 4.2 Upper Bound via Macdonald's $`\omega`$-Involution and $`\det_3^4`$ in $`\mathrm{GL}(3)`$

**Theorem 2 (Upper Bound in All Even Dimensions).**
*For every even dimension $`n = 2r \ge 4`$ and every $`d \ge 0`$ (putting $`K := d + 3`$):*

$$
\dim_{\mathbb{C}} (\mathrm{Div}^{d, 2})^{\mathrm{odd}} \;\le\; \dim_{\mathbb{C}} \big(\widehat{Q}_{d, 2}(\mathbb{C}^{2r})\big)^{\mathrm{SO}(2r, \mathbb{C}), \mathrm{odd}} \;\le\; \begin{cases}
1 & \text{if } n = 4k \text{ and } 2k + 1 \le K \le 3k, \\
0 & \text{otherwise.}
\end{cases}
$$

*Proof.* By Littlewood's restriction rule ($`\mathrm{GL}(n) \downarrow O(n)`$), $`\mathbb{S}_\lambda(\mathbb{C}^n)`$ contains a parity-odd $`\mathrm{SO}(n, \mathbb{C})`$-invariant if and only if $`\ell(\lambda) = n`$ and every part $`\lambda_i`$ is odd (and then with multiplicity $`1`$). By Lemma 3, every $`\mathbb{S}_\lambda`$ in $`\widehat{Q}_{d, 2}(\mathbb{C}^{2r})`$ has $`\lambda_1 \le 3`$. Thus any parity-odd $`\mathrm{SO}(2r)`$-invariant summand must have the form $`\lambda = (3^p, 1^{2r - p})`$ with $`3p + (2r - p) = 4d + 12 = 4K`$, i.e., $`p = 2K - r`$, and conjugate partition $`\lambda' = (2r, p, p)`$.

Its multiplicity in $`\widehat{Q}_{d, 2}(\mathbb{C}^{2r})`$ is bounded above by its multiplicity in $`\operatorname{Sym}^d(\mathbb{S}_{(2, 2)}(\mathbb{C}^{2r})) \otimes \mathbb{S}_{(3, 3, 3, 3)}(\mathbb{C}^{2r})`$. Any summand $`\mathbb{S}_\mu \subset \operatorname{Sym}^d(\mathbb{S}_{(2, 2)})`$ with $`c^\lambda_{\mu, (3,3,3,3)} > 0`$ satisfies $`\mu \subset \lambda`$, hence $`\mu_1 \le 3`$. By Macdonald's $`\omega`$-involution on plethysms ($`\omega(h_d[s_{(2, 2)}]) = h_d[\omega(s_{(2, 2)})] = h_d[s_{(2, 2)}]`$), the multiplicity of $`\mathbb{S}_\mu`$ ($`\mu_1 \le 3`$) in $`\operatorname{Sym}^d(\mathbb{S}_{(2, 2)})`$ equals the multiplicity of $`\mathbb{S}_{\mu'}`$ ($`\ell(\mu') \le 3`$) in $`\operatorname{Sym}^d(\mathbb{S}_{(2, 2)}(\mathbb{C}^3))`$. Because $`\mathbb{S}_{(2, 2)}(\mathbb{C}^3) \cong \operatorname{Sym}^2((\mathbb{C}^3)^*) \otimes (\det_3)^2`$, we have

$$
\operatorname{Sym}^d\!\big(\mathbb{S}_{(2, 2)}(\mathbb{C}^3)\big) \;\cong\; \operatorname{Sym}^d(\operatorname{Sym}^2((\mathbb{C}^3)^*)) \otimes (\det_3)^{2d} \;=\; \bigoplus_{\substack{a \ge b \ge c \ge 0 \\ a + b + c = 2d,\; a \le d}} \mathbb{S}_{(2a, 2b, 2c)}(\mathbb{C}^3),
$$

where every partition $`\mu' = (2a, 2b, 2c)`$ has **all even parts** and **multiplicity $`1`$**. Now pass to conjugates in the Littlewood–Richardson coefficient:

$$
c^\lambda_{\mu, (3, 3, 3, 3)} \;=\; c^{\lambda'}_{\mu', (4, 4, 4)} \;=\; c^{(2r, p, p)}_{(2a, 2b, 2c), (4, 4, 4)}.
$$

In $`\mathrm{GL}(3)`$, $`\mathbb{S}_{(4, 4, 4)}(\mathbb{C}^3) = (\det_3)^4`$ is $`1`$-dimensional, so tensoring with $`(4, 4, 4)`$ simply adds $`4`$ to each of the three rows:

$$
c^{(2r, p, p)}_{(2a, 2b, 2c), (4, 4, 4)} \;=\; \delta_{(2a + 4,\; 2b + 4,\; 2c + 4),\; (2r,\; p,\; p)}.
$$

This forces $`p = 2b + 4`$ to be **even**. Since $`p = 2K - r`$:
- If $`n = 4k + 2`$ ($`r = 2k + 1`$ odd), $`p`$ is odd $`\implies`$ **zero solutions** for all $`d \ge 0`$.
- If $`n = 4k`$ ($`r = 2k`$ even), $`p = 2K - 2k`$ is even, uniquely determining $`a = 2k - 2`$ and $`b = c = K - k - 2`$. The inequalities $`0 \le c \le b \le a \le d = K - 3`$ reduce to:

  ```math
  a \le d \iff 2k - 2 \le K - 3 \iff K \ge 2k + 1, \qquad b \le a \iff K - k - 2 \le 2k - 2 \iff K \le 3k
  ```

  (which also gives $`c = K - k - 2 \ge k - 1 \ge 0`$). Thus the multiplicity is $`1`$ for $`2k + 1 \le K \le 3k`$ and $`0`$ otherwise. $`\blacksquare`$

### 4.3 Existence, Order Reduction, and Linear Independence of $`H_{4k, K}`$ in All $`n = 4k`$

For $`n = 4k`$ ($`k \ge 1`$), signature $`(r, s)`$ ($`r + s = 4k`$), and $`j \in \{1, \dots, k\}`$ ($`K = 2k + j`$), define

$$
\mathcal{C}_{4k, 2k+j}(g, o) \;:=\; \operatorname{tr}_{\Lambda^{2k}}\!\Big((\star \widehat{T}^{(j)}) (\star \widehat{T}^{(k)})^2\Big), \qquad T^{(p)} := R^{\wedge p} \wedge g^{\wedge (2k - 2p)},
$$

where $`\widehat{T}^{(p)} : \Lambda^{2k} \to \Lambda^{2k}`$ is the metric-raised operator $`\langle \alpha, \widehat{T}^{(p)} \beta \rangle_g = T^{(p)}(\alpha, \beta)`$.

1. **Naturality, parity-oddness, and divergence-freeness:** $`\mathcal{C}_{4k, K}`$ is a smooth polynomial natural scalar containing three factors of $`\star`$ ($`\star_{-o} = -\star_o`$), so $`\mathcal{C}_{4k, K}(g, -o) = -\mathcal{C}_{4k, K}(g, o)`$. By Noether's second theorem, its Euler–Lagrange tensor $`H_{4k, K} := \mathrm{E}(\mathcal{C}_{4k, K})`$ is natural, symmetric, parity-odd, and identically divergence-free ($`\nabla^a (H_{4k, K})_{ab} = 0`$).

2. **Exact polarization and fourth-order cancellation in every signature $`(r, s)`$:** On $`\Lambda^{2k}(\mathbb{R}^{r, s})`$, $`\star`$ is self-adjoint ($`\langle \star \alpha, \beta \rangle_g = \langle \alpha, \star \beta \rangle_g`$) with $`\star^2 = (-1)^{4k^2 + s} = (-1)^s`$. Evaluating the complete polarization $`\Phi_{\mathcal{C}_{4k, 2k+j}}`$ on $`K = 2k + j`$ rank-$`1`$ curvature tensors $`R_i = w_i \otimes w_i`$ ($`w_i = a_i \wedge b_i \in \Lambda^2`$) gives, up to a positive combinatorial constant $`c_{k, j} > 0`$,

   ```math
   \Phi_{\mathcal{C}_{4k, 2k+j}}(w_1, \dots, w_K) \;=\; (-1)^s c_{k, j} \sum_{\substack{S_1 \sqcup S_2 \sqcup S_3 = \{1, \dots, K\} \\ |S_1| = j,\; |S_2| = |S_3| = k}} \det_{4k}(W_{S_2}, W_{S_3}) \, \langle W_{S_1} \wedge W_{S_2},\; W_{S_1} \wedge W_{S_3} \rangle_g,
   ```

   where $`W_S = \bigwedge_{i \in S} w_i`$. The fourth-order ($`\nabla^2 R`$, i.e. $`g_4`$) part of $`H_{4k, K} = \mathrm{E}(\mathcal{C}_{4k, K})`$ at $`g_1 = 0`$ is linearly generated by $`g_4 = v^2 \otimes q^4`$, which evaluates $`\Phi_{\mathcal{C}_{4k, K}}`$ on $`w_1 = u \wedge q`$, $`w_2 = v \wedge q`$ (satisfying $`w_1 \wedge w_2 = 0`$). In **every** partition $`S_1 \sqcup S_2 \sqcup S_3 = \{1, \dots, K\}`$, since $`|\{1, 2\}| = 2 < 3`$, at least one of $`S_1, S_2, S_3`$ misses $`\{1, 2\}`$, so its complement (one of $`S_2 \cup S_3`$, $`S_1 \cup S_3`$, $`S_1 \cup S_2`$) contains **both** $`1`$ and $`2`$. Hence at least one of $`W_{S_2} \wedge W_{S_3}`$, $`W_{S_1} \wedge W_{S_2}`$, $`W_{S_1} \wedge W_{S_3}`$ contains $`w_1 \wedge w_2 = 0`$ and vanishes identically! Therefore all fourth-order terms cancel identically, so $`H_{4k, K}`$ has order $`\le 3`$, i.e., $`H_{4k, K} \in \mathcal{V}_{4k, (r, s)}^{\mathrm{odd}}`$.

3. **Nonvanishing (exact third-orderness) and linear independence in every signature $`(r, s)`$:** On $`\mathbb{C}^{4k} = \bigoplus_{q=1}^k \mathbb{C}^4_q`$ with standard orthonormal basis $`\{e_1, \dots, e_{4k}\}`$, evaluate the $`D_3^2`$ symbol $`\Psi_{H_{4k, 2k+j}}`$ on:
   - Block $`1`$: $`u_0 = e_1`$, $`u_1 = e_2`$, $`u_2 = e_3`$, $`p_1 = e_4`$, $`p_2 = e_1 + e_2 + e_3`$ (giving $`\Psi_{H_{4, 3}} = 6`$);
   - Blocks $`2, \dots, j`$: three $`2`$-forms $`e_{4q-3}\wedge e_{4q-2}`$, $`e_{4q-1}\wedge e_{4q}`$, $`(e_{4q-3}+e_{4q-1})\wedge(e_{4q-2}-e_{4q})`$ each (contributing $`-6`$ per block);
   - Blocks $`j+1, \dots, k`$: two $`2`$-forms $`e_{4q-3}\wedge e_{4q-2}`$, $`(e_{4q-3}+e_{4q-1})\wedge(e_{4q-2}+e_{4q})`$ each (contributing $`+2`$ per block).
   Because $`\det_{4k}(W_{S_2}, W_{S_3})`$ requires exactly two $`2`$-forms from every $`\mathbb{C}^4_q`$, the sum factors across blocks to the exact nonzero integer

   ```math
   \Psi_{H_{4k, 2k+j}} \;=\; 6 \cdot (-6)^{j - 1} \cdot 2^{k - j} \;=\; (-1)^{j - 1} 2^k 3^j \;\neq\; 0.
   ```

   (Equivalently, on a product of $`k`$ oriented $`4`$-manifolds $`M_1^4 \times \dots \times M_k^4`$, every block with $`p_i \in \{0, 4\}`$ has zero trace under an odd number of Hodge stars, yielding $`\mathcal{C}_{4k, 2k+j} = \sum_{|S|=j} \prod_{i \in S} \mathcal{C}_{4,3}(g_i) \prod_{i \notin S} p_1(g_i)`$, whose variation along $`M_1^4`$ equals $`H_{4,3}(g_1) \sum_{1 \in S} \prod_{i \in S \setminus \{1\}} \mathcal{C}_{4,3}(g_i) \prod_{i \notin S} p_1(g_i) \neq 0`$.)
   By Zariski density of $`\mathbb{R}^{r, s} \subset \mathbb{C}^{4k}`$, each $`H_{4k, K}`$ is nonzero on real metrics of every signature $`(r, s)`$. Since $`H_{4k, 2k+1}, \dots, H_{4k, 3k}`$ are homogeneous of pairwise distinct derivative weights $`w = 2K \in \{4k+2, \dots, 6k\}`$, they are linearly independent. Combined with Theorem 2 and the Injectivity Corollary, this completes the classification in all even dimensions $`n = 2r \ge 4`$: $`\dim \mathcal{V}_{4k+2, (r, s)}^{\mathrm{odd}} = 0`$, and $`\dim \mathcal{V}_{4k, (r, s)}^{\mathrm{odd}} = k`$ with basis $`\{H_{4k, K} : K = 2k+1, \dots, 3k\}`$. $`\blacksquare`$

---

## 5. Complete Classification in All Odd Dimensions ($`n = 2r + 1 \ge 3`$)

For $`n = 2r + 1`$ odd, by Theorem 1 and the Injectivity Corollary, every nonzero $`E \in \mathcal{V}_{n, (r, s)}^{\mathrm{odd}}`$ has exact $`g_3`$-degree $`m = 1`$, and $`E \mapsto (\Psi_d)_{d \ge 0} \in \bigoplus_{d \ge 0} (\widetilde{\mathrm{Div}}^{d, 1})^{\mathrm{odd}}`$ is injective.

### 5.1 Four-Line Universal Vanishing for All $`w = 2d + 3 > n`$

**Theorem 3 (Universal Vanishing of $`\widetilde{\mathrm{Div}}^{d, 1}`$ for $`n \le 2d + 2`$).**
*For every $`d \ge 0`$ and every $`\Psi_d \in \widetilde{\mathrm{Div}}^{d, 1}`$ (parity-even or parity-odd, in any dimension $`n`$), fix arbitrary vectors $`u_1, p_1, a_1, b_1, \dots, a_d, b_d \in V_{\mathbb{C}}`$ and let $`S := \operatorname{span}(u_1, p_1, a_1, b_1, \dots, a_d, b_d) \subset V_{\mathbb{C}}`$. Then the quadratic form $`Q(u_0) := \Psi_d(a_1 \wedge b_1, \dots, a_d \wedge b_d;\; u_0, u_1;\; p_1)`$ vanishes identically on $`S`$. In particular:*
1. *If $`n \le 2d + 2`$ (i.e., $`w = 2d + 3 > n`$), then $`\Psi_d \equiv 0`$.*
2. *If $`n = 2d + 3`$ (i.e., $`w = n`$), then $`\det_n(u_0, u_1, p_1, a_1, b_1, \dots, a_d, b_d)`$ divides $`\Psi_d`$.*

*Proof.* Let $`B(v, w) := \Psi_d(a_1 \wedge b_1, \dots, a_d \wedge b_d;\; \{v, w\}, u_1;\; p_1)`$ be the symmetric bilinear form associated to $`Q`$. We show $`B(v, w) = 0`$ for every pair of generators $`v, w \in \{u_1, p_1, a_1, b_1, \dots, a_d, b_d\}`$:
1. **$`v = p_1`$, arbitrary $`w`$:** By (S1) ($`u_0 \mapsto u_0 + t p_1`$ invariance), $`B(p_1, w) = 0`$.
2. **Diagonal & same-pair entries:** $`B(u_1, u_1) = Q(u_1) = 0`$ by alternation in $`(u_0, u_1)`$. By (S3), $`Q(a_i) = Q(b_i) = Q(a_i + b_i) = 0`$ (since $`(a_i + b_i) \wedge b_i = a_i \wedge b_i`$), so $`B(a_i, a_i) = B(b_i, b_i) = B(a_i, b_i) = 0`$.
3. **Cross-terms $`B(a_i, u_1)`$ (and $`B(b_i, u_1)`$):** By symmetry of $`w_1, \dots, w_d`$, set $`i = 1`$ and substitute $`(x, y, u_0, u_1, p_1) = (b_1, a_1, u_1, u_1, p_1)`$ into the $`m = 1`$ uncontracted divergence identity (1):

   ```math
   \Psi_d\big(b_1 \wedge a_1, w_2, \dots;\; \{a_1, u_1\}, u_1;\; p_1\big) + \Psi_d\big(u_1 \wedge p_1, w_2, \dots;\; \{p_1, u_1\}, b_1;\; a_1\big) = 0.
   ```

   Since $`(b_1 \wedge a_1)^{\otimes 2} = (a_1 \wedge b_1)^{\otimes 2}`$, the first term is $`B(a_1, u_1)`$. In the second term, both $`p_1`$ and $`u_1`$ lie in the $`2`$-plane of the first curvature slot $`u_1 \wedge p_1`$, so by (S3) the bilinearization $`\{p_1, u_1\}`$ vanishes identically. Hence $`B(a_1, u_1) = 0`$.
4. **Cross-terms $`B(a_i, a_j)`$ ($`i \neq j`$, and similarly $`B(a_i, b_j), B(b_i, b_j)`$):** By symmetry, set $`(i, j) = (1, 2)`$ and suppress the fixed slots $`w_3, \dots, w_d`$. Define

   ```math
   T_1 := \Psi_d(a_1\wedge b_1, a_2\wedge b_2;\; \{a_1, a_2\}, u_1;\; p_1), \quad T_2 := \Psi_d(u_1\wedge p_1, a_2\wedge b_2;\; \{p_1, a_2\}, b_1;\; a_1),
   ```

   ```math
   T_3 := \Psi_d(u_1\wedge p_1, a_1\wedge b_1;\; \{p_1, a_1\}, b_2;\; a_2).
   ```

   Applying eq. (1) three times (using $`(x \wedge y)^{\otimes 2} = (y \wedge x)^{\otimes 2}`$, symmetry in $`(w_1, w_2)`$, and symmetry of $`\{\cdot, \cdot\}`$):
   - $`(x, y, w_2, u_0, u_1, p_1) = (b_1, a_1, a_2\wedge b_2, a_2, u_1, p_1) \implies T_1 + T_2 = 0`$;
   - $`(x, y, w_2, u_0, u_1, p_1) = (b_2, a_2, u_1\wedge p_1, p_1, b_1, a_1) \implies T_2 + T_3 = 0`$;
   - $`(x, y, w_2, u_0, u_1, p_1) = (u_1, p_1, a_1\wedge b_1, a_1, b_2, a_2) \implies T_3 + T_1 = 0`$.

   Summing $`(T_1 + T_2) - (T_2 + T_3) + (T_3 + T_1) = 2 T_1 = 0`$ yields $`B(a_1, a_2) = T_1 = 0`$.

Thus $`B \equiv 0`$ on $`S \times S`$, so $`Q \equiv 0`$ on $`S`$. If $`n \le 2d + 2`$, then generically the $`2d + 2`$ generators of $`S`$ span all of $`V_{\mathbb{C}}`$, so $`\Psi_d \equiv 0`$ by Zariski density. If $`n = 2d + 3`$, then $`\Psi_d`$ vanishes whenever the $`n`$ vectors $`(u_0, u_1, p_1, a_1, b_1, \dots, a_d, b_d)`$ are linearly dependent; since $`\det_n`$ is irreducible, $`\det_n`$ divides $`\Psi_d`$. $`\blacksquare`$

### 5.2 Vanishing for $`w < n`$ and Complete Classification at $`w = n`$

1. **Weight $`w = 2d + 3 < n`$:** $`\Psi_d`$ is a parity-odd $`\mathrm{SO}(n, \mathbb{C})`$-invariant polynomial of $`2d + 3 < n`$ vectors, which is identically $`0`$ by Weyl's First Fundamental Theorem (every $`\varepsilon_n`$-contraction repeats a vector).

2. **Reduction to exact weight $`w = n`$:** By (1) and Theorem 3(1), for odd $`n = 2r + 1`$, ONLY $`d = r - 1`$ ($`2d + 3 = n`$) can have $`\Psi_d \neq 0`$. Since $`m = 1`$ and $`E(g_0, 0, g_2, -g_3, o) = -E(g_0, 0, g_2, g_3, o)`$ forbids any $`g_3^0`$ term, $`E(g_0, 0, g_2, g_3, o)`$ is automatically a polynomial homogeneous of degree $`1`$ in $`g_3`$ and degree $`r - 1`$ in $`g_2`$ — i.e., **homogeneous of exact derivative weight $`w = n`$**!

3. **Dimensions $`n = 4k + 1`$ ($`r = 2k`$, $`d = 2k - 1`$):** By Theorem 3(2),

   ```math
   \Psi_d = \det_n(u_0, u_1, p_1, a_1, b_1, \dots, a_d, b_d) \cdot R(a_1, b_1, \dots, a_d, b_d;\; u_0, u_1;\; p_1),
   ```

   where $`R`$ is an $`O(n, \mathbb{C})`$-invariant polynomial of multidegree $`(1, 1, \dots, 1;\; 1, 1;\; 2)`$, antisymmetric in each $`(a_i, b_i)`$, symmetric in $`(w_1, \dots, w_d)`$, symmetric in $`(u_0, u_1)`$, and invariant under $`u_0 \mapsto u_0 + t p_1, u_1 \mapsto u_1 + s p_1`$. Hence $`R = R(Y_0, Y_1;\; w_1, \dots, w_d)`$ is a multilinear $`O(n, \mathbb{C})`$-invariant of $`d + 2 = 2k + 1`$ skew-symmetric matrices $`Y_0 = u_0 \wedge p_1, Y_1 = u_1 \wedge p_1, w_1, \dots, w_{2k-1} \in \mathfrak{so}(n, \mathbb{C})`$, symmetric under $`S_2(Y) \times S_{2k-1}(w)`$. Since $`n`$ is odd, $`O(n, \mathbb{C})`$-invariants of skew-symmetric matrices are spanned by products of traces $`\operatorname{tr}(M_{i_1} \cdots M_{i_s})`$. Because $`d + 2 = 2k + 1`$ is **odd**, every monomial contains at least one odd-length cycle $`C = \operatorname{tr}(M_{i_1} \cdots M_{i_s})`$ ($`s`$ odd). Reversing $`C`$ multiplies it by $`(-1)^s = -1`$ (since $`M_i^T = -M_i`$):
   - If $`C`$ contains $`0`$ or $`1`$ of $`\{Y_0, Y_1\}`$, reversing the $`w`$-entries in $`C`$ leaves all other cycles untouched and negates the product;
   - If $`C`$ contains both $`Y_0, Y_1`$, swapping $`Y_0 \leftrightarrow Y_1`$ and reversing the $`w`$-entries in $`C`$ leaves all other cycles untouched and negates the product.
   Hence symmetrizing over $`S_2(Y) \times S_{2k-1}(w)`$ kills every monomial: $`R \equiv 0 \implies \Psi_d \equiv 0 \implies \mathcal{V}_{4k + 1, (r, s)}^{\mathrm{odd}} = \{0\}`$.

4. **Dimensions $`n = 4k - 1`$ ($`r = 2k - 1`$, $`d = 2k - 2`$):**
   First, we prove:

   **Lemma 4 (No Odd-Dimensional Parity-Odd Scale-Invariant Natural Scalars).** *For every odd $`n \ge 1`$, every polynomial parity-odd natural scalar $`\ell`$ (of any finite order) of derivative weight $`w = n`$ vanishes identically.*

   *Proof.* By the Thomas replacement theorem (Riemann normal coordinates), $`\ell`$ is a linear combination of complete contractions of one $`\varepsilon_{i_1 \dots i_n}`$ with products of symmetrized covariant derivatives $`\nabla_{(j_1 \dots j_r)} R_{abcd}`$ of weights $`w_i = r_i + 2`$ summing to $`n`$. For each factor:
   - $`r = 0`$ ($`w_i = 2`$): by the first Bianchi identity $`R_{a[bcd]} = 0`$, at most $`2 = w_i`$ indices can contract into $`\varepsilon`$.
   - $`r = 1`$ ($`w_i = 3`$): by the first Bianchi identity, at most $`2`$ indices of $`(a, b, c, d)`$ can enter $`\varepsilon`$. If $`e`$ and two indices of $`R_{abcd}`$ enter $`\varepsilon`$, then either $`\nabla_{[e} R_{ab]cd} = 0`$ (second Bianchi), or $`\nabla_{[e} R_{a|b|c]d} = -\frac{1}{2}\nabla_{[e} R_{ca]bd} = 0`$ (first + second Bianchi). Thus at most $`2 < 3 = w_i`$ indices can enter $`\varepsilon`$.
   - $`r \ge 2`$ ($`w_i = r + 2 \ge 4`$): at most $`1`$ symmetric derivative index and $`2`$ curvature indices can enter $`\varepsilon`$, totaling $`\le 3 < 4 \le w_i`$.

   Therefore $`n \le \sum_i (\text{max }\varepsilon\text{-indices of factor }i) \le \sum_i w_i = n`$, forcing every $`r_i = 0`$ and hence $`n = \sum_i 2`$ to be **even**, a contradiction. $`\blacksquare`$

   Now let $`E \in \mathcal{V}_{4k - 1, (r, s)}^{\mathrm{odd}}`$. By §5.2(2), $`E`$ is polynomial and homogeneous of exact weight $`w = n = 4k - 1`$. By **Anderson–Pohjanpelto Theorem 1** (`arXiv:1202.5811v1`, valid in every signature $`(r, s)`$), there exist an everywhere-smooth natural scalar density $`L = \mu_g \ell`$ and an invariant polynomial $`P \in I^{2k}(\mathfrak{so}(r, s))`$ such that $`\mu_g E^{ab} = \mathrm{E}^{ab}(L) + C_P^{ab}`$. Put $`\Delta^{ab} := \mu_g E^{ab} - C_P^{ab} = \mathrm{E}^{ab}(\mu_g \ell)`$. Because $`\Delta^{ab}`$ is parity-odd and homogeneous of weight $`w = n`$, under constant metric rescaling $`g \mapsto \lambda g`$ we have $`\Delta^{ab}(\lambda g) = \lambda^{-1} \Delta^{ab}(g)`$. Setting $`\lambda = t^{-2}`$ ($`t > 0`$) and using coordinate dilation $`\delta_t(z) = t z`$, naturality gives $`\ell(t^{-2} g)|_0 = \ell(g_0, t g_1, t^2 g_2, \dots, t^q g_q)`$, and the variation of $`\int \ell(\lambda g) \mu_{\lambda g}`$ gives

   ```math
   \mathrm{E}^{ab}\!\big(\mu_g \, \ell(g_0, t g_1, t^2 g_2, \dots, t^q g_q)\big) = \lambda^{1 - n/2} \Delta^{ab}(\lambda g) = \lambda^{-n/2} \Delta^{ab}(g) = t^n \Delta^{ab}(g).
   ```

   Applying $`\frac{1}{n!} \left.\frac{\partial^n}{\partial t^n}\right|_{t=0}`$ (which commutes with $`\mathrm{E}^{ab}`$) and projecting onto parity-oddness yields $`\Delta^{ab} = \mathrm{E}^{ab}(\mu_g \ell_n^{\mathrm{odd}})`$, where $`\ell_n^{\mathrm{odd}}`$ is a polynomial parity-odd natural scalar of weight $`w = n`$. By Lemma 4, $`\ell_n^{\mathrm{odd}} \equiv 0`$, so $`\Delta^{ab} \equiv 0`$ and $`\mu_g E^{ab} = C_P^{ab}`$.

   Finally, since $`n = 4k - 1`$ is odd, the ring $`I(\mathfrak{so}(4k - 1, \mathbb{C}))`$ is freely generated by $`\operatorname{tr}(\Omega^2), \operatorname{tr}(\Omega^4), \dots, \operatorname{tr}(\Omega^{4k-2})`$. Since every part $`2\lambda_j`$ of a partition $`\lambda \vdash k`$ satisfies $`2\lambda_j \le 2k \le 4k - 2`$, the degree-$`2k`$ piece $`I^{2k}(\mathfrak{so}(r, s))`$ has exact dimension $`p(k)`$ with basis $`\{P_\lambda : \lambda \vdash k\}`$. To prove the $`p(k)`$ tensors $`\{C_{P_\lambda}\}`$ are linearly independent, suppose $`C_P \equiv 0`$ for some $`P = \sum_{\lambda \vdash k} c_\lambda P_\lambda`$. Then the symbol $`\Psi_{C_P} = \det_n \cdot P^{\mathrm{pol}}(u_0 \wedge p_1, u_1 \wedge p_1, w_1, \dots, w_{2k-2})`$ vanishes identically, so by Zariski density and the spanning of $`\mathfrak{so}(4k-1, \mathbb{C})`$ by simple $`2`$-forms, $`P^{\mathrm{pol}}(Y, Y, X, \dots, X) = 0`$ for every simple $`2`$-form $`Y`$ and every $`X \in \mathfrak{so}(4k-1, \mathbb{C})`$. Put $`X`$ in Cartan block-diagonal form on $`\mathbb{C} e_0 \oplus \bigoplus_{a=1}^{2k-1} \mathbb{C}^2_a`$ with $`2 \times 2`$ blocks $`\left(\begin{smallmatrix} 0 & x_a \\ -x_a & 0 \end{smallmatrix}\right)`$ ($`z_a := x_a^2`$), so $`P(X) = f(z_1, \dots, z_{2k-1})`$ is a homogeneous symmetric polynomial of degree $`k`$ in $`2k - 1 \ge k`$ variables. Taking $`Y = e_{2a-1} \wedge e_0`$ perturbs only the $`3 \times 3`$ block on $`\{0, 2a-1, 2a\}`$ to eigenvalues $`0, \pm i\sqrt{z_a + t^2}`$, shifting $`z_a \mapsto z_a + t^2`$ while leaving $`z_b`$ ($`b \neq a`$) fixed:

   ```math
   P(X + t Y) = f(z_1, \dots, z_a + t^2, \dots, z_{2k-1}) = f(z) + t^2 \frac{\partial f}{\partial z_a}(z) + O(t^4).
   ```

   Thus $`0 = \binom{2k}{2} P^{\mathrm{pol}}(Y, Y, X, \dots, X) = \frac{\partial f}{\partial z_a}(z)`$ for all $`a = 1, \dots, 2k-1`$, forcing $`f \equiv 0`$, hence $`P \equiv 0`$. Therefore $`\dim_{\mathbb{R}} \mathcal{V}_{4k-1, (r, s)}^{\mathrm{odd}} = p(k)`$ with basis $`\{C_{P_\lambda} : \lambda \vdash k\}`$. $`\blacksquare`$

---

## 6. Primary Sources Opened and Verified

1. A. Navarro and J. Navarro, *Lovelock's theorem at third order*, `arXiv:2612.24992v1` (15 December 2026) — full LaTeX source read (`Lemma 2.1`, `Lemma 2.2`, `Proposition 2.3`, `Proposition 3.1`, `Lemmas 4.1–4.3`, eq. (881), `Theorem A–C`).
2. I. M. Anderson and J. Pohjanpelto, *Variational Principles for Natural Divergence-free Tensors in Metric Field Theories*, `arXiv:1202.5811v1` (2012) — full LaTeX source read (`Theorem 1`, `Lemma 9`, `Section 5`).
3. Proposer's notes and verification scripts in `DelicateNorman/pc-open-questions-20261216` (commit `211ed2dc17d3748db150f39b894a022af1b69814`, `lovelock/{README.md,statement.md,verify.py,crosscheck.py}`) and GitHub Issue [#1773](https://github.com/OpenRSI-Foundation/physics-commons/issues/1773).
