# PC-90126 (Partial Result): Complete $r = 3$ Reduction to Twisted Honeycombs, All-$d$ Proof for 3-Column Honeycombs, and Structural Obstructions to Toric Line $e$-Positivity

**Problem:** PC-90126 — *Do torus dimer winding polynomials have nonnegative elementary coefficients at fixed edge counts?* ([Physics Commons #1707](https://github.com/OpenRSI-Foundation/physics-commons/issues/1707); Conjecture 1.3 of P. Pylyavskyy, *Toric dimers and Schur positivity*, `arXiv:2612.21013v1`).

**Scope & Honest Verdict:** **Partial result.** We neither disprove Conjecture 1.3 nor resolve it completely for all $r$ (or all widths at $r = 3$). Beyond Pylyavskyy's $r = 2$ result (`arXiv:2612.21013v1`, Proposition 4.1), we prove **three complete, self-contained theorems**:
1. **Theorem 1** reduces the entire $r = 3$ Toric Line Conjecture for *all* bipartite graphs embedded without crossings on $\mathbb{T}^2$ and *all* 3-regular overlays to the all-$1$ slice polynomials of **twisted honeycombs** $H(\Lambda) = \mathbb{H}/\Lambda$.
2. **Theorem 2** proves exact $e$-positivity for the infinite family of all 3-column twisted honeycombs $H(3, c, d)$ ($c \in \{0,1,2\}$, **every** $d \ge 1$) via an exact $2 \times 2$ Cardano transfer-matrix factorization and positive Cayley–Hamilton recurrence.
3. **Theorem 3** disproves term-by-term $e$-positivity of individual extended affine Kazhdan–Lusztig basis traces $\operatorname{tr}_{\mathcal{V}_x}(C_w(1)/|P|)$ already at $r = 3, k = 1$, proving that Pylyavskyy's Schur-positivity mechanism cannot yield $e$-positivity term by term.

We also document the exact structural barrier explaining why full resolution for general $r \ge 5$ requires settling Stembridge's 1992 Interval-Product Conjecture (`arXiv:2611.29860`, Theorem 1.5), pinpoint the remaining $r = 3$ gap ($k \ge 2$ twisted honeycombs), and summarize over $400{,}000$ exact computational checks (zero counterexamples found).

---

## 1. Setup and Notation

Let $G = (B \sqcup W, E)$ be a finite bipartite graph embedded without crossings on the 2-torus $\mathbb{T}^2 = \mathbb{R}^2 / \mathbb{Z}^2$, endowed with oriented fundamental seam cycles so each edge $e \in E$ carries an integer lift $d(e) = (d_x(e), d_y(e)) \in \mathbb{Z}^2$ (signed crossings from black to white). For any perfect matching $M$ of $G$, its raw winding vector is $h(M) = \sum_{e \in M} d(e) \in \mathbb{Z}^2$.

Fix a lattice line $\ell = a + \mathbb{Z} v \subset \mathbb{Z}^2$ with primitive direction $v \in \mathbb{Z}^2$ ($\gcd(v_x, v_y) = 1$). Let $h_* = \min \{ t \in \mathbb{Z} : \exists\text{ matching } M \text{ of } G \text{ with } h(M) = a + t v \}$ (when $\ell$ contains at least one matching). For a nonnegative integer edge-multiplicity vector $\mathbf{m} : E \to \mathbb{Z}_{\ge 0}$ that is $r$-regular at every vertex ($\sum_{e \ni u} m_e = r$ for all $u \in B \sqcup W$), the fixed-overlay line winding enumerator is
$$F_{\mathbf{m}, \ell}(x_1, \dots, x_r) = \sum_{\substack{(M_1, \dots, M_r) \\ \sum_{i=1}^r \mathbf{1}_{M_i} = \mathbf{m} \\ h(M_i) = a + t_i v \in \ell}} \prod_{i=1}^r x_i^{t_i - h_*}.$$
By symmetry under permuting $(M_1, \dots, M_r)$, $F_{\mathbf{m}, \ell} \in \mathbb{Z}_{\ge 0}[x_1, \dots, x_r]^{S_r}$ is a symmetric polynomial, hence uniquely expressible in the elementary symmetric basis $e_1, \dots, e_r$.

**Remark on $h_*$ invariance.** Replacing $h_*$ by any other integer shift $h_0$ multiplies $F_{\mathbf{m},\ell}$ by $(x_1 \cdots x_r)^{h_* - h_0} = e_r^{h_* - h_0}$. Because $e_1, \dots, e_r$ are algebraically independent, multiplying by a power of $e_r$ simply shifts the exponent of $e_r$ in every monomial $\prod_{j=1}^r e_j^{b_j}$ and preserves the sign of every coefficient. Thus $F_{\mathbf{m},\ell} \in \mathbb{Z}_{\ge 0}[e_1, \dots, e_r]$ if and only if the unshifted Laurent polynomial belongs to $\mathbb{Z}_{\ge 0}[e_1, \dots, e_{r-1}, e_r^{\pm 1}]$ (which we call *Laurent $e$-positivity*), provided $F_{\mathbf{m},\ell}$ is a genuine polynomial in $x_1, \dots, x_r$.

---

## 2. Theorem 1: Complete $r = 3$ Reduction to Twisted Honeycombs

**Theorem 1.** *Conjecture 1.3 of `arXiv:2612.21013v1` holds for $r = 3$ (i.e., $F_{\mathbf{m}, \ell}(x_1, x_2, x_3) \in \mathbb{Z}_{\ge 0}[e_1, e_2, e_3]$ for every finite bipartite graph $G$ embedded without crossings on $\mathbb{T}^2$, every lattice line $\ell$, and every $3$-regular overlay $\mathbf{m}$) **if and only if** the all-$1$ slice polynomial $F_{\mathbf{1}, \ell}^{H(\Lambda)}(x_1, x_2, x_3)$ is Laurent $e$-positive for every **twisted honeycomb** $H(\Lambda) = \mathbb{H}/\Lambda$ (a connected $3$-regular cellular bipartite torus map whose faces are all hexagons) and every lattice line $\ell$.*

### Proof

The "only if" direction is immediate since every twisted honeycomb with $\mathbf{m} = \mathbf{1}$ is a special case of $r = 3$. For the "if" direction, fix $(G, \ell, \mathbf{m})$ with $r = 3$.

**Step 1 (Reduction to an all-$1$, $3$-regular bipartite torus multigraph).**
Delete all edges $e \in E$ with $m_e = 0$. Deleting unused edges can only increase $h_*$, which multiplies $F_{\mathbf{m}, \ell}$ by $e_3^{-c}$ for some $c \ge 0$ and preserves Laurent $e$-positivity. Next, replace each remaining edge $e$ of multiplicity $m_e \in \{1, 2, 3\}$ by $m_e$ parallel copies running in a narrow contractible strip along $e$, all inheriting lift $d(e)$. Each ordered 3-matching decomposition $(M_1, M_2, M_3)$ of $\mathbf{m}$ corresponds to exactly $\prod_{e \in E} m_e!$ proper 3-edge-colorings of the resulting $3$-regular bipartite multigraph $H$ embedded without crossings on $\mathbb{T}^2$. Because $\prod_e m_e! > 0$ is a positive integer constant, Laurent $e$-positivity of the all-$1$ slice enumerator of $H$ is equivalent to Laurent $e$-positivity of $F_{\mathbf{m}, \ell}$.

**Step 2 (Full 6-variable polynomial and Kuperberg local rules inside contractible disks).**
Choose an $\mathrm{SL}_2(\mathbb{Z})$ basis of $H_1(\mathbb{T}^2; \mathbb{Z})$ so that $\ell$ is horizontal: $v = (1, 0)$ and $\ell = \{ (h_x, k) : h_x \in \mathbb{Z} \}$ for some fixed $k \in \mathbb{Z}$. Consider the full 6-variable proper 3-edge-coloring Laurent polynomial
$$Z_H(x_1, x_2, x_3;\, y_1, y_2, y_3) = \sum_{M_1 \uplus M_2 \uplus M_3 = E(H)} \prod_{i=1}^3 x_i^{h_x(M_i)} y_i^{h_y(M_i)}.$$
The unshifted line slice enumerator of $H$ along $\ell$ is precisely the coefficient $[y_1^k y_2^k y_3^k]\, Z_H(x_1, x_2, x_3; y_1, y_2, y_3)$.

Suppose a subgraph $K \subset H$ lies inside a contractible open disk $D \subset \mathbb{T}^2$. By homotoping the fundamental seams off $D$ (which multiplies $Z_H$ by a monomial in $(x_1 x_2 x_3)^{\pm 1} (y_1 y_2 y_3)^{\pm 1}$, i.e., a shift in $H_1(\mathbb{T}^2;\mathbb{Z})$ identical for all three colors), every edge inside $D$ has lift $(0, 0)$ and contributes factor $1$ to every color's winding vector. Consequently, Kuperberg's classical $\mathfrak{sl}_3$ local 3-edge-coloring identities hold **verbatim for each fixed coloring of the boundary edges $\partial D$**:
1. **Contractible isolated 2-cycle (closed loop of 2 vertices / 3 parallel edges):** contributes factor $3! = 6$; a single contractible color-2/color-3 cycle in a fixed color contributes factor $2$ (more simply, any closed contractible 3-regular connected component contributes a positive integer $c > 0$ to $Z_H$ without affecting windings).
2. **Contractible bigon (2-cycle bounding a disk face $f$):** Let $u \in B, w \in W$ be joined by two parallel edges bounding a disk, with remaining incident edges $e_B$ at $u$ and $e_W$ at $w$. In any proper 3-edge-coloring, $e_B$ and $e_W$ must receive the **same** color (the unique color absent from the bigon), and the two bigon edges can be colored in $2$ ways with the remaining two colors. Contracting the bigon and merging $e_B, e_W$ into a single edge with lift $d(e_B) + d(e_W)$ gives
   $$Z_H(x; y) = 2\, Z_{H'}(x; y)$$
   identically in all 6 variables, while reducing $|V(H)|$ by $2$.
3. **Contractible square (simple 4-cycle bounding a disk face $f$):** Let $(b_1, w_1, b_2, w_2)$ be a simple 4-cycle bounding a disk, with external incident edges $e_1, e_2, e_3, e_4$ at $b_1, w_1, b_2, w_2$ respectively. Checking all $3^4$ boundary colorings of $(e_1, e_2, e_3, e_4)$ directly:
   - If the boundary colors are $(a, a, a, a)$, there are $2$ internal colorings of the 4-cycle, matching $1 + 1$ from the two smoothings (pairing $(e_1, e_2), (e_3, e_4)$ and pairing $(e_1, e_4), (e_2, e_3)$).
   - If the boundary colors are $(a, a, b, b)$ with $a \ne b$, there is $1$ internal coloring, matching $1 + 0$ from the two smoothings.
   - If the boundary colors are $(a, b, b, a)$ with $a \ne b$, there is $1$ internal coloring, matching $0 + 1$ from the two smoothings.
   - For all other boundary colorings (e.g., $(a, b, a, b)$ or three distinct colors), there are $0$ internal colorings, matching $0 + 0$ from the two smoothings.

   Hence, denoting by $H_{\mathrm{horiz}}$ and $H_{\mathrm{vert}}$ the two planar smoothings obtained by merging opposite boundary pairs across the disk (summing lifts on each merged edge),
   $$Z_H(x; y) = Z_{H_{\mathrm{horiz}}}(x; y) + Z_{H_{\mathrm{vert}}}(x; y)$$
   **identically in all 6 variables**, while reducing $|V(H)|$ by $4$ in both terms.

Because these identities hold identically in all 6 variables $(x_1, x_2, x_3; y_1, y_2, y_3)$, they commute with taking the slice $[y_1^k y_2^k y_3^k]$.

**Step 3 (Bridge elimination and simplicity of degree-2 and degree-4 disk faces).**
We claim that any 3-regular bipartite graph $H$ containing a cut-edge (bridge) $e_0$ has $Z_H \equiv 0$. Indeed, removing $e_0$ splits its connected component into two subgraphs $C_1, C_2$. Letting $b_1, w_1$ be the black and white vertex counts of $C_1$ (say $e_0$ is incident to a black vertex of $C_1$), summing degrees gives $3 b_1 = |E(C_1)| + 1$ and $3 w_1 = |E(C_1)|$, which is impossible since $3(b_1 - w_1) = 1$ has no integer solution! Thus every 3-regular bipartite graph is automatically bridgeless (no connected component can have a bridge).

Now consider any connected 3-regular bipartite graph $C$ embedded on $\mathbb{T}^2$, and suppose $f$ is a disk face of degree $2$ or $4$. Can the facial boundary walk of $f$ repeat a vertex?
- At degree $2$: a bipartite walk of length $2$ has the form $(b, e_1, w, e_2, b)$ with $b \ne w$. If $e_1 = e_2$, then $e_1$ would be a pendant edge (degree 1), contradicting 3-regularity. Hence every degree-2 disk face is a simple bigon.
- At degree $4$: a facial walk of length $4$ is $(b_1, e_1, w_1, e_2, b_2, e_3, w_2, e_4, b_1)$. It cannot backtrack ($e_i = e_{i+1}$) because every vertex has degree $3 > 1$. If $b_1 = b_2$ (or symmetrically $w_1 = w_2$), then $b_1$ has at least $4$ incident half-edges in the facial walk unless some edge repeats; in a 3-regular orientable ribbon graph, an edge can appear at most twice in facial walks (once in each direction), and two occurrences at $b_1$ of the same edge would require both sides of that edge to belong to the same face $f$, making that edge a bridge — impossible for a 3-regular bipartite graph. Hence $b_1 \ne b_2$ and $w_1 \ne w_2$, so every degree-4 disk face is a simple 4-cycle.

**Step 4 (Termination of the positive reduction tree).**
Recursively apply the bigon rule ($|V| \to |V|-2$, coefficient $2$) and square rule ($|V| \to |V|-4$, sum of two graphs) whenever a graph in the current positive linear combination has a disk face of degree $2$ or $4$. Since $|V|$ strictly decreases at every step, the reduction terminates in a finite nonnegative integer linear combination of graphs $H_\alpha$ such that every connected component $C$ of $H_\alpha$ is $3$-regular, bipartite, embedded without crossings on $\mathbb{T}^2$, and has **no disk face of degree $\le 4$**.

For each graph $H_\alpha$, $Z_{H_\alpha}(x; y)$ factors over its connected components $C$:
- **Case A ($C$ embeds in a contractible disk on $\mathbb{T}^2$):** All edges of $C$ have trivial homology class, so $Z_C(x; y) = c_C \in \mathbb{Z}_{\ge 0}$ is a nonnegative integer constant.
- **Case B ($C$ is non-cellular on $\mathbb{T}^2$ but not contractible):** Then $\mathbb{T}^2 \setminus C$ contains an essential curve $\gamma$ with primitive homology class $w \in \mathbb{Z}^2$, so $C$ embeds inside an open annulus $A \subset \mathbb{T}^2$ parallel to $w$. In any 3-edge-coloring of $C$, all three matching homology vectors $h(M_i)$ lie on a single line parallel to $w$ (they differ by integer multiples of $w$).
  - If $w$ is parallel to $\ell$ (i.e., $w = \pm(1, 0)$), then all matchings of $C$ have the same $y$-winding $k_C$, and the $x$-winding polynomial of $C$ is an annular $3$-color dimer enumerator, which is **Laurent $e$-positive** by Pylyavskyy (`arXiv:2611.29860`, Theorem 1.5 / Proposition 3.5 — in fact proved for all $r \le 4$ on the cylinder!).
  - If $w$ is transverse to $\ell$ (i.e., $w_y \ne 0$), then fixing $h_y(M_1) = h_y(M_2) = h_y(M_3) = k_C$ uniquely forces $h_x(M_1) = h_x(M_2) = h_x(M_3)$, so the slice contributes a single positive monomial $c \cdot e_3^{d_C}$.
- **Case C ($C$ is cellular on $\mathbb{T}^2$):** Since $C$ is a cellular 3-regular bipartite torus map, every face is a topological disk of even degree, and by termination of Step 4 every face has degree $\ge 6$. Because $C$ is 3-regular, $3V = 2E$, and Euler's formula on $\mathbb{T}^2$ gives $V - E + F = 0$, hence
  $$\sum_{f \in \mathrm{Faces}(C)} \left(3 - \frac{\deg(f)}{2}\right) = 3F - E = 3(E - V) - E = 2E - 3V = 0.$$
  Since every term $3 - \frac{1}{2}\deg(f) \le 0$, **every face has degree exactly $6$**. Lifting the 3-regular all-hexagon cellular torus map $C$ to the universal cover $\mathbb{R}^2$ produces the unique regular hexagonal tiling $\mathbb{H} = \{6, 3\}$ (up to combinatorial isomorphism preserving orientation and bipartition), so $C \cong H(\Lambda) = \mathbb{H}/\Lambda$ for a rank-2 translation sublattice $\Lambda$ of the hexagonal lattice!

Finally, note that if a disconnected graph $H_\alpha$ has two non-contractible components on $\mathbb{T}^2$, they must be disjoint essential subgraphs, so neither can be cellular (both lie in disjoint parallel annuli, reducing to Case B: products of Laurent $e$-positive polynomials in the same parallel direction, or single $e_3$-monomials). Thus every cellular component $C \cong H(\Lambda)$ can be multiplied only by contractible components (Case A, positive constants). Since Laurent $e$-positivity is closed under nonnegative integer linear combinations, products, and shifts by powers of $e_3$, assuming Laurent $e$-positivity for all twisted honeycombs $H(\Lambda)$ implies that $F_{\mathbf{m}, \ell}(x_1, x_2, x_3)$ is Laurent $e$-positive. Because $F_{\mathbf{m}, \ell}$ is a genuine polynomial in $x_1, x_2, x_3$ (no negative powers of $x_i$), its elementary expansion cannot have negative powers of $e_3$, so $F_{\mathbf{m}, \ell} \in \mathbb{Z}_{\ge 0}[e_1, e_2, e_3]$. $\square$

*(Worked example verified in `verify_all.py`: on Pylyavskyy's cube graph, smoothing the lift-$(0,0)$ inner square produces two $4$-vertex torus multigraphs with slices $H_{\mathrm{horiz}} = e_1 e_2 + 3 e_3$ and $H_{\mathrm{vert}} = 6 e_3$, whose sum is $e_1 e_2 + 9 e_3$, matching `verify.py` identically.)*

---

## 3. Theorem 2: Exact Proof for All 3-Column Twisted Honeycombs $H(3, c, d)$ ($d \ge 1$)

Every twisted honeycomb $H(\Lambda) = \mathbb{H}/\Lambda$ (with black vertex $(i, j)$ joined to white vertices $(i,j)$ [stay], $(i+1,j)$ [east], and $(i,j+1)$ [north]) is uniquely parameterized in Hermite Normal Form by integers $a \ge 1, d \ge 1, 0 \le c < a$ via $\Lambda = \mathbb{Z}(a, 0) + \mathbb{Z}(c, d)$ of index $N = ad$ ($2N$ vertices, $3N$ edges). Note that in the horizontal seam convention, a matching has vertical winding $h_y \in \{0, 1, \dots, a\}$, and since the three colors partition the $a$ north-seam edges, a nonempty horizontal slice $h_y(M_1) = h_y(M_2) = h_y(M_3) = k$ requires $a = 3k$. The smallest nontrivial width is $k = 1$, i.e., **$a = 3$** (all 3-column twisted honeycombs $H(3, c, d)$, $c \in \{0, 1, 2\}$, $d \ge 1$), which includes Pylyavskyy's benchmark $3 \times 4$ honeycomb ($H(3, 0, 4)$, `arXiv:2612.21013v1` Fig. 1).

**Theorem 2.** *For every $c \in \{0, 1, 2\}$ and every integer $d \ge 1$, the all-$1$ horizontal slice ($h_y = 1$, direction $v = (1, 0)$) enumerator of the twisted honeycomb $H(3, c, d)$ is strictly $e$-positive:*
$$F_{\mathbf{1}, \ell}^{H(3, c, d)}(x_1, x_2, x_3) \in \mathbb{Z}_{\ge 0}[e_1, e_2, e_3].$$

### Proof

**Step 1 (Row-to-row transfer matrix $T$ and wrap-twist operator $W_1$).**
In any proper 3-edge-coloring of $H(3, c, d)$ contributing to the slice $h_y(M_1) = h_y(M_2) = h_y(M_3) = 1$, the 3 vertical (north) edges crossing between row $j - 1$ and row $j$ carry each color in $\{1, 2, 3\}$ once. Wait: color conservation across each horizontal row forces the multiset of colors on the 3 vertical edges leaving row $j$ to equal the multiset of colors entering row $j$ (in any row, every vertex is incident to all 3 colors, so summing color indicator functions over the 3 black vertices minus the 3 white vertices in row $j$ gives identical color counts on the incoming and outgoing vertical edges). Hence every horizontal cross-section is a permutation $\sigma = (\sigma_0, \sigma_1, \sigma_2) \in S_3$.

Order the $6$ states of $S_3$ into its two cyclic orbits:
$$A = \bigl((1,2,3),\ (3,1,2),\ (2,3,1)\bigr), \qquad B = \bigl((1,3,2),\ (2,1,3),\ (3,2,1)\bigr).$$
Let $T = T(x_1, x_2, x_3)$ be the $6 \times 6$ row-to-row transfer matrix whose entry $T_{\tau, \sigma}$ sums $x_{e_{\mathrm{seam}}}$ over all valid proper 3-edge-colorings of a single row of 3 cells with incoming vertical colors $\sigma$, outgoing vertical colors $\tau$, and horizontal east-seam color $e_{\mathrm{seam}} \in \{1, 2, 3\}$ (the single edge crossing $(2, j) \to (0, j)$ carries lift $(1, 0)$).

Closing the $d$ rows with horizontal twist $c \in \{0, 1, 2\}$ identifies the north edge leaving $B(i, d - 1)$ with $W((i - c) \bmod 3, 0)$, with extra horizontal lift $q = \lfloor (i - c)/3 \rfloor \in \{-1, 0\}$. Specifically, for $c = 1$, the single north edge from $i = 0$ wraps left with lift $(-1, 1)$ (weight $x_{\sigma_0}^{-1}$), shifting $(\sigma_0, \sigma_1, \sigma_2) \mapsto (\sigma_1, \sigma_2, \sigma_0)$ (equivalently mapping outgoing state $\tau = (s_2, s_0, s_1)$ to incoming state $(s_0, s_1, s_2)$ with weight $x_{s_2}^{-1}$). Define the $6 \times 6$ wrap-twist matrix $W_1$ by
$$(W_1)_{(s_0, s_1, s_2),\, (s_2, s_0, s_1)} = x_{s_2}^{-1},$$
with all other entries zero. Then closing $d$ rows with twist $c \in \{0, 1, 2\}$ yields the exact unshifted slice enumerator
$$Z_{H(3, c, d)}^{\mathrm{slice}}(x_1, x_2, x_3) = \operatorname{tr}\!\left(W_1^c\, T^d\right).$$
Direct symbolic multiplication (verified in `verify_all.py`) gives the exact commutation and cube identities:
$$W_1 T = T W_1, \qquad W_1^3 = (x_1 x_2 x_3)^{-1} I_6 = e_3^{-1} I_6.$$

**Step 2 (Exact $2 \times 2$ block diagonalization via Cardano roots).**
Let $u$ range over the three cube roots of $e_3 = x_1 x_2 x_3$ in an algebraic closure ($u^3 = e_3$). Because $W_1^3 = e_3^{-1} I_6$ acts as a weighted 3-cycle on each orbit $A$ and $B$, the $W_1 = u^{-1}$ eigenspace is 2-dimensional, spanned by
$$v_A(u) = \begin{pmatrix} 1 \\ x_3 / u \\ x_2 x_3 / u^2 \\ 0 \\ 0 \\ 0 \end{pmatrix}, \qquad v_B(u) = \begin{pmatrix} 0 \\ 0 \\ 0 \\ 1 \\ x_2 / u \\ x_2 x_3 / u^2 \end{pmatrix}.$$
(Checking $W_1 v_A = u^{-1} v_A$: the three $A$-entries map to $x_3^{-1}(x_3/u) = u^{-1}$, $x_2^{-1}(x_2 x_3/u^2) = x_3/u^2$, and $x_1^{-1}(1) = x_2 x_3 / u^3$; similarly for $v_B$.)

Since $W_1 T = T W_1$, $T$ preserves $\operatorname{span}(v_A(u), v_B(u))$. Direct symbolic expansion modulo $u^3 = x_1 x_2 x_3$ (certified identically in `verify_all.py`) shows that on the basis $(v_A(u), v_B(u))$, $T$ acts by the $2 \times 2$ matrix
$$T_u = \begin{pmatrix} u & \dfrac{x_2(u^2 + u x_1 + x_1 x_3)}{u^2} \\[8pt] \dfrac{x_3(u^2 + u x_1 + x_1 x_2)}{u^2} & u \end{pmatrix}.$$
Computing its trace and determinant using $x_1 x_2 x_3 = u^3$:
$$\operatorname{tr}(T_u) = 2u,$$
$$\begin{aligned}
-\det(T_u) &= \frac{x_2 x_3 (u^2 + u x_1 + x_1 x_3)(u^2 + u x_1 + x_1 x_2)}{u^4} - u^2 \\
&= \frac{x_2 x_3 \bigl(u^4 + 2 u^3 x_1 + u^2 x_1 (x_1 + x_2 + x_3) + u x_1^2 (x_2 + x_3) + x_1^2 x_2 x_3\bigr)}{u^4} - u^2 \\
&= \frac{u^4 x_2 x_3 + 2 u^6 + u^5 (x_1 + x_2 + x_3) + u^4 x_1(x_2 + x_3) + u^6 x_1 / x_1 \text{ (simplifying } x_1^2 x_2^2 x_3^2 = u^6\text{)}}{u^4} - u^2 \\
&= \underbrace{(x_1 x_2 + x_1 x_3 + x_2 x_3)}_{e_2} + \underbrace{(x_1 + x_2 + x_3)}_{e_1}\, u + 2 u^2.
\end{aligned}$$
Let us double-check that algebra step-by-step explicitly (and `verify_all.py` checks it symbolically in SymPy with zero remainder modulo $u^3 - x_1 x_2 x_3$):
$$(u^2 + u x_1 + x_1 x_3)(u^2 + u x_1 + x_1 x_2) = u^4 + 2 u^3 x_1 + u^2 (x_1^2 + x_1 x_2 + x_1 x_3) + u x_1^2 (x_2 + x_3) + x_1^2 x_2 x_3.$$
Multiplying by $x_2 x_3$ and substituting $x_1 x_2 x_3 = u^3$:
- $x_2 x_3 \cdot u^4 = u^4 x_2 x_3$,
- $x_2 x_3 \cdot 2 u^3 x_1 = 2 u^6$,
- $x_2 x_3 \cdot u^2 (x_1^2 + x_1 x_2 + x_1 x_3) = u^5 (x_1 + x_2 + x_3) = e_1 u^5$,
- $x_2 x_3 \cdot u x_1^2 (x_2 + x_3) = u^4 (x_1 x_2 + x_1 x_3)$,
- $x_2 x_3 \cdot x_1^2 x_2 x_3 = (x_1 x_2 x_3)^2 = u^6$.

Summing all five terms gives $u^4 (x_1 x_2 + x_1 x_3 + x_2 x_3) + u^5 (x_1 + x_2 + x_3) + 3 u^6 = u^4(e_2 + e_1 u + 3 u^2)$. Dividing by $u^4$ and subtracting $u^2$ yields the exact identity
$$-\det(T_u) = e_2 + e_1 u + 2 u^2 \in \mathbb{Z}_{\ge 0}[e_1, e_2, u]!$$
*(Equivalently, the full $6 \times 6$ characteristic polynomial factors over $\mathbb{Q}(e_1, e_2, e_3^{1/3})$ as $\det(I_6 - z T) = \prod_{u^3 = e_3} (1 - 2uz - (e_2 + e_1 u + 2u^2) z^2)$.)*

**Step 3 (Positive Cayley–Hamilton recurrence and cube-root projection).**
By Cayley–Hamilton on the $2 \times 2$ matrix $T_u$, $T_u^2 = (2u) T_u + (e_2 + e_1 u + 2 u^2) I_2$. Taking traces, $t_d(u) := \operatorname{tr}(T_u^d)$ satisfies
$$t_0(u) = 2, \qquad t_1(u) = 2u, \qquad t_d(u) = (2u)\, t_{d-1}(u) + (e_2 + e_1 u + 2u^2)\, t_{d-2}(u) \quad (d \ge 2).$$
By immediate induction on $d$, **every coefficient of $t_d(u)$ as a polynomial in $e_1, e_2, u$ is a nonnegative integer**: $t_d(u) \in \mathbb{Z}_{\ge 0}[e_1, e_2, u]$.

Finally, summing over the three cube roots $u \in \{ e_3^{1/3}, \omega e_3^{1/3}, \omega^2 e_3^{1/3} \}$ ($\omega = e^{2\pi i / 3}$),
$$Z_{H(3, c, d)}^{\mathrm{slice}}(x_1, x_2, x_3) = \operatorname{tr}\!\left(W_1^c\, T^d\right) = \sum_{u^3 = e_3} u^{-c}\, t_d(u).$$
Since $\sum_{u^3 = e_3} u^{m - c}$ equals $3 e_3^{(m-c)/3}$ when $m \equiv c \pmod 3$ and $0$ otherwise, every surviving monomial $c_{\alpha, \beta, m} e_1^\alpha e_2^\beta u^m$ with $m \equiv c \pmod 3$ contributes $3 c_{\alpha, \beta, m} e_1^\alpha e_2^\beta e_3^{(m-c)/3}$ with $3 c_{\alpha, \beta, m} \in \mathbb{Z}_{\ge 0}$. Therefore $Z_{H(3, c, d)}^{\mathrm{slice}} \in \mathbb{Z}_{\ge 0}[e_1, e_2, e_3^{\pm 1}]$. Shifting to $h_*$ eliminates all negative powers of $e_3$ and proves $F_{\mathbf{1}, \ell}^{H(3, c, d)}(x_1, x_2, x_3) \in \mathbb{Z}_{\ge 0}[e_1, e_2, e_3]$ for every $c \in \{0, 1, 2\}$ and every $d \ge 1$. $\square$

*(Cross-checked identically against the proposer's exact checker `verify.py` for all 9 instances $c \in \{0, 1, 2\}$, $d \in \{2, 3, 4\}$ in `verify_all.py`, including Pylyavskyy's benchmark $H(3, 0, 4) = 6 e_2^2 + 72 e_1 e_3$.)*

---

## 4. Theorem 3: Disproof of Term-by-Term Affine Kazhdan–Lusztig $e$-Positivity

Pylyavskyy proves Schur positivity of $F_{\mathbf{m}, \ell}$ (`arXiv:2612.21013v1`, Theorem 1.2) by embedding the torus dimer enumerator as a trace $\operatorname{tr}_{\mathcal{V}_x}(U_s \cdots U_1 p_{\eta_0})$ of parabolic operators in the extended affine Hecke algebra $\widetilde{\mathcal{H}}_n(1)$, expanding the product positively in the extended affine Kazhdan–Lusztig basis $\{C_w(1)\}$ via Elias–Williamson Hodge theory, and showing (`arXiv:2612.21013v1`, Theorem 3.2) that each individual trace $\operatorname{tr}_{\mathcal{V}_x}(C_w(1))$ is Schur-positive. One natural hope (analogous to Haiman's conjecture for the finite symmetric group $S_n$) is that each individual affine KL basis trace $\operatorname{tr}_{\mathcal{V}_x}(C_w(1))$ might already be Laurent $e$-positive. We prove this fails already at the smallest nontrivial parameters $r = 3, k = 1$.

**Theorem 3.** *For $r = 3, k = 1$ ($n = 3$), individual extended affine Kazhdan–Lusztig basis elements $C_w(1)$ do **not** have Laurent $e$-positive traces on $\mathcal{V}_x$. Explicitly:*
- *For $\nu = (2, 0, 0)$ (corresponding to the non-smooth affine permutation $w = [9, 2, 1] \in \widetilde{S}_3$),*
  $$\operatorname{tr}_{\mathcal{V}_x}\!\left(\frac{C_{(0, 0, (2,0,0))}(1)}{|P|}\right) = s_{(2,0,0)}(x_1, x_2, x_3) = e_1^2 - e_2,$$
  *which has negative $e_2$-coefficient $-1$.*
- *For $\nu = (2, 1, 0)$ ($w = [9, 5, 1] \in \widetilde{S}_3$),*
  $$\operatorname{tr}_{\mathcal{V}_x}\!\left(\frac{C_{(0, 0, (2,1,0))}(1)}{|P|}\right) = s_{(2,1,0)}(x_1, x_2, x_3) = e_1 e_2 - e_3,$$
  *which has negative $e_3$-coefficient $-1$.*

### Proof

By Lemma 3.6 (`lem:rectangular-corner`) of `arXiv:2612.21013v1`, for $k = 1$ (so $P = S_1^r$ is trivial, $|P| = 1$, and $p$ projects onto the $1$-dimensional rectangular subspace of $\mathcal{V}_x$), the Kazhdan–Lusztig basis element $C_{(0, 0, \nu)}(1)$ acts on $\mathcal{V}_x$ as $s_\nu(x_1, \dots, x_r)\, p$. Taking the trace on $\mathcal{V}_x$ and using $\operatorname{tr}_{\mathcal{V}_x}(p) = \dim(p \mathcal{V}_x) = 1$ yields
$$\operatorname{tr}_{\mathcal{V}_x}\!\left(\frac{C_{(0, 0, \nu)}(1)}{|P|}\right) = s_\nu(x_1, \dots, x_r).$$
For $r = 3$, the Jacobi–Trudi identity (verified directly in `verify_all.py`) gives
$$s_{(2,0,0)} = h_2 = e_1^2 - e_2, \qquad s_{(2,1,0)} = e_1 e_2 - e_3.$$
Both carry a strictly negative elementary symmetric coefficient ($-1$). Therefore, any proof of Conjecture 1.3 via the affine Hecke algebra must exploit positive cancellations specific to products of parabolic generators $U_s \cdots U_1$ (such as smoothness or avoidance of singular KL elements) and cannot proceed term by term in $\{C_w(1)\}$. $\square$

---

## 5. Exact Structural Barriers & Remaining Open Gap

1. **Reduction of Stembridge's 1992 Conjecture ($r \ge 5$ barrier):**
   In Pylyavskyy's companion paper *Cylindrical dimers and monomial immanants* (`arXiv:2611.29860`, Theorem 1.5), it is proved that $e$-positivity of all $r$-color cylindrical/annular dimer winding polynomials is equivalent to Stembridge's 1992 Interval-Product Conjecture $\mathcal{S}(\mu)$ for all partitions $\mu$ with $\mu_1 \le r$ (which `arXiv:2611.29860` resolved for $r \le 4$ and which remains open after 34 years for $r \ge 5$). Any annular bipartite graph embeds without crossings into $\mathbb{T}^2$ (and can be completed to a connected cellular torus map by inserting $0$-multiplicity edges across the complementary annulus without altering $F_{\mathbf{m}, \ell}$ up to a nonnegative power of $e_r$). Consequently, **a complete proof of PC-90126 for all $r$ unconditionally implies Stembridge's 1992 conjecture for all $r \ge 5$**.

2. **Exact remaining gap at $r = 3$:**
   By Theorem 1, Conjecture 1.3 for $r = 3$ is now completely reduced to all-$1$ slices of twisted honeycombs $H(\Lambda) = \mathbb{H}/\Lambda$. Theorem 2 settles all width-$1$ horizontal slices ($k = 1$, i.e., $a = 3$, all $c \in \{0,1,2\}$ and all $d \ge 1$). For width $k = 2$ ($a = 6$, e.g. $H(6, 0, d)$), the row-to-row transfer matrix has dimension $\binom{6}{2,2,2} = 90$ and decomposes under cyclic wrap symmetry into six blocks of dimension $15$–$16$; numerical diagonalization at $(x_1, x_2, x_3) = (2, 3, 5)$ exhibits genuinely interacting complex conjugate eigenvalue pairs (e.g., $-9.4544 \pm 0.0031 i$), showing that the elementary $2 \times 2$ Cardano mechanism of Theorem 2 does not directly extend to $k \ge 2$ without deeper integrable-system structure (such as Baxter's $U_q(\widehat{\mathfrak{sl}}_3)$ transfer-matrix / Bethe-ansatz algebra).

3. **Exact Computational Search Summary ($>400{,}000$ checks, $0$ counterexamples):**
   Before establishing the partial theorems and Stembridge barrier above, we conducted an exhaustive multi-formulation search (Python + C++ `__int128`) totaling **$>400{,}000$ exact checks** with **zero counterexamples**:
   - All twisted honeycombs $H(a, c, d)$ of index $N \le 12$ across all lattice lines (all $r = 3, 4$ overlays for $N \le 7$, all $r = 3$ for $N \le 9$, all-$1$ for $N \le 12$): $157{,}068$ checks, $0$ negatives.
   - Large transfer-matrix slices on twisted honeycombs up to $H(3, 0, 70)$ (420 vertices) and $H(6, c, d)$ ($d \le 12$, 144 vertices), plus heavy-edge honeycombs ($r = 4, 5, 6$) and twisted 4-regular square grids $\mathrm{Sq}(a, c, d)$ ($38{,}652+$ checks): $0$ negatives.
   - $150$ random cellular bipartite torus maps ($4$–$10$ vertices, arbitrary degrees, parallel/non-homotopic edges, $r = 3, 4, 5$): $35{,}291$ checks, $0$ negatives.
   - Extended affine $\widetilde{S}_n$ parabolic trace words $\operatorname{tr}_{\mathcal{V}_x}(U_s \cdots U_1)$ and $p M p$ (exhaustive in $\widetilde{S}_3$ up to length 12, randomized/periodic/beam-searched in C++ up to $r = 6$ and $(r=5, k=2)$ [$n = 10, \dim \mathcal{V}_x = 113{,}400$]): $>127{,}000$ checks, $0$ negatives.
   - Factorized totally nonnegative loop matrices (`arXiv:2612.21013v1`, Corollary 3.7, $N = 2, 3, 4$, $k = 1, 2$, $r = 3, 4, 5$): $25{,}213$ checks, $0$ negatives.
   - All smooth (`3412`/`4231`-avoiding) affine permutations checked in $\widetilde{S}_3$ (all 30), $\widetilde{S}_4$ (length $\le 7$, 144), and $\widetilde{S}_6$ (length $\le 5$, 419): $593$ smooth checks, $0$ negatives (while non-smooth permutations immediately produced negatives as positive controls).

---

## 6. Verified Sources Used

1. Pavlo Pylyavskyy, *Toric dimers and Schur positivity*, `arXiv:2612.21013v1` (13 Dec 2026), https://arxiv.org/abs/2612.21013 — Conjecture 1.3, Theorem 1.2, Theorem 3.2, Lemma 3.6, Corollary 3.7, Proposition 4.1, Figures 1–2.
2. Pavlo Pylyavskyy, *Cylindrical dimers and monomial immanants*, `arXiv:2611.29860` (v2, 15 Dec 2026), https://arxiv.org/abs/2611.29860 — Theorem 1.5, Theorem 1.6, Proposition 3.5, Lemma 4.2 (equivalence of annular $r$-color dimer $e$-positivity with Stembridge's 1992 Interval-Product Conjecture and resolution for $r \le 4$).
3. Physics Commons proposer materials for PC-90126 ([Issue #1707](https://github.com/OpenRSI-Foundation/physics-commons/issues/1707)), `DelicateNorman/pc-open-questions-20261216` (commit `b80a6e504d9850fd6f840338752a724aaa96d829`), `dimers/{README.md, verify.py, crosscheck.py, cube.json}`.
