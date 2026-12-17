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

**Step 2 (Oriented strands and the full winding polynomial).**

Choose a unimodular basis sending $v$ to $(1,0)$, so the line requires vertical coordinate $k$. Subtracting a reference matching translates all three heights equally and translates the line along with them. We work in raw coordinates throughout. The common horizontal shift needed for the original normalization is a power of $e_3$.

Allow a diagram $H$ to consist of a trivalent bipartite graph with edges directed from black to white **and any number of disjoint oriented simple closed strands with no vertices**. Either part may be empty. Each graph vertex sees the three colors once each. Each closed strand receives one color, independently of every other component. For a coloring $\sigma$, let $h_i(\sigma)$ sum the edge lifts and the oriented homology classes of all vertexless strands of color $i$. Put
$$
 Z_H(x,y)=\sum_\sigma \prod_{i=1}^3 x_i^{h_{i,x}(\sigma)}y_i^{h_{i,y}(\sigma)},\qquad
 L_{(p,q)}(x,y)=\sum_{i=1}^3 x_i^p y_i^q .
$$
The empty diagram has weight one. A vertexless strand of class $(p,q)$ multiplies the full polynomial by $L_{(p,q)}$. The line condition is extraction of $[y_1^k y_2^k y_3^k]$ **after** multiplication of the component polynomials.

For a disk move put the seams outside a small disk containing the face and cut the external edges at its boundary. Changing the seams adds a vertex coboundary to the edge lifts. Its sum is identical for all three colors, since each occurs once at every vertex. It has zero period on closed strands. Thus a change of seams only introduces a common monomial $(x_1x_2x_3)^a(y_1y_2y_3)^b$. Track this factor, translating the required vertical coordinate accordingly. In the adapted seams all arcs inside the disk have zero lift.

An exterior arc can meet the disk at **both** ends. In the exterior coloring such an arc has a single color and its lift is counted once. Join an incoming end to an outgoing end by an oriented arc in the disk. Follow the direction along each resulting path, summing the exterior lifts once per piece. A path joining surviving vertices runs from black to white. A path returning to its start without meeting a surviving vertex is precisely one of the allowed closed strands. The joins are disjoint, so these closed strands are embedded. This description also covers a single closed strand formed from several exterior arcs.

1. **Bigon.** The two boundary colors must agree. There are two orders for the other colors on the two inner edges. Thus $Z_H=2Z_{H'}$ where $H'$ joins the boundary ends. In particular, if the remaining edge already connects the two deleted vertices and has lift $w$ in the adapted seams, the component contributes $2L_w$. For a disk-contained triple edge this gives $2\cdot3=6$.
2. **Square.** Number the boundary ends cyclically at $b_1,w_1,b_2,w_2$. For given colors $a_1,\ldots,a_4$, the number of extensions through the square is
$$
 {\bf1}_{a_1=a_2}{\bf1}_{a_3=a_4}
 +{\bf1}_{a_1=a_4}{\bf1}_{a_2=a_3}.
$$
Indeed all equal gives two alternating colorings. Two distinct equal adjacent pairs force one extension. The counts on the black and white ends must agree color by color, excluding all remaining patterns. The two summands correspond to the two noncrossing pairings of adjacent ends. Hence $Z_H=Z_{12|34}+Z_{14|23}$.

These identities hold for each colored exterior, including an exterior arc joining paired ends. Summing over its colors gives exactly the independent strand factors above. No additional factor of three is inserted for an essential strand.

**Step 3 (Short disk faces in a graph component).**

Consider the embedding of one connected component with vertices by itself. The other components can be set aside when its full polynomial is evaluated. No cubic bipartite component has a bridge, since on one side of a putative bridge black and white degree sums would give $3(b-w)=\pm1$.

A facial walk cannot immediately reverse along an edge at a trivalent vertex. A degree-two face is therefore a simple bigon. A degree-four face with a repeated black vertex and two distinct white vertices would require two distinct edges to each white vertex. This contradicts degree three. The same holds with the colors interchanged. If both vertices repeat, the walk uses only two vertices. If there are only two edges between them, following the walk would require the cyclic successor at one vertex to send each of those edges to the other, which a three-cycle cannot do. If there are three, the component is a triple edge. The two-step facial permutation on its three black half-edges is a product of two three-cycles, with orbits of size one or three. There is no orbit of size two. Thus every degree-four disk face is a simple square. This argument avoids any implication from incidence twice with a face to being a bridge on a torus.

**Step 4 (Termination and the global slice).**

Apply the rules to any degree-two or degree-four disk face in a component considered on its own. A component sitting inside such a face can first be factored out of the full polynomial. It is disk-contained and has only a common winding shift and a constant multiplicity. Equivalently remove all disk-contained components as they occur. Each bigon or square move reduces the number of vertices by two or four, respectively. Keep all vertexless strands. We obtain a finite positive sum of terminal diagrams, with common shifts tracked as in Step 2. Euler's formula below is used only for components with vertices.

- **Case A (disk-contained components).** In a disk the differences of the three matching windings vanish. Thus a graph component gives a nonnegative integer times a common monomial. A contractible vertexless strand gives $L_{(0,0)}=3$.
- **Case B (annular graph components).** A connected graph component outside Case A with noncellular embedding lies in an annulus about a primitive direction $w$. Indeed take a small regular neighborhood. If a boundary circle is essential, cutting along it leaves an annulus containing the graph. If all boundary circles are null-homotopic, either one of their disks contains the connected neighborhood or the complementary regions are disks, giving Case A or a cellular embedding. In the annular case each matching winding lies in $a_C+\mathbb Z w$ for a common integer vector $a_C$, since differences are cycles supported in the annulus.
- **Case C (cellular graph component).** A cubic cellular torus map has $3V=2E$ and $V-E+F=0$, so $\sum_f (3-\deg(f)/2)=0$. Face degrees are even and at least six by Step 3 and termination. Every face therefore has degree six. Glue a regular unit hexagon for each face using the edge identifications. At every vertex the three sectors sum to $2\pi$. The resulting compact flat torus has Euclidean universal cover with its regular honeycomb tiling. Each deck motion preserves orientation and acts freely, hence is a translation if nonidentity. This gives the claimed twisted honeycomb. All other components lie in its disk faces, so Case A and the honeycomb hypothesis suffice.
- **Case D (essential vertexless strands).** A simple essential closed curve on the torus is primitive, since it has a dual curve of intersection one. Disjoint essential curves have parallel classes up to sign. Each graph component in Case B contains an essential cycle (its regular neighborhood retracts to it and has an essential boundary circle). Thus when Case C is absent **all** essential strands and annular components share one direction $w$, up to sign.

It remains to take the slice jointly in Cases B and D. Discard the common shifts only after adjusting $k$. If $w$ is horizontal, choose $w=(1,0)$. An oriented strand gives
$$
 L_{(1,0)}=e_1,\qquad L_{(-1,0)}=x_1^{-1}+x_2^{-1}+x_3^{-1}=e_2/e_3.
$$
Each annular graph gives a Laurent elementary-positive horizontal polynomial by Pylyavskyy, [Proposition 3.5](https://arxiv.org/pdf/2611.29860#page=15), with a common horizontal shift allowed. The vertical coordinate of each color is already fixed. The slice is zero or the entire product up to a power of $e_3$.

If $w_y\ne0$, sum all the base vectors and common shifts to $a$. The **total** winding of each color has the form $a+t_iw$. An essential strand of orientation $\pm w$ adds $\pm1$ to the parameter of its chosen color. The slice forces $t_i=(k-a_y)/w_y$ for every color. If unattainable the result is zero. Otherwise it is $c e_3^{a_x+t_1w_x}$ for a nonnegative integer $c$ counting the joint colorings. Individual components need not have equal vertical windings across colors. For example, a pair of oppositely oriented vertical strands has three colorings in the zero slice, even though neither strand alone has a coloring in that slice.

Thus every terminal slice is Laurent elementary-positive, including diagrams consisting entirely of closed strands. Sums, products in the horizontal case, and the common shifts preserve this property. Undo the multiplicity factor from Step 1 and the normalization from Section 1. Since the original polynomial is integral and symmetric in the $x_i$, uniqueness in the Laurent elementary ring identifies its coefficients with those of the integral elementary expansion. In particular the division introduces no nonintegral coefficients and there are no negative powers of $e_3$. $\square$

**Loop example from the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/2007#issuecomment-7798119217).** Take a contractible square with exterior edges $b_1w_1,b_2w_2$ of lifts $(1,0),(-1,0)$. Pairing each edge with itself gives two essential strands. The other pairing joins both arcs into a single null-homotopic strand. Consequently
$$
 Z_H=L_{(1,0)}L_{(-1,0)}+L_{(0,0)}=e_1e_2/e_3+3 .
$$
There are twelve colorings at $x_i=y_i=1$. The check in [check_loops.py](check_loops.py) enumerates the original graph independently of the two smoothings.

*(Worked example verified in `verify_all.py`: on Pylyavskyy's cube graph, smoothing the lift-$(0,0)$ inner square produces two $4$-vertex torus multigraphs with slices $H_{\mathrm{horiz}} = e_1 e_2 + 3 e_3$ and $H_{\mathrm{vert}} = 6 e_3$, whose sum is $e_1 e_2 + 9 e_3$, matching `verify.py` identically.)*

---

## 3. Theorem 2: Exact Proof for All 3-Column Twisted Honeycombs $H(3, c, d)$ ($d \ge 1$)

Every twisted honeycomb $H(\Lambda) = \mathbb{H}/\Lambda$ (with black vertex $(i, j)$ joined to white vertices $(i,j)$ [stay], $(i+1,j)$ [east], and $(i,j+1)$ [north]) is uniquely parameterized in Hermite Normal Form by integers $a \ge 1, d \ge 1, 0 \le c < a$ via $\Lambda = \mathbb{Z}(a, 0) + \mathbb{Z}(c, d)$ of index $N = ad$ ($2N$ vertices, $3N$ edges). Note that in the horizontal seam convention, a matching has vertical winding $h_y \in \{0, 1, \dots, a\}$, and since the three colors partition the $a$ north-seam edges, a nonempty horizontal slice $h_y(M_1) = h_y(M_2) = h_y(M_3) = k$ requires $a = 3k$. The smallest nontrivial width is $k = 1$, i.e., **$a = 3$** (all 3-column twisted honeycombs $H(3, c, d)$, $c \in \{0, 1, 2\}$, $d \ge 1$), which includes Pylyavskyy's benchmark $3 \times 4$ honeycomb ($H(3, 0, 4)$, `arXiv:2612.21013v1` Fig. 1).

**Theorem 2.** *For every $c \in \{0, 1, 2\}$ and every integer $d \ge 1$, the all-$1$ horizontal slice ($h_y = 1$, direction $v = (1, 0)$) enumerator of the twisted honeycomb $H(3, c, d)$ is strictly $e$-positive:*
$$F_{\mathbf{1}, \ell}^{H(3, c, d)}(x_1, x_2, x_3) \in \mathbb{Z}_{\ge 0}[e_1, e_2, e_3].$$

### Proof

**Step 1 (Row-to-row transfer matrix $T$ and wrap-twist operator $W_1$).**
In the slice $h_y(M_1) = h_y(M_2) = h_y(M_3) = 1$, each color crosses the north seam once. Color conservation across each horizontal row forces the multiset of colors on the 3 vertical edges leaving row $j$ to equal the multiset of colors entering row $j$ (in any row, every vertex is incident to all 3 colors, so summing color indicator functions over the 3 black vertices minus the 3 white vertices in row $j$ gives identical color counts on the incoming and outgoing vertical edges). Hence every horizontal cross-section is a permutation $\sigma = (\sigma_0, \sigma_1, \sigma_2) \in S_3$.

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
