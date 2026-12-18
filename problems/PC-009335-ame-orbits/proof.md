# Partial result for PC-9335: Exact LU classification of the 16-phase $\mathbb{F}_4$ AME(4,4) family and effective-existence orbit bounds

Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)

## 1. Scope (Partial Result) and Effective-Existence Parameters

This submission establishes a **partial result** for `PC-9335`:

- **Main checkable classification (§§5–7):** Exact LU classification of the 16-phase $\mathrm{AME}(4,4)$ family supported on the $\mathbb{F}_4$ affine code, proving the twelve-permutation rule and exact orbit parameter space $(S^1)^4 / (S^1 \times A_4)$ with explicit degree-8 and degree-12 invariants and no genericity assumptions.
- **Effective-existence / finiteness statement (§§1–4):** In general dimension $d \ge 3$, §§1–4 show that a finite basic closed semialgebraic orbit space indexed by simple diagrams exists in principle using integer polynomial arithmetic and rational linear algebra. **Important scope limitation:** For $d = 4$ and $d = 6$, the bounds $N = 2d^4$, $S = 4^{128}$ (at $d=4$), $D = N S^2$, and kernel degree cap $B = D^N$ are astronomical, and §§1–4 never compute an explicit generating set, defining relation, or inequality. Because the same Derksen + Procesi–Schwarz recipe applies to any compact group acting on an invariant real algebraic set, §§1–4 are an **effective-existence statement** rather than an explicit classification of $\mathrm{AME}(4,4)$ or $\mathrm{AME}(4,6)$, which remains open in general.

Here are the parameters. The cap $D$ counts total polynomial degree, including conjugates.

$$
N=2d^4,\quad S=d^{4d^2+3}4^{4d^2-3},\quad
D=N S^2,\qquad B=D^N.
$$

In particular the prescriptions for the two requested dimensions start with

| $d$ | $N$ | $S$ | $D$ | $B$ |
|---|---:|---|---|---|
| 4 | 512 | $4^{128}$ | $512\cdot4^{256}$ | $D^{512}$ |
| 6 | 2592 | $6^{147}4^{141}$ | $2592\cdot6^{294}4^{282}$ | $D^{2592}$ |

A diagram has $m$ white and $m$ black vertices and four **labelled** colors. Each color is a perfect matching between the two sides. Equivalently take four permutations in $S_m$, up to independent vertex renumbering on each side. A diagram evaluates to $F_G$ by putting $T_{i_1 i_2 i_3 i_4}$ at each white vertex, its complex conjugate at each black vertex, using the same index on the two ends of each edge, and summing every edge index independently from $1$ to $d$. Colors are never permuted. The empty diagram gives 1.

**Coordinates $u$.** For every connected *simple* diagram with $4\le m\le D/2$ take the real and imaginary parts of $F_G$. Simple means no two colors join the same pair. One can use the lexicographically first matching tuple for each diagram. Redundancy among these real coordinates is harmless.

**Realization conditions.** The following three prescriptions specify polynomials in just those coordinates.

1. Build the ambient list $p$ of real and imaginary parts for **all connected** diagrams $1\le m\le D/2$, including multiple edges. Let $Y$ be the corresponding formal real variables. Construct $Y=R(u)$ by the deletion rule of §3.
2. Form the matrix $C$ with columns indexed by $Y^\alpha$, $|\alpha|\le B$. A column is the coefficient vector of $p^\alpha$ in ordinary real monomials of degree at most $DB$ in the $N$ real amplitude coordinates. Include the constant. For every vector $b$ in a rational nullspace basis of $C$, impose
$$
\sum_\alpha b_\alpha R(u)^\alpha=0.
$$
3. Give $Y_i$ the weight $\deg p_i=2m_i$ of its diagram (also for identically zero components). For each $i\le j$, expand the following polynomial using columns $p^\alpha$ of weight $2m_i+2m_j-2$ by coefficient matching:
$$
\sum_{a=1}^{N}(\partial_a p_i)(\partial_a p_j)=
\sum_\alpha h_{ij,\alpha} p^\alpha.
$$
Use any rational solution, e.g. row reduction with free variables zero. Define the symmetric matrix $H_{ij}(Y)=\sum_\alpha h_{ij,\alpha}Y^\alpha$. Impose
$$
H(R(u))\succeq 0
$$
by nonnegativity of all principal minors.

These finite index rules give the equations and inequalities directly. For example a coefficient in step 2 can be obtained by enumerating edge assignments on a disjoint union, expanding each entry as $x+iy$ or $x-iy$, and taking the prescribed real or imaginary part for each factor. The large matrices in steps 2 and 3 are independent of the candidate point. One can also generate the relation ideal by elimination instead of using the redundant degree cap $B$.

## 2. Why the ambient list generates

Put $W=(\mathbb C^d)^{\otimes4}$. Complexifying its underlying real representation gives $W\oplus W^*$ with independent tensor and dual coordinates. The complexified action is that of $GL_d^4$, since $U(d)^4$ is Zariski dense in it. Invariants are balanced in the two types by scalar matrices. Polarize a bidegree $(m,m)$ polynomial separately in each type. By Schur–Weyl duality applied separately on each of the four legs, the invariant multilinear forms are spanned by the four independent matchings. Depolarizing gives exactly the diagrams, including at $m>d$ where there may be relations. Taking real parts after returning to real coordinates suffices once both real and imaginary components are included.

For an explicit cutoff apply [Derksen, Theorem 1.1 and Proposition 1.2 (*Proc. Amer. Math. Soc.* **129**, 955–963, 2001)](https://bpb-us-e1.wpmucdn.com/sites.northeastern.edu/dist/7/497/files/2020/12/A.I.a.7.pdf). We state both results and verify every hypothesis explicitly:
- **Derksen's Theorem 1.1:** For a linearly reductive algebraic group $G$ over an algebraically closed field $k$ of characteristic zero acting rationally on an $n$-dimensional vector space $V$, the minimal top degree $\beta(V)$ of generators of $\mathcal{O}(V)^G$ obeys
  $$\beta(V) \le \max\!\left\{2,\; \tfrac{3}{8}\, s\, \sigma(V)^2\right\}, \qquad s := \dim \mathcal{O}(V)^G \le n,$$
  where $\sigma(V)$ is the smallest degree $d$ separating the null cone (every $v \in V$ on which a nonconstant homogeneous invariant does not vanish has one of degree $\le d$).
- **Derksen's Proposition 1.2:** Let $G \subseteq \mathbb{A}^t$ be embedded as an affine variety defined by polynomials $h_1, \dots, h_l \in k[Z_1, \dots, Z_t]$ of degree at most $H := \max_r \deg(h_r)$, with $m := \dim G$, and let the rational representation $\rho: G \to \mathrm{GL}(V)$ have matrix entries $a_{i,j} \in k[Z_1, \dots, Z_t]$ of degree at most $A := \max_{i,j} \deg(a_{i,j})$. **If $\rho$ has finite kernel**, then $\sigma(V) \le H^{t-m} A^m$.

We check all hypotheses for our action on $V = W \oplus W^*$ ($\dim V = n = N = 2d^4$ over $\mathbb{C}$):
1. **Group choice and finite kernel:** Take $G = \mathrm{GL}_d \times \mathrm{SL}_d^3$ acting on $W$ by $g_1 \otimes g_2 \otimes g_3 \otimes g_4$ and on $W^*$ by $(g_1^{-1})^{\mathsf T} \otimes \cdots \otimes (g_4^{-1})^{\mathsf T}$. Because $G$ is a product of classical reductive groups over $\mathbb{C}$ ($\mathrm{char}=0$), $G$ is linearly reductive. Moving scalar determinants $\lambda_2, \lambda_3, \lambda_4 \in \mathbb{C}^\times$ into $g_1$ preserves the group image on $W \oplus W^*$, so $\mathbb{C}[V]^G = \mathbb{C}[V]^{\mathrm{GL}_d^4}$. If $(g_1, g_2, g_3, g_4) \in \ker\rho$, acting trivially on every decomposable tensor $|i_1 i_2 i_3 i_4\rangle$ forces each $g_r = c_r I_d$ ($r = 1,\dots,4$) with $c_1 c_2 c_3 c_4 = 1$. Since $g_2, g_3, g_4 \in \mathrm{SL}_d$, $c_2^d = c_3^d = c_4^d = 1$ and $c_1 = (c_2 c_3 c_4)^{-1}$, so $|\ker\rho| = d^3 < \infty$! (Using $\mathrm{GL}_d^4$ directly would fail the finite-kernel hypothesis because $\{(\lambda_1 I, \dots, \lambda_4 I) : \prod \lambda_r = 1\} \cong (\mathbb{C}^\times)^3$ is 3-dimensional.)
2. **Exact constants $(t, m, H, A, S, D)$:** Embed $G$ into $\mathbb{A}^t$ using four pairs of $d \times d$ matrices $(A_r, B_r)_{r=1}^4$ ($t = 8d^2$ coordinates) cut out by $A_r B_r - I_d = 0$ ($r = 1,\dots,4$, quadratic equations, degree $2$) and $\det(A_r) - 1 = 0$ ($r = 2, 3, 4$, degree $d$). Thus $H = \max\{2, d\} = d$ for every $d \ge 3$, and $m = \dim G = 4d^2 - 3$, so $t - m = 4d^2 + 3$. On $W$, $\rho$ acts via matrix entries that are 4-fold products $(A_1)_{i_1 j_1} (A_2)_{i_2 j_2} (A_3)_{i_3 j_3} (A_4)_{i_4 j_4}$ of degree $4$; on $W^*$, the inverse transpose acts via $(B_1)_{j_1 i_1} \cdots (B_4)_{j_4 i_4}$, also of degree $4$. Hence $A = 4$ (with no rational denominators). Applying Proposition 1.2 gives $\sigma(V) \le H^{t-m} A^m = d^{4d^2+3} 4^{4d^2-3} = S$, and Theorem 1.1 with $s \le N$ gives $\beta(V) \le \max\{2, \tfrac{3}{8} N S^2\} \le N S^2 = D$ (including at $m > d$, where diagram contractions become linearly dependent; because disconnected diagrams are products of connected ones, the connected diagrams of $m \le D/2$ vertices generate $\mathbb{C}[W \oplus W^*]^G$). Taking real and imaginary parts of all connected diagrams $1 \le m \le D/2$ yields a finite generating set $p = (p_1, \dots, p_s)$ of the real invariant ring $\mathbb{R}[\mathbb{R}^N]^{U(d)^4}$, because any real invariant polynomial extends complex-linearly to $W \oplus W^*$ and can be $U(d)^4$-averaged (equivalently expressed as real/imaginary parts of balanced complex invariants). In particular, the homogeneous linear systems for $H$ in Step 3 are consistent, and rational coefficients suffice by row reduction.

Restriction generates the invariant polynomial functions on the AME set as well. Average any polynomial extension of such a function over the compact group to get an invariant extension without changing the restriction. Invariant polynomials separate two disjoint compact orbits by polynomial approximation on their union followed by the same averaging.

## 3. Eliminate all repeated edges

Whenever a white and black vertex share two or more colors, choose two shared colors and sum them out. By the AME identity, the two tensors are replaced by $d^{-2}$ times the two Kronecker deltas matching the two remaining legs by color. Delete the two vertices, splicing each of those remaining colors through the deleted pair. A remaining color that already joined that pair contributes a closed loop of value $d$. Factor disconnected components and repeat until only simple components remain. On a simple component use its coordinate pair $u_\mathrm{Re}+i u_\mathrm{Im}$. Standardize vertex order at each step, choosing the first available pair and colors lexicographically, to fix a polynomial $R$ regardless of the candidate input. On actual AME tensors every choice gives the same result.

Each deletion lowers $m$. A nonempty simple component needs at least four vertices on each side. This proves generation by the stated smaller list on the AME locus. It also pins down the one-copy diagram to 1 and all two-copy subsystem-swap diagrams on pairs to $1/d^2$. Indeed the first deletion of a pair-swap leaves the one-copy diagram with multiplier $d^{-2}$. In particular every invariant polynomial of total degree below eight is constant here.

## 4. Why there are no spurious real points

For clarity, the cap on **relations** in step 2 need only cut out a variety set-theoretically. The following elementary degree argument explains why the ambient number of generators need not appear in this cap.

Let $p: \mathbb{C}^N \to \mathbb{C}^s$ be the complexified generating list (polynomials of total degree $\le D$ on $\mathbb{C}^N = W \oplus W^*$), and let $X := \overline{p(\mathbb{C}^N)} \subseteq \mathbb{C}^s$ be its complex Zariski closure, which is an irreducible affine variety of dimension $r \le \min(N, s)$ (being the closure of the image of irreducible $\mathbb{C}^N$). **Claim: $\deg(\overline{X}^{\mathrm{proj}}) \le D^r \le D^N = B$.**
- *Proof:* If $r = 0$, $p$ is constant and $\deg X = 1 \le D^0$. Assume $r \ge 1$. By Chevalley's constructibility theorem and the fiber dimension theorem applied to $p: \mathbb{C}^N \to X$, there is a nonempty Zariski-open dense subset $U \subseteq p(\mathbb{C}^N) \subseteq X$ (smooth in $X$) such that for every $y \in U$, every irreducible component of the fiber $p^{-1}(y) \subseteq \mathbb{C}^N$ has exact dimension $N - r$. Embed $\mathbb{C}^s \subset \mathbb{P}^s$ with closure $\overline{X} \subset \mathbb{P}^s$. A generic affine $(s - r)$-plane $L \subset \mathbb{C}^s$ (cut out by $r$ generic affine linear forms $\ell_1, \dots, \ell_r$ on $\mathbb{C}^s$) avoids $\overline{X} \setminus U$ and meets $X$ transversely at exactly $\deg(\overline{X})$ distinct points $y^{(1)}, \dots, y^{(\deg X)} \in U$. For each $\nu = 1, \dots, \deg X$, consider the projective closure $\overline{p^{-1}(y^{(\nu)})} \subset \mathbb{P}^N$ of pure dimension $N - r$: its intersection with the hyperplane at infinity $H_\infty = \mathbb{P}^N \setminus \mathbb{C}^N$ has dimension $\le N - r - 1$. Therefore a generic affine $r$-plane $E \subset \mathbb{C}^N$ (whose projective closure meets $H_\infty$ in a generic $(r-1)$-plane of $\mathbb{P}^{N-1}$) is completely disjoint from $\overline{p^{-1}(y^{(\nu)})} \cap H_\infty$ and meets each fiber $p^{-1}(y^{(\nu)})$ in a nonempty finite set of isolated points (since $\dim p^{-1}(y^{(\nu)}) = N - r$ and $E$ has codimension $N - r$). Because $L$ meets $X$ transversely at each $y^{(\nu)}$, those preimages are isolated solutions inside $E \cong \mathbb{C}^r$ of the $r$ polynomial equations $\ell_1(p|_E) = 0, \dots, \ell_r(p|_E) = 0$, each of degree at most $D$. By Bézout's theorem on $\mathbb{P}^r$ (or the affine Bézout bound for isolated components), the number of isolated common zeros in $E$ is at most $D^r$, so $\deg X \le D^r \le D^N = B$.

If $X \subsetneq \mathbb{C}^s$ and $z \in \mathbb{C}^s \setminus X$, a polynomial of degree at most $\deg X \le B$ vanishes on $X$ and is nonzero at $z$: if $\operatorname{codim} X = 1$, $X$ is cut out by a single defining polynomial of degree $\deg X$; for higher codimension, project from a generic $(s - r - 2)$-dimensional center in the hyperplane at infinity $\mathbb{P}^s \setminus \mathbb{C}^s$ avoiding $\overline{X}$ and the secants from $z$ to $\overline{X}$ (which form a cone of dimension $\le r + 1$ in $\mathbb{P}^s$) onto $\mathbb{P}^{r+1}$. This linear projection is finite on $\overline{X}$, maps $\overline{X}$ onto an irreducible hypersurface in $\mathbb{P}^{r+1}$ of degree at most $\deg X$ avoiding the image of $z$, and pulling back its defining equation (then dehomogenizing) produces a polynomial $g \in \mathbb{C}[Y_1, \dots, Y_s]$ of degree $\le \deg X \le B$ vanishing on $p(\mathbb{C}^N)$ with $g(z) \neq 0$.

Consequently, the rational nullspace basis $b$ of the degree-$\le B$ coefficient matrix $C$ in Step 2 spans the complex kernel too, and the real zero locus $\{y \in \mathbb{R}^s : \sum_\alpha b_\alpha y^\alpha = 0\}$ is **precisely** $V_{\mathbb{R}}(I) = \{y \in \mathbb{R}^s : g(y) = 0\ \forall g \in I\}$, where $I \subset \mathbb{R}[Y_1, \dots, Y_s]$ is the full relation ideal of $p = (p_1, \dots, p_s)$ on $\mathbb{R}^N$.

Now we verify the **Procesi–Schwarz real orbit-space theorem** (Procesi and Schwarz, *Invent. Math.* **81**, 539–554, 1985, [`doi:10.1007/BF01388587`](https://link.springer.com/article/10.1007/BF01388587); stated explicitly as Theorem 1 on p. 103 of [Sartori–Valente](https://www.math.ru.nl/~bosma/pubs/rwca04.pdf#page=105)) **applied through the deletion map $R$**:
- *Statement & hypotheses:* Let $K \subset O(N, \mathbb{R})$ be a compact Lie group acting linearly and orthogonally on $\mathbb{R}^N$, and let $p = (p_1, \dots, p_s)$ generate the invariant ring $\mathbb{R}[x_1, \dots, x_N]^K$. Then the orbit space is given by
  $$\mathbb{R}^N / K = p(\mathbb{R}^N) = \bigl\{ y \in \mathbb{R}^s \;\big|\; y \in V_{\mathbb{R}}(I)\ \text{and}\ \operatorname{grad}(y) \succeq 0 \bigr\},$$
  where $\operatorname{grad}(y)_{ij}$ represents the $K$-invariant polynomial $\langle \nabla p_i(x), \nabla p_j(x)\rangle$ expressed in $y = p(x)$.
- *Verification of hypotheses & map $R$:* Here $K = U(d)^4$ acts linearly on $\mathbb{R}^N \cong (\mathbb{C}^d)^{\otimes 4}$ preserving the Euclidean inner product $\langle T, T' \rangle_{\mathbb{R}} = \operatorname{Re} \sum_{i_1,\dots,i_4} T^*_{i_1 i_2 i_3 i_4} T'_{i_1 i_2 i_3 i_4}$, so $K \subset O(N, \mathbb{R})$ is a compact Lie group, and by §2 $p = (p_1, \dots, p_s)$ generates $\mathbb{R}[\mathbb{R}^N]^K$. Crucially, Step 3 computes $H_{ij}(Y) = \sum_\alpha h_{ij,\alpha} Y^\alpha$ by matching $\langle \nabla_{\mathbb{R}^N} p_i, \nabla_{\mathbb{R}^N} p_j\rangle$ on the **ambient** space $\mathbb{R}^N$ *before* edge deletion (differentiating after restricting to the AME locus would miss normal derivatives!). Thus $H_{ij}(p(x)) \equiv \langle \nabla p_i(x), \nabla p_j(x) \rangle$ on $\mathbb{R}^N$, so $H(y) \equiv \operatorname{grad}(y)$ on $V_{\mathbb{R}}(I)$.
- *Forward direction:* If $T \in \mathrm{AME}(4,d)$, the deletion rules of §3 hold identically on $T$, so $R(u(T)) = p(T) \in p(\mathbb{R}^N) \subset V_{\mathbb{R}}(I)$ and $H(R(u(T))) = H(p(T)) \succeq 0$.
- *Converse direction:* Suppose a candidate point $u$ satisfies both Steps 2 and 3 after substituting $Y = R(u)$, i.e. $y := R(u) \in V_{\mathbb{R}}(I)$ and $H(y) \succeq 0$. By the Procesi–Schwarz theorem, there exists a genuine tensor $T \in \mathbb{R}^N = (\mathbb{C}^d)^{\otimes 4}$ such that $p(T) = y = R(u)$. Because the construction of $R$ in §3 sets the 1-copy coordinate in $R(u)$ identically to $1$ and sets every 2-copy subsystem-swap coordinate on any two-party cut $J$ ($|J|=2$) identically to $1/d^2$, the reconstructed tensor $T$ satisfies $\|T\|_2^2 = 1$ and $\operatorname{Tr}(\rho_J^2) = 1/d^2$ for all six pairs $J$. Thus
$$
\|\rho_J - I/d^2\|_F^2 = \operatorname{Tr}(\rho_J^2) - \frac{1}{d^2} = 0,
$$
proving that all six 2-party marginals of $T$ are maximally mixed and $T \in \mathrm{AME}(4,d)$. Finally, because $R$ preserves every simple coordinate $u_i$ verbatim inside $p = R(u)$, we have $u(T) = u$, proving surjectivity onto the tested set with no spurious real points. Separation from §2 gives the claimed bijection (a homeomorphism by compactness of $\mathrm{AME}(4,d)/U(d)^4$ and continuity).

Note that §§1–4 establish **effective existence** only: the same compact-group Derksen + Procesi–Schwarz recipe applies to any invariant real algebraic set, and for $d = 4, 6$ the explicit generators, defining relations, and inequalities remain uncomputed ($N = 512, D = 512 \cdot 4^{256}$ at $d=4$). The explicit calculation of §§5–7 next gives the **checkable, concrete classification** on the 16-phase $\mathbb{F}_4$ $\mathrm{AME}(4,4)$ family.

## 5. A small coordinate with exact image on a four-dimensional family

Write $F=\mathbb F_4$. Index the four parties in a fixed order by $a\in F$, and choose arbitrary $z_{xy}$ on the unit circle for $x,y\in F$. Set
$$
T(z)=\frac14\sum_{x,y\in F}z_{xy}\bigotimes_{a\in F}|y+ax\rangle,\qquad R_x=\prod_{y\in F}z_{xy}.
$$
Any two labels determine the point, so every flattening across a pair is a scaled permutation with phases, as required.

For the simple diagram with colors matching white $s$ to black $s+a$ for all $s,a\in F$, the coordinate has **exact range** $[192,256]/4^8$ on this entire phase torus. In fact
$$
4^8 F_G=192+4\left|\sum_{x\in F}R_x\right|^2.
$$
The one-entry deformation gives $232+24\cos\theta$, consistent with [Rather et al., Eq. (22)](https://arxiv.org/pdf/2212.06737) in their matrix normalization.

To see this directly, denote the white and black assigned points by $(x_s,y_s)$ and $(x'_t,y'_t)$. Color zero forces $y'=y$. For $s\ne t$,
$$
x_s+x'_t=(y_s+y_t)/(s+t).
$$
Interchanging the two gives $x'_s+x_s$ constant. Write $y_s=U+V s+W s^2+L s^3$ by interpolation. The sum of the three divided differences on a triple of different indices must be constant across triples, since the $x$ terms cancel apart from the common shift. The cubic contribution is $L(st+tu+us)$ on $\{s,t,u\}$, which varies for $L\ne0$ (the coefficient of $L$ is the square of the omitted field element). Thus $L=0$ and all solutions are
$$
y_s=U+Vs+Ws^2,\quad x_s=Z+Ws,\quad x'_s=Z+V+Ws.
$$
For $W\ne0$ the two sides enumerate the same graph $y=U+(x-Z)(x-Z+V)/W$, contributing $3\cdot4^3=192$. For $W=0$ and $V\ne0$ the two sides run through vertical lines, contributing $R_Z/R_{Z+V}$. The same expression equals 1 when $V=0$. Summation gives the formula. Taking two line products equal to 1 and the other two equal to $e^{i\theta}$ attains every value in the interval. Together with §3 this proves the minimal total degree of a nonconstant invariant for AME(4,4) is eight.

## 6. A short exact LU rule on the nonzero-sum stratum

Let $E=\sum_x R_x$. For two members $T(z), T(\tilde z)$ of §5 with $E\ne0$, **arbitrary labelled local unitaries identify them if and only if**
$$
\tilde R_{c x+b}=\lambda R_x\quad(x\in F)
$$
for some $c\in F^\times$, $b\in F$ and a single phase $\lambda$. This uses only twelve permutations. It includes repeated products. No zero-sum point can be equivalent to a nonzero-sum point by §5. Section 7 treats two zero-sum points.

**Sufficiency.** The relabeling $y+ax\mapsto c(y+ax)+ab$ acts on points by $(x,y)\mapsto(cx+b,cy)$. Local diagonal gates multiply all four $R_x$ by the same phase. Conversely they realize every phase pattern with this property. In fact the patterns with equal line products form a connected torus of dimension 13 (choose their common product and three entries per line freely). The diagonal image lies in this torus. Its Lie algebra spans the constant function and the four three-dimensional spaces of zero-mean real functions of $y+ax$, one for each $a$. These spaces are mutually orthogonal for uniform points, since different labels are independent. Thus the image is a closed subgroup of full dimension and equals the torus. Apply this to the ratio of the two arrays after relabeling.

**Necessity.** Open the black vertex $t=0$ of the §5 contraction, dropping its conjugate entry and leaving the four incident indices free. This gives a tensor $C(T)$ transforming exactly like $T$ under arbitrary LU by cancellation of the other matched factors. It is supported on the same code as $T$ for the phase family. Indeed the code is a binary linear subspace of $F^4$. Every binary character trivial on the code acts by a product of diagonal sign matrices fixing $T$, hence also fixing $C(T)$. These characters separate all points outside the code from the code.

At a code point $(x,y)$ the opened contraction is
$$
C(T)_{(x,y)}=4^{-7} z_{xy}\big(12+E/R_x\big).
$$
To verify the coefficient, fix $Z+V=x,\ U=y$ in the preceding enumeration. The twelve assignments with $W\ne0$ had unit phase weight before opening. For $W=0$ summing the four possible $V$ gives $E/R_x$. Removing the conjugate phase at the fixed vertex multiplies each term by $z_{xy}$.

Flatten across any ordered pair of sites $J$ against its complement. The matrix
$$
4^8 C(T)_{J|J^c} T_{J|J^c}^{\dagger}-12I
$$
transforms by conjugation on $J$ alone. It is diagonal with eigenvalues $E/R_x$, each listed four times as $y$ varies. Thus equivalence implies equality of the multisets of products up to the common factor $\tilde E/E$ of modulus one. The affine permutations of $F$ form $A_4$: translations are double transpositions or identity and multiplication by a nonidentity scalar is a 3-cycle. With repeated products any odd matching can be made even by interchanging equal values.

For distinct products the eigenvalue matching gives the same permutation $\pi$ of the $x$ labels at every pair. Each eigenspace on two sites is spanned by four computational pairs forming the graph of a bijection. Its only product rays are those four rays, since a Cartesian support contained in such a graph is a singleton. Local factors must therefore be monomial. Writing their permutations as $p_a$, for all points we have
$$
p_a(y+ax)=p_0(y)+a\pi(x).
$$
At $x=0$ this gives $p_a(y)=p_0(y)+a\pi(0)$. Substituting back and using $a=1$ gives $A(x)=\pi(x)-\pi(0)=p_0(x)-p_0(0)$ with $A$ additive. The remaining colors force $A(ax)=aA(x)$, so $\pi(x)=cx+b$ as claimed. In particular a single multiset test would lose orientation for distinct products.

All steps in §§5–6 are analytic. The short test is specific to this support. The general classification uses the full simple-diagram coordinates and their real image conditions.

## 7. The exceptional stratum and the classification of the whole phase family

**The same twelve-permutation rule holds when $E=0$.** This closes the short classification for the entire family of §5. The two small linear rank certificates below concern this extra result alone.

Order $F$ as $0,1,b,b+1$, with $b^2=b+1$. For each of the weights
$$
w=(1,1,-1,-1),\qquad v=(2,1,-1,-2)
$$
take one of the following diagrams with $m=8,12$ respectively. Each row lists the zero-based black endpoints in white order for one color, in field order.

```python
check_witness((1,1,-1,-1), [
    [0,5,2,7,4,1,6,3],
    [2,3,5,1,6,7,4,0],
    [5,4,7,6,1,0,3,2],
    [1,7,3,5,2,4,0,6]])
check_witness((2,1,-1,-2), [
    [8,5,2,3,0,1,10,11,4,9,6,7],
    [11,10,9,8,7,6,0,4,3,2,1,5],
    [9,2,11,6,5,4,1,0,7,10,3,8],
    [1,11,4,2,10,7,8,9,5,3,0,6]])
```

Assign white vertices reference points $(x,y)$, in order of $x$, then copy, then $y$: take $\max(w_x,0)$ copies of the whole vertical line for each $x$. Assign black vertices similarly using $-w$. Use $v$ in place of $w$ for the second diagram. The displayed matchings preserve $y+ax$ at each color $a$ on the reference points. The edge equations for an arbitrary assignment of points to the vertices are linear over $F$. Their binary ranks are 58 and 90 out of $8m$ binary variables, respectively. To reproduce, for an edge of color $a$ from vertex $i$ to $j$ set both bits of
$$
a(x_i+x'_j)+y_i+y'_j
$$
to zero and do binary row reduction. The [checker](check.py) includes these matrices in implicit form. Both solution spaces therefore have size 64. They already contain 64 distinct assignments obtained from the reference points by
$$
(x,y)\longmapsto (c x+h,c y+k),\qquad c,h,k\in F.
$$
Distinctness follows by using two different reference points. For $c=0$ the phase weight is 1. For $c\ne0$ the phase depends only on the line products. Hence, writing $r_i=R_i$ and $q=w$ or $v$, we have
$$
4^{2m}F_{G_q}=16+4\sum_{\pi\in A_4}\prod_{i=0}^3 r_{\pi(i)}^{q_i}.
$$

Let $e_j$ denote elementary symmetric functions of $r$. As the entries are unit phases, $e_1=0$ implies $e_3=e_4\overline{e_1}=0$. Thus the multiset consists of opposite pairs $p,-p,q,-q$, by the even root polynomial. The first orbit sum gives twice $\sum_{|I|=2}(\prod_{i\in I}r_i)^2/e_4$. On this stratum,
$$
e_2^2/e_4=\sum_{|I|=2}(\prod_{i\in I}r_i)^2/e_4-2 .
$$
Indeed the complementary ordered pairs contribute 6 and the overlapping distinct pairs give $2\sum_{i\ne j}r_i/r_j=-8$. So the invariant fixes $2+(p/q)^2+(q/p)^2$, determining the multiset up to a common phase. The only ambiguities for the ratio are sign and inversion, both allowed in an unordered pair of opposite pairs.

An odd permutation is immaterial if entries repeat. If $e_2=0$ the roots form a regular square and multiplying by $i$ supplies an odd permutation. In all other cases the second orbit sum distinguishes even and odd orderings. Their difference, after multiplication by $e_4^2$, is up to sign the alternant with exponents $0,1,3,4$, equal to
$$
e_2 \prod_{i<j}(r_j-r_i).
$$
This identity follows by multiplying the Vandermonde determinant by $e_2$ and cancelling terms with repeated exponents. It is nonzero in the remaining case. Thus only an even matching is possible up to global phase. Sufficiency was proved in §6.

In particular this family has the explicit orbit parameter space $(S^1)^4/(S^1\times A_4)$ with the common phase and the indicated even permutations. Every parameter is realized by putting the desired product on one entry of each vertical line. This family is an illustration in addition to the unrestricted answer of §§1–4.
