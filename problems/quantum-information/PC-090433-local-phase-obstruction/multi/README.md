# Vanishing of separated Frobenius components of local multilinear forms

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## 1. Statement

Use the cochains of [Li, Li, Han, Zheng and Liu, arXiv:2612.39619, (5.53)–(5.54)](https://arxiv.org/pdf/2612.39619#page=49), over their finite field $E$ and with the sheaf pushed forward to the base $B_{\mathfrak p}$. Denote this cochain complex by $C^\bullet$, and its coboundary by $\delta$. In a Frobenius twist $C^{\bullet,[j]}$ all matrices are transformed entrywise by $z\mapsto z^{2^j}$. An input $x$ becomes $x^{[j]}$ under the corresponding semilinear identification.

Take a fixed $t\ge2$ and twists $j_1,\ldots,j_t$. The base has $r=2^\ell$ tree axes with residue fields of orders $q_i=2^{m_i}$, where $m_i=2\nu(M+2i)$, $M\ge1$ is odd and $\nu$ is sufficiently large as in [§4.1](https://arxiv.org/pdf/2612.39619#page=19). Our separation condition is that for **each** tree axis $i$ there are two argument slots $a,b$ with
$$
         \nu+1\ \le\ (j_b-j_a)\bmod m_i\ \le\ m_i-\nu-1.            \tag{1}
$$
Use least nonnegative residues. The slots may depend on the axis.

An ordered tuple of base cells has span at most $R$ if it lifts to the tree product so that in each tree the smallest connected subtree containing the projected cells has diameter at most $R$. Include both endpoints of an edge. For $R=1$ the cells lie in a common cube. A multilinear form has span at most $R$ if its coefficient tensor is supported on such tuples. We use fixed $R\ge1$ and take $\deg\mathfrak p$ sufficiently large in terms of $R,t$ and the degrees below. Then all bounded neighborhoods used in the proof lift to the tree product.

**Theorem.** Let $a_1,\ldots,a_t\ge1$ be fixed degrees. Assume (1). Suppose an $E$-multilinear form
$$
                     N:\prod_{b=1}^t C^{a_b,[j_b]}\longrightarrow E
$$
has span at most $R$ and vanishes whenever **all** inputs are coboundaries. Then there exist multilinear forms $Y_b$ of span at most $2^{a_1+\cdots+a_t}R$ such that on arbitrary input cochains
$$
             N(x_1,\ldots,x_t)
                =\sum_{b=1}^t Y_b(x_1,\ldots,\delta x_b,\ldots,x_t).       \tag{2}
$$
In $Y_b$ the degree of slot $b$ is $a_b+1$ and all other degrees stay unchanged. In particular $N$ vanishes on all tuples of cocycles. The main case for local phases is $a_b=2$ for every $b$. Equation (2) is an identity on the full cochain spaces.

For binary multilinear forms valued in $E$, expand by Frobenius powers independently in each slot. The resulting coefficients are $E$-multilinear in the twisted inputs and keep the same cell support. In one scalar variable the $[E:\mathbf F_2]$ powers $x^{2^j}$ for $0\le j<[E:\mathbf F_2]$ are independent by the root bound and form an $E$-basis of the binary linear functions $E\to E$. Applying this in each coordinate proves uniqueness. Thus if the original form vanishes on coboundary tuples, every component does so separately by restriction to these $E$-linear spaces. The theorem applies to all components satisfying (1).

## 2. The one-axis coefficient maps

Here we collect the input facts from the construction and verify the needed local rank. Before taking quotients the total cubical space is the product over the axes of $T_i\times_I K_{m,m}$, with $m=2^\ell$. A tree vertex carries a label on its side of the bipartite graph, and an edge carries two endpoint labels. In each axis push the coefficient system to its tree by summing over all such fiber labels, before any group quotient. Write $U_v,W_e$ for the resulting vertex and edge spaces on that axis, and $R_{v,e}:U_v\to W_e$ for the restrictions. An edge-label pair reads only the matching input endpoint label. Use $U_v^{[j]},W_e^{[j]}$ for the twists.

The following are the two rank properties we use.

* Every $R_{v,e}$ is surjective.
* Under (1), at each vertex the joint restriction
$$
        \bigotimes_{b=1}^t U_v^{[j_b]}
                  \ \longrightarrow\
        \bigoplus_{e\ni v} \bigotimes_{b=1}^t W_e^{[j_b]},
           \qquad \bigoplus_{e\ni v}\bigotimes_{b=1}^t R_{v,e}^{[j_b]}     \tag{3}
$$
is surjective. All tensor products in the proof are over $E$.

For verification, use the restriction formulas [(4.13), (4.16)–(4.23)](https://arxiv.org/pdf/2612.39619#page=21) and the coordinates in [§5.3, page 50](https://arxiv.org/pdf/2612.39619#page=50). At weight $d=s=1$ the opposite endpoint label can be selected independently by the freely chosen function of that label. For fixed labels and one opposite jet monomial of total degree $u\ge0$, the allowed source sections include all bidegree $(D,b_0-h)$ forms with
$$
          D=p_0\frac{q-1}{2^\nu+1}+b_0+h-2\sqrt q\,(b_0-u),
                  \qquad q=q_i,\qquad p_0\ge b_0 .
$$
Here $b_0$ denotes the paper's jet truncation parameter $b$, a power of two, with $0<h<b_0$. Different opposite jet monomials are independent. For $0\le k<b_0$ let $d_k=\lfloor(D-k)/b_0\rfloor$. Since $q\ge2^{6\nu}$,
$$
              d_k\ \ge\ \frac{q-1}{2^\nu+1}-2\sqrt q-1
                    \ \ge\ q/2^{\nu+1}
$$
for all sufficiently large $\nu$. For the last inequality, divide by $q/2^\nu$. The first fraction becomes $(1-1/q)/(1+2^{-\nu})$ while the subtracted terms total at most $2^{1-2\nu}+2^{-5\nu}$.

At a projective point $P$ of $\mathbf P^1(\mathbf F_q)$ and with an adapted complementary vector $Q$, set $X=P+xQ$, $Y=P+yQ$, $x^{b_0}=0$. Use the sections
$$
       X_0^{(D-k)\bmod b_0}X_1^k H(X_0^{b_0},X_1^{b_0})
                    Y_0^{b_0-h-c}Y_1^c,\qquad 0\le c\le b_0-h,
$$
where $H$ ranges over all homogeneous forms of degree $d_k$. The $H$ factor is evaluated at $P^{[\,\log_2 b_0\,]}$. The remaining factors form a basis at each edge. In the chart $P_0\ne0$, division by the common unit $X_0^D$ leaves successive powers of $X_1/X_0$ up to nonzero constants, because $X_0^{b_0}=P_0^{b_0}$. The ratio has nonzero linear coefficient. In the other chart the exponents $(D-k)\bmod b_0$ run through the same full range. The $Y$ variable undergoes an ordinary homogeneous basis change. The type-one conjugation in the paper gives another fixed Frobenius permutation of the projective points, and any subsequent frame changes are invertible on each edge. Thus independently in each slot the available edge outputs contain the full projective evaluation code of degree $d_k$ in these coordinates. This proves individual surjectivity.

For the two slots selected by (1), undo the common twist $j_a$. On projective points the remaining twist has exponent $L=2^{(j_b-j_a)\bmod m_i}$, because the parameter coordinates lie in $\mathbf F_q$. The transformed coefficients of $H$ still range freely over $E$. For any two evaluation degrees $d,d'$ available in the slots, the products include the degree-$(d+Ld')$ monomials of exponents $u+Lu'$ for $0\le u\le d$ and $0\le u'\le d'$. Since $d\ge L-1$ and $Ld'\ge q$, these cover all exponents in that degree and span evaluations at all $q+1$ projective points. The first $q$ monomials interpolate arbitrary values on the finite points and vanish at infinity. The last monomial handles infinity. This gives surjectivity in the pair of slots. For any one output edge use a preimage supported there in the pair's output, then use individual surjectivity in every remaining slot on that edge. Pure output tensors span, proving (3).

## 3. Total chains with controlled support

Let $F$ be the pushed-forward base sheaf. For a multi-index $p=(p_1,\ldots,p_t)$ the chain space $K_p(R)$ has a summand
$$
                            \bigotimes_{b=1}^t(F_{\sigma_b}^{[j_b]})^*
$$
for every ordered tuple of base cells $\sigma_b$ of dimensions $p_b$ and span at most $R$. The star denotes the linear dual. The boundary $\partial_b$ drops a face in slot $b$ using transposed restrictions. It preserves the span bound. The total complex has differential $\partial=\sum_b\partial_b$ and degree $\sum_b p_b$. All signs are immaterial in characteristic two.

We claim that $K(R)$ has zero homology in positive total degrees for every fixed $R$ and sufficiently large tower parameter. The claim holds for the larger radii used below as well. Work first on the trees with finite-support chains before taking group quotients.

### 3.1. A single tree, span one

For a closed edge $e=[v,w]$ take the tensor of the $t$ ordinary dual coefficient complexes on that edge. Individually their degree-one boundary maps are injective by Section 2. In slot $b$ let $P_b$ be their degree-zero homology, abbreviating
$$
             A_b=(U_v^{[j_b]})^*,\qquad B_b=(U_w^{[j_b]})^*,\qquad
             J_b=(W_e^{[j_b]})^* .
$$
Then $P_b$ is the sum of the embedded copies of $A_b,B_b$ with precisely their copies of $J_b$ identified. The tensor complex on the edge has only degree-zero homology, $\bigotimes_b P_b$, by tensoring over a field.

The subcomplex of tuples at a single vertex has just two summands $D_v=\bigotimes_b A_b$ and $D_w=\bigotimes_b B_b$ in degree zero. Their images intersect in $J_e=\bigotimes_b J_b$ inside $\bigotimes_b P_b$, by choosing bases adapted to the intersections. The relative complex of the edge modulo these endpoint tuples therefore has homology $J_e$ in degree one, with connecting map into $D_v\oplus D_w$ given by the two endpoint inclusions. It has $(\bigotimes_b P_b)/(D_v+D_w)$ in degree zero and no other homology.

Modulo the tuples at a single vertex, the whole span-one complex on the tree is the direct sum of those relative edge complexes. The combined connecting map $\bigoplus_e J_e\to\bigoplus_v D_v$ is injective, because at each vertex the incident images are independent by the transpose of (3). The homology sequence gives vanishing in positive degrees.

For descent we record the degree-zero homology filtration. Its successive quotients consist of one $J_e$ per edge, then one $D_v/\sum_{e\ni v}J_e$ per vertex, then the relative degree-zero quotients just computed. The first piece follows by identifying the two endpoint copies of each independent $J_e$. For the relative quotients use the tensor filtration from $J_b\subset P_b$, with
$$
                           P_b/J_b=(A_b/J_b)\oplus(B_b/J_b).
$$
Its surviving tensor pieces have some slots of type $A_b/J_b$, some of type $B_b/J_b$, at least one of each, and the remaining slots of type $J_b$. This follows by choosing complements in the two endpoint spaces for the calculation. The filtration and the displayed quotient spaces themselves use no choice of complements.

### 3.2. Larger spans, including branching

In a tree the hull of more than two cells can branch. Filter by the number of edges of the hull, meaning the smallest subtree containing the tuple. For fixed $R$ there are only boundedly many edges in a hull, as it joins at most $2t$ vertices of pairwise distance at most $R$. For every new subtree $T$ of diameter at most $R$ with at least two edges, the relative complex is the tensor complex on $T$ modulo the sum of the tensor complexes on the subtrees obtained by removing a single leaf and its incident edge. Indeed a proper subtree misses some leaf of $T$. Distinct new hulls of the same size contribute a direct sum of relative complexes.

There is a direct computation of this relative homology. Pick an internal root of $T$. For a single slot, write its ordinary chain complex on $T$ as the direct sum of its root vertex space in degree zero, a complement to the incoming edge-dual image at each nonroot vertex in degree zero, and a two-term isomorphism for each edge. In this last summand the edge space in degree one maps to its actual boundary in degree zero. The sum is direct and exhaustive by stripping leaves, using the injective boundary component at the child endpoint. Use the same choices for every subtree containing the root. Removing a leaf deletes just its complement and its edge isomorphism. Every one-leaf removal here contains the internal root.

Tensoring these decompositions, the relative complex retains precisely the choices of one summand per slot that collectively use every leaf, either its complement or its edge isomorphism. A summand containing a two-term isomorphism has zero homology. Thus only degree-zero homology survives.

For its natural filtration write $T_0$ for $T$ without all its leaves, which is nonempty and connected. For slot $b$ let $P_b(T)$ be ordinary degree-zero homology on $T$. Filter it by $P_b(T_0)\subset P_b(T)$. The quotient is the direct sum over leaves of their vertex duals modulo the respective incoming edge duals. The relative degree-zero tensor quotient keeps exactly the pieces using every leaf among these leaf quotients, with remaining factors from $P_b(T_0)$. This is also immediate from the root calculation. If further filtration is needed for $P_b(T_0)$, start from its center and attach vertices by increasing distance. When the center is an edge use its two endpoints in tree type order. This filtration is intrinsic under type-preserving tree motions, and gives vertex duals or vertex duals modulo the incoming edge dual. The homology sequence at each hull size now proves the one-axis positive-degree vanishing and gives a filtration of its degree-zero homology by the stated pieces.

### 3.3. Products, fiber labels and descent

Upstairs the span-$R$ complex is the tensor of the one-axis complexes. Indeed locality involves only the tree cells, and in each slot the coefficient system is an external tensor product as in [Definition 4.4, (4.24)](https://arxiv.org/pdf/2612.39619#page=22). Its homology is concentrated in degree zero and equals the tensor of the one-axis degree-zero homologies.

The group acting is $\mathcal D=\Gamma_{\mathfrak p}\times G^t$ with $G=(\mathbf Z/m)^r$. All slots have the same motion in the base tree product and independent fiber motions. The chain complex on the quotient is the coinvariant complex. For the base, each indicated tuple admits simultaneous lifts unique up to the common tree action, by the injectivity radius. In each slot the independent fiber orbits give precisely the cells and dual coefficient spaces of the pushforward on the quotient. Boundaries agree since faces and transposed restrictions descend. See [(4.3), (4.12)](https://arxiv.org/pdf/2612.39619#page=20) and [(5.54)](https://arxiv.org/pdf/2612.39619#page=49) for the actions and pushforward. The fixed-radius injectivity used here follows from the argument on [page 18](https://arxiv.org/pdf/2612.39619#page=18) applied with any fixed larger radius in place of four. There are only finitely many relevant conjugacy classes for each fixed radius by cocompactness and local finiteness.

All chain groups upstairs are free over $E[\mathcal D]$. Their summands are permuted with trivial stabilizers of the indices. The free type-preserving action on the tree product gives trivial tree stabilizer. Each slot also specifies at least one fiber vertex label per axis, using either endpoint if it specifies an edge. In an axis $i$ the two labels translate by $g_i-g_{i-1}$ and $g_i$ respectively, with $g_0=0$. Fixing one per axis forces successively all $g_i=0$.

The degree-zero homology upstairs is free for the same reason after filtration. In the one-axis pieces of Sections 3.1 and 3.2 each index specifies a tree vertex, edge or finite subtree. Fixing a finite subtree fixes its center vertex or center edge, and an edge has distinguished endpoint types. Every slot still specifies at least one fiber vertex label on the axis. For a vertex dual modulo an edge-dual image, the decomposition by vertex labels survives because restriction reads only the matching endpoint label. This applies also to the joint vertex quotient $D_v/\sum J_e$ by taking the tuple of matching labels. The tensor filtration over axes therefore has quotients with freely permuted summands, using the actions of [(4.12), (4.23) and Proposition 4.5](https://arxiv.org/pdf/2612.39619#page=23). Such a module is free by taking bases on orbit representatives and translating them. A filtration with free successive quotients splits over the group ring, by lifting free bases.

The augmented upstairs complex ending in this free degree-zero homology splits over the group ring. Split its last surjection and continue inductively, since each successive kernel is a projective direct summand. Thus taking coinvariants preserves this exactness despite the characteristic dividing the order of the fiber group. This proves the claim for $K(R)$.

## 4. Filling on a neighborhood in one slot

Take a base vertex and the neighborhood that lifts to the product of closed tree balls of radius $S$ about a lift of that vertex. For a single twisted coefficient system its ordinary dual chain complex on this subcomplex has zero homology in positive degrees. Upstairs each axis gives a finite tree and the root calculation of Section 3.2 applies. Tensor over the axes and take coinvariants by the one fiber group $G$ only. The same degree-zero filtration and free-module proof applies. In particular each positive-degree cocycle on this neighborhood is locally a coboundary by finite-dimensional duality. A primitive there extends arbitrarily as a cochain to the full base, so the local cocycle is the restriction of a global coboundary.

We use the following consequence. In each of several slots truncate the ordinary dual chain complex on this neighborhood at its assigned degree $a_b$, keeping degrees $\ge a_b$ and setting the outgoing differential from $a_b$ to zero. Grade it by the excess over $a_b$. The tensor of these truncated complexes has zero homology in positive excess. At excess zero its homology is dual to the tensor product of the spaces of local $a_b$-cocycles. Both assertions follow from the single-slot homology and tensoring over the field. For no remaining slots use the ground field in excess zero.

## 5. Completing the middle tensor to a cycle

Write $D=\sum_b a_b$. For multidegree $p$ define the deficit and excess
$$
        d(p)=\sum_b(a_b-p_b)_+,\qquad e(p)=\sum_b(p_b-a_b)_+ .
$$
Split the total differential as $\partial=H+L$, where $H$ drops one slot with $p_b>a_b$ and $L$ drops one slot with $p_b\le a_b$. The former keeps the deficit unchanged and lowers the excess. The latter increases the deficit by one and keeps the excess unchanged. Hence $H^2=L^2=HL+LH=0$, by splitting $\partial^2=0$ according to deficit.

Start with $X_0=N$ of total degree $D$ and deficit zero. We construct $X_d$ of total degree $D$ and deficit $d$ with
$$
                  H X_d=L X_{d-1},\qquad
                  \operatorname{span}(X_d)\le 2^d R
                           \qquad (1\le d\le D).                  \tag{4}
$$
Here $H X_0=0$. At step $d$, $L X_{d-1}$ is $H$-closed, since $HL=LH$ in characteristic two and $L^2=0$. It has excess $d-1$.

Group this right side by the set of low slots $p_b<a_b$, their degrees, actual cells and a coefficient basis index in each such slot. This grouping is preserved by $H$ on the remaining slots because they never drop below $a_b$ under $H$. There is at least one low slot. Pick one vertex of one of its fixed cells. All cells in this group belong to the neighborhood of Section 4 with $S=2^{d-1}R$ centered at that vertex. Indeed each tuple has span at most $S$. Place the remaining slots into the tensor of ordinary truncated chain complexes on this neighborhood. Here the cells need not be jointly in a single cube. The inclusion of the supported chains commutes with $H$.

* If $d>1$, the excess is positive, so the group bounds in this tensor complex by Section 4.
* If $d=1$, exactly one slot is low and its degree is $a_b-1$. The group comes from $\partial_b N$. Its pairing with arbitrary local cocycles in the other slots is zero. Extend each independently to a global coboundary as in Section 4. In slot $b$, evaluation at the fixed coefficient index of the boundary amounts to evaluating $N$ on the coboundary of a cochain supported on the fixed low cell. Thus all arguments to $N$ are coboundaries. The group is supported in the neighborhood so its value is unchanged by the extensions. The excess-zero characterization of Section 4 now gives a filling.

Reinsert the fixed low slots and sum the fillings. This gives $X_d$ satisfying (4). Every new tuple has all its cells in the same product of radius-$S$ balls and hence has span at most $2S$. Allowing this radius increase avoids a requirement that the independent fillings preserve joint membership in one cube.

Since the deficit never exceeds $D$, $L X_D=0$. Consequently $\sum_{d=0}^D X_d$ is a cycle of positive total degree $D$ in $K(2^D R)$. By Section 3 it is a boundary. The component at $p=(a_1,\ldots,a_t)$ is exactly $N$ because every other $X_d$ has positive deficit. Taking this component of the boundary gives (2), as required.

## Scope and checks

This result concerns local multilinear forms over a field of characteristic two. It does not assume a lifting of a multilinear identity through a higher power of two. Such a lift, if used in a gate argument, requires a separate proof. The number of slots, degrees and initial span are fixed independently of the tower parameter.

The [center-complex theorem](box.md) provides positive-degree homology bounds and a separate argument that works without (1) for sufficiently many factors. The [finite checker](check_multilinear.py), [output](multilinear.txt) and [verification notes](trace/README.md) give small examples for the two chain models.

OpenAI Codex assisted with research, proof development and verification.
