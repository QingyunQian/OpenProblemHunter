# A local pairing obstruction for the parity-augmented cubical code

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Result

Consider the binary CSS code in [Li, Li, Han, Zheng and Liu, arXiv:2612.39619, §5.3, (5.53)–(5.54)](https://arxiv.org/pdf/2612.39619#page=49) with $\ell=3$. Take parameters in their sufficiently large regime and sufficiently far up the tower. Use any binary bases within the stalks. Allow any parity qubits whose individual input bits project to faces of a common top cube of the **base** $B_{\mathfrak p}$. This includes the parity extension used for [(5.59)–(5.60)](https://arxiv.org/pdf/2612.39619#page=51). A parity extension here means that a computational word $z$ is replaced by the word listing its original bits and these parities, with the same amplitudes on the corresponding words.

**Theorem.** No product of integer powers of physical T on this code acts on its entire logical space as T on one qubit and identity on all others, even up to a global phase and in an arbitrary encoding.

This addresses *all* such physical phase choices, without assuming a Pontryagin-square formula for their logical action. The same proof applies to any fixed $\ell$ in this tower for which the hypotheses below hold, still testing physical and logical T. The result does not exclude action on a selected subspace or the higher physical rotation levels used in the paper. It is specific to the indicated codes and locality condition, so it does not settle [PC-90433](https://github.com/OpenRSI-Foundation/physics-commons/issues/3548).

The proof uses a mixed Frobenius component of a necessary bilinear pairing. Its key feature is that the product of the two local evaluation codes, one suitably twisted, spans the full set of edge symbols. We give the chain argument explicitly, including descent through the finite fiber group in characteristic two.

## 1. What a physical T pattern would force

Write $C^j$ for the cochains over $E$ in (5.53), viewed by (5.54) as cochains on the base with the pushed-forward sheaf. Set $Z=\ker(\delta:C^2\to C^3)$ and $A=\delta C^1$. The CSS basis is indexed by $Z/A$. For a physical pattern of integer exponents $c_j$ the exponent on $z\in Z$ is
$$
                          f(z)=\sum_j c_j p_j(z)\pmod8,
$$
where the $p_j$ are binary linear functionals on the binary space underlying $C^2$. Each is supported on faces of a common base cube. Preservation of the code makes $f$ constant on each coset, since different cosets have disjoint support and the code has a single basis vector per coset.

A single logical T would give two adjacent exponent values, by the spectrum alone. Since $f(0)=0$, one has $f=\pm l$ on $Z$ for a **nonzero** binary linear functional $l$ vanishing on $A$. Indeed $l=f\bmod 2$. Polarizing modulo four gives
$$
              M(x,y)=\sum_j(c_j\bmod 2)p_j(x)p_j(y)=l(x)l(y)
                             \qquad (x,y\in Z).                    \tag{1}
$$
Both sides equal $(f(x)+f(y)-f(x+y))/2\bmod2$, as follows by expanding the binary sums as integers. The left side is defined on all cochains of degree two. Its matrix is supported on ordered pairs of base cells contained in some common cube.

Let $a=[E:\mathbf F_2]$. Write $y^{[L]}$ for a Frobenius twist with $L$ a power of two. In bases, twist coordinates and all matrices by raising their entries to the $L$-th power. Regard $M$ as $E$-valued. It has a unique expansion
$$
     M(x,y)=\sum_{s,t=0}^{a-1} M_{s,t}(x^{[2^s]},y^{[2^t]})
$$
with each coefficient pairing $E$-bilinear on the indicated twisted spaces. This follows by expanding a binary linear function of one field coordinate in the independent functions $z^{2^s}$. Their independence follows by the root bound, and their number is the dimension over $E$ of the space of binary linear maps $E\to E$. Apply the expansion in each argument. It preserves the indicated cell-pair support, and commutes with restriction to $E$-linear subspaces by uniqueness.

For $0<j<a$, put $L=2^j$. The restriction of $M_{0,j}$ to $Z\times Z^{[L]}$ must be nonzero and vanish when either argument is a coboundary and the other a cocycle. To see nonvanishing, choose $v\in Z$ with $l(v)=1$. The expansion of $l(tv)$ as a function of $t\in E$ has all coefficients nonzero. Squaring its value fixes it, so the coefficients cycle by squaring, and at least one is nonzero. Apply (1) to two independently scaled copies of $v$. Vanishing on the indicated coboundaries follows by the same expansion or by uniqueness on the corresponding subspaces.

We will show that for $j=2\nu$ the restriction of **every** local pairing of this mixed type vanishing on coboundaries against cocycles is zero. Here $\nu$ is the walking-place parameter in [§4.1, page 19](https://arxiv.org/pdf/2612.39619#page=19).

## 2. Local evaluation on one tree

Write $r=2^\ell$, $m=2^\ell$ for the number of axes and the number of labels on each side of the fiber graphs, respectively. The base is a quotient of $\prod_{i=1}^r T_i$ by a type-preserving group $\Gamma=\Gamma_{\mathfrak p}$ acting freely. Over the product before quotienting, the total space uses in each direction the tree $T_i$ paired by types with a complete bipartite graph $K_{m,m}$. The full group for one copy of the code is $\Gamma\times G$, where $G=(\mathbf Z/m)^r$. In axis $i$ the two fiber labels change by
$$
                         (g_i-g_{i-1},g_i),\qquad g_0=0.
$$
These data are in [(4.3), (4.12), (4.24)](https://arxiv.org/pdf/2612.39619#page=20). In particular the action on any tuple of fiber vertices, one chosen on either side per axis, is free. Fixing the tuple forces $g_i=0$ successively. The free action of $\Gamma$ and the large injectivity radius are as in [§4.1, pages 17–18](https://arxiv.org/pdf/2612.39619#page=18). We use that the union of closed cubes containing a fixed face in the base lifts to the corresponding union in the product. For a fixed number of axes this only needs a fixed radius. The finite-conjugacy-class argument there for radius four applies verbatim to any fixed radius, by local finiteness and cocompactness.

Before either quotient, push each one-axis sheaf to its tree by direct summation over **all** fiber labels. Write $U_v$ for its vertex space and $W_e$ for its edge space over $E$. Thus $U_v$ is summed over the label of the corresponding endpoint and $W_e$ over both endpoint labels. Let $R_{v,e}:U_v\to W_e$ be restriction. Each input endpoint label contributes only to edge labels with that endpoint. We require two facts for every vertex $v$.

1. $R_{v,e}$ is onto for each incident edge $e$.
2. With $L=2^{2\nu}$, the map
$$
      U_v\otimes U_v^{[L]}\ \longrightarrow\
      \bigoplus_{e\ni v} W_e\otimes W_e^{[L]},
           \qquad \bigoplus_{e\ni v}(R_{v,e}\otimes R_{v,e}^{[L]})          \tag{2}
$$
is onto. All tensor products here and below are over $E$.

### Verification of the two facts

Use [equations (4.13), (4.16)–(4.23)](https://arxiv.org/pdf/2612.39619#page=21) and the local coordinates of [§5.3, page 50](https://arxiv.org/pdf/2612.39619#page=50). For a fixed input fiber label, the sector $d=s=1$ contains arbitrary functions of the opposite fiber label, so it suffices to consider one fixed pair of labels at a time. Suppress the axis index and put
$$
 q=q_i=2^{2\nu(M_{\rm w}+2i)},\qquad e_i=\frac{q-1}{2^\nu+1},
 \qquad D=p_0 e_i+b+h-2\sqrt q\,(b-u).
$$
Here $M_{\rm w}\ge1$ is the odd place parameter denoted $M$ in the paper, $u$ denotes the degree of a fixed opposite-endpoint jet monomial, $u\ge0$, and $h<b$ are the jet parameters of the paper with $b$ a power of two. The opposite-endpoint slots are independent. We use $p_0\ge b$ from the construction. In particular, for sufficiently large $\nu$ and every $0\le j<b$,
$$
        d_j=\left\lfloor\frac{D-j}{b}\right\rfloor
          \ \ge\ q/L\ \ge\ L .
$$
Indeed $D/b\ge (q-1)/(2^\nu+1)+1-2\sqrt q$ and $q\ge 2^{6\nu}$. These inequalities also ensure $2\nu<[E:\mathbf F_2]$ because $E$ contains the residue fields.

The incident edges are labeled by projective points $P\in\mathbf P^1(\mathbf F_q)$. In an adapted frame $(P,R)$ the freely chosen sections have bidegree $(D,b-h)$ and are evaluated at $X=P+xR$, $Y=P+yR$, modulo $x^b$. The type-one endpoint uses the conjugate coordinates, which give the same argument after applying the field automorphism to the projective parameter. Write $r_j=(D-j)\bmod b$. Use the sections
$$
            X_0^{r_j}X_1^j H(X_0^b,X_1^b)\,Y_0^{b-h-c}Y_1^c,
                \qquad 0\le c\le b-h,
$$
where $H$ ranges independently over homogeneous forms of degree $d_j$. Since $x^b=0$ the $H$ factor evaluates at $P^{[b]}$. The other factors are a basis in each edge symbol. For the $X$ variable, if $P_0\ne0$, divide by the common unit $X_0^D$ to get powers $(X_1/X_0)^j$ times nonzero constants, since $X_0^b=P_0^b$. The ratio has nonzero linear coefficient, so the successive powers span the truncated ring. In the other chart the powers have exponents $r_j$, a permutation of $0,\ldots,b-1$. The $Y$ change is an ordinary invertible homogeneous change of basis. Any subsequent frame change on the target symbol is invertible as well.

Thus after invertible edge-by-edge coordinate choices, the available outputs include independently in each slot the evaluations of forms of degree $d_j$ on the projective points permuted by the same Frobenius. This proves the first fact. For (2), fix any pair of slots of degrees $d,d'$. Pair an evaluation with a twisted evaluation. The resulting forms of degree $d+Ld'$ include the monomials of exponents
$$
                       a+La',\qquad 0\le a\le d,\quad 0\le a'\le d'.
$$
They cover every exponent from zero through $d+Ld'\ge q$. The evaluations therefore span all $q+1$ outputs. On the affine chart use the first $q$ monomials to interpolate arbitrarily, then use the last monomial for infinity and adjust the affine values. The input slots and fiber labels in the two arguments are independent, proving (2).

## 3. Chains supported on pairs of cells in a common cube

Let $F$ be the pushed-forward sheaf on the base and $F'=F^{[L]}$. Form a double chain complex $K_{p,q}$ with one summand
$$
                             F_\sigma^*\otimes (F'_\tau)^*
$$
for each ordered pair of a base $p$-cell $\sigma$ and a base $q$-cell $\tau$ that lie in a common cube. The star on a vector space denotes its linear dual. The differentials $\partial_1,\partial_2$ drop a face in their respective arguments using the transposed restriction maps. They commute and square to zero. Over characteristic two the total differential is $\partial_1+\partial_2$.

We prove that the homology of the total complex vanishes in positive degrees. We first work on the trees before quotienting and use chains of finite support.

### One axis

Use the same definition on one tree with coefficient spaces $U_v,W_e$ and their twists. Denote this complex by $K_i$. For a single closed edge $e=[v,w]$, its subcomplex is the tensor product of the two ordinary coefficient chain complexes on that edge. In the first one, $W_e^*$ maps injectively into $U_v^*\oplus U_w^*$ by the two transpose maps, by fact 1. Degree-zero homology is the resulting quotient $P_e$. Both endpoint spaces embed in $P_e$ with intersection exactly the common copy of $W_e^*$. Use primes for the twisted copy. By tensoring, the homology on the closed edge is concentrated in degree zero, with value $P_e\otimes P'_e$.

The subcomplex of equal vertex pairs on the edge has only degree zero. Its two summands are
$$
                  D_v=U_v^*\otimes (U'_v)^*,\qquad
                  D_w=U_w^*\otimes (U'_w)^* .
$$
Their images in $P_e\otimes P'_e$ meet precisely in the common copy of $J_e=W_e^*\otimes (W'_e)^*$. This follows by choosing bases adapted to the two intersecting subspaces in each factor. Thus the relative complex modulo the equal vertex pairs has only the following homology.

* In degree one it has $J_e$, with connecting map into $D_v\oplus D_w$ given by the two endpoint inclusions.
* In degree zero it has the direct sum, over $(s,t)=(v,w),(w,v)$, of
$$
                     (U_s^*/W_e^*)\otimes ((U'_t)^*/(W'_e)^*).      \tag{3}
$$
Indeed after quotienting out both same-endpoint tensor spaces, only the two opposite-endpoint products modulo the common subspaces remain.

On the whole tree, modulo the equal vertex pairs, the relative complex is the direct sum of the edge-relative complexes. The combined connecting map from $\bigoplus_e J_e$ to $\bigoplus_v D_v$ is injective. In fact at *each* vertex all the incident $J_e$ have independent images by the transpose of (2). The homology sequence proves that $H_j(K_i)=0$ for $j>0$.

We record a natural filtration of $H_0(K_i)$ for use below. Its successive quotients are

1. one copy of $J_e$ per edge,
2. one copy of $D_v/\sum_{e\ni v}J_e$ per vertex,
3. the spaces (3) per ordered adjacent pair.

For the first piece, use the independent incident images in each $D_v$ and impose the connecting relations identifying the two copies of each $J_e$. The second piece is the remaining quotient of the equal vertex pairs. The third is the relative degree-zero homology just computed. These subspaces and quotients are preserved by the induced tree and fiber actions. In particular no equivariant choice of complements has been assumed.

### Product and descent

On the tree product with all fiber labels still present, the local complex is precisely $\widetilde K=\bigotimes_i K_i$. The two cells need only share a cube in the tree product, with **no** compatibility imposed on their fiber labels. The tensor identity follows from the product incidence rules and the external tensor product of sheaves in [Definition 4.4](https://arxiv.org/pdf/2612.39619#page=22). Over a field the homology is thus concentrated in degree zero and equals $\bigotimes_i H_0(K_i)$, as is also seen by splitting complexes of vector spaces into their homology and two-term isomorphisms.

Take the group
$$
                        \mathcal D=\Gamma\times G\times G ,
$$
acting by the same tree motion in both copies and by independent fiber motions. The desired complex $K$ on the base is the coinvariant complex of $\widetilde K$ for $\mathcal D$. In detail, pairs sharing a base cube have a simultaneous lift to the tree product, unique up to the common $\Gamma$ action by the local injectivity already stated. In each component, passing to orbits of the individual fiber cells and their coefficient spaces gives exactly the pushforward on the quotient. Boundary maps agree since a lifted cell has one face of each specified type and endpoint and its dual restriction maps descend. This description uses sums over representatives of cells in the chain groups, with no division by an orbit order.

Here coinvariants preserve the needed exactness for a specific reason. Every chain group of $\widetilde K$ is free over the group ring $E[\mathcal D]$. Its direct summands are permuted with trivial stabilizers of their indices. Fixing a product cell fixes a tree vertex since types are preserved, hence the tree motion is trivial. In each fiber copy one sees a tuple of vertex labels, one per axis, even when some cells are edges, so both fiber motions are trivial as well. A basis in one summand per orbit and its translates give a free basis.

The same freeness holds for $H_0(\widetilde K)$. Filter the tensor product of the one-axis homologies by the filtrations above. Each successive quotient is a sum of tensor products of the stated pieces. In a one-axis piece, the index always specifies a tree vertex or edge. It also specifies a fiber vertex label in each argument, or both labels if that argument is an edge. For clarity, in the vertex quotient $D_v/\sum J_e$ the two endpoint labels are still separate indices, because restriction uses only the matching input endpoint label for each edge-label pair. Hence each $J_e$ image splits by those endpoint labels. The same reasoning applies to (3), where the two arguments use opposite endpoints. Tree frame changes and fiber translations preserve these decompositions up to permutation by [(4.12), (4.23) and Proposition 4.5](https://arxiv.org/pdf/2612.39619#page=23). Thus the same trivial-stabilizer argument makes every filtration quotient free over $E[\mathcal D]$. Extensions with free quotient split by lifting a free basis, proving the assertion for the whole homology.

Consequently the exact augmented complex
$$
        \cdots\longrightarrow\widetilde K_1\longrightarrow
            \widetilde K_0\longrightarrow H_0(\widetilde K)\longrightarrow0
$$
splits over the group ring. Start by splitting the last surjection onto the free module. Its kernel is projective as a direct summand of a free module. Split the preceding surjection onto that kernel and continue. Taking coinvariants preserves this split exactness, proving the claimed vanishing in positive degrees for $K$. In particular the argument works when the characteristic divides the fiber group order.

## 4. Extending a local pairing to a cycle

We also need a local statement for a single copy of the coefficient system. On the union of closed cubes containing a given base face, the dual coefficient chain complex has zero homology in positive degrees, both before and after the twist. To prove this, lift the union to the product of trees. It is a product of closed intervals on active axes and closed vertex stars on the other axes. Before descending by $G$, on each interval or star the degree-one boundary is injective by fact 1 at the leaf endpoints. Its degree-zero homology has a filtration consisting of the central vertex dual and the individual leaf duals modulo the images of the incident edge duals. Indeed the edge relations identify the edge subspaces at the leaves with their images at the center, and no nonzero combination of the relations lies entirely at the center. For an interval choose either endpoint as center. These pieces still split by the corresponding fiber vertex labels. Tensor the complexes and descend by $G$ alone. The same free-module argument as above gives the local vanishing.

Now regard the coefficient pairing $N=M_{0,2\nu}$ as an element of $K_{2,2}$. Vanishing on two coboundaries gives $\partial_2\partial_1N=0$. For each fixed first edge the corresponding component of $\partial_1N$ is a closed second chain of degree two supported in the union of closed cubes containing that edge. By the local statement it bounds there. Choosing such fillings gives $N_{1,3}\in K_{1,3}$ with
$$
                          \partial_2N_{1,3}=\partial_1N .
$$
Then $\partial_1N_{1,3}$ is closed in the second direction. Fill it by $N_{0,4}$ using the local statement for each first vertex. Interchanging the two arguments similarly gives $N_{3,1}$ and $N_{4,0}$. Thus
$$
                    N_{0,4}+N_{1,3}+N+N_{3,1}+N_{4,0}
$$
is a total cycle of degree four. By Section 3 it is a boundary. Its $(2,2)$ component has the form $\partial_1Y_{3,2}+\partial_2Y_{2,3}$ and so evaluates to zero on every pair of cocycles. This contradicts the nonzero restriction required in Section 1 and proves the theorem.

## 5. Allowing larger local neighborhoods

The conclusion still holds if each parity has support of any fixed bounded diameter in the base, taking the tower parameter sufficiently large for that bound. More precisely, fix $R\ge1$ and allow pairs of base cells whose lifts have the following property. In each tree the two projected cells lie in a common segment of at most $R$ edges. As in Section 2 take the injectivity radius large enough that the indicated neighborhoods lift without identifications. This holds for every fixed $R$ eventually. The condition for $R=1$ is exactly the previous condition. Bounded-diameter supports in the base satisfy a bound of this kind after enlarging $R$ to include the endpoints of cells.

Indeed the local double complex still factors upstairs by tree axes. On a tree filter the new one-axis complex by the maximum allowed length of the minimal containing segment. When passing from length $s-1$ to $s\ge2$, the relative complex is a direct sum over oriented segments of length $s$. For one such segment with endpoints $v,w$ and first and last edges $e,f$, respectively, it is
$$
                   (W_e^*\longrightarrow U_v^*)
                       \otimes ((W'_f)^*\longrightarrow (U'_w)^*).
$$
The first cell must be $v$ or $e$ and the second $w$ or $f$. Taking the inward endpoint of either edge reduces the span and hence vanishes in the relative complex. The maps shown are injective. Thus each step adds only degree-zero homology, in the form of a tensor product of the two endpoint quotients, with the same fiber label decomposition as in (3). The filtration and free-module proof in Section 3 continue to apply.

For the local filling in Section 4 the neighborhood of a fixed cell now lifts to a product of finite subtrees. For a fixed vertex in one axis the allowed cells form the closed ball of radius $R$. For a fixed edge they form that edge with the branches on either side extended by $R-1$ further steps. In a finite tree the degree-one boundary stays injective by removing the leaves successively. Root the tree and attach the other vertices in increasing distance order. Its degree-zero homology has a filtration by the initial vertex dual and the successive new vertex duals modulo the incoming edge duals, again with the corresponding fiber labels. This proves the extension.

The argument allows any parity count. In particular it also excludes conjugating the physical phase layer by binary linear circuits whose output bits depend only on bounded neighborhoods of the original input cells, provided one decodes by the inverse circuit and uses only parity ancillas or zero inputs. Such a conjugated layer yields exactly the parity exponent in Section 1.

## 6. Logical rank bound

In the same regime write $m_i=\log_2 q_i$ and $m_*=\min_i m_i=2\nu(M_{\rm w}+2)$. For **any** code-preserving pattern of physical T powers as above, the binary polarization $M(x,y)$ on $Z$ from the left side of (1) descends to $V=Z/A$. In fact its expression by differences of $f\bmod 4$ is invariant under adding coboundaries to either argument. Denote this induced pairing by $B$. Then
$$
                   B=0 \quad\text{or}\quad
                   \operatorname{rank}_{\mathbf F_2} B
                            \ \ge\ m_*-4\nu+2=2\nu M_{\rm w}+2.
$$

To see this, for every integer $j$ in the interval $2\nu\le j\le m_*-2\nu$ repeat Sections 2–4 with $L_j=2^j$. The projective evaluation degrees in each axis are at least $q_i/2^{2\nu}$, hence at least both $L_j$ and $q_i/L_j$. Thus every mixed coefficient $B_{0,j}$ vanishes. This does not use the rank-one hypothesis from Section 1.

Suppose instead that $B$ has positive binary rank $s\le m_*-4\nu+1$. Factor it over the binary field as
$$
                         B(x,y)=\sum_{i=1}^s l_i(x)k_i(y),
$$
where each list consists of independent binary linear forms. Let $l_{i,0},k_{i,0}$ be the $E$-linear coefficients at Frobenius power one. These lists are still independent over the binary field, since squaring determines every other component of a binary-valued function from its first one. As $y$ varies let $W\subset E^s$ be the image of $y\mapsto(k_{i,0}(y))_i$.

Any $s$ consecutive Frobenius transforms of $W$ span $E^s$. Indeed, starting with a nonzero transform, the accumulated span grows at every step until full. If it stops growing, the current span is invariant under entrywise squaring, since squaring takes each summand to the next one. A proper invariant span has a nonzero binary annihilator. To see this, its annihilator is also invariant, so its unique reduced row echelon basis is fixed by squaring and has binary entries. This would give a binary relation among the $k_{i,0}$ after undoing the first twist.

But for every $x$, the vector $(l_{i,0}(x))_i$ annihilates the transforms for all the consecutive $j$ in the given interval, since $B_{0,j}=0$. This forces all $l_{i,0}=0$, a contradiction. In particular a nontrivial gate with nonzero polarization cannot be concentrated on fewer than the stated number of logical bits in binary linear coordinates.

## A simpler observation before adding parity qubits

Without parity qubits across different base two-faces, even an arbitrary diagonal phase on each entire base two-face block, multiplied over the blocks, can only act by a binary character up to a global phase if it preserves the code. For any square choose two incident edges on different axes. Their coboundaries overlap only at the given square in the base. The restriction from each edge onto that square is surjective by fact 1, or directly by (4.23) with arbitrary opposite fiber labels. For the quotient description one may fix the input edge lift and specify the outputs independently on its cofaces over that square using the opposite label, as in [(5.55)](https://arxiv.org/pdf/2612.39619#page=49). Apply the multiplicative second difference of the total phase on these two coboundaries at zero. It is one by coset invariance. All other blocks cancel, so the normalized local phase obeys $g(a+b)=g(a)g(b)$ for arbitrary inputs on this square. It is therefore a sign character. The longer argument above allows the cross-face parities, for which this simple cancellation need not hold.

The [finite checks](check_pairing.py), [output](pairing.txt) and [verification record](trace/README.md) include illustrative examples for the interpolation and local homology steps. The [four-point obstruction](README.md) separately treats the specific higher-angle Pontryagin mechanism.

OpenAI Codex assisted with research, proof development and verification.
