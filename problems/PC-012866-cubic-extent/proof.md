# A constant-or-superpolynomial gap for hereditary hypergraph states

We address the **stabilizer extent** alternative in [PC-12866](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12866). The classification is complete for maximum edge size three. The extension in §5 allows every fixed maximum edge size under a restriction on edges of size at least four. No sparseness assumption is imposed on triples. The sampling implication is one-sided, as the example in [#2954](https://github.com/OpenRSI-Foundation/physics-commons/issues/2954) makes important.

## Priority and improved support bound

**What follows from prior work.** Use binary logarithms. Write $M_x(y,z)=T(x,y,z)$. The order-two Pauli moment is $\mathbb E_x 2^{-\mathrm{rank} M_x}$ by [Kagamihara and Tsuchiya, Theorem 1, Eq. 12](https://arxiv.org/pdf/2602.23687v2). Adding degree at most two is a diagonal Clifford. Averaging $(-1)^{T(x,y,z)}$ first over $z$ and then over $y$ identifies that same moment with the bias, $2^{-\mathrm{AR}(T)}$. Hence [Haug, Lee and Kim, Eq. 10 at order two](https://arxiv.org/pdf/2305.19152v3) and the finite-field estimate in [Moshkovitz and Zhu, Section 1.2](https://arxiv.org/pdf/2603.11038v1) give
$$
\log_2\xi\ \ge\ \mathrm{AR}(T)/4\ \ge\ \mathrm{SR}(T)/20\ \ge\ c(T)/20 .
$$
For the last inequality, intersect the kernels of the linear factors in a slice decomposition across the three slots. Combined with the coset upper bound in Section 2 this already gives constant extent iff $c$ is bounded. Moreover [Draisma and Karam, Theorem 1.1 and Corollary 4.3](https://arxiv.org/pdf/2303.03485v1) give a stronger induced obstruction. For each growing integer $u$ choose a tensor exceeding the rank threshold $G_3(u)$. This is possible if $c$ is unbounded. Partition rank equals slice rank for triples. A coordinate restriction to $O(u^{3/2})$ positions per slot has slice rank above $u$. Take the union of the three sets. Its induced tensor still has rank above $u$ by restriction monotonicity. Its size $s$ tends to infinity since rank is at most $s$. Thus the induced examples have extent $\exp(\Omega(s^{2/3}))$, excluding polynomial growth. We credit the hereditary cubic equivalence and this stronger existential estimate to that combination.

**Constructive contribution.** Section 3 returns actual binary maps giving the identity tensor or an explicit annihilating subspace, in $2^{O(m^2)}\mathrm{poly}(n)$ time. A high-slice-rank restriction alone does not supply either output. We can sharpen the support guarantee for those maps to
$$
 S'\le 6m^3+3m(m^2+1).
$$
Keep previously imposed rows first in elimination, extending the pivot list only when a new constraint is independent. Old pivot positions thus persist. In the low-rank branch, every saved vector is supported on the current pivots and at most $r+1$ free coordinates, $r=m^2$. Across all $3m$ selected vectors the union of pivot coordinates costs at most $6mr$ once. In the pencil branch all $x_i$, including after back substitution, share the initial $b+r+1$ coordinates. Each new $y_i,z_i$ costs at most $r+1$ coordinates. Since $1+2m\le3m$, this also satisfies the displayed bound. The code appends rows in this order and checks the tighter union bound. Thus the constructive alternative alone yields induced extent $\exp(\Omega(s^{1/3}))$ along a sequence when $c$ is unbounded. This remains weaker than the existential exponent above. The fixed-parameter maps and the pair-incidence theorem in Section 5 are the contributions claimed here. The latter uses restrictions of the higher-degree phase and a link argument beyond the cubic rank comparison.

## 1. Structural test

Work over the binary field, using the algebraic normal form
$$
 f_H(x)=\sum_{e\in E}\prod_{i\in e}x_i,\qquad
 |H\rangle=2^{-n/2}\sum_x(-1)^{f_H(x)}|x\rangle .
$$
A constant term is harmless. Let $T$ have entries one precisely at ordered permutations of triples in $E$, zero elsewhere. Define
$$
 c(T)=\min\{\mathrm{codim}\,U:T(U,U,U)=0\}.
$$
Here the three arguments are allowed to vary independently in the same binary linear subspace. For cubic phases $T(a,b,c)=\Delta_a\Delta_b\Delta_c f_H(0)$, with $\Delta_a f(x)=f(x+a)+f(x)$. Deleting vertices restricts the tensor to their complement in all three modes.

**Theorem 1.** For any induced-subhypergraph-closed family of arity at most three, the following are equivalent.

1. $c(T)$ is uniformly bounded.
2. The stabilizer extent is uniformly bounded.
3. The stabilizer extent is bounded by a polynomial in vertex count.

In the first case the stabilizer rank is bounded too, with a deterministic polynomial-time decomposition and polynomial-time adaptive Pauli sampling. Otherwise there are induced examples on unbounded sizes $s$ with extent at least $\exp(\Omega(s^{1/4}))$. This last assertion is along a sequence. It gives neither a rank lower bound nor computational hardness.

A quantitative certificate dichotomy proves the theorem. Given any integer $m\ge1$, one can find in time $2^{O(m^2)}\mathrm{poly}(n)$ either

* a zero subspace of codimension at most $B=6m^3+m^2$, or
* three lists of $m$ vectors $x_i,y_j,z_k$ supported altogether on at most $S=3m(B+1)$ vertices, with
$$
 T(x_i,y_j,z_k)=[i=j=k].
$$

The second certificate is a diagonal restriction by linear maps in the three arguments. It need not be an induced matching of edges. Its union of supports **is** a small induced witness for large extent. All linear maps in this argument operate on the tensor, with no assumption of an allowed quantum gate implementing three different basis changes on the same qubits.

## 2. From a certificate to extent

For reference, stabilizer extent $\xi$ is the minimum squared coefficient 1-norm in expansions in normalized pure stabilizer states. Write $F$ for maximum squared overlap with such a state. Taking the inner product of an expansion with the target gives $\xi\ge 1/F$.

If a zero subspace has codimension $b$, on each of its $2^b$ cosets the cubic polynomial becomes quadratic or lower. Indeed its third differences vanish there, which tests every cubic coefficient in the new coordinates. The normalized phase on a coset is a stabilizer state by affine encoding and quadratic signs. The disjoint cosets have coefficients of magnitude $2^{-b/2}$, giving rank and extent at most $2^b$.

Here is a lower bound valid in all degrees $d\ge3$. For a degree at most $d$ binary polynomial let $A$ be its $d$-fold difference, a multilinear tensor, and set
$$
 \beta(A)=\mathbb E_{a_1,\dots,a_d}(-1)^{A(a_1,\dots,a_d)} .
$$
It is nonnegative and can only increase on restricting any input to a linear subspace. Indeed, average that input first. The average indicates that its contracted linear functional vanishes on the averaging space. One can change the inputs one by one. In particular a diagonal certificate of size $m$ in degree $d$ forces
$$
 \beta(A)\le (1-2^{1-d})^m .
$$
The lists are independent within each mode, as is seen by testing on the partner vectors, and the restricted average factors across the $m$ coordinates.

For clarity, a direct Gowers bound gives
$$
 F\le\beta(A)^{1/2^d},\qquad \xi\ge\beta(A)^{-1/2^d}. \tag{1}
$$
A normalized stabilizer on an affine space $L$ of codimension $h$ has amplitudes $2^{-(n-h)/2}1_L q$ with a quadratic phase $q$ extendible to the whole space. Use affine coordinates for $L$ extended to affine linear functions. In those coordinates $q$ is a constant times a product of fourth roots raised to bits and signs raised to quadratic monomials, by the binary stabilizer normal form. Its third multiplicative differences are one. The overlap is at most $2^{-h/2}$ by support. Alternatively expand $1_L$ in characters, whose coefficients have total absolute value one. For any character $\chi$, the modulus of the average of $g=(-1)^f\bar q\chi$ is at most $\beta(A)^{1/2^d}$. Indeed $|\mathbb E g|^2=\mathbb E_a\mathbb E_x g(x+a)\overline{g(x)}$, and repeated Cauchy–Schwarz on the previously introduced shifts bounds $|\mathbb E g|^{2^d}$ by the mean $d$-fold multiplicative difference. All factors except the top binary tensor disappear. Thus the amplitude is also at most $2^{h/2}\beta(A)^{1/2^d}$. Multiply the two amplitude bounds to obtain (1).

In degree three the diagonal certificate on its induced support therefore gives extent at least $(4/3)^{m/8}$. The estimate also holds on the parent by the same certificate. If $c(T)$ is unbounded, take $c(T)>B$ for each $m$. The resulting induced orders satisfy $m\le s\le S=O(m^4)$. This proves the desired gap once the construction is established.

## 3. Constructing the certificate

Put $r=m^2$. Write $M_a(y,z)=T(a,y,z)$ on the **whole** space. Start with $U=\mathbb F_2^n$ and no blocks. At each stage let $b=\mathrm{codim}\,U$. Maintain $b\le6r$ times the number of completed blocks.

Choose the usual nullspace basis of $U$ with one distinct free coordinate per vector and at most $b$ common pivot coordinates. Every combination of $r+1$ of these vectors has weight at most $b+r+1$.

While more than $r$ basis vectors remain, inspect all nonzero combinations of the first $r+1$ remaining vectors.

* If one has $\mathrm{rank}\, M_a\le2r$, save it and discard one participating basis vector. Continue with the other original basis vectors. The saved vectors are independent since each has a discarded free coordinate absent in all subsequent choices.
* If there is no such combination, apply the high-rank construction below and terminate.

If the loop finishes, the saved vectors span a subspace of codimension at most $b+r$ in the ambient space. Test all triples of them. If all evaluations vanish, return this subspace. Otherwise pick a triple $a,b',c$ with value one and record it as a block. Intersect $U$ with the three full radicals $\ker M_a,\ker M_{b'},\ker M_c$. This costs at most $6r$ additional codimensions. Every mixed triple using vectors from different blocks has zero evaluation, since one earlier vector and one later vector already annihilate the form in the remaining slot. After $m$ blocks the corresponding three lists give the required diagonal. The support bound follows by summing the individual weight bounds.

**High-rank construction.** There is a pencil $P$ of dimension $r+1$ supported on at most $b+r+1$ coordinates, all of whose nonzero vectors $x$ have $\mathrm{rank}\,M_x>2r$. Discard earlier blocks. Build three lists from scratch. At step $i=1,\ldots,m$, choose nonzero $x_i\in P$ killing the entire earlier square, i.e. $T(x_i,y_j,z_k)=0$ for all $j,k<i$. This takes at most $(i-1)^2$ linear conditions. Define
$$
 Y_i=\{y:T(x_a,y,z_j)=0,\ a\le i,\ j<i\},\quad
 Z_i=\{z:T(x_a,y_j,z)=0,\ a\le i,\ j<i\}.
$$
These are subspaces of the full ambient space. Each costs at most $i(i-1)$ codimensions, so the restriction of $M_{x_i}$ to their product still has positive rank. This follows by deleting at most that many rows and columns after basis changes. Choose nullspace basis vectors $y_i,z_i$ pairing to one. Each has weight at most $r+1$.

For every $a$, the matrix $T(x_a,y_j,z_k)$ is diagonal. Unequal $j,k$ were killed when the later of $y_j,z_k$ was added if $a\le\max(j,k)$, and when $x_a$ was added otherwise. The table of diagonal entries with rows $a$ and columns $j$ is upper unitriangular. Eliminate above its diagonal by operations only on the $x$ list. This does not enlarge the union of supports. The size and running-time bounds follow. The construction uses only binary elimination, rank tests and searches on at most $r+1$ binary coefficients.

## 4. Effective simulation on the bounded side

One need not be given a bound for the family. Try successive $m$ until a zero subspace is returned. This terminates for any input since a diagonal requires $m\le n$. On a family with $c(T)\le C$ the inequality $(4/3)^{m/8}\le 2^C$ bounds every unsuccessful $m$ by a constant. The algorithm thus runs in polynomial time on that family. No claim is made about the size of its constant.

On each coset, values at the origin, basis vectors and pair sums in affine coordinates determine the quadratic signs including the constant. For any adaptive transcript prefix compute its probability as the squared norm after the specified sequence of projectors. Each stabilizer component stays an unnormalized stabilizer or zero. One can keep global phases by using the affine quadratic form throughout. Equivalently, for each pair of initial components contract the bra, the forward and adjoint projector circuits and the ket. Change single-site Pauli bases by Clifford gates, fix the projected bit, and undo the basis change. CNOT, phase and Hadamard matrix elements contribute only affine constraints, fourth-root linear phases, binary quadratic signs and powers of $1/\sqrt 2$. Eliminate the constraints and evaluate the quadratic sum. For a bit $u$ its sum gives $1+i^a(-1)^{\ell}$ for some affine bit $\ell$. Even $a$ gives an affine constraint and a factor two, odd $a$ gives a constant times a fourth-root phase on $\ell$. A binary linear form modulo four lifts to the sum of bits minus twice the sum of pair products modulo four, so elimination preserves the form. This is polynomial work with polynomial bit lengths. The sum over a bounded number of pairs yields exact prefix probabilities, also for repeated measurements. Dyadic rounding of each next conditional probability to error at most $\epsilon/L$ gives total variation error at most $\epsilon$ for $L$ steps by coupling, with efficient classical feedforward.

## 5. A higher-arity classification

**Theorem 2.** Let $k$ be fixed. Suppose each pair of vertices occurs together in at most a fixed $\Delta$ edges of size **at least four**. For hereditary families of arity at most $k$ polynomial extent is equivalent to the conjunction of

* a bounded total number of edges of size at least four, and
* bounded $c(T)$ for the triple part.

Again the positive side gives constant extent and rank and effective adaptive simulation. This allows dense triples, e.g. all triples with a common linear factor in their cubic phase. The bound on large-edge pair incidence matters to this formulation. The phase $x_1x_2\sum_{i\ge3,j>i}x_ix_j$ has bounded extent even on all induced graphs by fixing the first two bits, yet unboundedly many four-edges.

**Proof.** For sufficiency, fix the bounded set of all vertices on large edges. Each assignment leaves the same cubic tensor on the complement, with lower terms possibly changed. Restriction does not increase $c$. Apply §4 on each slice, keeping the fixed bits in the stabilizer components. The equal-weight assembly costs at most a bounded factor in rank and extent.

For necessity induct on $k$, starting with Theorem 1. First, the matching number of the large edges is bounded. Otherwise choose arbitrarily many disjoint edges of the same size $d\ge4$, say $p$ edges. Within their union there are $O_{k,\Delta}(p)$ other large edges meeting two or more blocks and using two vertices of one block, by counting within-block pairs. Other cross-block large edges use at least four different blocks and number $O_{k,\Delta}(p^2)$ by counting all pairs. For any fixed $m$ a uniform $m$-subset of the blocks retains in expectation at most
$$
 O_{k,\Delta}(p)(m/p)^2+O_{k,\Delta}(p^2)(m/p)^4
$$
such cross edges. Take $p$ sufficiently large. Some $m$ blocks thus induce just their own top edges, possibly with arbitrary proper subedges and lower terms, including triples between blocks. The degree-$d$ difference tensor restricts to a diagonal of size $m$ by selecting in each mode the corresponding vertex of every block. By (1) the extent is exponential in $m$ on $dm$ vertices, a contradiction.

Choose the union $S$ of a maximal large-edge matching. This is a bounded vertex cover of the large edges. Fix the bits on $S$ in every possible way. The resulting family on the remaining vertices, closed also under deletions there, has arity at most $k-1$ and the same pair bound. It has polynomial extent: to get a slice on $t$ vertices first induce on those vertices together with $S$, then project the bits in $S$ to their specified values. Projection and deletion of fixed bits maps each stabilizer to a stabilizer of norm at most one or zero. Normalization costs $2^{|S|/2}$ in coefficient norm because the original amplitudes are flat. Thus the induction hypothesis applies uniformly, even if the chosen cover varies between graphs. Constant phases and duplicate monomials canceled modulo two have no effect.

All edges containing two or more cover vertices are bounded in number **among the large edges** by $\Delta\binom{|S|}{2}$. For $v\in S$, compare the all-zero slice and the slice with just $v$ set to one. Their polynomial sum is exactly the link consisting of monomials remaining after deleting $v$ from edges meeting $S$ in just $v$. The number of link edges of size at least four is bounded by induction on the two slices. Its triple tensor has bounded $c$, by intersecting the two zero subspaces. Moreover each vertex belongs to at most $\Delta$ such link triples by the pair bound with $v$. A bounded-degree triple system with unboundedly many triples has arbitrarily large induced matchings: repeatedly choose one triple and discard all triples meeting any vertex in any triple intersecting it, a bounded cost. Its resulting diagonal would contradict the upper bound $2^{c}$ for the pure cubic phase via (1). So the number of link triples is bounded as well. Summing over $v$ proves the required total bound. Finally the all-zero slice controls the original triple tensor off the cover, costing at most $|S|$ further codimensions to lift its zero subspace. This completes the induction.

## Scope and relation to prior work

The [workshop](https://arxiv.org/abs/2508.04823) motivates structural questions for hypergraph states. [Gachechiladze, Gühne and Miyake](https://arxiv.org/abs/1805.12093) construct universal resources. The stabilizer descriptions and simulation framework are standard, see [Dehaene and De Moor](https://arxiv.org/abs/quant-ph/0304125) and [Bravyi et al.](https://arxiv.org/abs/1808.00128). For context on isolating polynomial-size high-rank subtensors see [Draisma and Karam](https://arxiv.org/abs/2303.03485), and on the analytic-rank connection [Janzer](https://arxiv.org/abs/1902.11207). Our constructive dichotomy gives sparse diagonal maps directly, with an elementary proof and an explicit zero-space algorithm.

We leave arbitrary dense higher arities, the converse for efficient sampling and the separate exact-rank dichotomy open. Disjoint triples already exhibit efficient sampling with exponential extent as discussed in [#2954](https://github.com/OpenRSI-Foundation/physics-commons/issues/2954).
