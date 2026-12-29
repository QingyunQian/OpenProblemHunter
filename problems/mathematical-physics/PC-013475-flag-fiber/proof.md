# A compact semialgebraic fiber and a finite triangulation rule

Qingyun Qian

## Output

For [PC-013475](https://openrsi.foundation/openrsi-physics/commons/p/PC-013475/) the following rule returns a closed topological manifold and its \(K\)-action. It also gives a terminating procedure to return a finite simplicial complex homeomorphic to that manifold. The input requires no lattice generators, deformation path or fundamental polyhedron.

Work first with the homogeneous representation \(\iota\). Write \(U\subset Y=G/Q\) for its domain, \(X=H/K,\ o=K\), and use \(h x\) for the action via \(\iota\) on \(Y\). Choose a compact semialgebraic realization of \(Y\) with its ambient Euclidean distance. Let
\[
 d(x)=\mathrm{dist}(x,Y\setminus U),\qquad
 w(x)=\max(0,d(x)-1/m).
\]
Use the first positive integer \(m\) such that
\[
 \forall x\in U\quad \exists h\in H\quad d(h^{-1}x)>1/m. \tag{1}
\]
If \(U\) is empty return the empty fiber. For a nonempty proper action of this noncompact group the whole compact \(Y\) cannot be \(U\).

On \(\mathfrak h\) take the Cartan inner product corresponding to \(K\) and let \(\|\cdot\|_F\) be its Frobenius matrix norm. Define
\[
 C(x,g)=\max_{h\in H}\ w(h^{-1}x)\,\|\mathrm{Ad}_H(g^{-1}h)\|_F^2.
\]
**Return the set**
\[
 \boxed{F_{\rm alg}=\{x\in U:\ C(x,1)\le C(x,g)\ \text{for every }g\in H\}} . \tag{2}
\]
The action is the restriction of \(\iota(K)\). All maxima and quantifiers in this prescription are real algebraic tests as detailed below. The use of a maximum in place of an invariant integral is important for this property.

## 1. Reduction and the comparison of fibers

I use the homogeneous reduction and deformation theorem of [Fiber bundles associated with Anosov representations, §3](https://arxiv.org/pdf/2303.10786). The fiber in the question's associated-bundle construction is obtained by a smooth \(H\)-equivariant map \(p:U\to X\), taking the fiber over \(o\), then using the invariant domain identification along the deformation to transport the bundle. In particular the structure group is furnished by the stabilizer \(K\). The \(H\)-action on \(U\) is proper and cocompact. For clarity, the latter two facts follow already from the corresponding lattice facts. Write \(H=\Gamma C_0\) with compact \(C_0\). If \(hD\cap D\ne\varnothing\) for a compact \(D\subset U\), the lattice part must carry \(C_0D\) to meet \(D\), giving only finitely many choices. Cocompactness follows since \(H\)-orbits contain lattice orbits.

Here is a direct uniqueness statement that will also certify that (2) is a manifold. Let \(p,q:U\to X\) be **any two continuous \(H\)-equivariant maps**. Let \(\mathfrak h=\mathfrak k\oplus\mathfrak p\) be the Cartan decomposition. For \(x\in p^{-1}(o)\) write \(q(x)=\exp(Z)o\) with the unique \(Z\in\mathfrak p\). Define
\[
 x\longmapsto y=\exp(-Z)x .
\]
Then \(q(y)=o\) and \(p(y)=\exp(-Z)o\). Interchanging \(p,q\) therefore gives the exact inverse. Global Cartan coordinates on \(X\) and their \(K\)-equivariance prove this is a \(K\)-equivariant homeomorphism, smooth with smooth inverse if both maps are smooth. This compares the actual topological fibers even if a chosen coordinate description has singularities. It does not use cancellation of a Euclidean factor in a product of spaces.

Thus different equivariant fibrations for the given \(H\)-action cannot give non-homeomorphic fibers. The same holds after transporting any of these associated bundles along any permitted deformation, since transport itself identifies fibers. The equivariance here is the one responsible for the specified principal-\(K\) construction. At a deformed representation only the lattice action need be directly visible on flags. No extension of that deformed representation to a homomorphism \(H\to G\) is assumed. Arbitrary unrelated smooth bundle structures on the total quotient are outside this comparison.

## 2. Existence and compactness of the minimax fiber

The open sets \(H\{d>1/m\}\) increase to \(U\) and descend to a cover of the compact orbit space. Hence (1) terminates. The support of \(w\) is compact in \(U\). Properness implies the \(h\)'s contributing to \(C(x,g)\) lie in a common compact set when \(x\) varies in a compact subset of \(U\). Therefore \(C\) is continuous. It is independent of replacing \(g\) by \(gk\) for \(k\in K\). It also satisfies \(C(bx,bg)=C(x,g)\).

For each fixed \(h\), the cost \(gK\mapsto \|\mathrm{Ad}(g^{-1}h)\|_F^2\) is proper and strictly convex along every nonconstant geodesic. Indeed along \(g=g_0\exp(sZ)\), \(0\ne Z\in\mathfrak p\), diagonalize the self-adjoint \(\mathrm{ad}(Z)\) in the Cartan inner product. The cost becomes
\[
 \sum_i b_i e^{-2s\lambda_i},
 \qquad b_i>0,
\]
where the \(b_i\)'s are squared row norms of the invertible \(\mathrm{Ad}(g_0^{-1}h)\) in this basis. At least one eigenvalue is nonzero by semisimplicity. Properness follows in Cartan coordinates about \(hK\), since \(\mathrm{ad}(Z)\) is trace-free and injectively depends on \(Z\), so its most negative eigenvalue tends uniformly to \(-\infty\) as \(\|Z\|\to\infty\).

The maximum is proper by a single positive weight. It is strictly geodesically convex by using a maximizing \(h\) at an interior point of each segment. Its weight is positive by (1), so its strict convexity inequality is bounded above at the endpoints by the maximum's chord. Thus there is a unique minimizer \(q(x)\in X\). It varies continuously. Near each \(x\) a single \(h\) retains a positive lower bound on its weight, and \(C(x,1)\) stays bounded. Minimizers therefore remain in a compact set, and each subsequential limit is the unique minimizer at the limit point. Invariance gives \(H\)-equivariance. Formula (2) is exactly \(q^{-1}(o)\).

To see compactness directly, choose compact \(D\subset U\) with \(HD=U\). For \(x=hd\) in (2), \(h^{-1}o=q(d)\) lies in the compact \(q(D)\). The map \(H\to X\) has compact fiber \(K\) and is proper, so the possible \(h\)'s lie in a compact set. Formula (2) is closed in \(U\), hence compact. The comparison of §1 identifies it with the closed smooth fiber of the theorem. Alternatively a smooth equivariant map is a submersion already on the action directions, which gives the same manifold conclusion.

## 3. Executing the rule with real algebraic operations

As usual an algorithm on Lie data uses exact defining data, e.g. algebraic structure constants, matrices and flag representatives, or an ordered field of real coefficients with sign decisions. Formula (2) still specifies the manifold for arbitrary real data. No bit algorithm is asserted for an unspecified noncomputable real number.

**Group variables.** Use adjoint flag actions, as the centers lie in the parabolics. A single \(h\) in (1)–(2) can be represented by the pair
\((\mathrm{Ad}_H h,\mathrm{Ad}_G\iota(h))\), which avoids assumptions of faithful linearity of a finite cover. Here is an explicit way to form its semialgebraic image. In the direct sum of the two adjoint spaces take the matrix Lie algebra
\(\mathfrak s=\{(\mathrm{ad} X,\mathrm{ad}\,d\iota(X))\}\).
Decompose the complexified representation into a direct sum of irreducible \(\mathfrak s_\mathbb C\)-modules, fixing actual summands even at multiplicities. This is finite linear algebra and, if needed, existence of bases of invariant subspaces and irreducibility are real closed field tests in each dimension. Use the identity component of the real matrix group normalizing \(\mathfrak s\), preserving each indicated complex summand and having determinant one on each. Its Lie algebra is exactly \(\mathfrak s\). Indeed derivations of the semisimple Lie algebra are inner, so subtracting an element of \(\mathfrak s\) from any infinitesimal normalizer leaves a commuting operator. This operator preserves the summands, hence is scalar on each by Schur's lemma, and traceless there, hence zero. Conversely \(\mathfrak s\) satisfies the conditions. Uniqueness of the connected Lie subgroup with that Lie algebra proves the assertion. Connected components of semialgebraic sets are semialgebraic and can be extracted by real algebraic algorithms. The same method gives the adjoint group of \(G\). One can use the Cartan involution to extract \(K\), or use orthogonality of \(\mathrm{Ad}_H h\) in the Cartan metric.

**The deleted flags.** Realize a parabolic flag as its parabolic Lie subalgebra, represented by the orthogonal projection onto that plane in a fixed Euclidean basis. These are compact semialgebraic orbits, since the parabolic is its own normalizer and the orbits of a semialgebraic group are given by existential formulas. Relative positions are the indicated diagonal orbits, using a representative pair for each of the finitely many double Weyl cosets. It remains to know the homogeneous boundary image, not a parametrization of a deformed limit set.

Choose a nonzero \(A\) in a positive rank-one Cartan ray of \(H\) and take the attracting \(P\)-flag \(b\) of the split element \(d\iota(A)\). This flag is computable without an exponential: put the split element into the closed positive chamber of \(G\) and take the flag of the prescribed type there, then conjugate back. Equivalently test for a fixed flag whose induced infinitesimal action on the tangent quotient has strictly negative eigenvalues. Both are real algebraic procedures. To recall why this works, the lattice Anosov assumption gives divergence of each required simple root along powers of a nontrivial axial lattice element. Its hyperbolic part is conjugate to \(\exp(sA)\) for some \(s>0\), and the commuting compact part changes Cartan projections by a bounded amount. Thus the required roots are strictly positive on the chamber representative of \(d\iota(A)\). Splitness follows from the real weight decomposition of a split torus in a semisimple representation. The attracting parabolic is unique by the root-space description, even with walls in the other roots. Conjugating gives the same construction for any forward endpoint of an axis. The resulting boundary map on the visual sphere is the \(H\)-translate of \(b\). Indeed the stabilizer of the forward endpoint preserves \(b\), since its Lie root spaces have nonnegative weight and its compact centralizer preserves the attracting flag. This map agrees with the dynamics-preserving map on the dense lattice attracting endpoints, hence everywhere.

Consequently delete exactly the \(y\) for which some \(h\) places \((\iota(h)b,y)\) in the chosen union of relative positions. This completes a finite semialgebraic definition of \(U\). Distance to a closed subset of \(Y\), the Frobenius cost, and maxima attained as in §2 use only real quantifiers and algebraic comparisons. Real closed field quantifier elimination therefore implements (1) and (2).

**Finite cell output.** Apply semialgebraic triangulation to the compact set (2). For a particularly simple termination argument one may enumerate finite abstract simplicial complexes and finite Boolean polynomial graph formats with unspecified real coefficients. Test by quantifier elimination whether some choice of coefficients defines the graph of a continuous bijection from the standard realization of the candidate complex onto (2). Continuity uses the usual quantified \(\epsilon,\delta\) test. Compactness makes such a bijection a homeomorphism, and the semialgebraic triangulation theorem ensures a successful format eventually occurs. This is a finite algorithm without an efficiency claim.

## 4. A family for checking the rule

Let \(\mathrm{SL}_2(\mathbb R)\) act on \(m\) copies of its standard plane, \(m\ge2\), with boundary \(m\)-planes and target projective lines. Delete lines contained in a boundary plane. This is the lower of the two relative positions, exchanged with its complement by opposition. The singular values are those of the standard plane repeated \(m\) times, giving the required gap. The surviving points are projective classes of rank-two \(2\times m\) matrices \(Z\). Every positive definite \(W\) gives an equivariant point of the determinant-one positive matrix model of \(X\) by
\[
 q_W([Z])=\frac{ZWZ^t}{\sqrt{\det(ZWZ^t)}}.
\]
For \(W=I\) the fiber is \(V_2(\mathbb R^m)/\{\pm1\}\), by scaling the orthogonal rows to unit length. Thus (2) yields this model up to \(K\)-equivariant homeomorphism. The comparison sends frames to \(q_W([Z])^{-1/2}Z\), checked in the companion program. The general rule needs neither such an explicit quadratic map nor a dimension-specific classification.

For comparison with specialized constructions see [Hart](https://arxiv.org/pdf/2601.07705), [nearly geodesic domains](https://arxiv.org/abs/2303.11260), [Evans and Tamburelli](https://arxiv.org/pdf/2609.31567) and [the exceptional group case](https://arxiv.org/abs/2611.14503). The algorithm uses the standard semialgebraic triangulation and real closed field quantifier elimination theorems, not a recognition algorithm for manifolds.
