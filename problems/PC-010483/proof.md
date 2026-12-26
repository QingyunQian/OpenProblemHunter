# A necessary condition for finite AME moduli from conditional local rotations

Consider labeled parties, with one local unitary on the **entire** physical site. For $N\ge4$, suppose AME states exist at $(N,r)$ and $(N,q)$ with $r,q\ge2$. Then $(N,rq)$ cannot answer PC-10483 affirmatively. In fact near **every** grouped product of such states the real local dimension of the quotient is at least
\[
 (N-1)\max\{(r-1)(q^2-1),(q-1)(r^2-1)\}.
\]
In particular there are uncountably many orbits arbitrarily close to each product, even if both seeds themselves have isolated orbits. There is no minimal-support or stabilizer hypothesis.

## Conditional replacement lemma

Write the two seeds as $A$ and $B$, with computational labels on the first leg of $A$. Let $P_a=|a\rangle\langle a|$ there. For **any** list $B_a$ of normalized AME states on the $q$ layer,
\[
 \Psi=\sum_{a=1}^r (P_a A)\otimes B_a
\]
is AME after grouping corresponding sites.

Indeed let $S$ have size $\lfloor N/2\rfloor$. If the control site is discarded then the cross terms vanish by orthogonality on that discarded leg. The surviving $B$ marginals are all the same normalized identity and the sum of the $A$ marginals is its own normalized identity. If the control is kept, then
$\mathrm{Tr}_{S^c}(P_a |A\rangle\langle A|P_b)=P_aP_b/r^{|S|}$ on the retained $A$ sites. Again only diagonal terms remain and the $B$ marginals have the required form. This proves the lemma for both parities of $N$.

## Counting inequivalent directions

Choose traceless real diagonal functions $f_\alpha$ on the $r$ labels, orthonormal in the uniform probability measure, and a traceless Hermitian basis $H_\nu$ with $\mathrm{Tr}(H_\mu H_\nu)/q=\delta_{\mu\nu}$. For $j=2,\ldots,N$ let
\[
 B_a(t)=\left[\prod_{j=2}^N
 \exp\left(i\sum_{\alpha,\nu} t_{j\alpha\nu} f_\alpha(a)H_{\nu,j}\right)\right]B .
\]
By the lemma the whole real parameter box is admissible. The tangent vectors at zero are
\[
 i(f_\alpha A)\otimes(H_{\nu,j} B).
\]
They form a complex-orthonormal list by the one- and two-site marginals of the two seeds. The two-site marginals are available for $N\ge4$.

Each tangent is orthogonal to the full orbit tangent, including on-site generators entangling the two layers. Expand such a generator on physical site $i$ as a sum of products $X_i\otimes Y_i$. When $i\ne1$, the $A$ inner product contains $\langle A|f_\alpha X_i|A\rangle=0$. When $i=1$, the $B$ inner product contains $\langle B|H_{\nu,j}Y_1|B\rangle=0$. These identities also give orthogonality to the phase direction.

To pass from derivatives to actual moduli use the compact group $\prod_{i=1}^N SU(rq)$ acting on projective space. It has the same orbits there as the full local unitary group. At **any** AME state the variance of a sum of traceless one-site generators equals the sum of their normalized squared Hilbert–Schmidt norms, by the same two-site test. Hence the projective stabilizer has zero Lie algebra and is finite. The local orbit dimension is $D=N((rq)^2-1)$.

Now compose the parameterization with the group action near the identity. Its differential at the product has rank $D+m$, $m=(N-1)(r-1)(q^2-1)$. The constant rank theorem gives an embedded patch after shrinking. Equivalently the parameter box remains transverse in the sense of zero tangent intersection with the orbit directions after shrinking, since this is a full column rank condition. In a local normal slice to the orbit the projection of this box has injective differential. One can see this without a global quotient theorem. Use the group and a smooth disk normal to the orbit as local coordinates by the inverse function theorem. Projection along the group coordinates gives an embedded $m$-disk. If necessary take the disk using the invariant metric exponential. Only the finite stabilizer identifies points in a sufficiently small normal disk, by uniqueness of the nearest orbit point in a tubular neighborhood of the compact orbit. Finite identifications preserve dimension. Swapping the two seeds gives the stated maximum.

## Scope and consequences

For six qubits a seed is the wheel graph state with five rim vertices and one hub. To check the seed, take a cut with the hub and two rim vertices on one side. Up to dihedral symmetry the binary cross-adjacency rows with the hub first are $(111,001,100)$ or $(111,101,110)$. Both triples are independent. Thus the sign rows of the graph-state flattening are orthogonal by binary character cancellation, since internal edges just give row and column phases. Pairing two such seeds gives at least 15 local real parameters modulo all grouped local unitaries at $(6,4)$. This is a lower bound through the specified product point.

More generally, for fixed $N\ge4$ any candidate with finite nontrivial moduli must have local dimension indecomposable in the set of dimensions admitting $N$-party AME states. The statement is stronger than nonisolation of one specially engineered seed, and weaker than a classification of the indecomposable cases. Isolated points elsewhere at the same dimension are compatible with this conclusion.
