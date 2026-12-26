# A forbidden-pattern test for routed unitaries, including a crown-free obstruction

Here a four-crown means the four-by-four all-ones relation with a perfect matching removed. The problem bibliography mentions a reported four-site obstruction. I give an explicit test that also works on a seven-site relation containing no induced four-crown.

## Graph test

Restrict to an induced square subrelation (other boundary dimensions can be one). Suppose an invertible matrix $M$ over a prime field has both $M$ and $M^{-T}$ supported in this relation, with rows indexed by outputs. Suppose there is a column $i$ with the following properties.

* The allowed neighborhood $N$ of $i$ contains at least two outputs. Both columns $M_i,(M^{-T})_i$ are nonzero at **every** position of $N$.
* No other active input has an allowed neighborhood containing $N$.

Then the relation fails universal representability by routed unitaries. The transpose version also holds by reversing the unitary routed circuit.

## Why a split must leave a local observable

Use the usual unitary routed semantics, with practical unitaries onto the accessible output direct sum, as in [Routed Quantum Circuits](https://arxiv.org/abs/2011.08120), Secs. 3–4. The following detail distinguishes the test from a wire dimension count in ordinary unitary circuits.

Take the cut just after **all** gates with no active input ancestor other than possibly $i$, inserting identity boundary wires if needed. This is a down-set. Include $i$ itself and leave other active boundary inputs outside. Each wire leaving the cut either ends at an output or reaches a first gate with some other active input ancestor. A wire carrying information from $i$ can therefore reach only a proper subset of $N$: for a gate meeting another input this follows from intersection of neighborhoods. Ancestor-free resources in this down-set have only one-dimensional accessible output from a one-dimensional input and cannot prepare auxiliary entangled pairs.

The down-set, a subcircuit of a well-composed unitary routed diagram, acts on the single nontrivial input as a unitary onto its accessible wire space. In elementary terms this space is a direct sum, over allowed boundary label tuples, of tensor products of the corresponding wire sectors. This uses unitary routing in both directions: each elementary map is onto the allowed target sectors, and the compatibility of the routes under sequential and parallel composition preserves this property. Equivalently use the canonical concept shape of [the lattice formulation](https://arxiv.org/abs/2508.11762), discussion after Theorem 4.9 in the concluding section, where the input with no containing neighbor splits at its singleton concept. This step would fail for an arbitrary isometric encoder into a strict subspace of a tensor product.

There is a non-scalar single-wire sector-preserving observable on this cut. If two accessible tuples differ, project onto one value of a wire label that differs. Otherwise one of the tensor factors of the unique tuple must have dimension greater than one, and one can use a projection inside that sector. Either operator preserves the accessible subspace. Pull it back through the down-set to obtain a non-scalar operator on $i$. Push it forward through the remaining circuit and it is supported only on the outputs reachable from that wire. More explicitly an insertion $K$ may be moved through the next practical unitary $V$ as $VKV^\dagger$ on its output legs. The identity $V K=V K V^\dagger V$ holds on the incoming reachable subspace, since the insertion maps the cut space into itself and hence maps every propagated valid vector into another valid vector. Gates disjoint from the insertion can be skipped. At the full output the global unitary is surjective. This proves that some non-scalar input observable must have proper output support in $N$.

## A unitary defeating that requirement

Give each active boundary wire dimension equal to the field order. Implement $|x\rangle\mapsto|Mx\rangle$. A one-site Weyl monomial $X_i^u Z_i^v$ is carried to the shift with vector $u M_i$ times the clock with vector $v(M^{-T})_i$. This shows both compatibility with the relation (equivalently use the inverse on output observables) and that every nonidentity monomial on $i$ acts nontrivially at every output in $N$. Distinct monomials remain orthogonal. Partial trace over **any one** such output annihilates the whole traceless input algebra after transport. No non-scalar element can have the support required by the split. This is the contradiction.

## Two forbidden induced relations

1. On four bits take $M=J-I$ over the binary field with $J$ all ones. Then $M^2=I$, so the four-crown fails. All three nonidentity Pauli directions spread to all three neighbors of the chosen input.
2. On seven trits take the circulant whose columns are shifts of
\[
 (-1,1,1,0,1,0,0)^T .
\]
Use its support as the relation. Integer autocorrelations at shifts 1, 2 and 3 are respectively $-1+1,-1+1,1-1$, and the others follow by reflection. The diagonal correlation is four. Hence $M^{-T}=M$ over the ternary field. The seven neighborhoods are distinct of size four, so the test applies.

For the second relation take the **unsigned** binary incidence matrix. Its rank over the binary field is three. Indeed multiplication by the support polynomial $1+x+x^2+x^4=(1+x)(1+x^2+x^3)$ modulo $x^7-1$ has rank $7-4$, since that polynomial divides $x^7-1$ in characteristic two. Every four-crown has binary rank four by the first example. No row and column selection can produce one here.

Thus even excluding the four-crown throughout a graph is insufficient. This is a graph-only necessary test with explicit witnesses, not a sufficiency characterization. Arbitrary local CPTP gates can use additional encoded subspaces. These examples are Clifford permutations and the obstruction concerns the routed-unitary requirement specifically.
