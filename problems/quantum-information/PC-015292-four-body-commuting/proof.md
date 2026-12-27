# When two-site overlaps force commuting four-qubit interactions to be Pauli checks

**PC-015292 · Partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A geometry-independent case

Consider a sum of pairwise commuting Hermitian terms of support size at most four on qubits, with the inverse-polynomial energy promise in the question. Always take actual supports, deleting identity factors and setting aside scalars. Call a used qubit classical if a nonscalar one-qubit Hermitian there commutes with all terms.

**Theorem.** Suppose

1. two distinct terms overlap in at most two qubits,
2. each pair of qubits occurs together in at most two terms, and
3. every used qubit occurs in at least five terms and none is classical.

Then a single choice of one-qubit bases makes **every term** a scalar plus a real multiple of one Pauli string. In particular the decision problem on this subclass belongs to NP. No projector, rank, factorization or embedding hypothesis is imposed. The NP conclusion survives adding arbitrary local perturbing terms whose union of supports has $O(\log n)$ qubits, even if these extra terms fail to commute.

A nonempty four-body example has qubits on the 32 edges of the four-dimensional cube. Use the 16 vertex stars and 24 square boundaries. Each edge meets two stars and three squares. Two adjacent edges belong to one star and one square. Two disjoint edges can share at most one square. The usual $X$ stars and $Z$ squares satisfy the assumptions. The theorem applies to *all* commuting assignments with these actual supports and no classical qubits, including independent energy scales and choices of local coordinates.

## Local axes

For terms $A,B$ intersecting in a set $S$, all Hermitian coefficient matrices of $A$ on $S$ commute with all those of $B$ there. Expand in Hermitian bases on the disjoint private factors and compare coefficients of the commutator. At an actual single-qubit intersection each side has a nonscalar coefficient. Commutation forces both coefficient spans to lie in $\operatorname{span}(I,Z)$ for a common traceless unit Pauli axis $Z=\mathbf z\cdot\boldsymbol\sigma$, unique up to sign.

At a given occurrence $v\in A$, at most three other terms containing $v$ meet $A$ also elsewhere, by condition 2. Thus there is a single-qubit intersection at $v$, and $A$ has an axis there. Applying this at every occurrence makes each term a real function of its own local axes, since the corresponding one-site dephasings fix the term individually. Different terms may use different axes at a site.

Fix $A$ throughout the next argument. At $v$ the incident terms cannot all use its axis, by nonclassicality. In fact at least two use different axes from $A$ at $v$. Otherwise a unique dissenter would have to meet all four or more others in a second site, impossible by the same count. Each dissenting term meets $A$ on exactly $\{v,w\}$, and their $w$ are distinct.

## The two possibilities on an overlap

Suppose $B$ disagrees with $A$ at $v$ on their overlap $\{v,w\}$. Use $Z,S$ for the axes of $A$ and $Z',S'$ for $B$ there. Disagreement means nonparallel, including identification of an axis with its negative.

* If $S,S'$ are parallel, orient them identically. Condition on each of the two eigenvalues at $w$. In each sector at least one term must be independent of $v$, since otherwise nonzero private coefficients times $[Z,Z']$ give a nonzero commutator. As both terms use $v$, each has dependence on $v$ in exactly one sector, and these sectors are opposite. Record a directed edge $v\to w$ on the sites of $A$. This says precisely that $A$ can depend on $v$ only for a specified value at $w$.
* If $S,S'$ disagree, both terms depend on the pair only through its parity in their respective bases, and the two axes are perpendicular at each site. Record an undirected edge $v{-}w$.

For the second claim expand $A$ on the overlap in $I,Z,S,ZS$, with private coefficients $a,b,c,d$ respectively. Use primed coefficients for $B$. Independence of $S,S'$ gives $b\otimes d'=d\otimes b'=0$ by taking the $[Z,Z']$ component on the first qubit and the traceless component on the second. Indeed the double-product commutator uses the **anticommutator** on the second qubit in this component and hence contributes only a scalar there. Exchanging the sites gives $c\otimes d'=d\otimes c'=0$. If $d=0$, actual support forces $b,c\ne0$ and hence $d'=0$, making $b\otimes b'[Z,Z']$ nonzero, impossible. Likewise $d'\ne0$. Thus all four single-site coefficients vanish. Finally
$$
[Z\otimes S,Z'\otimes S']
=(\mathbf s\cdot\mathbf s')[Z,Z']\otimes I+
(\mathbf z\cdot\mathbf z')I\otimes[S,S']
$$
forces both inner products to vanish. This also proves that $A$ is invariant under flipping the two eigenvalue signs at the ends of each undirected edge.

## Counting eliminates the directional cases

Every site of $A$ has at least two distinct neighbors counted by outgoing or undirected edges. By the pair multiplicity bound, between two sites there can be at most one edge of either sort.

No directed edge $v\to w$ can end at a vertex of an undirected edge $w{-}u$. Indeed $u\ne v$. Choose an assignment of the other sites for which changing $v$ changes the function $A$. Simultaneously flipping $w,u$ preserves both function values, giving dependence on $v$ in the forbidden sector at $w$.

Let $U$ be the set of sites incident to no undirected edge. If $U$ is nonempty, each of its vertices must have at least two outgoing edges inside $U$. This requires $2|U|\le\binom{|U|}2$, contradicting $|U|\le4$. So there are no directed edges at all. Each component of the remaining undirected graph has at least three vertices, hence the graph is connected. Pair flips on a connected graph generate the entire even-weight flip group, as can be seen by adding edges along paths. Therefore the function $A$ is constant on each of the two parity classes. It has the required form
$$
A=\alpha_A I+\beta_A\bigotimes_{v\in\operatorname{supp}A}Z_{A,v}.
$$

Repeating for each term shows that every pair of axes at a site is parallel or orthogonal. A single oriented orthonormal frame at each qubit sends all used directions to signed coordinate axes. Hence one product of one-qubit unitaries gives the claimed form for all terms simultaneously.

**Weaker criterion.** The same proof works when the degree hypothesis is replaced by two checks at each occurrence. The term has a one-dimensional span of traceless local coefficients there, and at least two other terms use nonparallel axes there relative to that term. In particular this includes ordinary four-valent square toric-code checks. These are tests of input matrices, with no knowledge of an eigenstate required.

## Certificates and logarithmically supported exceptions

For exact rational complex input, coefficient spaces are found by expanding the constant-size terms in the Pauli basis. Dimensions, parallelism and orthogonality are rational tests. Local frames come from normalization and cross products. With constant locality their coefficients can be computed to inverse-polynomial error in polynomial time. In particular exponentially small nonzero rational vectors can first be scaled by their largest component before normalization. The Pauli directions and signs are fixed by exact tests, so rounding only affects scalar coefficients. For the commuting Pauli sum, guess consistent joint eigenvalues for an independent generating set. Binary stabilizer elimination tracks phases of dependent terms and gives the corresponding energy. Every independent sign assignment is realized, since the product of independent sign projectors has positive trace. This gives an NP verification with total rounding error less than one quarter of the promise gap.

For the extension, distinguish the commuting core and perturbation in the input, or supply their partition as part of the certificate and verify the hypotheses. After the local basis changes use a Clifford $C$ taking the core Pauli strings to diagonal strings. Such a Clifford is obtained by stabilizer elimination, successively taking an independent generator to a single $Z$ and clearing that coordinate in the rest. For perturbations on a union $D$ of $s=O(\log n)$ qubits, every resulting Pauli string is a product, up to phase, of the $2s$ images under $C$ of $X_j,Z_j$ for $j\in D$. All their bit-flip masks thus lie in a binary subspace $M$ of dimension at most $2s$.

Every computational-basis coset $x+M$ spans an invariant subspace of the **entire** Hamiltonian. Guess $x$, form its matrix on at most $4^s$ basis vectors by Pauli action and estimate the lowest eigenvalue to within the promised precision. The matrices are polynomial size, the number of strings is polynomial and the error from approximating coefficients is bounded by the sum of absolute errors. The direct sum over cosets is exhaustive, proving the extension without a perturbative strength assumption.

The unrestricted four-local and general commuting Hamiltonian hardness questions remain open here. A reduction to the stated subclass proving QMA-hardness would imply $\mathrm{QMA}=\mathrm{NP}$.
