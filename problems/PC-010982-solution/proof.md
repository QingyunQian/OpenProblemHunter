# Siblings on cycles suffice

Let each vertex $`i`$ output a label $`t_i`$ in its children together with a null symbol. Give vertex $`k`$ a bit

```math
a_k(t)=\prod_{i\in{\rm Pa}(k)} [t_i=k].
```

The empty product is one. These are exactly the parameters of Definition 5 in Tselentis and Baumeler. We prove their conjecture. We use their necessity result (Theorem 5) only for the final characterization.

## A cancellation at fixed output strings

For arbitrary local stochastic interventions write $`p_k(t_k\mid a)`$ for the law of the outgoing label at input bit $`a`$. We must show

```math
Z=\sum_t\prod_k p_k(t_k\mid a_k(t))=1 .
```

This sum counts fixed points when the interventions are deterministic. Importantly no party's output is assumed to be freely fixable independently of the interventions.

Write $`b_k(t_k)=p_k(t_k\mid0)`$ and $`d_k(t_k)=p_k(t_k\mid1)-b_k(t_k)`$. Thus $`\sum b_k=1`$ and $`\sum d_k=0`$ over its output alphabet. At **each fixed string** expand the product of $`b_k+a_k d_k`$. A subset $`S`$ contributes

```math
Z_S=\sum_t \left(\prod_{k\in S}a_k(t)\right)
\left(\prod_{k\in S}d_k(t_k)\right)
\left(\prod_{k\notin S}b_k(t_k)\right).
```

The empty subset contributes one. For every nonempty subset there are two cases.

* If $`S`$ contains siblings $`i,j`$, a common parent $`p`$ would need both $`t_p=i`$ and $`t_p=j`$. So the first product is zero pointwise. This includes a common parent in $`S`$.
* Otherwise the subgraph induced on $`S`$ is acyclic. Any directed cycle in it would be a cycle in the original graph, whose required two siblings would both belong to $`S`$, even if their common parent were outside. Take a sink $`s`$ of this finite induced graph. No factor $`a_k`$ for $`k\in S`$ uses $`t_s`$. The only remaining factor depending on $`t_s`$ is $`d_s(t_s)`$, of sum zero.

Hence $`Z_S=0`$ for every nonempty $`S`$. This proves consistency, and exactly one simultaneous fixed point for every tuple of deterministic interventions. In particular no induction that removes a vertex while trying to preserve the sibling condition is needed. Chords impose no restriction on the argument.

## Quantum model and faithfulness

Give the outgoing systems the orthonormal label bases and each incoming system the computational bit basis. The conditional Choi operator for $`k`$ is

```math
R_k=\sum_{t_{{\rm Pa}(k)}} |t_{{\rm Pa}(k)}\rangle\langle t_{{\rm Pa}(k)}|
 \otimes |a_k(t)\rangle\langle a_k(t)| .
```

Each operator is positive with trace over the child input equal to identity on its parents' outputs. Extend by identities. All commute. Their product has exactly the diagonal entries $`\prod_k[i_k=a_k(t)]`$ in the joint incoming and outgoing basis. Thus contraction with any collection of local CPTP Choi matrices reduces to $`Z`$, using their nonnegative diagonals with unit output sums. Transposes in the link convention do not change this conclusion. Instrument probabilities are positive by positivity of the product and normalized by the same argument upon summation.

For clarity, even with ancillary inputs the same expansion works at operator level. Tracing each outgoing ancilla and retaining the classical label defines a POVM on the incoming ancilla for each bit. Replace $`b_k,d_k`$ by the corresponding effects and differences, and products on different ancillary spaces by tensor products. The sums are identity and zero. The total tester is therefore identity, including on entangled ancillary inputs.

For every parent edge $`i\to k`$, send label $`k`$ from all other parents and switch $`i`$ between $`k`$ and null. The child input flips deterministically. This witnesses signalling in the conditional channel on every prescribed edge. No extra parent is used. Together with the known necessity theorem this gives precisely the admissible graphs. If self-loops are allowed as one-vertex cycles, they fail the stated condition automatically.

## Two further checks on the mechanism

For the proposed parameters one can see failure on any cycle with no siblings directly. Each vertex of the graph has at most one child on this cycle. The cycle vertices each have exactly their successor there. Freeze outside outputs to their cycle child if present and null otherwise. Let a cycle vertex send its successor on input one and null on zero. Both all-zero and all-one cycle inputs give fixed points, with the other inputs then determined. This converse concerns these particular parameters. Necessity for arbitrary models uses the cited theorem.

The sufficiency argument also works if the incoming bit preparations are replaced independently at each vertex by any two distinct fixed density operators. In the diagonal parent control basis the normalization still uses the two stochastic output laws obtained by feeding those states to the intervention. Distinctness preserves faithfulness. This supplies a continuous family with nonorthogonal preparations.

## Independent finite check

For two distinct possible outgoing strings $`t,t'`$ to be simultaneous fixed points, at every position where they differ the incoming bits must differ. This is also sufficient, since the required local functions can then be completed arbitrarily. The script searches for these pairs and compares with direct enumeration of simple directed cycles on all loopless labeled graphs through four vertices. Absence of such pairs implies existence as well. Under uniformly random independent local truth tables the expected fixed point count is one, by summing the constant probability $`1/\prod_k |O_k|`$ over all strings.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
