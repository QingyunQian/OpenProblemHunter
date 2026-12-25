# An explicit open wedge of finite-query bound magic for unital qubit channels

Prove exact equality between adaptive n-use and single-use fidelity on a relatively open set beyond a Clifford facet for every finite n.

Use the facet where the last Bloch column sums to one. About its barycenter, normalized Choi trace-norm radius $`1/[(1+\sqrt3)n6^n]`$ suffices on the exterior side. The key is that every stabilizer branch tying the face either prepares a fixed stabilizer or factors through a single channel use even after transverse perturbations.

## The face

Let $`R`$ be the Bloch matrix and $`s(R)=\sum_i R_{i3}`$. Proper signed permutations give $`s\le1`$. Twelve saturate, with mean $`R_0`$ having last column $`(1,1,1)/3`$ and other columns zero. They span an affine space of dimension eight (exact integer rank check supplied). The full dimension is nine, hence this is a facet and the mean is relatively interior. The normalized Choi state, reference first, is

```math
J_0=\tfrac12\sum_{b=0,1}|b\rangle\langle b|\otimes\rho_b,\qquad \rho_b=\tfrac12[I+(-1)^b(X+Y+Z)/3].
```

It is full rank. Thus arbitrarily small perturbations increasing $`s`$ are available among unital channels. Feeding the positive Z eigenstate already beats the stabilizer benchmark there.

## Reduction without assuming teleportation covariance

For each channel call use a fresh normalized Choi pair and condition the Bell contraction on the identity outcome. This simulates the call up to constant success probability even on entangled inputs. Refine all measurement records, purifications of stabilizer randomness by classical branching, and any discarded outputs by Z measurements. Fidelity of a mixture cannot exceed the best refined branch. For $`l\le n`$ uses each nonzero refined branch is thus a map

```math
J^{\otimes l}\longmapsto K J^{\otimes l} K^\dagger
```

followed by normalization. The vector of K, normalized to unit Euclidean norm, is a pure stabilizer tensor on $`2l+1`$ qubits. This follows by feeding halves of Bell pairs through the fixed Clifford and postselected Pauli circuit. We may bound all such tensors, including ones outside the original adaptive protocol.

Use $`W=I-X-Y-Z`$. The condition for beating the benchmark is strictly negative unnormalized W expectation. At $`J_0`$ all branches have nonnegative expectation. We classify the zero cases.

## Rigidity of a tying branch

Fixing all reference bits to a word b gives a map $`K_b`$ from the l output legs to the final qubit. Nonzero slices have pure stabilizer vectors after normalization. They differ only by product Paulis and scalars. Indeed in a Pauli measurement on a pure stabilizer state a random result can be reversed by an anticommuting stabilizer; inductively transport the remaining measurement outcomes by the accumulated Pauli. In particular the final output is either always a pure stabilizer factor, or always maximally mixed in the normalized slice vector. These alternatives follow by the one-qubit stabilizer marginal rule.

If the original unsliced tensor has a pure final factor there is nothing to prove. If each slice has one, all such output states are Pauli translates of the same eigenstate. Only its positive-axis choice ties W. All nonzero slices must tie because the conditional inputs are full rank stabilizer mixtures. Thus they have identical output ray and K itself has this fixed factor.

Otherwise each $`K_b`$ is proportional to a rank-two stabilizer-code decoder. Tracing the final leg of the vector gives the normalized rank-two code projector on the input legs up to transpose. The Bell correlations with the final leg specify logical Paulis and hence a Clifford decoding. Each $`\rho_{b_j}`$ is a Clifford rotation of the same positive face-center state (a signed odd permutation with all signs negative takes the positive vector to its opposite). Absorb these rotations into the decoder. By the strict-interior result of Campbell and Browne for copies of a state in an open octahedron face, a nontrivial code projection would have output strictly inside the octahedron, contradicting equality. Therefore each slice passes one input through a Clifford and contracts the others against a stabilizer bra. For $`l=1`$ this is automatic.

Product Pauli equivalence fixes the passed leg j for every nonzero slice, since the final leg forms a Bell pair with precisely that leg. The passed Cliffords differ by Paulis up to phase, since a Pauli before a Clifford can be moved after it. On a tying slice the output Bloch vector must be $`(1,1,1)/3`$, the only signed permutation of either input vector tying this face. Flipping $`b_j`$ negates all three coordinates and no Pauli can undo that. Thus $`b_j`$ is constant on the nonzero slices. Moreover no nonidentity Pauli fixes the positive vector, so the passed Clifford itself is common up to phase. Collecting the slices gives

```math
K=(\langle b_j|\otimes U)_j\otimes L_{\rm rest}
```

up to reordering, where the first factor contracts the reference and applies U to the output. For **any** perturbed product of Choi states this branch, when successful, is exactly one use with a computational-basis input and Clifford readout.

## A uniform radius

Use a normalized vectorization of $`K`$. At the center

```math
J_0=\frac{I\otimes I}{4}+\frac{Z\otimes(X+Y+Z)}{12}.
```

The branch witness is the expectation of $`W\otimes(J_0^T)^{\otimes l}`$ in that pure stabilizer vector, up to a fixed tensor permutation. Every Hermitian Pauli string has expectation $`0`$ or $`\pm1`$ in it. The witness therefore lies in $`12^{-l}\mathbb Z`$. Every nontie is at least $`12^{-l}`$.

Let $`\delta=\|J-J_0\|_1`$. Since the difference is traceless Hermitian its operator norm is at most $`\delta/2`$. In the proposed open ball

```math
\delta<\frac{1}{(1+\sqrt3)n6^n}
```

we have $`\|J\|_\infty\le(1+1/\sqrt3)/4+\delta/2<1/2`$. Telescoping the tensor product in operator norm bounds the witness change by

```math
(1+\sqrt3)l\,2^{-l}\delta <12^{-l} \qquad (1\le l\le n).
```

This preserves every strict sign. The tying classifications hold for the entire product input manifold. Thus on the exterior side of the facet the enlarged open ball works for all the adaptive branches in the question. Its radius is $`4^n`$ times the previously stated sufficient radius. No optimality of the radius is claimed.

## Context and sources

Campbell and Browne (0908.0836, especially the strict-interior argument after Lemma 2, and 0908.0838) supply the state-reduction theorem. I use it on conditional slices of a Choi contraction. The flag rigidity argument and uniform unnormalized gap extend the state statement to an open channel neighborhood, not merely a measure-and-prepare line.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1424) · [arXiv 0908.0836](https://arxiv.org/abs/0908.0836) · [arXiv 0908.0838](https://arxiv.org/abs/0908.0838)


## Revision of 25 December 2026

The supplement derives the rigidity of tying branches and increases the guaranteed normalized Choi trace-norm radius by a factor of $`4^n`$.

See the [supplement](revision.md) and [session excerpts with UTC anchors](trace/session.md). Run `python3 -IB revision_check.py` in this directory and compare with [revision_output.txt](revision_output.txt). The additional tests cover explicit cases.
