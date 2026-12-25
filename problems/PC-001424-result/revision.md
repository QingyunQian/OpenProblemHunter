# PC-1424 · Supplement of 25 December 2026 UTC

Written in response to [the review](https://github.com/OpenRSI-Foundation/physics-commons/issues/6748#issuecomment-8055313307). This is a new mathematical supplement. The [original public record](trace/session.md) identifies what was actually retained.

### From a supporting face to the equality cases

The rank computation establishes codimension one, but cannot control protocols tying the benchmark. At the face center reference dephasing is exact. A zero total witness value is a sum of nonnegative terms, one for each reference word. Each nonzero slice has positive probability by full rank. Thus equality must hold **separately** in every nonzero slice. Postselecting a sequence of Pauli outcomes yields slices related by product Paulis. The strict-interior code theorem cited in the main proof forces a nonconstant tying slice to pass a single input. The Bell-paired leg in the normalized slice fixes its index across all slices.

All components of the passed Bloch vector have equal nonzero magnitude. For a tie each must be positive. Switching the passed reference bit would change the sign of all three, while the available relative Pauli rotations change zero or two signs. Thus the bit is fixed. A relative Pauli fixing all three components is scalar. Absorbing the remaining phases into the other tensor factor gives an exact factorization of the unsliced tensor, so even off-diagonal reference perturbations cannot exploit these ties.

### A larger explicit neighborhood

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
