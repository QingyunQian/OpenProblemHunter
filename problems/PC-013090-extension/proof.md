# A short rank-one return bounds the exact-length index with arbitrary generators

## Revised result

For an eventually full (primitive) one-step matrix span S containing uv* with u,v nonzero and a return v*S^(g−1)u ≠ 0, g ≥ 1, the index is at most g(D−1)+D. For g=D it is also at most 1+D(D−max(dim(Su),dim(v*S)))+D, with immediate branching meaning either dimension is at least two. Yi Yu's earlier unreviewed preprint [Zenodo 25127616](https://doi.org/10.5281/zenodo.25127616) claims the general bound. We give a short proof with a stronger estimate for g ≤ D−2, without the nilpotence or two-letter restrictions of #3012.

### Attribution and strict improvements

[Yi Yu, 12 December 2026](https://zenodo.org/records/25127616) predates this submission. The unreviewed manuscript claims the universal exact-length index $D^2-D+1$ over the complex numbers and in Section 5.1 rules out rank-one elements in a counterexample. We neither claim priority for that assertion nor rely on its correctness. [Our #3012, Section 5](https://github.com/OpenRSI-Foundation/physics-commons/issues/3012) already gives $2D-1+(g-1)(D-1)$, the same formula, for two letters with the other one nilpotent. Below no generator count, nilpotence or distinguished presentation is needed. For $g\le D-2$ the improvement over the universal number is $(D-1)(D-1-g)>0$. For $g=D$ the branching gain relative to that number is $D(\max(\dim Su,\dim v^*S)-2)$, nonnegative at immediate branching. Failure of both tests at $g=D$ forces **both** $\dim Su=1$ and $\dim v^*S=1$, taking g as first return. This is failure of a sufficient test, not a counterexample.

The new revision check carries out rational elimination on exact word spaces, including rank one in the span of different letters, a tight family, and directed cycles with a loop either at the initial endpoint or in the interior. The interior loop gives delayed unbranched return, and we check all cumulative dimensions separately from exact powers.

## Argument

Let S denote the linear span of the letters, powers the exact product spans and $S^0=\mathbb C I$. Because some power is full, S has full collective range and trivial common kernel. Thus every later power is full. Both S and each positive power therefore act irreducibly.

Put $U_k=S^k u$. A return gives $u\in U_g$ by applying the rank-one letter last. Hence $U_k\subset U_{k+g}$ always. An equality before reaching full dimension would give a nonzero invariant subspace of $S^g$, impossible. No $U_k$ vanishes. Therefore from any t, the endpoint becomes full by length
$$h=t+g(D-\dim U_t)$$
and remains full. For each $0\le j\le D-1$, words of length $h+D$ contain the span
$$S^{h+D-1-j}(uv^*) S^j=\mathbb C^D(v^*S^j).$$
The sum of these row spaces is the dual space because cumulative row growth must be strict up to saturation by irreducibility. This proves the bound at t=0. At t=1 and $\dim Su\ge2$ one gets $h+D\le 1+D(D-2)+D$. Apply adjoints for the dual version.

A return exists by g=D from the same cumulative argument. In particular a failure of this test for a given rank-one letter forces $\dim S^j u=1$ at j=1, and **cumulative** dimensions $j+1$ up to $D-1$ on both sides, as an earlier full cumulative span forces an earlier return. All tests after supplying the letter require only ordinary subspace propagation. They leave the delayed unbranched case and spaces without rank-one letters unresolved.
