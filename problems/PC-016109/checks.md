# Verification notes

1. **No advice for the evaluator.** At locality at most $s$ it returns the normalized trace. At larger locality $n\le100k$ permits the deterministic Toeplitz search in the allowed time. The matrix is advice only on the lower-bound side.
2. **No need for a clean preparation.** The promised projection probability equals overlap of the reduced state with the desired pure state. Decoding, discarding and measuring cannot increase its trace distance from the ideal one.
3. **Address bias.** Near-perfect total variation does not give a guarantee at one Boolean address. It bounds the bad fraction in the much larger field domain. A fixed list of good directions works for all inputs by a union bound. The list is not resampled conditional on postselection.
4. **Zero-mass locations.** The added uniform component gives every conditioning event a floor even on bad lines. On a good address the lower bound for the correct conditional probability simplifies to $180/211$, above $4/5$.
5. **Field size.** There are at least $m+1$ nonzero interpolation parameters. Distinct parameters suffice even for a zero direction, where the restricted polynomial is constant.
6. **Size.** The physical length is $4(m+1)r$, the matrix needs $O(n^2)$ advice bits and all postselection copies together have polynomial size. Postselection is exponentially rare at worst in a polynomial of the original length.
