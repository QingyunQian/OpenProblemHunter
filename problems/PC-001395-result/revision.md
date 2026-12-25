# PC-1395 · Supplement of 25 December 2026 UTC

Written in response to [the review](https://github.com/OpenRSI-Foundation/physics-commons/issues/6563#issuecomment-8055474207). This is a new mathematical supplement. The [original public record](trace/session.md) identifies what was actually retained.

### Why both copies have to remain

The action on imaginary octonions makes the boost $`B(u)`$ and the skew cross-product map $`A(u)`$ equivalent real representations. A projection onto the seven-dimensional isotypic component retains both. Projecting onto just one of them can take an element out of the gate algebra. Use one copy of the joint irreducible representation and keep its full vector of multiplicities $`c_S`$.

### Recovering a single coefficient from a block

Change the input at one active site $`i`$ in the bracket. At every other vector site, the mixed products vanish. For a choice of $`A`$ sites $`T`$ away from $`i`$, the surviving projector block has rank

```math
6^{|T|}2^{|J\setminus\{i\}|-|T|}.
```

For a changed adjoint site take all of $`J`$ as the unchanged set in this formula. The blocks exhaust the unchanged vector space by the binomial theorem. On each block, parity fixes the changed letter when that site is vector type. The surviving bracket has one coefficient $`(-1)^{|T|}c_S^2`$, times the corresponding local commutator and any unchanged adjoint squares. Thus there is no interference from another multiplicity.

The remaining slots of the bracket are symmetric and time-space block diagonal, whose intersection with the local tangent space is scalar. If there is an unchanged adjoint slot, evaluate on its time axis and then on its nonzero square support. The scalar would have to vanish on the first and be nonzero on the second for any surviving coefficient. If all sites are vector type, changing one block bit reverses the letter required at $`i`$. Compare the two commutators on a Cayley unit orthogonal to the quaternionic plane and on that plane. They cannot be scalar multiples. This excludes the entire multiplicity vector at all arities at least two.

The additional enumeration checks block ranks and parity through eleven active sites. The arity-independent assertion follows from the block argument.
