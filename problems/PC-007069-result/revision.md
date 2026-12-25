# PC-7069 · Supplement of 25 December 2026 UTC

Written in response to [the review](https://github.com/OpenRSI-Foundation/physics-commons/issues/6557#issuecomment-8055300992). This is a new mathematical supplement. The [original public record](trace/session.md) identifies what was actually retained.

### Separating a vector generator from a rotation

A first derivative at a forbidden product outcome leaves rotations and the time-space mixing letter $`B`$. An all-$`B`$ word is removed by normalization, but a word with a rotation elsewhere can still contribute. At a slot with only mixing letters, average the second derivative at an antipodal outcome. Each term carries a positive local diagonal weight $`1-1/m`$. Keeping the sign bias at the other sites as a variable distinguishes words by the number of other rotation factors. Their lowest nonvanishing power has one sign, whereas the zero-bias average is zero and every sign pattern is nonnegative. This is why it suffices to exclude the mixing copy at one slot.

### The corrected one-slot argument

Assume the first site has no $`B`$ letter in any generator. The time row on that site kills $`A`$ and retains only the identity. Consequently the **second** marginal evolves autonomously by a rotation $`R_t`$. The time row at the second site need not kill $`B`$, so the analogous assertion for the first site requires proof.

Fix a first-site input $`a`$ and a time. Write the first output marginal on product inputs as $`f_a(b)=d_a+L_ab`$, suppressing the trace coordinate. It is affine in the second input. The correlation matrix $`C_a(b)`$ is also affine in $`b`$. For unit $`b`$ the second marginal is pure. The pure-marginal lemma gives

```math
C_a(b)=f_a(b)(R_tb)^T.
```

Average at $`b`$ and $`-b`$. Then

```math
C_a(0)=(L_ab)(R_tb)^T\quad\text{for every unit }b.
```

Every row of the fixed left side is parallel to each of two orthogonal directions $`R_tb_1,R_tb_2`$. It is zero. Hence $`L_ab=0`$ on the sphere and $`L_a=0`$. This proves independence of the first marginal from the other input. Affinity now extends $`C_a(b)=d_a(R_tb)^T`$ from the sphere to the whole ball. This proof works for every $`a`$, including mixed inputs.

The affine map $`a\mapsto d_a`$ takes the ball onto itself since the inverse flow has the same product form. It fixes the center by uniqueness of the center of symmetry and thus is orthogonal, with positive determinant along the continuous flow. Products span the tensor space. Exponentials generate the connected group, and the same argument applies with the sites exchanged.

### Why the remaining pair is exceptional

Both dimensions three and seven admit skew maps built from a vector cross product. They can mix with boosts under local conjugation. Fixing the three-dimensional input direction in a bracket makes all mixed terms vanish and exposes a symmetric first-site square outside the tangent space. Cancellation would require proportional seven-dimensional brackets. Testing on the extra Cayley unit separates them because ordinary plane rotation vanishes there whereas the cross-product bracket has norm two. The original check tests these brackets. The added test checks the independence argument on antipodal axes and exhibits the obstruction to nonzero $`L_a`$.
