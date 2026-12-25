# PC-15929 · Supplement of 25 December 2026 UTC

Written in response to [the review](https://github.com/OpenRSI-Foundation/physics-commons/issues/6491#issuecomment-8055299934). This is a new mathematical supplement. The [original public record](trace/session.md) identifies what was actually retained.

### Why projection alone is insufficient

Start with two equal measure-and-prepare channels. Measure in the $`Z`$ basis and prepare the two states with Bloch vectors $`(\pm4/5,3/5,0)`$. On the line of all trace-one Hermitian outputs the required rule is the identity. Deleting the normal coordinate and then restoring the fixed offset sends $`(1,0,0)`$ to $`(1,3/5,0)`$ outside the ball. The prescribed image on the line does not justify using that extension.

### How to choose the missing coordinate

An affine map on the line must satisfy two different bounds inside and outside the unit ball. Lifting the norm squared to a linear objective on positive matrices replaces the squared radius by a scalar cost. The rank-one extremality argument in the proof makes its envelope concave. A line through the corner of the two bounds therefore suffices. In the example, letting the longitudinal coordinate grow forces slope $`\lambda=1`$. This explains why discarding the other coordinate loses the required norm control.

For a general slope the target is a scalar $`g(v)`$ with $`g(p)=1`$ and $`\delta g(v)^2\le 1-\lambda+\lambda |v|^2`$. Use

```math
z(v)=(\sqrt{1-\lambda},\sqrt{\lambda}v),\qquad \delta=|z(p)|^2.
```

For $`\delta>0`$ the projection coefficient onto $`z(p)`$ is $`g(v)=z(v)\cdot z(p)/\delta`$. The exact surplus before division by $`\delta`$ is

```math
\lambda(1-\lambda)|v-p|^2+\lambda^2(|p|^2 |v|^2-(p\cdot v)^2).
```

Both terms are nonnegative. At zero slope this is the constant rule. At unit slope and nonzero offset it keeps precisely the required normal component. At $`\delta=0`$ the matrix pencil forces zero target offset, so no division is needed. The revision program checks both endpoints and the non-collinear residual identity.
