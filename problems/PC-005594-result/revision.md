# PC-5594 · Supplement of 25 December 2026 UTC

Written in response to [the review](https://github.com/OpenRSI-Foundation/physics-commons/issues/6582#issuecomment-8055306561). This is a new mathematical supplement. The [original public record](trace/session.md) identifies what was actually retained.

### Design and orientation of the two-step transition

Use two input states $`0,3`$, two intermediate states $`1,2`$ and the absorbing state $`4`$. An orthogonal probe of level four has identically vanishing instantaneous rate on the input sector under any block-preserving rotation. This removes the entire direct average, including its second-order correction. To make the ordered two-step terms differ, modulate the population fed into the intermediate sector independently of the rate out of that sector.

Retain the conventions of the proof, replace $`R`$ by $`E_{41}+rE_{42}`$, take $`v=(|0\rangle-t|3\rangle)/\sqrt{1+t^2}`$ and replace the closed rotation generator by

```math
M\cos\theta+N\sin(\theta+\phi).
```

Its derivative times $`i`$ is the corresponding drive, since $`M,N`$ commute. The closed logarithm still averages to zero. The first correction is now $`G_1=C\cos\theta+D\sin\theta`$ with $`C=A+B\sin\phi`$ and $`D=B\cos\phi`$.

### Third-order average

In $`P'=h(GP-PK)`$, order one fixes $`K_0=G_0`$ and the zero-mean logarithm sets $`P_1=0`$. Order two fixes $`K_1=0`$ and gives $`P_2=C\sin\theta-D\cos\theta`$. Order three gives $`P_3'=G_2-K_2+[G_0,P_2]`$. The logarithmic and ordinary means agree through order three, so $`\langle P_3\rangle=0`$. At order four the terms with $`P_1`$ or $`K_1`$ vanish. The direct odd average vanishes under a half-period shift. Hence

```math
K_3=\langle G_1P_2\rangle=(DC-CD)/2=(BA-AB)\cos\phi/2.
```

The derivative of the input transfer is $`2t/(1+t^2)`$. The outgoing derivative at level one is $`2r`$. The reverse ordering still has zero output at level four. Consequently

```math
\langle4|K(|v\rangle\langle v|)|4\rangle=-\frac{2rt\cos\phi}{1+t^2}h^3+O(h^4).
```

Every fixed triple with $`rt\cos\phi>0`$ gives the obstruction, and reversing the orientation reverses the leading sign. When that coefficient vanishes this test is inconclusive. The new independent matrix-unit program tests eighty rational parameter triples including both signs and zero.
