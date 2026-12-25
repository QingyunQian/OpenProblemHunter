# A missing transition acquires a negative rate

Take $`\hbar=1`$, levels $`0,\ldots,4`$, $`E_{ij}=|i\rangle\langle j|`$, $`J_{ab}=E_{ba}-E_{ab}`$. Set $`M=J_{12}`$, $`N=J_{03}`$, and use

```math
H(\theta)=i(-M\sin\theta+N\cos\theta),\qquad L=E_{10},\quad R=E_{41}+E_{42}.
```

The fixed dissipator is the sum of the two ordinary Lindblad dissipators with jump term $`L\rho L^\dagger`$ or $`R\rho R^\dagger`$ and anticommutator coefficient $`-1/2`$. There is no normalization factor on $`R`$.

Put $`h=1/\omega`$. The closed micromotion is exactly $`U=\exp(h(M\cos\theta+N\sin\theta))`$ since the rotations commute, with closed effective Hamiltonian zero and log of mean zero. In this frame the generator $`G`$ uses the conjugated jumps $`U^\dagger L U,U^\dagger R U`$. Write

```math
G=G_0+hG_1+h^2G_2+h^3G_3+\cdots,\qquad G_1=A\cos\theta+B\sin\theta.
```

Here $`A,B`$ are derivatives under the respective rotations. Odd coefficients have zero mean by shifting by $`\pi`$.

## Fixing the second gauge

The periodic factor and effective generator are analytic near $`h=0`$. Indeed the one-cycle fundamental matrix of $`V'=hGV`$ starts at identity and has analytic logarithm. Divide this log by $`2\pi h`$ with removable singularity, obtaining a first Floquet choice with periodic factor $`P_0`$ starting at identity. Solve $`\langle\log(P_0 e^Z)\rangle=0`$ for constant $`Z`$ by the analytic implicit function theorem, whose derivative in $`Z`$ at zero is identity. Conjugate the effective generator accordingly. Brackets $`\langle\cdot\rangle`$ denote period average.

Expand $`P'=h(GP-PK)`$ with $`P=I+\sum h^j P_j`$ and $`K=\sum h^j K_j`$. Successive periodicity and mean-log conditions give

```math
K_0=G_0,\quad P_1=0,\quad K_1=0,\quad P_2=A\sin\theta-B\cos\theta,\quad \langle P_3\rangle=0.
```

In particular $`P_2'=G_1`$. Averaging the next two equations gives $`K_2=\langle G_2\rangle`$ and

```math
K_3=\langle G_3+G_1P_2+[G_0,P_3]\rangle=(BA-AB)/2.
```

The order-four constant of $`P`$ does not enter. This calculation uses the requested mean-log gauge throughout.

## Testing positivity

Take $`\rho=|v\rangle\langle v|`$ with $`v=(|0\rangle-|3\rangle)/\sqrt2`$. Every instantaneous generator has zero $`44`$ entry on this input since jumps only go from the first layer to the middle and from the middle to the last. Thus every direct average contributes zero.

In $`B\rho`$ the middle block is $`E_{11}`$, since the derivative of $`|\langle0|e^{tN}v\rangle|^2`$ is 1 at zero. The other terms stay in the input block. The derivative of the rate from level 1 into level 4 under the $`M`$ rotation is the derivative of $`(\cos t+\sin t)^2`$, hence 2. So $`(AB\rho)_{44}=2`$. By contrast $`B`$ has no output in level 4 for any input since $`R`$ is unchanged by $`N`$, so $`(BA\rho)_{44}=0`$.

Consequently $`(K\rho)_{44}=-h^3+O(h^4)<0`$ for sufficiently small positive $`h`$. A positive semigroup starting at this state would require a nonnegative right derivative of its initially zero level-4 probability. The obstruction already occurs before any phase-dependent similarity transformation.

## Continuous parameter extension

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

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver


## Revision of 25 December 2026

The new calculation gives a family of negative third-order rates and isolates the drive orientation. It also tests when the leading coefficient vanishes.

See the [supplement](revision.md) and [session excerpts with UTC anchors](trace/session.md). Run `python3 -IB revision_check.py` in this directory and compare with [revision_output.txt](revision_output.txt). The additional tests cover explicit cases.
