# A missing transition acquires a negative rate

Take $`\hbar=1`, levels $`0,\ldots,4`, $`E_{ij}=|i\rangle\langle j|`, $`J_{ab}=E_{ba}-E_{ab}`. Set $`M=J_{12}`, $`N=J_{03}`, and use

```math
H(\theta)=i(-M\sin\theta+N\cos\theta),\qquad L=E_{10},\quad R=E_{41}+E_{42}.
```

The fixed dissipator is the sum of the two ordinary Lindblad dissipators with jump term $`L\rho L^\dagger` or $`R\rho R^\dagger` and anticommutator coefficient $`-1/2`. There is no normalization factor on $`R`.

Put $`h=1/\omega`. The closed micromotion is exactly $`U=\exp(h(M\cos\theta+N\sin\theta))` since the rotations commute, with closed effective Hamiltonian zero and log of mean zero. In this frame the generator $`G` uses the conjugated jumps $`U^\dagger L U,U^\dagger R U`. Write

```math
G=G_0+hG_1+h^2G_2+h^3G_3+\cdots,\qquad G_1=A\cos\theta+B\sin\theta.
```

Here $`A,B` are derivatives under the respective rotations. Odd coefficients have zero mean by shifting by $`\pi`.

## Fixing the second gauge

The periodic factor and effective generator are analytic near $`h=0`. Indeed the one-cycle fundamental matrix of $`V'=hGV` starts at identity and has analytic logarithm. Divide this log by $`2\pi h` with removable singularity, obtaining a first Floquet choice with periodic factor $`P_0` starting at identity. Solve $`\langle\log(P_0 e^Z)\rangle=0` for constant $`Z` by the analytic implicit function theorem, whose derivative in $`Z` at zero is identity. Conjugate the effective generator accordingly. Brackets $`\langle\cdot\rangle` denote period average.

Expand $`P'=h(GP-PK)` with $`P=I+\sum h^j P_j` and $`K=\sum h^j K_j`. Successive periodicity and mean-log conditions give

```math
K_0=G_0,\quad P_1=0,\quad K_1=0,\quad P_2=A\sin\theta-B\cos\theta,\quad \langle P_3\rangle=0.
```

In particular $`P_2'=G_1`. Averaging the next two equations gives $`K_2=\langle G_2\rangle` and

```math
K_3=\langle G_3+G_1P_2+[G_0,P_3]\rangle=(BA-AB)/2.
```

The order-four constant of $`P` does not enter. This calculation uses the requested mean-log gauge throughout.

## Testing positivity

Take $`\rho=|v\rangle\langle v|` with $`v=(|0\rangle-|3\rangle)/\sqrt2`. Every instantaneous generator has zero $`44` entry on this input since jumps only go from the first layer to the middle and from the middle to the last. Thus every direct average contributes zero.

In $`B\rho` the middle block is $`E_{11}`, since the derivative of $`|\langle0|e^{tN}v\rangle|^2` is 1 at zero. The other terms stay in the input block. The derivative of the rate from level 1 into level 4 under the $`M` rotation is the derivative of $`(\cos t+\sin t)^2`, hence 2. So $`(AB\rho)_{44}=2`. By contrast $`B` has no output in level 4 for any input since $`R` is unchanged by $`N`, so $`(BA\rho)_{44}=0`.

Consequently $`(K\rho)_{44}=-h^3+O(h^4)<0` for sufficiently small positive $`h`. A positive semigroup starting at this state would require a nonnegative right derivative of its initially zero level-4 probability. The obstruction already occurs before any phase-dependent similarity transformation.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
