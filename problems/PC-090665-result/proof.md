# A spin-independent additive depletion bound and large-spin patch order on the triangular lattice

Bounds on the corner structure factor for the exact ground states. They separate the thermodynamic upper estimate from a lower estimate on growing but finite patches.

For every spin $`S\ge1/2`$ even the limsup of the maximal ground-state squared order parameter is at most $`S^2-10^{-7} S`$. On the other side, translation-averaged three-color patches of color-graph diameter $`o(\sqrt S)`$ have normalized squared order tending to one, uniformly in sufficiently large tori. The first estimate uses local transverse quantum fluctuations conditioned on the macroscopic color spins.

## Energy below the classical value

Use a nearest-neighbor matching leaving at most $`O(L)`$ sites uncovered (pair along rows). At each site choose its spin frame by rotating about the common $`y`$ axis to the appropriate 120-degree direction. On each pair take the normalized vector

```math
(|S,S\rangle+t|S-1,S-1\rangle)/\sqrt{1+t^2},\qquad t=1/8,
```

where the entries are local magnetic numbers. Unpaired spins point in the classical directions. The mean length on each paired site is $`S-u`$, $`u=t^2/(1+t^2)`$. An external bond between paired sites costs $`-(S-u)^2/2`$. On a matched bond the longitudinal cost is even lower by $`u(1-u)/2`$. The double-lowering coefficient is $`(\cos(2\pi/3)-1)/4=-3/8`$, giving transverse expectation $`-3St/(2(1+t^2))`$. Cross terms vanish by the magnetic numbers. Thus with three bonds per site

```math
\limsup E_L/L^2\le -3S^2/2+3Su-3St/(4(1+t^2))=-3S^2/2-3S/65.
```


## Joint limit with one triangle

Average any sequence of ground states over translations. This preserves the measured structure factor. For colors $`a=1,2,3`$ let $`M_a`$ be the mean spin over the sites of that color. Along a subsequence they have a joint classical law, and fixed local observables have conditional states given $`M_a=m_a`$. Indeed their components are uniformly bounded at fixed $`S`$, their commutators with each other and with fixed local observables vanish in norm, and one may take limits of all mixed word expectations. In the GNS representation the commutators vanish on the cyclic domain by these same norm bounds. The joint spectral theorem then gives the law and, by Radon–Nikodym for the finitely many matrix elements of each local algebra, the conditional states. The law has $`|m_a|\le S`$ by bounds on every directional component.

The conditional one-site means are exactly $`m_a`$: against any polynomial of the means, average the site over color-preserving translations, which fix all the $`M_a`$. The energy per site can be computed by taking the mean over the three translates by color of one up triangle and summing its three bonds, since up triangles partition bonds. Each conditional triangle therefore has the three prescribed single-site vectors in the corresponding order. Write $`d_a=S-|m_a|`$ and $`d=\mathbb E\sum_a d_a/3`$.

## Transverse covariance estimate

Align the local axes with these conditional means (arbitrarily for zero mean). For a site $`a`$ the squared state norms of $`S^+`$, $`S^-`$, and the centered longitudinal component are at most

```math
(2S+1)d_a,\quad (2S+1)(1+d_a),\quad 2S d_a
```

respectively, by the ladder formulas in the variable $`S-S^z`$. The same smaller bound for the centered longitudinal component holds for its adjoint. In each of the nine terms of a centered bond dot product expanded using these three operators per end, the coefficient has absolute value at most one since the complex polarization vectors have norm at most one. In state Cauchy–Schwarz at least one of the factors can always use the small bound: place a raising operator on the right or a lowering operator on the left, commuting distinct sites. The other factor uses the larger bound. More explicitly one can choose which endpoint gets the small bound separately for each ordered operator type, independently of the conditional state. Average also over both orientations of every bond, giving uniform endpoint colors. Cauchy–Schwarz then bounds the mean absolute correction per bond by $`9(2S+1)\sqrt{d(1+d)}\le36S\sqrt{d(1+d)}`$.

The sum of the three mean-vector products is at least $`-3S^2/2`$ by completing the square. Comparing the energy bounds gives $`108\sqrt{d(1+d)}\ge3/65`$, hence $`d>10^{-7}`$. The limiting structure factor with the normalization of the question is

```math
\mathbb E\left[{1\over3}\sum_a |m_a|^2-\left|{1\over3}\sum_a m_a\right|^2\right]
 \le S^2-Sd .
```

This argument applies to any subsequential limit, including maximizing choices.

## Lower bound before the thermodynamic order scale

Let $`T`$ denote the sum of spins on a triangle. The translation-averaged expectation of $`T^2`$ on either orientation equals $`3S(S+1)+2E_L/L^2\le3S`$ by the classical product trial. Across a shared edge the triangle difference is the difference of two same-color spins. Its squared state norm is at most $`12S`$. Connect these opposite vertices in the color graph. Any two sites within $`r`$ such steps have mean squared spin difference at most $`12Sr^2`$ by the triangle inequality.

Take a patch made of equally weighted complete up triangles, using the same number of sites counted with multiplicity per color. Suppose all sites of each color in the patch are within $`r`$ color steps of each other. Each color average has squared expectation in the sense of its mean square at least $`S(S+1)-6Sr^2`$ by the pair-difference identity. The patch mean over all colors has mean square at most $`S/3`$ by convexity applied to the triangle sums. Thus the patch structure factor with the same normalization is at least $`S(S+1)-6Sr^2-S/3`$, and at most $`S(S+1)`$. This proves the stated scaling and makes explicit the failure of this estimate when the patch is sent to infinity first.

## Context and sources

The comparison point is the 120-degree product state in the proposal. For numerical context see [White and Chernyshev](https://arxiv.org/abs/0705.2746). Neither a spin-wave expansion nor an assumption about the symmetry of an extremal ground state enters the bounds.

[Proposal #5237](https://github.com/OpenRSI-Foundation/physics-commons/issues/5237) · [arXiv 0705.2746](https://arxiv.org/abs/0705.2746)
