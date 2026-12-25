# No-record propagation can enhance a spacelike source term in a finite-resolution detector

No model-independent suppression. Explicit two-bin first-click probability with all final field states summed, for compact heralded sources. Also the separate unconditioned local-source case.

The first correction to the vacuum-subtracted one-particle signal has sign controlled by a quadratic in two spacelike propagator amplitudes. It is positive for some compact sources even including the final interaction correction. For a deterministic local unitary source the strictly local inclusive signal is unchanged from vacuum at every order.

## Finite-resolution model

Use the free massless scalar in 3+1 dimensions and real compact smooth smearings. A single two-state detector starts in its ground readout state. Couple $`X`$ of the detector linearly to the spatially smeared field throughout two successive monitoring bins. Between readouts the interaction-picture evolution in bin $`j`$ is $`\exp(-i\lambda X F_j)`$ up to a scalar phase, $`F_j=\phi(f_j)`$. This follows from the c-number field commutator and $`X^2=I`$. The temporal weighting is included in $`f_j`$. One can use translates of a positive smooth bin profile supported on the closed bin, positive throughout its interior. At each boundary read the energy-basis bit with an ideal amplifying register. Projecting onto no record gives $`\cos(\lambda F_j)`$ on the field. The first record in bin two therefore has field class operator up to phase

```math
K=-i\sin(\lambda F_2)\cos(\lambda F_1).
```

This is the finite product with no-record projection, not a normalized evolution conditioned on a successful miss. The tree and corrected predictions below use exactly the same apparatus, bins, preparation and smearing.

## Which source term

Take a heralded one-particle preparation $`|J\rangle=\phi(J)|0\rangle/\|\phi(J)|0\rangle\|`$ with real compact source wholly earlier in coordinate time but spacelike to the full two-bin support. It is realizable as the weak-source single-transition branch of an auxiliary probe coupled linearly in the source region. In that limit it also isolates the normalized one-particle sector of a linear coherent source. Let

```math
A=\langle0|F_1|J\rangle,\quad B=\langle0|F_2|J\rangle,\quad
V_j=\langle0|F_j^2|0\rangle,\quad k=\langle0|F_1 F_2|0\rangle .
```

$`A,B`$ are real smeared spacelike Wightman functions, equal there to time-ordered contractions in the convention without an extra $`i`$. Subtract the vacuum background **at the same order** in the first-record probability, writing $`\Delta P=\langle K^\dagger K\rangle_J-\langle K^\dagger K\rangle_0`$. There is no final field postselection.

## Sign calculation

Writing $`\Delta`$ for this difference, Wick contraction of the two external source fields gives

```math
\Delta F_2^2=2B^2,\quad
\Delta F_2^4=12V_2 B^2,\quad
\Delta\{F_1^2,F_2^2\}/2=2V_2 A^2+2V_1 B^2+8AB\Re k .
```

For example the last expression pairs both external fields to the first bin, both to the second, or one to each in eight ways. Expanding the two cosines around the central sine squared yields

```math
\Delta P=2\lambda^2 B^2\left[1-\lambda^2\left(2V_2+V_1+V_2 r^2+4r\Re k\right)+O(\lambda^4)\right],\quad r=A/B .
```

The term $`2V_2`$ comes entirely from the final click. Everything else inside the correction comes from the two no-record factors. The series is justified by expanding the finite Weyl sums in Gaussian and one-particle expectations, analytic near zero at fixed smearings.

For identical translated bins take $`V_1=V_2=V`$. If $`\Re k>7V/8`$ and $`r=-2`$, the bracket coefficient is $`7V-8\Re k<0`$. Thus restricted propagation enhances the signal and even overcomes the final sine saturation. For $`r=0`$ it suppresses it. Both inequalities are strict at sufficiently small nonzero coupling. The raw tree signal need not be large.

## These conditions can be realized simultaneously

Fix a nonzero smooth nonnegative spatial profile. Use consecutive translates of a unit-integral temporal bump of duration $`h`$ compressed into bins of width $`h`$. As $`h`$ decreases, both one-particle smearing vectors approach the same equal-time spatial smearing in norm by dominated convergence of the mass-shell integral (rapid spatial Fourier decay and locally integrable $`d^3p/|p|`$). Hence $`\Re k/V\to1`$. Fix a small positive $`h`$ first. A constant temporal coupling across the two bins gives the same limit using rectangular weights.

The two vacuum contractions define independent real linear functionals of sources in the allowed region. To see this, at a fixed earlier source time $`s`$ take source centers far out on a spatial ray at distance $`R`$. The kernel is proportional to $`(|R e-x|^2-(t-s)^2)^{-1}`$. After integration against either bin, the leading $`R^{-2}`$ coefficients agree, but the $`R^{-4}`$ coefficients differ by the nonzero change of the mean squared time separation under the forward shift $`h`$. All spatial moments are identical. The ratio therefore cannot be constant for every sufficiently large $`R`$. Take two such centers giving an invertible matrix, then approximate the point sources by compact smooth bumps while preserving invertibility. Real linear combinations prescribe $`(A,B)`$ up to common normalization, in particular $`(-2,1)`$ or $`(0,1)`$. Nonzero contraction ensures a nonzero state. This construction fixes the source before varying $`\lambda`$. It does not take a zero-bin-width limit in the probability comparison.

## Operational qualification

If the preparation instead means the full deterministic unitary generated by a compact local source, it commutes with both bin interactions and the records by microcausality. Then its inclusive first-click probability equals the vacuum one exactly. Keeping the one-particle term of that state alone loses cancellations with other sectors. A heralded excess or an isolated Feynman contribution is not an unconditioned signal. This distinction matters when interpreting suppression as a possible cure for a causality problem.

## Finite check

The check evaluates the exact ordered Weyl sum for sample covariance data with a nonzero commutator, testing the expansion independently. Realizability for compact smearings follows from the argument above.

## Context and sources

The time-of-arrival paper suggests suppression by restricted propagation beyond its tree expression. I use the finite-resolution alternative in the card and distinguish the one-particle contribution from a fully inclusive deterministic source experiment. No earlier Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10798) · [arXiv 2210.05591](https://arxiv.org/abs/2210.05591) · [arXiv 2602.14175](https://arxiv.org/abs/2602.14175)
