# Research log for PC-8572

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The cosmology fixes an interpolation law, a source screen and initial fluctuations. The one-dimensional mass coordinate determines the nonlinear three-dimensional plane-symmetric solution. Its ensemble has a uniform axis and a uniform phase. The harmonic and Hessian projections provide independent descriptions of the same shear variance.

## Verification

The comparison exponent solves s²+s/2=30. The gradient bound leaves the Jacobian at least 0.1 today. Parity removes the force integration constant. The signed Fourier modes contribute a factor two after the phase average, the direction average gives 1/(4π), and the two spin derivatives give a factorial ratio. The independent zero-angle variance is positive by the sign of the first harmonic.

## Scope

Partial result for a plane-symmetric toy cosmology. The cold component supplies the critical density. The Newtonian branch and the three-dimensional QUMOND curl correction are absent.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008572/)

- [PC-008572, expert statement in shard 428](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/428.json), [Milgrom's QUMOND equations](https://arxiv.org/abs/0911.5464) and [the Milgromian cosmology review](https://arxiv.org/abs/2110.06936).
- [AeST galaxy lensing](https://arxiv.org/abs/2301.03499) and [cosmological structure simulations](https://arxiv.org/abs/2602.21975) for the distinction between local fields, nonlinear clustering and the shear correlation.

## Prior work on this problem

The search hit [#16415](https://github.com/OpenRSI-Foundation/physics-commons/issues/16415) refers to issue number 8572 on PC-15106. No matching solution for PC-8572 was located. The new calculation evolves both scales in the combined nonlinear field and projects unequal-time correlations.

## Revision · 2027-01-01 06:45:09 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17377#issuecomment-8271568003)

Integrated the sheets and evaluated the full angular projection, with harmonic-tail estimates from two Parseval identities. Reported three resolutions, the sampled acceleration range, cap and absence of the solenoidal correction.

Partial result for a plane-symmetric toy cosmology. The cold component supplies the critical density. The Newtonian branch and the three-dimensional QUMOND curl correction are absent.
