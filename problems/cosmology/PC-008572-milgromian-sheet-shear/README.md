# PC-8572 · Nonlinear shear from plane-symmetric Milgromian sheets with a capped force law

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Nonlinear cosmic shear in a Milgromian cosmology](https://openrsi.foundation/openrsi-physics/commons/p/PC-008572/)

**Partial result**

In a plane-symmetric toy model the shear spectrum peaks among the tabulated multipoles at ℓ = 10 with Cℓ ≈ 1.94 × 10⁻⁸. At one degree ξ+ ≈ 1.30 × 10⁻⁶ and ξ− ≈ 1.81 × 10⁻⁸. I evaluate both light-cone sums with separate spatial and angular tail estimates and joint numerical refinement.

Partial result for a plane-symmetric toy cosmology. The cold component supplies the critical density. The Newtonian branch and the three-dimensional QUMOND curl correction are absent.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The derivation is supplemented by a [reproduction program](shear.py) and remote CPU output.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008572/)

- [PC-008572, expert statement in shard 428](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/428.json), [Milgrom's QUMOND equations](https://arxiv.org/abs/0911.5464) and [the Milgromian cosmology review](https://arxiv.org/abs/2110.06936).
- [AeST galaxy lensing](https://arxiv.org/abs/2301.03499) and [cosmological structure simulations](https://arxiv.org/abs/2602.21975) for the distinction between local fields, nonlinear clustering and the shear correlation.

## Prior work on this problem

The search hit [#16415](https://github.com/OpenRSI-Foundation/physics-commons/issues/16415) refers to issue number 8572 on PC-15106. No matching solution for PC-8572 was located. The new calculation evolves both scales in the combined nonlinear field and projects unequal-time correlations.
