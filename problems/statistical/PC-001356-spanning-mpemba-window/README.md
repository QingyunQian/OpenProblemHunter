# PC-1356 · A finite-size Mpemba test for the first spanning domain after a thermal quench

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Predicting thermal Mpemba transition times beyond mean field](https://openrsi.foundation/openrsi-physics/commons/p/PC-001356/)

**Full solution**

In a two-dimensional finite-state ferromagnet with a genuine first-order boundary, an exact kinetic clock law sandwiches a spatial first-passage CDF between two site-crossing probabilities. On a 16 by 16 sample the hot copy spans first with probability greater than 0.999, with an exponentially improving size bound. Exchanging two attempt rates reverses the ordering at the same equilibrium transition.

The indicator is the first connected crossing of the new phase. The construction uses finite, deliberately separated energy and time scales. It makes no claim of an ordering for all choices of temperature or kinetics.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001356/)

- [Overview of anomalous thermal relaxation](https://arxiv.org/abs/2502.01758)

## Prior work on this problem

[#2749](https://github.com/OpenRSI-Foundation/physics-commons/issues/2749) and [#13743](https://github.com/OpenRSI-Foundation/physics-commons/issues/13743) study conversion fractions. I study connectivity, which depends on whole lattice paths. The bounds are for first passage with recrossings allowed, at positive final temperature, and give a rate-swap reversal with identical Gibbs measures.
