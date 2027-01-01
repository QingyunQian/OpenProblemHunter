# PC-15047 · A super-classical heat-transport exponent forces large reversed flux through entire wall layers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can infinite-Prandtl stress-free convection in three dimensions exceed the classical heat-transport exponent?](https://openrsi.foundation/openrsi-physics/commons/p/PC-015047/)

**Partial result**

For N = Nu along a realizing sequence of long times, a super-classical family requires a horizontal low-pass convective flux, averaged from the wall to some height, at most −c N⁴/(Ra log Ra). This holds separately at both walls. If the negative part is uniformly O(N), then N = O((Ra log Ra)^(1/3)).

A criterion involving cumulative flux does not assume phase coherence of individual modes or pointwise positivity at fixed heights. I do not prove that the required negative cumulative flux is absent.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015047/)

[Official PC-015047](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/752.json) · [Ding, Jin, Li and Wen](https://arxiv.org/pdf/2612.03184) · [Subsequent preprint listed in the problem](https://open-research-index.vercel.app/r/hexagon/2612.05155)

## Prior work on this problem

Ding et al. bound the exponent by 2/5 using fourth moments, and the problem reports a subsequent prefactor improvement. Here a mode-dependent Stokes estimate isolates a necessary reversal after both spectral and vertical integration. I found no matching solution issue.
