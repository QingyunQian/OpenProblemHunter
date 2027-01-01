# Research log for PC-15047

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The test was built from frequency-dependent coercivity, then expressed through cumulative low-pass work before taking absolute bounds. I checked that the time subsequence can realize the prescribed limsup and the top plate transform leaves the sign convention unchanged.

## Verification

The stress-free boundary conditions kill both boundary terms in the weighted fourth-order identity. The k≤1 trace uses mean-zero v′. For k>1 both short-interval estimates have constants independent of horizontal period. The K integral of the differentiated weight is 1/(cz²), giving the logarithm only above the small-layer cutoff. The choice l=2/N then gives the fourth-power condition.

## Scope

A criterion involving cumulative flux does not assume phase coherence of individual modes or pointwise positivity at fixed heights. I do not prove that the required negative cumulative flux is absent.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015047/)

[Official PC-015047](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/752.json) · [Ding, Jin, Li and Wen](https://arxiv.org/pdf/2612.03184) · [Subsequent preprint listed in the problem](https://open-research-index.vercel.app/r/hexagon/2612.05155)

## Prior work on this problem

Ding et al. bound the exponent by 2/5 using fourth moments, and the problem reports a subsequent prefactor improvement. Here a mode-dependent Stokes estimate isolates a necessary reversal after both spectral and vertical integration. I found no matching solution issue.
