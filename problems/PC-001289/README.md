# PC-1289 · Refined opposite-pole delays for a planar wall crossing a screened sphere

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1289) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** At R = 2 and v = 0.25, extrapolated downstream times are about 9.9, 21.5 and 25.3 for g = 0.4, 4 and 12. At R = 4, g = 4 the downstream switch near 48.45 lies beyond the old endpoint 45. The revised run extends to 57.

Solve the time-dependent axisymmetric equation with the body field initially suppressed. Vary the coupling-density product, radius and speed. Compare pole and equator traces with the exact free-wall signal.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10029#issuecomment-8117321068) identified the finite-grid bias and the missed late switch.

## Reproduction

Compile `g++ -std=c++17 -O3 -march=native -fopenmp-simd refine.cpp -o refine`. Run `./refine N` for N in 5, 10, 15, 20, 25. See the [revised output](refined.txt). The original Python program and its shorter window are historical controls only.

## Sources

[Stadnik](https://arxiv.org/abs/2006.00185), [prior planetary simulations](https://arxiv.org/abs/2105.01894).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10029#issuecomment-8117321068) · [Revised argument](proof.md)
