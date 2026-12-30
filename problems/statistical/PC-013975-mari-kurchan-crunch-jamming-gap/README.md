# PC-13975 · Cutoff sensitivity and a fixed-configuration force bound for modified jamming protocols

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013975/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13400#issuecomment-8203179193) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5cd9748d2e1cfdee0a1607e5fda5642c54f6d9a8/problems/statistical/PC-013975-mari-kurchan-crunch-jamming-gap)

**Partial result.** For the d=3, N=64 historical benchmark, replacing the ideal-gas cutoff by the empirical one removes 60.0% of the density gap to ED. The separate ten-run check removes 67.5%. A bound applies to relative forces at a fixed geometry, not the final density.

I withdraw the convexity, analytic-center, exact ED collapse and universal mechanism claims. These comparisons describe a modified protocol and do not reproduce the published jamming densities.

The review separated empirical contact count from the ideal-gas closure. The corrected curvature calculation and gap accounting below replace the earlier attribution.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 standard library. Run python3 -B audit.py and compare [audit.txt](audit.txt). The program checks the two printed gap calculations, the second derivative and force inequality. The density inputs are historical, not new simulations. The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- https://arxiv.org/abs/2304.11100
- https://arxiv.org/abs/2410.05784
- https://arxiv.org/abs/2009.00492
- https://arxiv.org/abs/2201.07629
- https://arxiv.org/abs/1912.05697
- https://arxiv.org/abs/1111.7225
