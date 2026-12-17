# PC-90167 research log · 2026-12-17

1. Read [#1781](https://github.com/OpenRSI-Foundation/physics-commons/issues/1781), the frozen task, the pilot search report, baseline files and verifier. Used the exact threshold 48/5 in the large case.
2. Inspected the active rows of the 904-block internal pilot. Appended a cap of 96 blocks, starting on the half-offset grid. An exploratory sequential linear program on that profile left a substantial moment imbalance. Its tentative reaches were discarded.
3. Implemented a sparse primal-dual iteration. With a small fixed regularizer, a large stack reached approximately 9.7567 while some moment equations were still violated. Increased the force floor and ramped up the final regularization. Recovered exact rational equilibrium by completing a force and first moment at each block, then ran the unmodified checker.
4. For 100 blocks, screened staircase profiles with repeated alternating pairs. The shuffled list contained 1187 profiles. The first candidate to pass the preliminary screen above 4.187 was at zero-based index 24. Completed its nonlinear search and exact correction, then checked it at the official threshold.
5. Independently recomputed support, geometry, signed forces and centered torques with Python fractions on two machines. Rebuilt both witnesses from the selected width profiles and reproduced both evaluator outputs byte for byte.

The numerical screening values only selected profiles for further work. The claims rely exclusively on the two exact certificates.
