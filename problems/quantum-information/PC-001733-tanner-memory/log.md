# Research log · 2026-12-27 UTC

1. Reviewed the revised PC-1733 family requirement, the prior challenge
   and review, and the local-code and spectral assumptions of Zhu et al.
   A small one-address exploratory grid helped choose the local linear
   functions and circuit ordering. A common finite search rule for the
   congruence images selects the two-address block at the first level.
   The one-address exploratory grid is excluded from the comparison.
2. Fixed the paired protocol in [benchmark.md](benchmark.md) after
   exploratory work on the candidate but before computing the paired
   failure probabilities. This is an exploratory comparison, with no
   claim of preregistration. Reconstructed the block and checked all
   support, rank, distance, connectivity and CNOT layer conditions.
3. Evaluated the primary single-fault table with decoding of separate
   runs. Independent bit-parallel forward propagation reproduced the
   exact pair failures from the backward circuit analysis. The large
   contribution of declared failures motivated a follow-up.
4. Preserved the first test and changed the decoder for both participants
   in a separate analysis. Matched the new pair counts by grouping and
   independent sorting. Bounded Tanner triple rejections using fixed
   linear projections. A projected collision is treated conservatively.
5. The study compares the two stated circuits with noisy terminal
   readout. Its quantum cost model excludes classical table computation
   and lookup latency. The modest block sizes, low noise grid and
   single matched duration limit the scope of the conclusion.
