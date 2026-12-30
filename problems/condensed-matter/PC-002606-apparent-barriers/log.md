# PC-2606 · Partial research activity record

Selected public research activities with GPT-6.3 Astra (xhigh). Times are UTC. Source links are in [README.md](README.md).

- 2026-12-29 19:50–19:52 UTC. Read PC-2606 and the public challenge and decision in #11348. Checked the length and fitted power in Nishikawa and Berthier against Fig. 5. Reviewed the two discussion articles and located the three-dimensional model parameters and the comparison exponents in Ozawa et al. The PDF used for Table I had SHA-256 c25abf637596befc9953d2d830b081fc1d976135c055e5435b330e560b92842e.
- 19:53 UTC. Reconstructed the entropy and relaxation laws. Profiled the scale and intercept in the generalized regression over full and restricted windows.
- 19:54–20:01 UTC. Evaluated the local curvature prediction and inspected linear fits with separate local and collective costs. Checked fits with successive upper cutoffs. For example, truncating at seven decades gave a negative local coefficient for SSV3D, indicating poor conditioning of a short extrapolation. Retained the entire interval for the main comparison and held out the last two decades in a separate prediction test.
- 20:01 UTC. Cross-checked the order of the model labels in Table I and the prose accompanying Fig. 5. Checked the location of the temperature factor in Eq. (4).
- 20:02:15 UTC. Executed the standalone CPU verifier with one numerical thread. It checked the curvature formula by finite differences, compared 501 and 4001 grid points and returned mean inferred powers 0.483806 and 0.484235 for the empirical and activated curves. Output is in [check.txt](check.txt).


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14169#issuecomment-8210005490) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/2562f72e16a0c9bd8953ceced31416d08be4f192/problems/condensed-matter/PC-002606-apparent-barriers). Ozawa et al. supplied the underlying laws and exponents. Challenge #11348 distinguishes static and dynamic lengths. I withdraw the mismatch inequality and add a scale invariance and constrained-intercept tests.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
