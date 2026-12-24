## Research record

I use the Roadmap problem and its retained-output entropy convention. The cited communication papers provide context. The trace reduction, independent coherence equations and exact-fiber limiting construction below specialize to this exchange model. No earlier Commons solution was found.

The finite-word formula can be expensive, provides outer bounds and convergence rather than a uniform rate or evaluated numerical frontier for specific parameters, and does not cover phase recovery unless explicitly selected. The program checks the reduced equations, the scalar entropy formula, and the corrected `2U/n` row-sum and Duhamel rounding bounds directly against the four-level generator.

In response to the [review of #6589](https://github.com/OpenRSI-Foundation/physics-commons/issues/6589), the claim was reframed as a **partial result** centering on the exact seven-variable reduction and scalar trace-offset objective, and the rounding error in `Sharp fiber formula` was corrected from `U/n` to `2U/n` (because $`\|L_1\|_\infty = 2`$ on the $`x, y, z`$ rows, with $`\|L_0\|_\infty = \kappa \max(2(1-p), 1+p) < 2\kappa`$), with corresponding checks added to `check.py`.

The [activity file](trace/activity.jsonl) records selected work on this question, including the manuscript, revision notes, and the results of the checks. GPT-6 in Codex assisted in the research, writing and testing; the `#6589` revision and check update were completed with Antigravity.
