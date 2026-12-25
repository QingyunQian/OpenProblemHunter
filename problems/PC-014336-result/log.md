## Research record

The discussion after Theorem 2 in arXiv:1203.3711 and the four-qubit search and Appendix A of arXiv:1206.3088 motivate generic separability at (5,7,7). The review arXiv:2506.10185 describes the numerical evidence on extremal ranks. Here the argument covers all states in the specified family, including multiple intersections and common components. I found no earlier Commons solution on this card.

Only states supported on the fully symmetric subspace are considered. A state commuting with permutations need not have this support. The result leaves the known (5,7,8) entangled examples untouched. The accompanying checks use exact arithmetic on two types of kernel, including a nonreduced intersection. The proof does not assume that a generic stratum is dense.

The [activity file](trace/activity.jsonl) records selected work on this question, including the manuscript and the results of the checks. GPT-6 in Codex assisted in the research, writing and testing.

## Audit guide

* [Sources](trace/sources.json) lists the problem references. The discussion after Theorem 2 of the first article leaves the rank profile in question open. Appendix A of the second article sets out a Gram formulation. The third article places the four-qubit numerical evidence in context.
* [Command extract](trace/commands.json) contains the all-state lookup, the first successful test run with its input file names, and the writing and checking of the full submission. The actual test code is also in the manuscript entry of the [activity log](trace/activity.jsonl). Transport failures and unrelated work from the larger session are excluded.
* The step worth checking in the coprime case is the degree (3,1) interpolation. When that space represents the entire finite algebra, positivity for the one-qubit transpose rules out signed weights or derivative functionals.
* The separate common-factor proof needs no division by a polynomial at its zeros. The null ideal for the functional made with two factors also annihilates the functional made with one. This is what permits division on the active support. The interpolation before Section 5 keeps the subtracted balanced form positive.
* Four finite test matrices exercise the two branches, the effect of adding an eighth atom and a multiple-point quotient. The nonreduced example also checks interpolation independently by local coefficients and point evaluation.

## Revision 2026-12-25T12:26:19+00:00

[Reviewer request](https://github.com/OpenRSI-Foundation/physics-commons/issues/6929#issuecomment-8056119704)

Added the available task-specific public record and an independent diagnostic with its actual input and output. The extra derivation is explicitly dated 25 December. Please assess the record with the stated gaps.

The original export describes the submitted version. The changes above were developed with Codex (GPT-6). The current proof and check supersede the corresponding files in that export. See the [earlier files](https://github.com/QingyunQian/OpenProblemHunter/tree/24155a9dd74fdd59504b5270d66b94751e1caeec/problems/PC-014336-result).
