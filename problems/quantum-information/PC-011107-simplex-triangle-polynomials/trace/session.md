# Research session excerpts for PC-11107

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

I kept the deterministic reduction and sign-separation lemma of #2817. Direct simplex charts and the weighted sum permit smaller critical matrices. I bounded the separation constants by scalar expressions.

## Earlier working manuscript

## Direct simplex coordinates
Use the six-letter deterministic reduction of Titov (#2817). On each product face eliminate one probability per source and impose positivity by a trace-form sign sum. Bound the degrees and heights for the weak conversion universally so that no second elimination determinant is used in the answer.

## Recorded events in the coordinating session

**2027-01-01 02:59:09 UTC** · Problem and sources

    Read PC-011107 at 5c795f2e236fc41bb236cfcb3a3c7171706d84ae · data/commons/p/555.json. Explicit semialgebraic characterization of the binary-outcome classical triangle-local set

**2027-01-01 02:59:44 UTC** · Earlier submissions

    Checked Physics Commons open and closed issues for PC-11107 and PC-011107. Search hits by issue number: 3270, 3257, 2817, 16908, 3244, 2859, 3357, 2834.

**2027-01-01 03:00:49 UTC** · Literature and priority check

    triangle network classical local binary outputs closed form membership elementary elimination polynomial sign characterization 2026 seven dimensional simplex | Sources requested https://arxiv.org/abs/1709.00707 https://arxiv.org/abs/2610.37854 https://borowiecki.dev/pdf/1206.5115 | Document searches https://arxiv.org/pdf/1709.00707 triangle

**2027-01-01 03:14:38 UTC** · Working manuscript

    Saved preliminary definitions and a working result for comparison with the final theorem.

**2027-01-01 03:17:59 UTC** · Manuscript review

    Checked Laurent exponents, signature factors, minimal-face interior and all slack bounds, including identically vanishing coefficients and an empty sign product. All faces enter the common height constants.

**2027-01-01 03:18:07 UTC** · Manuscript review

    Checked Laurent exponents, signature factors, minimal-face interior and all slack bounds, including identically vanishing coefficients and an empty sign product. All faces enter the common height constants.

## Revision · 2027-01-01 06:01:40 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17740#issuecomment-8273202311)

Credited Section 7 of #3257 explicitly and separated the determinant-order reduction from a description of the actual boundary.

Sharper determinant order for an unexpanded elimination procedure. Explicit geometric characterization of the binary triangle boundary remains open.
