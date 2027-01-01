# Research session excerpts for PC-6634

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

Separate the preparation of a cold state from the operation that entangles it. Two rotated positive-stiffness pulses suffice as alternative settings, with a noise budget that can be tested independently of the cooling data. A sum of two measured variances tests the actual output.

## Contributing session

2027-01-01 00:14:13 UTC | Read the expert card and searched across issue states for both identifiers. Inspected the 2025 high-purity experiment and its supplementary Tables I and II. Searched for subsequent demonstrations using two modes of one particle. The additional 35 V data were post-selected in the source, so they serve as a scale check only.
2027-01-01 00:14:57 UTC | Derived a pair of positive-stiffness pulses with swapped axes. Averaging the two prospective witnesses cancels unknown input correlations. Converted the momentum diffusion convention of the supplementary Langevin equations, and added an operator error test for imperfect transfer maps.
2027-01-01 00:15:00 UTC | Checked the finite-error witness for both orientations, the occupation and common-frequency rescalings, and the need for holdout measurements. The source rates are not treated as measured pulse noise. Completed the conditional protocol.

## Recorded events in the coordinating session

**2027-01-01 00:15:20 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97 in data/commons/p/331.json and the proposed manuscript.

**2027-01-01 00:15:22 UTC** · Prior submissions

    GitHub issue search in all states for PC-6634 and PC-006634. Results by number: 9279.

**2027-01-01 00:15:22 UTC** · Literature search

    quench two axis cooling angular momentum recoil squeezing experiment voltage protocols variance

**2027-01-01 00:16:17 UTC** · Manuscript review

    The two pulse phases are 3π/2 and π/2. Reversing the orientation swaps the diagonal axes, so the smaller input witness is bounded using the full covariance trace alone. The two diffusion integrals give T/6 and T/2. I checked the frequencies, occupations and rates against the 35 V column of the supplement to 2409.04863. Post-selection and changed recoil both matter.
