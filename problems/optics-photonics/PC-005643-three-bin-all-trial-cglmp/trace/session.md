# Research session excerpts for PC-5643

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The design uses fixed frames and a total outcome rule. I checked null and multiple-click cases, the extremal input criterion and the finite-sample decision rule separately from the prediction of optical performance.

## Contributing session

2027-01-01 01:34:02 UTC | Read the high-dimensional roadmap, spectral-bin CGLMP and time-bin qubit experiments. No earlier issue answer located in either numbering. Selected a three-bin switched receiver retaining the full trial list, with a source design adapted to asymmetric bin transmission.
2027-01-01 01:35:14 UTC | Checked the qutrit Bell operator against the nonmaximal-state result and fixed the shifted-outcome convention. Keeping all null outputs at zero gives a three-edge spectral test in terms of the single-or-double arrival probabilities. Chose a rational asymmetric-loss example and bounded the fixed-trial rejection tail.
2027-01-01 01:35:15 UTC | Completed the analytic design and checked the signs in the local bound, the symmetric transmission reduction and the two opposite-sign asymmetric examples. The finite-count tail statement uses a prescribed stopping size and no measured data.

## Recorded events in the coordinating session

**2027-01-01 01:37:43 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics 6aaef94184e3d24930ca7bfbc33a21c2889f1af2 in data/commons/p/282.json and the proposed manuscript.

**2027-01-01 01:37:45 UTC** · Prior submissions

    GitHub issue search in all states for PC-5643 and PC-005643. Results by number: none.

**2027-01-01 01:37:45 UTC** · Literature search

    time bin qutrit entanglement CGLMP detection loophole active unequal phases optimal visibility

**2027-01-01 01:59:08 UTC** · Literature check

    Vedovato loophole free time bin Bell 190401 CGLMP qutrit 3 time loss switching inequality 2026 · https://arxiv.org/abs/2604.06528

**2027-01-01 01:59:42 UTC** · Manuscript review

    I independently checked the four signed phase offsets and the modulo-three deterministic bound. The loss diagonal is −2 times the probability of at least one arrival. The normalized negative score matrix has nonnegative two-by-two minors, leaving a single determinant test. The unequal transmission example gives a positive advantage at u=13/20 and a negative one at u=1. The concentration bound uses a score range of eight.
