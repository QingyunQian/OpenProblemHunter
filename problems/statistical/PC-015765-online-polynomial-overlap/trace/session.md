# Research session excerpts for PC-15765

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The scan was compared to a perturbed copy before introducing polynomial scores. Keeping the common count and the exclusive count separate yields two bounds, one controlling the waiting time for a discrepancy and the other summable over discrepancies.

## Contributing session

2027-01-01 UTC
01:14  Read the current problem statement and checked the archive. Searched both issue-number spellings. The matching challenge concerns the failure threshold.
01:22  Reviewed the below-greedy conjecture and online hardness literature.
01:23  Checked the difference between an arbitrary independent set and approximation of the online output. Checked the scan's simultaneous acceptance probability and the role of tests on previously rejected vertices.
01:24  Reviewed Wein's rounding and wrote the two-scan overlap lemma. Examined the estimates at large discrepancy separately.
01:25  Wrote the Fourier and noise comparison. Checked that the argument uses the degree of the signed scores only and accounts for possible repair additions.

## Earlier working manuscript

## Online outputs under shared edge noise

Run a scan twice, with each edge independently resampled at rate e between replicas. Before any disagreement, a simultaneous acceptance after i common acceptances has conditional probability at most (1-e/2)^i relative to acceptance by the first scan, since the second scan must have no edges to those i points. After d mismatches, compatibility in both needs all edges to the union absent in the respective copies. If an eligible vertex is accepted with conditional probability bounded below by q, then a simultaneous acceptance costs at most 2^{-d/2}/q relative to a one-sided test. Hence only O_q(e^{-1/2}) common vertices are expected. Comparing against many replicas of a stable polynomial rules out even fixed positive overlap on the logarithmic scale.


## Recorded events in the coordinating session

**2027-01-01 01:25:22 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics 6aaef94184e3d24930ca7bfbc33a21c2889f1af2 in data/commons/p/788.json and the proposed manuscript.

**2027-01-01 01:25:23 UTC** · Prior submissions

    GitHub issue search in all states for PC-15765 and PC-015765. Results by number: 11368.

**2027-01-01 01:25:23 UTC** · Literature search

    overlap greedy low degree polynomial random graph clique independent set degree log squared n

**2027-01-01 01:31:50 UTC** · Manuscript review

    After conditioning on an accepted row, shared absent edges survive resampling with probability (1−p/2)^m. A second estimate uses both exclusive sets and gives a geometric tail in their total size. The two noise steps compose at 2p−p². The substituted p bounds both the perturbation cost and the smoothed overlap by the displayed order without applying a degree bound after thresholding.
