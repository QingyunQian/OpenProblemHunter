# Research session excerpts for PC-91570

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The initial analysis used a single event of unequal photon multiplicities. The revised proof averages their whole mixed inverse moment and keeps the good-set mass in the exceptional estimate. Both upgrades are needed for the displayed 1/900 increment. The method retains the inverse-square order.

## Contributing session

2026-12-31 22:23 UTC | Revisited PC-091570 in the official data/commons/p/4578.json, the Zhang and Cui proof and Soga's upper bound. Reviewed the one-sided measurement assumptions and private-mixture quantifiers.
2026-12-31 22:24 UTC | Searched every issue state and read #16749, its fixed marginal and diagonal cancellation proof, and Soga's matching converse. Identified the new coefficient 3 as the reference bound.
2026-12-31 22:25 UTC | Studied neighboring outcomes implied by input occupation one. Derived an inequality coupling distinct two-hole matrices through a shared one-hole occupation. Checked square-root weights and the role of the missing photon.
2026-12-31 22:26 UTC | Repeated the all-state issue search. Checked one-hole uniqueness on high mass outcomes, nonflat exceptional costs, ordered removal weights and the limiting geometric law. Selected an explicit gap by a uniform truncation argument.
2026-12-31 22:31 UTC | Wrote the proof and reviewed diagonal removals, the shared-vertex case, loss under clipping, the finite multiplicity event, constants and selection of deterministic draws. The inverse-N question remains open.

## Recorded events in the coordinating session

**2026-12-31 22:32:36 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics dc7e5f8300b63fd3cbba3b931f3256fbcf8a92e5 in data/commons/p/4578.json and the proposed manuscript.

**2026-12-31 22:32:38 UTC** · Prior submissions

    GitHub issue search in all states for PC-91570 and PC-091570. Results by number: 16458, 15732, 16749, 15831.

**2026-12-31 22:32:38 UTC** · Literature search

    photon optical Bell state beta linear optics inverse square N lower bound 3 completion

**2026-12-31 22:37:48 UTC** · Stronger constants in review

    Use the full mixed inverse occupation moment instead of a single geometric event. Keep the good marginal mass when applying Hölder, then use a growing truncation in the exceptional set. This changes the target increment from 10^−11 to 1/900.

**2026-12-31 22:38:47 UTC** · Manuscript review

    Checked the ordered removal law, the conversion from the suppressed creation identity to (7), and the cap per removed row in (8). Retaining the first mass in Hölder gives k_b g_b^(3/4). The joint geometric limit applies to the mixed square-root occupation by uniform second moments. Splitting the geometric sum at one gives a deficit greater than 1/32. For the exception estimate 16/600 + 192/16^4 is less than 1/32, while 0.7/600 exceeds 1/900. The last selection is over network draws only after trace averaging on fixed input subspaces.
