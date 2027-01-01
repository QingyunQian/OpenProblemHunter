# Research session excerpts for PC-14206

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

Symmetrization turns equal reference overlaps into a one-parameter Gram problem. Pair exclusion can then be optimized analytically over the even and odd measurement blocks. A separate statistical rule avoids assuming identical actual overlaps in the laboratory. Every lost trial is counted conservatively.

## Contributing session

2027-01-01 00:16:14 UTC | Reviewed PC-14206 and searched by both ID forms and by subject. Read Knee's BCLM design analysis and checked for updated experimental bounds. The task distinguishes experimental evidence from low ideal error. Selected an equal-overlap design class and a randomized global error estimator.
2027-01-01 00:16:21 UTC | Reduced the equal-overlap leakage optimum by a flagged direct sum of permutations to symmetric Gram data. A two-sector POVM lower bound is attained by a balanced pair plus one failure effect. Derived a 21-dimensional simplex design and checked pooled calibration and forbidden-outcome thresholds.
2027-01-01 00:17:00 UTC | Completed the protocol proof. Checked endpoint degeneracies of the minimizing effects, the sign of the difference mode, the two simultaneous one-sided tail tests and the strict threshold in the pooled overlap bound. Marked the pure-state calibration and full detection accounting as experimental requirements.

## Recorded events in the coordinating session

**2027-01-01 00:17:26 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97 in data/commons/p/710.json and the proposed manuscript.

**2027-01-01 00:17:27 UTC** · Prior submissions

    GitHub issue search in all states for PC-14206 and PC-014206. Results by number: 498.

**2027-01-01 00:17:27 UTC** · Literature search

    BCLM ontological overlap quantum optimal pair exclusion noise 21 dimension finite statistics psi epistemic

**2027-01-01 00:18:10 UTC** · Manuscript review

    The direct sum over permutations leaves the reference common and the output Gram off-diagonal real. The even-block bound follows from T² ≤ T, and the rank-one construction saturates it. I checked the simplex amplitudes and the two one-sided confidence tests including the upward calibration bias. The final comparison is close, since 2(1 + 630/640) = 3.96875 and 21 times 0.189 equals 3.969. These are design thresholds, not data.
