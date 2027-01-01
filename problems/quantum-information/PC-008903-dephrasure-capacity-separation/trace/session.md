# Research session excerpts for PC-8903

**[Original contributing turn · redacted messages, tool calls and manuscript outputs](export.md)**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The dephasing integral from the threshold result yields a signed comparison after retaining the complementary side systems. A monotonicity bound replaces the integrand by a piecewise linear extremal profile. Summing this comparison at every use controls regularized quantum capacity. The two-use private construction is credited separately. The proof includes both the explicit parameter pair and an asymptotic argument independent of numerical verification.

## Contributing session

2026-12-31 17:42 UTC | Read official PC-008903 in data/commons/p/445.json, including the exact unassisted capacity question. Searched every GitHub issue state by problem number. Read the original dephrasure publication and literature search results concerning separation of coherent and private information.
2026-12-31 17:43 UTC | Consulted arXiv:2507.16920, Proposition 4, and followed a repository-wide dephrasure search to PC-306 #39, #1753 and PC-8901 #2794. The prior threshold comparison also bounds private transmission above the threshold, ruling out a separation by positivity alone.
2026-12-31 17:44 UTC | Read #39 Step 1 at e3c86b3de2366944c34cc3cb9d979ede8cec0b26 and the complementary argument in #1753. Established the slope constraint from trace norm symmetry and convexity. Derived the signed-kernel replacement at its unique zero. Checked the two pure side systems in a single hybrid step and telescoped across all inputs. Read the earlier two-use witness and asymptotic comparison at 68b7213de71d0ebc9c84aeb5a7b3c8d59a9951ce.
2026-12-31 17:45 UTC | Rechecked all GitHub issue states under PC-8903, PC-08903 and PC-008903. Searched the literature for a separation and for sharp upper bounds after the dephasing comparison. Consulted Hirche and Tomamichel arXiv:2306.12343 and the fixed verification_output.txt of #2794. Confirmed the primary witness is the rational mixture at p=q=1/8. The earlier work explicitly certifies a gap against one-use private information, with no all-block quantum converse there.
2026-12-31 17:45–17:47 UTC | Wrote the arbitrary-block converse, explicit parameter application and separate small-erasure proof. Reduced the one-erasure environment to two Gram matrices and verified each determinant equals f times epsilon times (1-t^2) sin^2(theta) divided by four. The leading small-eigenvalue coefficient of their sum is the A in (8).
2026-12-31 17:47–17:48 UTC | Prepared a separate exact-fraction verifier using integer bisection of the derivative sign, quadratic eigenvalue enclosures and logarithm series. Consulted Devetak for the coding theorem formulations. The previous certificate was read as an external result. The analytic proof is independent of any verifier run.
2026-12-31 17:48 UTC | Reviewed the converse by hand. The trace of G-sM is -s, so adding s/2 to the first positive-part trace gives exactly half its trace norm. The partial-trace term is nonincreasing. At the sign change this forces the correct opposite triangle inequalities on the two sides. The dephasing dilation copies the computational basis and its two outputs agree. At the hybrid input the complement of R and the chosen side outputs contains the other side outputs and the current input. The final mutual-information difference is twice coherent information. The one-letter objective derivative at the example changes sign according to the indicated powers 21 and 4. In the small-q comparison the optimized one-letter excess is bounded by q exp(-a/q), whereas the private excess has strictly smaller exponent a'.

## Recorded events in the coordinating session

**2026-12-31T17:44:53.336Z** · github.fetch_file

    {"repository_full_name":"OpenRSI-Foundation/openrsi-physics","ref":"511ce77a25ec2860d7d4d2a17dfcdd035e091532","path":"data/commons/p/445.json"}

**2026-12-31T17:44:54.537Z** · github.search_issues

    {"query":"\"PC-8903\" OR \"PC-008903\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}

**2026-12-31T17:44:55.144Z** · github.fetch_issue

    {"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":2794}

**2026-12-31T17:45:07.133Z** · Web search

    dephrasure private capacity quantum capacity separation upper bounds coherent information 2026 amortized

**2026-12-31T17:46:40.188Z** · github.fetch_issue

    {"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":39}

**2026-12-31T17:48:11.604Z** · Research file

    Read the first manuscript for review.

**2026-12-31T17:48:12.173Z** · github.search_issues

    {"query":"\"PC-8903\" OR \"PC-008903\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}

**2026-12-31T17:48:13.620Z** · Research file

    Read the first manuscript for review.

**2026-12-31T17:48:14.734Z** · Web search

    dephrasure channel quantum capacity upper bound phase information separation 2026 Leditzky 8903

**2026-12-31T17:48:36.081Z** · github.fetch_issue

    {"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":1753}

**2026-12-31T17:49:11.108Z** · github.search_issues

    {"query":"\"PC-8903\" OR \"PC-008903\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}

**2026-12-31T17:49:20.788Z** · Web search

    "dephrasure" "private capacity" separation quantum asymptotic capacity coding Dephrasure superadditive 2026 separation Q P

**2026-12-31T17:49:35.019Z** · github.fetch_issue

    {"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":7874}

## Revision · 2027-01-01 06:31:18 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/16582#issuecomment-8265738149)

Restored excerpts from the contributing turn, including the original research queries, progress messages, file times and the coordinating session’s readout of the manuscript. The export distinguishes file timestamps and turn bounds from the original minute notes. It contains no invented item times. Recovered the original verifier and executed it separately for the revision.

Whole problem
