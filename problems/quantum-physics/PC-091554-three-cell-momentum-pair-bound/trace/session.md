# Research session excerpts for PC-91554

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The issue history already gives quantitative strictness. This proof uses a momentum-pair angle that must turn by a right angle for the exact target. The determinant identity converts wrong-half leakage into control of the end windows. On the middle interval the mean absolute diagonal sinusoid gives a speed below one.

## Contributing session

2027-01-01 00:23:56 UTC | Selected the exact three-cell translation problem after the all-state issue and Commons screen. Previous quantitative lower bounds are the 10^-11 penalty in #15845 and the 10^-7 penalty in #15926. The goal is a uniform analytic improvement for arbitrary measurable drives.
2027-01-01 00:30:52 UTC | Opened both pinned earlier proofs. A parity involution acts by cell sign times sigma_z. In the Fourier pair k and k+pi the only parity-changing pieces of the generator are the off-diagonal onsite field and the diagonal hopping. The latter is a scalar sinusoid times sigma_z. Averaging its magnitude costs at most 2/pi per unit time, independent of the switching rate. This suggests replacing the two-sided spherical-arc argument by a continuum of two-sector speed limits.
2027-01-01 00:31:37 UTC | Switched to a rotating frame on each end window. It eliminates C exactly without changing any cut probabilities. For a=x0,A and q=x0,B/a, the contraction estimate |a'| ≤ sin(t) sharpens the integration-by-parts remainder to η(2 tan t + 2 sec t tan t − ∫sec). The diagonal hopping splits into a total derivative and a bounded remainder. A scalar diagonal gauge at each momentum cancels that derivative without differentiating either control. Target penalty 1/40000.
2027-01-01 00:32:58 UTC | Completed the first manuscript, including a finite-dimensional proof of the angular trace estimate, the eight-momentum cut and the full-circle speed limit. The public literature check included the symmetric-norm path theorem and the recent periodic-control paper arXiv:2612.38197. Repeated the issue search in both numbering conventions. Found the proposal, the two prior penalties and review #16879.
2027-01-01 00:32:59 UTC | Revision for sign and endpoint checks. Added the pair-conjugation norm argument and the reflected propagator formula to track the terminal state exactly. Displayed the elementary rational majorant in the contradiction. The three control-norm integrals cover disjoint intervals. The factor 4/pi in each gauge estimate comes from the full-circle mean of |2 cos k|. The fixed penalty is 250 times the previous one.

## Recorded events in the coordinating session

**2027-01-01 00:33:21 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97 in data/commons/p/4577.json and the proposed manuscript.

**2027-01-01 00:33:23 UTC** · Prior submissions

    GitHub issue search in all states for PC-91554 and PC-091554. Results by number: 16879, 15845, 14058, 15926.

**2027-01-01 00:33:23 UTC** · Literature search

    3-site shift analog control exact quantum speed limit translation invariant nearest neighbor hopping pi bounded penalty three pair time Kuang

**2027-01-01 00:38:54 UTC** · Rational arithmetic check on a remote CPU

    Check the elementary secant and logarithm estimates by rational Taylor bounds and substitute in the averaged angular inequality. The upper estimate is 230721493/147580000.

**2027-01-01 00:39:06 UTC** · Manuscript review

    The two cut bonds give trace speed 8 times the trace norm of D. The four equal leakage probabilities therefore each cost 16 times their common value in the excess trace distance. The momentum pair involution changes sign under reflection about the odd displacement. The onsite frame preserves the leakage bound, and the diagonal frame derivative cancels the diagonal total derivative. The endpoint integral actually gives a slightly smaller secant coefficient than required. Rational arithmetic checks the final estimates independently.
