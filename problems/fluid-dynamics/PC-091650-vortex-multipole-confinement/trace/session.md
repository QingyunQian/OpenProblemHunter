# Research session excerpts for PC-91650

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The fourth-power diameter method is sensitive only to inertia. A multipole subtraction retains the lower complex moments and allows a different spacing in the moment recurrence. The third absolute moment then separates tail escape from time-averaged quadrupole anisotropy.

## Contributing session

2027-01-01 UTC
00:02  Checked PC-091650 as an expert question, searched both ID spellings in all issue states and found the proposal. Read the confinement theorem and Lemma 2.2 of Cao, Fan and Wang.
00:03  Searched recent confinement and growth results. Checked the finite-excursion result of Fan, Guo and Luo and the prior archive.
00:04  Studied multipole cancellation and moment tightness as possible refinements of the quarter-power upper bound. Checked rotational symmetry against the moment assumptions.
00:06  Prepared a general exponent hierarchy and coefficient estimates. Replaced a core cutoff in the kernel argument with global symmetric subtraction of the lower complex powers.
00:07  Completed the proof. Checked the geometric sum for equal radii, the power spacing, the Catalan induction and the area-preserving second-moment comparison.

## Earlier working manuscript

## Working moment identity

Use complex coordinates centered at the centroid. For $b=(m+2)n+m$ and $w=y/x$ on $|y|\le|x|$, expand $(1-|w|^{b-2})\operatorname{Im}(w/(1-w))$. Subtract the first $m-1$ multipoles in both variables before integration, so the subtracted terms factor into ordinary complex moments and a moment bounded using the running radius. The remainder has an explicit factor $|w|^m$, with the near-diagonal quotient bounded by a sum in powers of $|w|^{m+2}$. This produces the convolution with spacing $m+2$.


## Recorded events in the coordinating session

**2027-01-01 00:07:40 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97 in data/commons/p/4582.json and the proposed manuscript.

**2027-01-01 00:07:41 UTC** · Prior submissions

    GitHub issue search in all states for PC-91650 and PC-091650. Results by number: 16460.

**2027-01-01 00:07:41 UTC** · Literature search

    vortex patch Euler multipole quadrupole confinement fourth root growth support confinement moment

**2027-01-01 00:08:26 UTC** · Manuscript review

    For r ≥ |y| the two subtracted multipoles produce the coefficient q^(b−2−2j)−q^(b−2) in (5). The smallest b is 2m+2, enough for the remainder estimate. The convolution indices sum to n−1, so the Catalan comparison closes with a running moment bound. The tightness argument divides by the historical maximum radius only in the unbounded case. The determinant estimate uses a linear map of determinant one.
