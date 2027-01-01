# Research session excerpts for PC-2957

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The input results give a translation-invariant Gibbs limit and infinite nesting. The argument converts the resulting density estimate into two sparse deterministic rings of possible edits. Restricting the inverse-map count to those rings is essential when the density has no effective rate.

## Contributing session

2027-01-01 UTC
00:18  Read expert record PC-002957 and checked both ID spellings in the all-state issue search. The number-only match was an unrelated challenge to PC-008328.
00:19  Located the XOR paper and the translation-invariant Gibbs result. Checked the limitations of the latter at x=1.
00:27  Reviewed the torus conclusion and the planar circuit argument in the XOR paper.
00:34  Verified that no earlier submission for this problem appeared in the working archive. Read Remark 2.4 of arXiv:2306.01527 on the discontinuity of the Gibbs kernel.
00:35  Verified Proposition 4.11 of arXiv:2001.11977 and Theorem 2 of arXiv:2508.20917, including the recentering convention, and searched for recent finite-volume results.
00:40  Recorded the two-ring edit lemma. Restricted entropy counting to deterministic rings. Checked the conditioning rule under arbitrary wiring and searched for matching subexponential estimates.
00:41  Wrote the complete partial theorem. Verified the radial margins in both traversal directions, the inverse reconstruction and the subdomain amplification.

## Earlier working manuscript

## Two deterministic rings

For a typical translate, all infinite-volume spin clusters are finite by the surrounding-loop theorem. Thus the expected density of sites connected by their own spin to distance R/20 vanishes uniformly in balls of radius 2R, by recentering. Choose a deterministic ring between R/2 and 2R/3, and one between 4R/3 and 3R/2, with expected o(R) such sites. On one ring kill only long minus crossings and on the other kill long plus crossings. The edits can be decoded by a subset of O(R) prescribed sites of size o(R). The resulting entropy and log probability cost are both sublinear. Opposite spin barriers force an interface loop, including for unrestricted exterior wiring.


## Recorded events in the coordinating session

**2027-01-01 00:41:19 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97 in data/commons/p/147.json and the proposed manuscript.

**2027-01-01 00:41:20 UTC** · Prior submissions

    GitHub issue search in all states for PC-2957 and PC-002957. Results by number: 2957.

**2027-01-01 00:41:20 UTC** · Literature search

    loop O(n) model hexagonal lattice macroscopic circuit critical subexponential annulus uniform boundary condition rerooting infinite volume

**2027-01-01 00:45:17 UTC** · Manuscript review

    Recentring is applied inside a smaller induced domain with the outside fixed. A finite detection radius is taken to the limit before increasing it. The two editing rings are fixed by the exterior before the random input is drawn. Each obstruction uses an unaltered path segment up to the first middle crossing. Counting inverse maps requires only a subset of a linear number of sites. The amplification uses conditioning and not independence.
