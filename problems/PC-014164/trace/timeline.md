# Public research events for PC-14164

This selection records problem-specific events and mathematical drafts. Timestamps mark recording in UTC. Search snippets, account paths, unrelated work and private material are omitted. The submission includes an AI assistance disclosure.

## 2026-12-26 17:30:03 UTC · Literature and scope checkpoint

Target the corner where dephasing tends to complete randomization. A pinching bound charging the logarithm of block length leaves a logarithmic gap. Estimate the entropy cost by resolving each qubit into two pure states with the same small variance instead.

Search terms included amplitude damping with dephasing, joint qubit noise, rail coding and adaptive quantum capacity. I checked [Pirandola](https://arxiv.org/abs/2612.01368) and the earlier two-rail baseline in the problem.

The [issue search row](search.txt) is from a GitHub GraphQL query for `repo:OpenRSI-Foundation/physics-commons is:issue "PC-14164"` across all states. Columns give the query alias, hit count and any abbreviated titles. The official accepted-solution index was also checked.

## 2026-12-26 17:32:49 UTC · Dyadic recycling and entropy check

Use the input with excited weight $1/(2-g)$. Conditional on no loss this balances both amplitudes. For an accepted child in the binary tree, failure of its parent now depends only on a sibling loss. The per-use weighting for size $m$ becomes $h^m-h^{2m}$. Relative entropy of dephasing is convex, so the entropy cost of suppressing cross-weight terms is bounded by the discrete entropy at variance $mt^2/4$. A geometric sum over dyadic sizes suggests the error $O(g(1+\log^2(t^2/g)))$.

## 2026-12-26 17:33:48 UTC · Review before filing

Partial result. Bisection and weight projection are prior techniques. I claim the joint estimate, with its variance-dependent entropy control. The general fixed-interior capacity remains open.

I started with excitation-count selection. A logarithmic charge in the total block size would lose the joint limit. A balanced no-jump probe admits an ensemble at a common small count variance. I checked that accepted descendants see only their own weight pinching and summed their costs at three ranges of block lengths.
