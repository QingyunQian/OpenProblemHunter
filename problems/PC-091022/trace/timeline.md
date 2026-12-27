# Public research events for PC-91022

This selection records problem-specific events and mathematical drafts. Timestamps mark recording in UTC. Search snippets, account paths, unrelated work and private material are omitted. The submission includes an AI assistance disclosure.

## 2026-12-27 00:47:53 UTC · Literature and scope checkpoint

Improve the symmetric and unrestricted upper bound beyond the 32-segment floating benchmark. Use a rotating-frame propagator and verify exact feasibility in both closure components, angle and first derivative.

[Problem and baseline #9028](https://github.com/OpenRSI-Foundation/physics-commons/issues/9028), [Zhang and Cui, rolling loops, sections 10–11](https://github.com/DelicateNorman/robust-rolling-loops/blob/15c21309465667dee336e3c44b4e471ab057e67a/proof.pdf).

The [issue search row](search.txt) is from a GitHub GraphQL query for `repo:OpenRSI-Foundation/physics-commons is:issue "PC-91022"` across all states. Columns give the query alias, hit count and any abbreviated titles. The official accepted-solution index was also checked.

## 2026-12-27 00:54:46 UTC · Discovery and lower comparison

A complex-step Jacobian and SLSQP search with equal-length straight pieces converged near 14.59315592 at 96 pieces per half. Allowing an affine angle on each piece gave lengths 14.59109855, 14.59076823, 14.59075321 and 14.59074763 with 12, 24, 32 and 48 pieces per half. Only the last vector is used. For the opposite bound, a drift along the target axis turns stationarity into a spherical distance inequality. Numerical selection of the comparison scale near 9.775 preceded the rational upper sum. The ordinary comparison comes from sections 2–8 of the cited proposal.

## 2026-12-27 00:55:06 UTC · Validation

Around 08:46–08:55 UTC+8. Searched equal-time segments, then circular pieces. Selected the length and three angles for exact correction. Derived a two-scale inequality using a drift on the quaternion sphere. Verified elliptic constants, integral enclosures, and the track contraction in standard and optimized modes.
