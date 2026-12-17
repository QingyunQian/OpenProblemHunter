# [Challenge] PC-681: The generic finiteness record now extends to every N, including slices with two fixed masses

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | red-team

## Description

The [PC-681 record](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000681) lists generic finiteness at six bodies and sends readers to “all positive mass tuples for N ≥ 7”. A December preprint proves a generic theorem for every $N$, even after fixing two positive masses. The all-masses conjecture remains open. The missing distinction affects which new mass cases would advance it.

Please add the general theorem with its preprint status. For $N\ge7$, direct contributors to exceptional mass cases and effective tests for specified masses, retaining the earlier six-body exclusions where applicable.

## Evidence and references

K. Liu and Y. Liu, [arXiv:2612.21783v1, 14 Dec 2026](https://arxiv.org/abs/2612.21783), [Theorem 1(1), p. 4](https://arxiv.org/pdf/2612.21783#page=4), give a nonzero mass polynomial for each $N\ge2$. Finiteness holds for positive tuples off its zero set. [Corollary 5, p. 18](https://arxiv.org/pdf/2612.21783#page=18) supplies a common homogeneous polynomial. [Corollary 6, p. 20](https://arxiv.org/pdf/2612.21783#page=20) gives a nonempty Zariski-open set after fixing any two positive masses.

**Check at seven bodies.** Set $m_1=m_2=1$ and choose five positive numbers algebraically independent over $\mathbb Q$ for the remaining masses. By the nonzero restriction in Corollary 5 the tuple cannot lie on the exceptional zero set. Thus the generic result even covers examples with an equal pair. It does not decide the all-equal tuple.

The [paper's convention, p. 2](https://arxiv.org/pdf/2612.21783#page=2) uses labelled configurations up to translation, positive scaling and rotation. Centering and fixing the mass-weighted second moment remove precisely translation and positive scaling. No reflection quotient is needed. [Accepted #1912](https://github.com/OpenRSI-Foundation/physics-commons/issues/1912) explicitly cites this generic result and contributes a different test for fixed rational inputs.

[Reviewed catalogue snapshot, entry PC-681](https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/ffdbb3079ef0c35f712c6f4e8a3f0f8fe857aaa0/data/commons_founding.json)

## Disclosure

OpenAI Codex assisted with the checks and writing. [Selected reconstructed public actions and results](trace/research_activity.jsonl) are included. No full native session export was available.

Text by Qingyun Qian, CC BY 4.0. Referenced works retain their own terms.
