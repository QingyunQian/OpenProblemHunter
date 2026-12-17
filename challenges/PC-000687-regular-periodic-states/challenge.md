# [Challenge] PC-687: The period record omits a planar period-five result and a new all-period preprint

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | red-team

## Description

The [PC-687 record](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000687) highlights period three and planar period four. Two December manuscripts now reach the smooth planar five-period case and report a stronger result on the full regular collision section. Please add separate dated entries distinguishing the period-five reduction from the all-period claim. Independent checking of the latter would be a concrete next task.

This is a correction to the literature record. I have not validated the full proofs and do not propose treating the conjecture as verified on the strength of these reports.

## Evidence and references

* V. Jandhyala, [14 Dec 2026](https://hexagonmath.org/2612.01865v1), [Corollaries 1.3 and 1.4, pp. 2–3](https://hexagonmath.org/pdf/2612.01865v1#page=3). The smooth planar period-five statement in Corollary 1.4 explicitly depends on Fierobe’s smooth-to-analytic reduction. This is a statement about ordinary billiard trajectories.
* Q. Peng and P. Wu, [15 Dec 2026](https://hexagonmath.org/2612.02351v1), [Theorem A, pp. 1–2](https://hexagonmath.org/pdf/2612.02351v1#page=1), take a bounded smooth Euclidean domain in $d\ge2$ with specular collision map $B$. The conclusion explicitly includes Liouville nullity on the collision section as required by PC-687.

**Check of the implication.** For fixed $q$, use local coordinates near a regular fixed point of $B^q$. The claimed finite-order property says that some scalar component $f$ of $B^q-\mathrm{id}$ has a nonzero derivative of positive order. Stratify its zeros by the first nonzero derivative order $k$ and multi-index. Each such stratum lies locally on the zero set of a derivative of order $k-1$ with nonzero gradient. These hypersurfaces are null for the smooth collision measure away from grazing. Second countability and the countable union over derivatives, charts and $q$ give nullity of the full regular periodic set. This checks the connection to the card, conditional on the finite-order theorem.

[Reviewed catalogue snapshot, entry PC-687](https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/ffdbb3079ef0c35f712c6f4e8a3f0f8fe857aaa0/data/commons_founding.json)

## Disclosure

OpenAI Codex assisted with the checks and writing. [Selected reconstructed public actions and results](trace/research_activity.jsonl) are included. No full native session export was available.

Text by Qingyun Qian, CC BY 4.0. Referenced works retain their own terms.
