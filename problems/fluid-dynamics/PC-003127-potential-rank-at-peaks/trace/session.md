# Research session excerpts for PC-3127

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The first criterion concerned a potential close to a line on one rescaled time slice. Analytic rigidity strengthens this to a second singular value test and an exclusion of concentration near any rectifiable curve of bounded scaled length. The proof uses compactness of the limiting curve family and the ancient-flow limit.

## Contributing session

2027-01-01 UTC
00:51  Checked PC-003127 as an expert question, checked the earlier archive and searched both ID forms across all issue states. Found no matching solution. Opened the cited forced Navier-Stokes paper.
00:53  Searched for related vector-potential, direction and continuation results. Verified the bounded ancient planar Liouville theorem and the precise hypotheses of the time analyticity theorem.
00:54  Wrote the single-time line-valued obstruction. Checked the small BMO corollary in the posing source and reviewed the compactness argument for bounded mild solutions.
00:55  Recorded the rank-one rigidity proof in a second draft. Verified the extension of the local straight characteristics, differentiation in the initial point, and analytic continuation of planar level sets.
00:56  Completed the two estimates for arbitrary finite bounds. Checked the forced rescaling, endpoint compactness, analyticity across the selected time, the planar reduction and the uniform curve limit. Simplified the vertical equation using the projected heat kernel.

## Earlier working manuscript

## Single-time obstruction

Normalize at velocity records M with spatial scale nu/M, time scale nu/M^2 and potential scale nu. A single time slice of an ancient limit whose bounded Coulomb potential lies on a line over a set of positive volume would lie on that line everywhere, by spatial analyticity. Solenoidality then gives translation invariance parallel to the line. Forward uniqueness and interior time analyticity propagate this symmetry into the entire past. The planar ancient Liouville theorem reduces the remaining vertical component to a bounded drifted caloric function. A bounded potential excludes a nonzero constant velocity by testing against large normalized bumps.


## Recorded events in the coordinating session

**2027-01-01 00:57:30 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97 in data/commons/p/156.json and the proposed manuscript.

**2027-01-01 00:57:32 UTC** · Prior submissions

    GitHub issue search in all states for PC-3127 and PC-003127. Results by number: none.

**2027-01-01 00:57:32 UTC** · Literature search

    Navier Stokes singularity bounded vector potential gradient rank one ancient mild solution analytic geometric rigidity epsilon regularity vorticity

**2027-01-01 01:00:04 UTC** · Manuscript review

    The rescaling sends viscosity to one, the record to a nonvanishing value and the projected smooth force to zero. In the rank-one argument differentiating the entire line identity in the fixed direction gamma double prime at the given point yields a contradiction unless the second direction is tangent. Symmetry propagates forward by uniqueness and backward by time analyticity only after extending the limiting solution past zero. The planar Liouville result allows a time-dependent spatial constant. The remaining heat and potential bounds force zero.
