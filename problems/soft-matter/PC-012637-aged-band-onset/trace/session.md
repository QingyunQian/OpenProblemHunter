# Research session excerpts for PC-12637

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

I compared the two loading protocols before and after exhaustion of a stored structural contribution. An independent integration checks the interval in which only one layer flows.

## Earlier working manuscript

## Paired rheology
Use a series elastic and plastic shear model with an age-dependent strain-hardening peak followed by loss of the aged structure. A small local difference in the exhaustion strain separates the layers. Compare the stress-controlled transient at fixed excess above the true threshold with a rate-controlled transient under exactly the same constitutive equations.

## Recorded events in the coordinating session

**2027-01-01 03:46:29 UTC** · Problem and sources

    Read PC-012637 at 5c795f2e236fc41bb236cfcb3a3c7171706d84ae · data/commons/p/631.json. Preparation-dependent ductile and brittle yielding under constant shear stress

**2027-01-01 03:46:30 UTC** · Earlier submissions

    Checked Physics Commons open and closed issues for PC-12637 and PC-012637. Search hits by issue number: none.

**2027-01-01 03:47:29 UTC** · Literature and priority check

    aging fluidity model preparation shear banding transition creep matched excess stress physical aging wax model 2026 | Sources requested https://arxiv.org/abs/2312.14278 https://arxiv.org/abs/2501.17952 | Document searches

**2027-01-01 03:48:21 UTC** · Working manuscript

    Saved preliminary definitions and a working result for comparison with the final theorem.

**2027-01-01 03:48:46 UTC** · Remote CPU check

    Ran paired.py with Python 3. Output
    age 0 creep time to strain 1 693.1471806
    age 1 creep time to strain 1 3.8007012
    old jump factor 41.0 prepeak bound 0.008333333333333333
    bulk arrest time after peak 0.024520000000000004 arrest strain 1.000098002729595
    limiting stress 1.5 half drop time 3.465735902799726


**2027-01-01 03:49:31 UTC** · Manuscript review

    The creep threshold is computed from first passage, not assigned by the flow curve. The bulk strain bound closes the rate-controlled argument. Auxiliary quadrature and a time step check use the same excess and layer parameters.

## Revision · 2027-01-01 06:39:13 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17764#issuecomment-8273395865)

Withdrew the independent-layer argument after evaluating its larger second jump. Replaced it with a convex coupled dissipation law and continuous contact loss. Derived the contrast instability, the active-set transition and permanent bulk arrest for both protocols. Compared with Moorcroft and Fielding and checked both integrations on a remote CPU.

Whole problem via the viscoelastic-model option, for a specified rested material with collective plastic dissipation.
