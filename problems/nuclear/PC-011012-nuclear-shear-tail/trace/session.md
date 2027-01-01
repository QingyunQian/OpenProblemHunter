# Research session excerpts for PC-11012

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

I compared the stress definitions to the Breit matrix element, checked the common and relative error budgets separately, and reviewed what the helium measurement alone can constrain.

## Contributing session

2027-01-01 UTC.
01:20–01:22 Read the official radius definitions. At 01:33 checked the problem against archive paths and both ID spellings across all issue states.
01:38–01:39 Checked the mean-field radius equations and coherent helium measurement and saved a first stress-transform manuscript.
01:39–01:40 Derived the two integration-by-parts identities, exact cut-plane normalization and the separate error tests.
01:40 Saved the English solution, scope, references and claim.

## Earlier working manuscript

# A third independent form-factor functional

Mass, scalar and spin-two squared radii are linear in the forward slope and the forward D-term. For a spherical stress one can integrate its shear density directly to get a different momentum integral from a slope. Analytic form factors with tiny deviations on a measured spacelike band can change this integral by a fixed amount. A model-controlled extraction should bound the tail and distinguish a measured Compton form factor from a total QCD moment.


## Recorded events in the coordinating session

**2027-01-01 01:40:34 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics 6aaef94184e3d24930ca7bfbc33a21c2889f1af2 in data/commons/p/550.json and the proposed manuscript.

**2027-01-01 01:40:35 UTC** · Prior submissions

    GitHub issue search in all states for PC-11012 and PC-011012. Results by number: none.

**2027-01-01 01:40:35 UTC** · Literature search

    spin zero nuclear stress shear radius recoil Breit D form factor nuclear strong force tail

**2027-01-01 01:59:43 UTC** · Manuscript review

    I checked the recoil derivative with t=−Q² and both integrations by parts. The Q-weighted integral of the conformal perturbation reduces to the sum of two beta functions, so its prescribed shift survives even while the low-momentum error vanishes. The shear error uses the smallest permitted absolute denominator.

## Revision · 2027-01-01 06:11:54 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17701#issuecomment-8273031415)

Derived both radial moment factors from conservation, cited the two earlier formulas and separated the finite-band obstruction from that identity.

Exact reduction for a spin-zero Breit-frame extraction, finite-band instability of the shear radius and quantitative requirements for a model-controlled separation.
