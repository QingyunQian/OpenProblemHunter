# Research session excerpts for PC-4618

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The proof first specifies what part of sheet randomness survives velocity resolution, then uses two thicknesses in the collar estimate for distinct purposes. The counterexample was checked on a fixed time integral to respect the timing clarification.

## Contributing session

2027-01-01 UTC
01:13  Examined the posted definition of averaged dissipation and the fixed-force condition.
01:25  Checked both issue spellings and the archived topics. Found the timing challenge.
01:26  Reviewed Kato's wall criterion and searched for lower bounds from the Euler trace. Recorded the two corrector thicknesses and the shear example.
01:27  Wrote the comparison and variance estimates. Checked the 3/5 power, the simply connected curl argument and the odd sine mesh normalization.

## Earlier working manuscript

## Energy and stochastic vorticity

On a simply connected vessel with a smooth Euler solution, nondegeneracy in resolved spacetime velocity is equivalent to nondegeneracy on some compactly supported vorticity test. A Kato corrector makes the latter imply positive mean dissipation already on the viscous wall scale. A different choice of corrector thickness, ν^{4/5}, coupled to the trace of Euler yields a deterministic lower bound of order ν^{3/5} for dissipation when that trace is nonzero. A pressure- or force-driven shear starting from zero supplies an explicit weak anomaly without stochasticity and with no separating sheets.


## Recorded events in the coordinating session

**2027-01-01 01:27:53 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics 6aaef94184e3d24930ca7bfbc33a21c2889f1af2 in data/commons/p/230.json and the proposed manuscript.

**2027-01-01 01:27:54 UTC** · Prior submissions

    GitHub issue search in all states for PC-4618 and PC-004618. Results by number: 3623.

**2027-01-01 01:27:54 UTC** · Literature search

    Eulerian spontaneous stochasticity randomly forced Kato dissipation boundary layer weak anomaly smooth limit 2026

**2027-01-01 01:33:26 UTC** · Manuscript review

    For δ=ν the two collar costs in the relative energy inequality are proportional to √Dν and Dν. For δ=ν^{4/5}, dissipation o(ν^{3/5}) makes both o(ν^{2/5}), contradicting the nonzero Euler trace. The odd sine grid has spacing 2√ν and the height-averaged derivative norm has the Parseval factor 1/2. The shear force is independent of viscosity.
