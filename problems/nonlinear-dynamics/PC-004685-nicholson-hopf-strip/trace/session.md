# Research session excerpts for PC-4685

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The uniform trapping argument was checked at the endpoint b=2 first. A tangent multiplier gives a non-strict quadratic inequality. The signed cubic remainder is handled by extracting the odd harmonics before absorbing the remaining terms into the fourth power.

## Contributing session

2027-01-01 UTC
01:30  Read the expert problem and known sufficient conditions. Found no corresponding archive folder. Searched all issue states in both spellings, with unrelated numeric hits only.
01:31  Checked the local and global criteria against the cited literature. Wrote the first strip argument and its frequency separation observation.
01:32  Completed the proof of the tangent-line estimate, uniform trap and finite-window fourth-moment bound. Checked the precise sufficient inequality in Liz, Tkachenko and Trofimchuk, Theorem 2.1.

## Earlier working manuscript

## A uniform strip next to the delay-independent boundary

Put b=log(p/δ)=2+ε and center the dimensionless population at b. Its restoring feedback is h(y)=(1+ε)y−ε y²/2−(1−ε)y³/6+O(y⁴). The Popov line at the first imaginary root gives a nonpositive integrated sector defect yh−h²/(1+ε), up to interval endpoints. Its cubic term has no sign. The equation itself suppresses that term because frequencies near odd multiples of π cannot form a triple summing to zero. Away from those bands the linear operator is bounded below uniformly, so the integral of y³ costs a small multiple of the fourth moment plus endpoints. A trapping interval shrinking to the equilibrium at ε=0 then gives global convergence in a strip reaching the local stability threshold.


## Recorded events in the coordinating session

**2027-01-01 01:33:10 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics 6aaef94184e3d24930ca7bfbc33a21c2889f1af2 in data/commons/p/234.json and the proposed manuscript.

**2027-01-01 01:33:11 UTC** · Prior submissions

    GitHub issue search in all states for PC-4685 and PC-004685. Results by number: 8327, 8666, 8841.

**2027-01-01 01:33:11 UTC** · Literature search

    Nicholson blowflies global stability first Hopf 2 log p delta global attractivity near 2 all delay

**2027-01-01 01:40:06 UTC** · Manuscript review

    At the crossing the real part of the inverse root derivative is positive. The chosen multiplier cancels the derivative at the first phase π. The high-frequency envelope estimate uses q of order δ⁻². Outside the odd harmonic windows the real part is uniformly positive, and the cutoff derivative gives two point masses controlled in the weighted L² estimate. No three frequencies in the windows can sum to zero.
