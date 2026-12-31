# Research session excerpts for PC-6467

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

Subtracting the smooth core isolates a difference of stress tensors with small twist. Conservation makes meridional pressure an integral of one null component. Positive weights then control transport to the equator. Rotation averages allow a test in the weak limit even if finite-rank stresses oscillate.

## Contributing session

2026-12-31 UTC. 22:12 examined the official PC-6467 page, searched for both issue-number forms across all states and checked the original Grey Galaxy and revolving state construction in 2305.08922.
22:15 consulted 2512.00158v2 and the descendant discussion of 2305.08922. Searched for boundary null-stress or Ward-identity constraints at finite coupling. Derived the positive weights by integrating the meridional conservation law separately on the two hemispheres.
22:16 wrote the criterion and rechecked the southern integration sign, the coefficient of meridional pressure, the rotation smearing of spin, and the example of narrow inclined great circles. The null-projection conditions are imposed on a difference and are not presumed in the finite-coupling theory.

## Recorded events in the coordinating session

**2026-12-31 22:18:27 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics dc7e5f8300b63fd3cbba3b931f3256fbcf8a92e5 in data/commons/p/323.json and the proposed manuscript.

**2026-12-31 22:18:28 UTC** · Prior submissions

    GitHub issue search in all states for PC-6467 and PC-006467. Results by number: none.

**2026-12-31 22:18:28 UTC** · Literature search

    rotating ABJM CFT thermodynamic speed light equator stress distribution positive energy extremal Kerr entropy AdS

**2026-12-31 22:19:31 UTC** · Manuscript review

    The meridional conservation law gives $(s^3p)'=s^2 c a$ on both hemispheres, reversing orientation at the south pole. I checked the kernel on the constant function, the twist weights and the sign of the smoothed spin rotation factor. The great-circle example saturates the exponent without asserting microscopic realizability.
