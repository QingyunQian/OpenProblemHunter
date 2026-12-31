# Research session excerpts for PC-91644

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The construction retains the earlier clipping and antisymmetric correction. Computing the unweighted finite-step Gaussian response permits a separate return bound with a geometric stopping comparison. Both ingredients enter the same visibility estimate.

## Contributing session

2026-12-31 22:32 UTC | Read PC-091644 in the official data/commons/p/4582.json and searched issues across all states. Identified #16184 as the all-POVM visibility baseline.
2026-12-31 22:34 UTC | Read the pinned proof of #16184, the Zhang and Chen Gaussian update and the earlier Goel locality comparison. Distinguished projective-versus-general and all-POVM claims.
2026-12-31 22:36 UTC | Derived the exponential comparison outside a unit disk with quadratic interior and evaluated the unweighted Gaussian response by an integral over the inverse squared length. Repeated the issue search and checked the step and correction constants.
2026-12-31 22:38 UTC | Wrote the radial response, the return inequality and the completion of the local model. Reviewed normalized densities, martingale increment variance, geometric discount, common randomness and the explicit visibility comparison.

## Recorded events in the coordinating session

**2026-12-31 22:39:11 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics dc7e5f8300b63fd3cbba3b931f3256fbcf8a92e5 in data/commons/p/4582.json and the proposed manuscript.

**2026-12-31 22:39:11 UTC** · Prior submissions

    GitHub issue search in all states for PC-91644 and PC-091644. Results by number: 16449, 15987, 16184.

**2026-12-31 22:39:11 UTC** · Literature search

    Werner locality Bell nonlocality visibility arbitrary finite POVMs beyond steering threshold 1-1/d Gaussian

**2026-12-31 22:40:25 UTC** · Manuscript review

    Verified the Gaussian transition shifts the projected squared length by h and keeps a uniform phase. Conditioning on the two starting radii makes the total radius deterministic after n steps and gives the integral in (3). The return comparison handles the step crossing radius one from either side, and the sub-Markov square inequality yields (4). The shared branch weights do not depend on settings, the antisymmetric sums preserve normalization, and the final extrapolation cancels the full error matrix. The relative gain is 3.6w, at least 2.4.
