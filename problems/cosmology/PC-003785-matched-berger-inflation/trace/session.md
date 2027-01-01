# Research session excerpts for PC-3785

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The comparison holds the whole compact disturbance fixed while replacing its distant extension. The curvature constraint is balanced first by Cotton–York shear and scalar velocity, then by a radial mass equation in the field collar. A strict causal margin protects the homogeneous computation of both threshold crossings. The comparison leaves open the effect of contact with the collar or periodic exterior. The result is partial.

## Contributing session

2026-12-31 UTC. 22:32 read the official PC-3785 prompt, the accepted scope of #8440 and the prior challenge via an all-state issue search. Compared spherical and inhomogeneous inflation studies including 2607.06441 and 2509.26470.
22:33 consulted Gourgoulhon chapter 6 on the Cotton–York tensor. Constructed the shear and the two compensation collars. Derived the quadrature for the round threshold and the continuation to the smooth end of inflation.
22:33–22:35 wrote the exact matched initial data and homogeneous evolution proof. Rechecked the sign of the momentum constraint, the mass equation, the free positive root of the velocity, the nonzero exit velocity, the proper radii and the causal margin for a central ball. This is an analytic local comparison without a numerical threshold estimate.

## Recorded events in the coordinating session

**2026-12-31 22:35:24 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics dc7e5f8300b63fd3cbba3b931f3256fbcf8a92e5 in data/commons/p/189.json and the proposed manuscript.

**2026-12-31 22:35:25 UTC** · Prior submissions

    GitHub issue search in all states for PC-3785 and PC-003785. Results by number: 10173, 8440, 3785.

**2026-12-31 22:35:25 UTC** · Literature search

    numerical relativity inflation initial conditions inhomogeneities periodic torus asymptotically FLRW large curvature 60 efolds

**2026-12-31 22:35:55 UTC** · Manuscript review

    Checked the expanding-sign momentum constraint on the scalar ramp and the mass equation with the radial inverse metric factor. At the smallest initial H the maximal ramp drop is 0.0175 H₀, leaving H_b above 1.03 H₀. At zero anisotropy the scalar velocity is positive even after the finite 60-fold interval. The reparameterized exit has a simple root and the round causal integral is strictly below π/4. The threshold transfers to an entire small congruence of central geodesics in both geometries. None of these arguments asserts a global threshold for an arbitrary profile.

**2027-01-01 00:02:39 UTC** · Review correction

    The compact cell including the compensating collar agrees in both constructions. At fixed curvature the homogeneous equations have no cap angle dependence up to the causally protected exit. Equation (5) therefore describes a curvature threshold only when amplitude is held fixed.
