# PC-15728 · Vacuum-dimer calibration exposes unresolved projection errors in the polaron comparison

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015728/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14129#issuecomment-8209993517) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/d6eec1f6d13a2196b54c1c9273fea4a4b04894a5/problems/atomic-molecular/PC-015728-bose-polaron-strong-coupling-ground-state)

**Partial result.** For equal masses and inverse scattering length 0.05, the radial reference is μE = −0.00134473. The finite projection PIGS and DMC tests fail to reproduce it consistently. I withdraw the cross-method validation and the claimed ordering of variational accuracy.

This is a negative benchmark at one two-body parameter point, with a finite-difference check. It gives no converged polaron energy, residue, cloud population, phase boundary or many-body ordering.

The omitted dimer is now tested with both engines, two time steps and two trial parameters. The discrepancy is larger than the internal error estimates in several runs.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy, SciPy and g++ with OpenMP. Run python3 -B radial.py and python3 -B audit.py. Compare [radial.txt](radial.txt) and [audit.txt](audit.txt). Stochastic errors are diagnostics only. The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- https://arxiv.org/abs/2306.09075 (A. Christianen, J. I. Cirac, and R. Schmidt, Phase diagram for strong-coupling Bose polarons, SciPost Phys. 16, 067 (2024) — opened and read verbatim from LaTeX source and Fig. 8)
- https://arxiv.org/abs/2501.09618 (P. Massignan, R. Schmidt, G. E. Astrakharchik, A. Imamoglu, M. Zwierlein, J. J. Arlt, and G. M. Bruun, Polarons in atomic gases and two-dimensional semiconductors, Rev. Mod. Phys. 98, 035002 (2026) — opened and read verbatim from LaTeX source)
