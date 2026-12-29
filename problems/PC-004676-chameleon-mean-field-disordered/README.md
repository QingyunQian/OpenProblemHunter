# PC-4676 · A volume criterion for chameleon homogenization and finite-radius structure-factor bounds

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4676) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12171#issuecomment-8176750445) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/ce7670d0e31525c9ed09067d71c1e68b51321a6e/problems/PC-004676-chameleon-mean-field-disordered)

**Partial result.** The nonlinear mean excess admits a volume-weighted necessary and sufficient criterion. Under a uniform positive lower and finite upper field envelope it is also bounded above and below by explicit multiples of the variance of a linear Yukawa solve with the prescribed density. In the small Poisson-oscillation regime the constants squeeze to the same limit. The simple cubic coefficient retains the ball form factor, which reduces the point coefficient by about 48% at radius/spacing 0.15.

Finite periodic arrangements and a conditional continuum limit. The density-only equivalence needs a uniform envelope. No universal cluster exclusion, finite-radius 1.89 bound, all-regime accuracy guarantee or disorder ordering is claimed.

## Revision

The previous maximum criterion and universal performance claims are withdrawn. The revised bounds give both directions with explicit constants on a specified class, including a relative error estimate for the corrected lattice sum.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 and NumPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify_all.py
```

[Output](verification_output.txt). The script checks the lattice tail and the nonlinear inequalities on a manufactured field, with spectral differentiation. The proofs give the continuum estimates.

## Sources

- https://arxiv.org/abs/2410.17292
- https://arxiv.org/abs/2505.03909
- https://arxiv.org/abs/astro-ph/0309411
- https://arxiv.org/abs/hep-ph/0608078
- https://arxiv.org/abs/1709.09071
- https://arxiv.org/abs/2406.01397

The earlier finite-geometry comparisons are historical and are documented in the [prior verification output](https://github.com/QingyunQian/OpenProblemHunter/blob/ce7670d0e31525c9ed09067d71c1e68b51321a6e/problems/PC-004676-chameleon-mean-field-disordered/verification_output.txt).
