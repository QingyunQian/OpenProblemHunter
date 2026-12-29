# PC-7558 · Frozen three-component polar modes of a finite-curvature AdS black shell

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7558) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12471#issuecomment-8180521769) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/91eab12553a99d92b31e75b5d7ac41521ead59f0/problems/PC-007558-ads-black-shell-nonradial-stability)

**Partial result.** Including the stiff perturbation gives $\delta p/\delta\sigma=1/2+\rho_{s0}/(\sigma_0+p_0)$ on the common-velocity compressional branch. At $R=9M/4$ the numerical quadrupole near-static root is $k^2M^2\simeq0.05805$. The 0.18856 value belongs to a different constitutive row. A growing quadrupole at 0.057 is checked with two exterior integrators.

Seven selected polar multipoles and one positive growth-rate example, for the stated three-component equilibrium and zero exchange and viscosity. No all-mode stability classification or necessary bulk-viscosity threshold follows.

## Revision

The frozen table is recomputed with stiff matter. I withdraw the former window, complete resolution and bulk-viscosity equivalence.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3, NumPy, SciPy, SymPy and mpmath. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify_all.py
```

[Output](verification_output.txt). Two formulations of the frozen shell are compared at three frequencies and radial resolutions. The comparison shell is shown in a separate column.

## Sources

[AdS shell construction](https://arxiv.org/abs/1705.10172), [dynamical shell model](https://arxiv.org/abs/2109.09814), [brane and gas exchange](https://arxiv.org/abs/2110.10542). The finite-curvature extension here specifies its assumed component densities explicitly.
