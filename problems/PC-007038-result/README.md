# PC-7038 · A positive displacement completion and a quadratic Hausdorff law for the unrestricted moment problem

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Explicit characterization of reduced states lacking naturally correlated system-bath extensions and accuracy of the variational bound](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7038)

**Partial result**. Continuum moment interpretation of the written constraints, with no uniform bound on the displacement as the spin marginal approaches rank one. I distinguish it from a stronger uniform perturbation problem.

On the time-smeared thermal field algebra the forbidden set is exactly the pure sphere for nonzero coupling. The closed trial region has Hausdorff distance $`c\lambda^2+o(\lambda^2)`$ from it. I give an explicit convergent scalar formula for $`0<c<\infty`$ using the Drude poles. The trial region is not an inner bound for the literal unrestricted fixed-coupling completion problem.

The continuum convention matters. The Hermitian corrections are functionals on smeared observables, with a positive state at the end. No global trace-class thermal density exists for an infinite continuum. An additional normality condition for all negative times, a uniform perturbative norm bound or a fixed joint ansatz would change the problem. I do not solve those stronger versions.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
