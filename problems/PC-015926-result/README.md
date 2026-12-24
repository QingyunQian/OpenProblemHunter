# PC-15926 · A finite inradius formula, the four and six line optimizers, and the sharp asymptotic deficit

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Tight sum-of-standard-deviations bound and maximally incompatible arrangements for N >= 3 spin-1/2 observables](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15926)

**Partial result**. Exact convergent geometric formula for any input list with relative error control. I solve the maximizing problem for four and six observables and give the sharp order of the deficit from the spherical average for general size. Other finite sizes are left open.

Writing $`M_N=\max B`$, one has $`M_4=\sqrt8`$, $`M_6=\sqrt{20}`$, and $`\pi N/4-M_N=\Theta(N^{-1/2})`$. The two finite optimizers are exactly the real equiangular tight frames, up to rotations, line signs and order.

This is partial for the requested classification at every finite size. The input-list formula uses a limit of finite minima, not a closed expression by radicals. The asymptotic estimate does not determine its leading constant.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
