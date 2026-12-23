# PC-3230 · An exact spatial stress cutoff can separate from the viscosity length in three dimensions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Scaling exponent relating the solidity length to structural relaxation time in ultraviscous liquids](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3230)

**Partial result**. The comparison of the two lengths at fixed observation time divided by relaxation time. I solve a compressible, overdamped transient-stress model and give a criterion for whether a solid-like signal is even visible.

At $`t=h\tau_\alpha`$, for every fixed contrast in $`(0,1)`$ the outer fourth-harmonic cutoff is asymptotic to an explicit constant times $`\sqrt{Gt/\zeta}`$ when the viscosity scale $`l=o(\sqrt{Gt/\zeta})`$. If $`l`$ dominates this scale, the maximum contrast is $`O((Gt/\zeta)^2/l^4)`$. A passive example has a cubic inverse viscosity tail in wave number, $`l\propto\tau_\alpha^{1/3}`$, and a spatial cutoff proportional to $`\tau_\alpha^{1/2}`$.

The model tests whether one exponent can be inferred from another. It does not determine the exponent of a specific molecular liquid. The observation uses a local shear impulse and a relative angular threshold.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
