# PC-11735 · The exact energy-resolved mean participation ratio of iid dark states by tagged-emitter averaging

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Large-N mean inverse participation ratio of dark states in the disordered single-excitation Tavis-Cummings (random arrowhead) model](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11735)

**Full solution**. The disorder and eigenstate averaged inverse participation ratio in a bulk energy window. The result includes the box distribution throughout its open band, with a simultaneous shrinking-window limit there, and a sequential limit for general densities at almost every occupied energy.

Write $`h(e)=\operatorname{pv}\int \rho(w)/(e-w)\,dw`$, $`\alpha=(e/g^2-h(e))/\rho(e)`$ and $`B(u)=\sqrt\pi e^{-u^2}+\pi u\,\mathrm{erf}(u)`$. The answer is $`1-\int_{\mathbb R} e^{-2u^2}B(u)/(B(u)^2+\alpha^2u^2)\,du`$. At the center of a centered box it is about 0.39868128 for every fixed nonzero coupling. The integral is strictly increasing in the absolute detuning parameter and approaches one at infinity.

Fixed nonzero collective coupling and independent bare levels with a density. The bulk answer is an averaged limit. No concentration of individual eigenvector IPRs is assumed. The included finite-size comparison and decimal quadrature are diagnostics, not error certificates.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
