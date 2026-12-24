# PC-8109 · Accelerated Born–Infeld germs with openness only within the analytic compatibility class

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Local finiteness of an accelerated Born–Infeld point charge’s field energy and momentum](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8109)

**Partial result**. Prescribed analytic acceleration and a family of singular initial data satisfying all orders of compatibility at the charge. I prove local existence and integrability for that family. Openness is relative to the analytic compatibility conditions below, with independent smooth exterior perturbations.

A change of tangential variables reduces the full nonlinear equations to a regular singular radial system with shifts 0 and 2. A convergent majorant gives solutions with energy density $`O(r^{-2})`$ in a tube about the charge. The data include time-dependent and angularly nonconstant free traces.

This gives no claim of Sobolev well-posedness at a point source or openness among all data satisfying Gauss alone. It is an existence construction with restrictive but explicit compatibility at the singularity.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
