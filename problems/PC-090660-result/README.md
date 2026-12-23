# PC-90660 · The Debye–Hückel limit for canonical fermionic jellium by screened splitting and cell-count trials

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[The Debye–Hückel limiting law for the electron gas at positive temperature](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90660)

**Full solution**. The fixed-temperature three-dimensional Task and milestones 1–3, including the classical point plasma.

For every fixed positive inverse temperature, $`\lim_{\rho\downarrow0}\beta(f-f_0)/\kappa^3=-1/(12\pi)`$. The proof gives both classical bounds and an antisymmetric trial density matrix for the quantum upper bound.

The claim is for the stated ordinary thermodynamic limit followed by low density. The treatment does not include mobile positive charges or fixed degeneracy. The argument is analytic and warrants independent scrutiny.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
