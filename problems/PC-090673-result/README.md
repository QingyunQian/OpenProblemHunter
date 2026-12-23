# PC-90673 · An inverse cube-root upper bound on ballistic weight away from three interaction resonances

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[No ballistic transport without integrability: prove that the Drude weight of a non-integrable fermion chain vanishes at every positive temperature](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90673)

**Partial result**. Milestone 1 in a strong-interaction limit, including the ray $`(V,W)=(3s/2,s)`$ as $`s\to\infty`$. The estimate is for the actual finite-coupling dynamics with the thermodynamic limit first.

For $`M=\min(|V|,|V-W|,|V-2W|)\ge1`$ the infinite-temperature Drude weight satisfies $`D_{\rm tr}\le C M^{-1/3}`$ with an absolute constant. No finite nonzero interaction is claimed to have exactly zero weight.

No dynamical approximation by a projected model at long times is used. The exceptional lines arise from the diagonal energy denominators and need not be phase boundaries.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
