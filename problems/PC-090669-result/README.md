# PC-90669 · The quasiparticle entropy formula for a constrained Bethe chain with momentum-dependent scattering

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Entanglement growth after a quench: prove the Alba–Calabrese quasiparticle formula for the XXZ chain](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90669)

**Partial result**. Milestone 1 in the stated scattering-phase sense. The model is the nearest-exclusion hopping chain at density 1/3 after a period-three product quench.

For hopping 1/2 and initial pattern 100, the entropy per site at fixed $`t/\ell=\zeta`$ tends to $`(2\ln2/3)\int_{-\pi}^{\pi}\min(1,3\zeta|\sin k|)\,dk/(2\pi)`$. The iterated two-cut growth rate is $`4\ln2/\pi`$ along complete periods.

The scattering phase is linear in the momentum difference, with constant spatial shift. This is an interacting exclusion model reducible to free hopping in particle coordinates. It does not settle the easy-axis XXZ Néel quench.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
