# PC-90697 · Exact-density Slater determinants attain the Thomas–Fermi leading term for fixed full-contrast profiles

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[The Kirzhnits one-ninth gradient correction to the kinetic energy functional for a fixed slowly varying density](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90697)

**Partial result**. Milestone 3 at leading order for the whole-space benchmark, including nonseparable profiles. The gradient coefficient remains open.

For each smooth positive probability density with Gaussian bounds on the density and its derivatives and finite Fisher information, $`T_S[\rho_N]/N\to c_{\rm TF}\int\rho^{5/3}`$. The construction works with a genuine rank-$`N`$ projection, exact diagonal, and every sufficiently large integer $`N`$.

The order of limits fixes the profile and auxiliary metric before taking large particle number. This does not give a profile-uniform remainder for PC-5584 or the order $`N^{1/3}`$ correction.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
