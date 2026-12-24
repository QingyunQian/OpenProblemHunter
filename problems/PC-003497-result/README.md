# PC-3497 · The central charge counts reliably inferable uniform labels in one critical ground state

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Learning-theoretic formulation of quantum criticality and relation between conformal central charge and effective latent parameters](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3497)

**Full solution**. A single-copy inference game with arbitrary collective readout on an interval and a hidden label generated on its complement.

At fixed agreement and uniformity tolerances with sum below one, the maximum label alphabet is $`(\ell/a)^{c/3+o(1)}`$. Thus the effective number of learnable binary parameters grows as $`(c/3)\log_2(\ell/a)`$. Restricting readout to a fixed register removes the growth.

The game allows knowledge of the ground state and collective measurements. It does not require separated spin-by-spin readout. The result assumes the fixed-order Rényi asymptotics on both sides of one and does not deduce them from von Neumann scaling alone.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
