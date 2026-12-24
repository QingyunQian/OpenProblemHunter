# PC-3497 · The central charge counts reliably inferable uniform labels in one critical ground state

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Learning-theoretic formulation of quantum criticality and relation between conformal central charge and effective latent parameters](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3497)

**Partial result**. A single-copy uniform-label inference game with arbitrary collective readout on an interval and a hidden label generated on its complement.

At fixed agreement and uniformity tolerances with sum below one, the maximum label alphabet is $`(\ell/a)^{c/3+o(1)}`$, so the number of reliably inferable shared label bits $`k=\log_2 M`$ grows as $`(c/3)\log_2(\ell/a)`$ (collapsing to $`O(1)`$ under fixed-register readout). Scope: $`k=\log_2 M`$ counts inferable label bits growing with $`\ell/a`$ rather than a fixed latent-parameter count $`k`$ in the sense of Eq. (3) of arXiv:2309.13898 ($`I\approx (k/2)\log_2 N`$). Compared with Czech et al. (arXiv:1410.1540, Sec. 4, Eqs. 38–41, smooth min-/max-entropies $`(c/3)\log(\ell/a)`$) and Orús et al. (quant-ph/0509023, exact single-copy distillation $`(c/6)\log L`$), the fixed error tolerance accounts for $`c/3`$ vs $`c/6`$, while our contribution is the operational label game (at arbitrary fixed $`c>0`$) and its matching converse for arbitrary collective POVMs.

The game allows knowledge of the ground state and collective measurements. It does not require separated spin-by-spin readout. The result assumes the fixed-order Rényi asymptotics on both sides of one and does not deduce them from von Neumann scaling alone.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
